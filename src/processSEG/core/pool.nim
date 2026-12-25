## `ProcessPool`: persistent worker threads that apply a `PipelinePlan`
## across the rows of a block (the integration doc's "Threading model").
##
## ```nim
## var pool = newProcessPool(workers = 4)        # once: threads start here
## let plan = flow.compile(float32, dtMs = 2, samples = 2001)
## pool.apply(plan, raw, processed, meta)        # per frame or chunk; blocks
## pool.apply(plan, samples, meta)               # in place
## pool.correlateInto(corr, raw, correlated, meta) # vibroseis correlation
## pool.traceAmplitudeInto(raw, meta, AmplitudeParams(), amps) # amplitude QC
## pool.pickInto(picker, raw, meta, picks)       # first breaks
## pool.pickInto(picker, raw, meta, picks, earlier) # and the onsets before them
## pool.averageSpectrogramInto(sg, raw, meta, amp) # averaged spectrogram
## pool.fkAmplitudeInto(fk, raw, meta, 0, amp)   # f-k amplitude
## pool.averageAmplitudeInto(sp, raw, meta, firstCol, amp) # averaged spectrum
## ```
##
## **Workers.** The threads start once, in `newProcessPool`, sleep on a
## condition variable between jobs and are joined when the pool is
## destroyed, so a job costs a wake-up and a join on a counter, not a thread
## start. Each worker owns its `Workspace` and grows it to the plan's size on
## its first job (`reserve` is a no-op after that): the caller never handles
## workspaces.
##
## **A job.** `apply` validates its arguments on the caller's thread (it
## raises `ValueError` as `PipelinePlan.apply` does, before any sample
## changes) and returns when every worker is done. The workers take the rows
## in runs of about 256 KB of samples, each from a shared counter as it
## finishes its last one, so a block whose rows differ in cost (dead or
## short traces, a busy core) is still shared out evenly. The result is
## identical to the single-thread `apply`, bit for bit. A per-panel
## normalization needs the whole panel: its factor is computed by one
## worker over every row, then the next part of the plan runs on all
## workers again.
##
## **What crosses threads.** No managed value does: a tensor's storage is
## reference counted without atomics, and copying a seq (a plan holds some)
## allocates on the thread that copies it. `apply` passes raw pointers to the
## plan, the rows and the meta, and because it blocks until every worker is
## done, they outlive the work. Each worker's `Workspace` is its own thread's
## variable.
##
## **Callers.** One job runs at a time per pool; a second caller (from
## another thread, through a pointer to the pool) waits for the first to
## finish. A pool cannot be copied; move it. Destroying it stops and joins
## its workers, so it must not be destroyed while another thread is in
## `apply`. A viewer that wants to abandon a frame checks `plan.generation`
## before drawing.

import std/[atomics, locks, math]
import parseSEG
import rows, types, workspace
import ../pipeline
import ../vibroseis/correlate
import ../qc/[amplitude, firstbreak]
from ../fft/plan import fftLanes, lanesFor
import ../fft/spectrogram
from ../fft/fk import FkPlan
import ../fft/fk as fk
import ../fft/spectrum
from ../filter/iir import iirLanes

type
  JobFn = proc(ctx: pointer, worker: int, ws: var Workspace) {.nimcall,
      gcsafe, raises: [].}

  WorkerArg = object
    state: ptr PoolState
    index: int

  PoolState = object
    lock: Lock          # guards everything below
    wake: Cond          # a new job or stop, for the workers
    done: Cond          # pending reached 0, for the caller
    call: Lock          # one apply at a time
    jobId: int          # bumped for each job; workers run each id once
    pending: int        # workers still on the current job
    stop: bool
    fn: JobFn
    ctx: pointer
    workers: int
    threads: ptr UncheckedArray[Thread[WorkerArg]]
    partialRaw: pointer # grow-once batch partials (caller thread)
    partial: ptr UncheckedArray[float64]
    partialCap: int
    counts: ptr UncheckedArray[int]
    countsCap: int

  ProcessPool* = object
    ## Persistent worker threads with a private workspace each. Construct with
    ## `newProcessPool`. Calls using the same pool wait for any job already in
    ## progress. Move the pool to transfer ownership. Destruction stops and joins
    ## its workers when the pool is idle.
    state: ptr PoolState

proc `=destroy`*(p: ProcessPool) =
  ## Stops the workers (they finish no job: the pool is idle when destroyed)
  ## and joins them.
  if p.state != nil:
    let s = p.state
    acquire s.lock
    s.stop = true
    broadcast s.wake
    release s.lock
    for i in 0 ..< s.workers:
      joinThread(s.threads[i])
    deinitCond s.wake
    deinitCond s.done
    deinitLock s.lock
    deinitLock s.call
    deallocShared s.threads
    if s.partialRaw != nil: deallocShared s.partialRaw
    if s.counts != nil: deallocShared s.counts
    deallocShared s

proc `=wasMoved`*(p: var ProcessPool) =
  ## Leaves `p` without workers, so destroying it does nothing.
  p.state = nil

proc `=copy`*(dst: var ProcessPool, src: ProcessPool) {.error.}
  ## A pool cannot be copied (a compile error); move it.
proc `=dup`*(src: ProcessPool): ProcessPool {.error.}
  ## A pool cannot be copied (a compile error); move it.

proc workerLoop(a: WorkerArg) {.thread.} =
  let s = a.state
  var ws = initWorkspace()
  var seen = 0
  while true:
    acquire s.lock
    while not s.stop and s.jobId == seen:
      wait s.wake, s.lock
    if s.stop:
      release s.lock
      break
    seen = s.jobId
    let fn = s.fn
    let ctx = s.ctx
    release s.lock
    fn(ctx, a.index, ws)
    acquire s.lock
    dec s.pending
    if s.pending == 0:
      signal s.done
    release s.lock

proc newProcessPool*(workers = 4): ProcessPool =
  ## A pool of `workers` threads, started now. Raises `ValueError` for
  ## `workers < 1`, and `ResourceExhaustedError` when the OS refuses a thread
  ## (the threads already started are joined). A defect on a worker (a
  ## failed assertion, out of memory) ends the process, as on any thread.
  if workers < 1:
    raise newException(ValueError, "a pool needs workers ≥ 1, got " & $workers)
  let s = createShared(PoolState)
  initLock s.lock
  initLock s.call
  initCond s.wake
  initCond s.done
  s.workers = workers
  s.threads = cast[ptr UncheckedArray[Thread[WorkerArg]]](allocShared0(
    sizeof(Thread[WorkerArg]) * workers))
  result.state = s
  for i in 0 ..< workers:
    try:
      createThread(s.threads[i], workerLoop, WorkerArg(state: s, index: i))
    except ResourceExhaustedError:
      s.workers = i # =destroy joins only the threads that started
      raise

func workers*(p: ProcessPool): int {.inline, raises: [].} =
  ## The number of worker threads (0 for a pool moved from or never made).
  if p.state == nil: 0 else: p.state.workers

proc run(s: ptr PoolState, fn: JobFn, ctx: pointer) {.raises: [].} =
  ## Runs `fn` on every worker and waits for all of them. The caller holds
  ## `s.call`.
  acquire s.lock
  s.fn = fn
  s.ctx = ctx
  s.pending = s.workers
  inc s.jobId
  broadcast s.wake
  while s.pending > 0:
    wait s.done, s.lock
  release s.lock

proc runEmpty(ctx: pointer, worker: int, ws: var Workspace) {.nimcall,
    gcsafe, raises: [].} =
  discard

proc ping*(p: ProcessPool) =
  ## Runs an empty job on every worker and waits: the pool's per-job
  ## overhead, for benchmarks; also a way to check the workers are up. An
  ## `AssertionDefect` for a pool moved from or never made.
  doAssert p.state != nil, "a ProcessPool must come from newProcessPool"
  acquire p.state.call
  run(p.state, runEmpty, nil)
  release p.state.call

# ---------------------------------------------------------------- row runs --

type
  RowQueue = object
    ## The rows of a job, handed out in runs of `grain` rows to whichever
    ## worker asks next (one fixed range per worker ran a
    ## block whose first half was dead at half speed).
    next: Atomic[int]
    rows, grain: int

const runBytes = 256 * 1024 # of samples per run: the tile of `runPart`

proc reset(q: var RowQueue, rows, cols, sampleBytes: int, batch = fftLanes) =
  ## A queue of `rows` rows of `cols` samples of `sampleBytes` bytes each,
  ## in runs of whole batches of `batch` rows. The default is `fftLanes`,
  ## a multiple of every `lanesFor` width (8, 4 and 2), so a run starts on
  ## a lane of the width the FFT uses.
  q.rows = rows
  q.grain = max(batch, runBytes div max(1, cols * sampleBytes) div batch * batch)
  q.next.store(0)

template eachRun(q: var RowQueue, span, body: untyped) =
  ## Runs `body` with `span`, a `Slice[int]` of rows, for each run this
  ## thread gets from `q`, until none is left.
  while true:
    let first = q.next.fetchAdd(q.grain)
    if first >= q.rows: break
    let span {.inject.} = first .. min(q.rows, first + q.grain) - 1
    body

# -------------------------------------------------------------------- apply --

type
  ApplyCtx[T: SampleType] = object
    plan: ptr PipelinePlan[T]
    src, dst: RowBlock[T] # src has no rows for an in-place apply
    meta: ChunkMeta
    part: int
    factor: float64
    queue: RowQueue

proc partJob[T](ctx: pointer, worker: int, ws: var Workspace) {.nimcall,
    gcsafe, raises: [].} =
  let c = cast[ptr ApplyCtx[T]](ctx)
  try:
    ws.reserve(c.plan[].workspaceSize)
    let fromSrc = c.part == 0 and c.src.len > 0
    c.queue.eachRun(span):
      let src = (if fromSrc: c.src.sub(span) else: RowBlock[T]())
      c.plan[].runPart(src, c.dst.sub(span), c.meta.sub(span), c.part, c.factor, ws)
  except ValueError as e:
    raiseAssert "checked by apply: " & e.msg

proc panelJob[T](ctx: pointer, worker: int, ws: var Workspace) {.nimcall,
    gcsafe, raises: [].} =
  if worker != 0: return
  let c = cast[ptr ApplyCtx[T]](ctx)
  try:
    ws.reserve(c.plan[].workspaceSize)
  except ValueError as e:
    raiseAssert e.msg
  let b = (if c.part == 0 and c.src.len > 0: c.src else: c.dst)
  c.factor = c.plan[].panelFactorOf(b, c.meta, c.part, ws)

proc applyBlocks[T](p: ProcessPool, plan: PipelinePlan[T], src,
    dst: RowBlock[T], meta: ChunkMeta) =
  doAssert p.state != nil, "a ProcessPool must come from newProcessPool"
  plan.checkApply(src, dst, meta)
  var ctx = ApplyCtx[T](plan: addr plan, src: src, dst: dst, meta: meta)
  acquire p.state.call
  for part in 0 ..< plan.partCount:
    ctx.part = part
    ctx.factor = NaN
    if plan.partNeedsPanel(part):
      run(p.state, panelJob[T], addr ctx)
    ctx.queue.reset(dst.len, dst.cols, sizeof(T))
    run(p.state, partJob[T], addr ctx)
  release p.state.call

proc apply*[T: SampleType](p: ProcessPool, plan: PipelinePlan[T],
    b: RowBlock[T], meta: ChunkMeta) =
  ## Applies the plan in place and blocks while the workers process its rows.
  ## Produces the same samples as serial `PipelinePlan.apply`. Raises
  ## `ValueError` on the caller's thread before changing samples, under the
  ## same conditions as the serial form.
  p.applyBlocks(plan, RowBlock[T](), b, meta)

proc apply*[T: SampleType](p: ProcessPool, plan: PipelinePlan[T], src,
    dst: RowBlock[T], meta: ChunkMeta) =
  ## Applies the plan from `src` into `dst`, splitting rows across workers and
  ## waiting for completion. Produces the same samples as serial `apply`.
  ## Shapes must match. Exact aliasing runs in place. Shape errors and partial
  ## overlap raise `ValueError` on the caller's thread before changing samples.
  if src.len != dst.len or src.cols != dst.cols:
    raise newException(ValueError, "src is " & $src.len & " × " & $src.cols &
      ", dst " & $dst.len & " × " & $dst.cols)
  p.applyBlocks(plan, src, dst, meta)

proc apply*[T: SampleType](p: ProcessPool, plan: PipelinePlan[T],
    samples: var Tensor[T], meta: ChunkMeta) =
  ## `apply` in place on a `[rows, cols]` tensor (C-contiguous; raises
  ## `ValueError` otherwise).
  meta.checkShape(samples)
  p.apply(plan, rowBlock(samples), meta)

proc apply*[T: SampleType](p: ProcessPool, plan: PipelinePlan[T],
    src: Tensor[T], dst: var Tensor[T], meta: ChunkMeta) =
  ## `apply` from `src` into `dst`, tensors of the same shape (C-contiguous;
  ## raises `ValueError` otherwise). `dst` is not resized.
  meta.checkShape(src)
  meta.checkShape(dst)
  p.apply(plan, rowBlock(src), rowBlock(dst), meta)

# -------------------------------------------------------------- correlation --

type
  CorrCtx[T: SampleType] = object
    plan: ptr CorrelationPlan[T]
    src, dst: RowBlock[T]
    meta: ChunkMeta
    queue: RowQueue

proc corrJob[T](ctx: pointer, worker: int, ws: var Workspace) {.nimcall,
    gcsafe, raises: [].} =
  let c = cast[ptr CorrCtx[T]](ctx)
  try:
    ws.reserve(c.plan[].workspaceSize)
    c.queue.eachRun(span):
      c.plan[].correlateInto(c.src.sub(span), c.dst.sub(span), c.meta.sub(span), ws)
  except ValueError as e:
    raiseAssert "checked by correlateInto: " & e.msg

proc correlateInto*[T: SampleType](p: ProcessPool, plan: CorrelationPlan[T],
    src, dst: RowBlock[T], meta: ChunkMeta) =
  ## Vibroseis correlation of `src` into `dst` with the rows split across the
  ## workers; blocks until they are done. Raises `ValueError` as
  ## `CorrelationPlan.correlateInto` does, before any sample changes.
  doAssert p.state != nil, "a ProcessPool must come from newProcessPool"
  plan.checkCorrelate(src, dst, meta) # on the caller's thread
  var ctx = CorrCtx[T](plan: addr plan, src: src, dst: dst, meta: meta)
  ctx.queue.reset(src.len, src.cols, sizeof(T))
  acquire p.state.call
  run(p.state, corrJob[T], addr ctx)
  release p.state.call

proc correlateInto*[T: SampleType](p: ProcessPool, plan: CorrelationPlan[T],
    src: Tensor[T], dst: var Tensor[T], meta: ChunkMeta) =
  ## The tensor form of the pooled correlation.
  meta.checkShape(src)
  meta.checkShape(dst)
  p.correlateInto(plan, rowBlock(src), rowBlock(dst), meta)

# ------------------------------------------------------------ amplitude QC --

type
  AmpCtx[T: SampleType] = object
    params: AmplitudeParams
    src: RowBlock[T]
    meta: ChunkMeta
    dst: ptr UncheckedArray[TraceAmplitude]
    queue: RowQueue

proc ampJob[T](ctx: pointer, worker: int, ws: var Workspace) {.nimcall,
    gcsafe, raises: [].} =
  let c = cast[ptr AmpCtx[T]](ctx)
  try:
    ws.reserve(traceAmplitudeWorkspace(c.src.cols))
    c.queue.eachRun(span):
      traceAmplitudeInto(c.src.sub(span), c.meta.sub(span), c.params,
        c.dst.toOpenArray(span.a, span.b), ws)
  except ValueError as e:
    raiseAssert "checked by traceAmplitudeInto: " & e.msg

proc traceAmplitudeInto*[T: SampleType](p: ProcessPool, b: RowBlock[T],
    meta: ChunkMeta, params: AmplitudeParams, dst: var openArray[
        TraceAmplitude]) =
  ## `qc/amplitude.traceAmplitudeInto` with the rows split across the
  ## workers, each with its own workspace (`traceAmplitudeWorkspace`,
  ## reserved by the worker); blocks until they are done. The same results
  ## and errors (raised on the caller's thread, before any work).
  doAssert p.state != nil, "a ProcessPool must come from newProcessPool"
  meta.checkShape(b)
  params.validate
  if dst.len != b.len:
    raise newException(ValueError, "dst holds " & $dst.len &
      " values, the block has " &
      $b.len & " rows")
  if b.len == 0: return
  var ctx = AmpCtx[T](params: params, src: b, meta: meta,
    dst: cast[ptr UncheckedArray[TraceAmplitude]](addr dst[0]))
  ctx.queue.reset(b.len, b.cols, sizeof(T))
  acquire p.state.call
  run(p.state, ampJob[T], addr ctx)
  release p.state.call

proc traceAmplitudeInto*[T: SampleType](p: ProcessPool, samples: Tensor[T],
    meta: ChunkMeta, params: AmplitudeParams, dst: var openArray[
        TraceAmplitude]) =
  ## The tensor form of the pooled amplitude QC.
  meta.checkShape(samples)
  p.traceAmplitudeInto(rowBlock(samples), meta, params, dst)

# ------------------------------------------------------------ first breaks --

type
  PickCtx[T: SampleType] = object
    plan: ptr FirstBreakPlan[T]
    src: RowBlock[T]
    meta: ChunkMeta
    dst: ptr UncheckedArray[FirstBreakPick]
    earlier: ptr UncheckedArray[FirstBreakPick] # nil: not returned
    queue: RowQueue

proc pickJob[T](ctx: pointer, worker: int, ws: var Workspace) {.nimcall,
    gcsafe, raises: [].} =
  let c = cast[ptr PickCtx[T]](ctx)
  try:
    ws.reserve(c.plan[].workspaceSize)
    c.queue.eachRun(span):
      if c.earlier == nil:
        c.plan[].pickInto(c.src.sub(span), c.meta.sub(span),
          c.dst.toOpenArray(span.a, span.b), ws)
      else:
        c.plan[].pickInto(c.src.sub(span), c.meta.sub(span),
          c.dst.toOpenArray(span.a, span.b), c.earlier.toOpenArray(span.a, span.b), ws)
  except ValueError as e:
    raiseAssert "checked by pickInto: " & e.msg

proc runPick[T](p: ProcessPool, plan: FirstBreakPlan[T], b: RowBlock[T],
    meta: ChunkMeta, dst, earlier: ptr UncheckedArray[FirstBreakPick]) =
  # Picks the rows of `b` (at least one), its arguments checked, on the workers.
  var ctx = PickCtx[T](plan: addr plan, src: b, meta: meta, dst: dst, earlier: earlier)
  # Runs of whole IIR batches: a run's band-pass then fills every lane
  # (dead rows aside), where 8-row runs filled a third of them.
  ctx.queue.reset(b.len, b.cols, sizeof(T), iirLanes)
  acquire p.state.call
  run(p.state, pickJob[T], addr ctx)
  release p.state.call

proc pickInto*[T: SampleType](p: ProcessPool, plan: FirstBreakPlan[T],
    b: RowBlock[T], meta: ChunkMeta, dst: var openArray[FirstBreakPick]) =
  ## `FirstBreakPlan.pickInto` (`qc/firstbreak`) with the rows split across
  ## the workers, each with its own workspace; blocks until they are done.
  ## The same picks, bit for bit, and the same errors (`checkPick`, raised
  ## on the caller's thread, before any work).
  doAssert p.state != nil, "a ProcessPool must come from newProcessPool"
  plan.checkPick(b, meta, dst.len)
  if b.len > 0:
    p.runPick(plan, b, meta, cast[ptr UncheckedArray[FirstBreakPick]](addr dst[0]), nil)

proc pickInto*[T: SampleType](p: ProcessPool, plan: FirstBreakPlan[T],
    b: RowBlock[T], meta: ChunkMeta, dst, earlier: var openArray[FirstBreakPick]) =
  ## The same picks into `dst`, and into `earlier[row]` the onset before the
  ## row's pick that takes its confidence, `noPick()` where there is none, as
  ## the `FirstBreakPlan.pickInto` with `earlier` gives them. `dst` and
  ## `earlier` must be two arrays.
  doAssert p.state != nil, "a ProcessPool must come from newProcessPool"
  plan.checkPick(b, meta, dst.len, earlier.len)
  if b.len > 0:
    p.runPick(plan, b, meta, cast[ptr UncheckedArray[FirstBreakPick]](addr dst[0]),
      cast[ptr UncheckedArray[FirstBreakPick]](addr earlier[0]))

proc pickInto*[T: SampleType](p: ProcessPool, plan: FirstBreakPlan[T],
    samples: Tensor[T], meta: ChunkMeta, dst: var openArray[FirstBreakPick]) =
  ## Picks each row of a C-contiguous `[rows, samples]` tensor using the
  ## pool, with the same results as `FirstBreakPlan.pickInto`. Blocks until
  ## all picks are ready. Raises `ValueError` for a shape mismatch or as
  ## `checkPick`.
  meta.checkShape(samples)
  p.pickInto(plan, rowBlock(samples), meta, dst)

proc pickInto*[T: SampleType](p: ProcessPool, plan: FirstBreakPlan[T],
    samples: Tensor[T], meta: ChunkMeta, dst, earlier: var openArray[FirstBreakPick]) =
  ## The pooled picks with their earlier onsets, on a tensor.
  meta.checkShape(samples)
  p.pickInto(plan, rowBlock(samples), meta, dst, earlier)

# ---------------------------------------------------- averaged spectrogram --

const avgBatchRows = 16 # fixed: the sum's order must not follow the worker count

proc ensureAvgScratch(s: ptr PoolState, elems, slots: int) =
  ## Grows the pool's partial buffer to `elems` float64 and `slots` counts.
  ## The caller holds `s.call`. A no-op when it already fits. The new block
  ## is allocated before the old one is freed, so a failed allocation leaves
  ## the pool holding the block it still owns.
  if elems > s.partialCap:
    let raw = allocShared0(elems * sizeof(float64) + 64)
    let aligned = (cast[int](raw) + 63) and not 63
    if s.partialRaw != nil: deallocShared s.partialRaw
    s.partialRaw = raw
    s.partial = cast[ptr UncheckedArray[float64]](aligned)
    s.partialCap = elems
  if slots > s.countsCap:
    let counts = cast[ptr UncheckedArray[int]](allocShared0(slots * sizeof(int)))
    if s.counts != nil: deallocShared s.counts
    s.counts = counts
    s.countsCap = slots

proc addSquares(src: ptr UncheckedArray[float64],
    dst {.noalias.}: ptr UncheckedArray[float64], n: int) {.noinline, raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  for i in 0 ..< n:
    dst[i] = dst[i] + src[i] * src[i]
  {.pop.}

proc addPartial(src: ptr UncheckedArray[float64],
    dst {.noalias.}: ptr UncheckedArray[float64], n: int) {.noinline, raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  for i in 0 ..< n:
    dst[i] = dst[i] + src[i]
  {.pop.}

proc meanSqrt(dst {.noalias.}: ptr UncheckedArray[float64], n: int,
    u: float64) {.noinline, raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  for i in 0 ..< n:
    dst[i] = sqrt(dst[i] / u)
  {.pop.}

template eachAvgSlot(c: untyped; body: untyped) =
  ## Claims batch slots until none remain. The body sees `slot`, `row0`,
  ## `row1` and `dest` (nil when there are no bins) and stores the rows it
  ## kept in `c.counts[slot]`. One worker writes each slot.
  let nbSlot = c.nb
  while true:
    let slot {.inject.} = c.next.fetchAdd(1)
    if slot >= c.nBatches: break
    let batch = c.firstBatch + slot
    let row0 {.inject.} = c.lo + batch * c.batchRows
    let row1 {.inject.} = min(c.hi, row0 + c.batchRows - 1)
    let dest {.inject.} = if nbSlot == 0: nil
      else: cast[ptr UncheckedArray[float64]](addr c.partial[slot * nbSlot])
    body

template runAvgWaves(state: ptr PoolState; nb, span: int; amp: var openArray[
    float64]; launch: untyped): int =
  ## Fixed batches of `avgBatchRows`, at most two waves of partials per
  ## worker, summed in batch order on this thread. `launch` runs one wave:
  ## it sees `batch0` and `nWave`, and the partials and counts are already
  ## zero. The caller holds `state.call`.
  let batchCount = (span + avgBatchRows - 1) div avgBatchRows
  let slots = min(batchCount, 2 * state.workers)
  ensureAvgScratch(state, slots * nb, slots)
  var usedWave = 0
  var batch0 {.inject.} = 0
  while batch0 < batchCount:
    let nWave {.inject.} = min(slots, batchCount - batch0)
    if nWave > 0 and nb > 0:
      zeroMem(addr state.partial[0], nWave * nb * sizeof(float64))
    for s in 0 ..< nWave: state.counts[s] = 0
    launch
    for s in 0 ..< nWave:
      let kept = state.counts[s]
      if kept > 0:
        if nb > 0:
          addPartial(cast[ptr UncheckedArray[float64]](addr state.partial[s *
              nb]),
            cast[ptr UncheckedArray[float64]](addr amp[0]), nb)
        usedWave += kept
    batch0 += nWave
  if usedWave > 0 and nb > 0:
    meanSqrt(cast[ptr UncheckedArray[float64]](addr amp[0]), nb, float64(usedWave))
  usedWave

type
  AvgCtx[T: SampleType] = object
    plan: ptr SpectrogramPlan[T]
    src: RowBlock[T]
    meta: ChunkMeta
    nb, lo, hi, batchRows: int
    firstBatch, nBatches: int
    partial: ptr UncheckedArray[float64]
    counts: ptr UncheckedArray[int]
    next: Atomic[int]

proc avgJob[T](ctx: pointer, worker: int, ws: var Workspace) {.nimcall, gcsafe,
    raises: [].} =
  ## One wave: each claimed slot is one batch, written by this worker only.
  let c = cast[ptr AvgCtx[T]](ctx)
  try:
    ws.reserve(c.plan[].averageWorkspace)
  except ValueError as e:
    raiseAssert "checked by averageSpectrogramInto: " & e.msg
  let nb = c.nb
  let tmpAt = when T is float32: 0 else: c.plan[].workspaceSize.f64
  let tmp = ws.scratch(float64, nb, tmpAt)
  eachAvgSlot(c):
    var kept = 0
    for r in row0 .. row1:
      if c.meta.isLive(r):
        let live = c.meta.liveSamples(r, c.src.cols)
        if live > 0:
          let src = c.src.rowPtr(r)
          if averagedRow(src, live):
            c.plan[].spectrogramInto(src.toOpenArray(0, live - 1),
              tmp.toOpenArray(0, nb - 1), ws)
            if amplitudesFinite(tmp, nb):
              addSquares(tmp, dest, nb)
              inc kept
    c.counts[slot] = kept

proc averageSpectrogramInto*[T: SampleType](p: ProcessPool, sg: SpectrogramPlan[
    T], b: RowBlock[T], meta: ChunkMeta, amp: var openArray[float64],
    rows = 0 .. int.high): int =
  ## The power average of `spectrogramInto` over the live rows of `b` in
  ## `rows` (clipped to the block), the pool form of `averageSpectrogramInto`.
  ## Rows are cut into fixed batches of 16, not by worker count; each batch
  ## is summed in row order into its own partial, and this thread adds the
  ## partials in batch order and divides. One worker and many give the same
  ## bits. That grouped sum can differ from the serial form's single running
  ## sum in the last bits (within about 1e-12 of the frame peak on float64
  ## data in range). A row the serial form drops is dropped here: not live,
  ## no live sample, a float64 row whose live input samples leave the safe
  ## range (a NaN, an infinity, a subnormal, or a nonzero sample below
  ## 1e-100 or above 1e140), or a NaN or an infinity in its spectrogram.
  ## Returns the rows used; with none, `amp` is all zero. There is no `stop`:
  ## the pool runs the job to completion. Raises `ValueError`, before any job
  ## starts and before `amp` changes, when `b` does not match `meta`, the
  ## interval is not the plan's, or a live row is longer than the plan. An
  ## `amp` of another length is an `AssertionDefect`. Partials live on the pool
  ## (at most two per worker at once, grown once) and are never allocated
  ## inside a job.
  doAssert p.state != nil, "a ProcessPool must come from newProcessPool"
  meta.checkShape(b)
  if not sameInterval(meta.dtMs, sg.dtMs):
    raise newException(ValueError, "the rows' interval " & $meta.dtMs &
      " ms is not the plan's " & $(sg.dtMs) & " ms")
  let nb = sg.frames * sg.bins
  doAssert amp.len == nb, "amp needs frames·bins values"
  let lo = max(rows.a, 0)
  let hi = min(rows.b, b.len - 1)
  if lo <= hi:
    for r in lo .. hi:
      if meta.isLive(r):
        let live = meta.liveSamples(r, b.cols)
        if live > sg.samples:
          raise newException(ValueError, "a live row of " & $live &
            " samples is longer than the plan's " & $sg.samples)
  if nb > 0:
    zeroMem(addr amp[0], nb * sizeof(float64))
  if lo > hi: return 0
  let span = hi - lo + 1
  var ctx = AvgCtx[T](plan: addr sg, src: b, meta: meta, nb: nb, lo: lo, hi: hi,
    batchRows: avgBatchRows)
  var used = 0
  acquire p.state.call
  try:
    used = runAvgWaves(p.state, nb, span, amp):
      ctx.partial = p.state.partial
      ctx.counts = p.state.counts
      ctx.firstBatch = batch0
      ctx.nBatches = nWave
      ctx.next.store(0)
      run(p.state, avgJob[T], addr ctx)
  finally:
    release p.state.call
  used

proc averageSpectrogramInto*[T: SampleType](p: ProcessPool, sg: SpectrogramPlan[
    T], samples: Tensor[T], meta: ChunkMeta, amp: var openArray[float64],
    rows = 0 .. int.high): int =
  ## `averageSpectrogramInto` on a `[rows, cols]` tensor. Returns the rows
  ## used. The plan stays usable.
  meta.checkShape(samples)
  p.averageSpectrogramInto(sg, rowBlock(samples), meta, amp, rows)
# ----------------------------------------------------------------------- f-k --

type
  FkCtx[T: SampleType] = object
    plan: ptr FkPlan[T]
    src: RowBlock[T]
    meta: ChunkMeta
    firstCol: int
    live: ptr UncheckedArray[int]
    specRe, specIm: ptr UncheckedArray[T]
    amp: ptr UncheckedArray[float64]
    extreme: bool
    scratch: WorkspaceSize
    queue: RowQueue

proc fkTimeJob[T](ctx: pointer, worker: int, ws: var Workspace) {.nimcall,
    gcsafe, raises: [].} =
  let c = cast[ptr FkCtx[T]](ctx)
  try:
    ws.reserve(c.scratch)
  except ValueError as e:
    raiseAssert "checked by fkAmplitudeInto: " & e.msg
  c.queue.eachRun(span):
    fk.fkTimeRun(c.plan[], c.src, c.meta, c.firstCol, c.live, span.a,
      span.b - span.a + 1, c.specRe, c.specIm, ws)

proc fkFreqJob[T](ctx: pointer, worker: int, ws: var Workspace) {.nimcall,
    gcsafe, raises: [].} =
  let c = cast[ptr FkCtx[T]](ctx)
  try:
    ws.reserve(c.scratch)
  except ValueError as e:
    raiseAssert "checked by fkAmplitudeInto: " & e.msg
  c.queue.eachRun(span):
    fk.fkFreqRun(c.plan[], c.specRe, c.specIm, span.a, span.b - span.a + 1,
      c.amp, c.extreme, ws)

proc fkAmplitudeInto*[T: SampleType](p: ProcessPool, plan: FkPlan[T],
    b: RowBlock[T], meta: ChunkMeta, firstCol: int, amp: var openArray[float64],
    rows = 0 .. int.high): int =
  ## `FkPlan.fkAmplitudeInto` with the time FFTs split across the workers in
  ## runs of `fftLanes` traces (a multiple of `lanesFor`, which `fkTimeRun`
  ## uses) and the spatial pass split by frequency, the
  ## modulus with that pass. Blocks until both passes are done. The same
  ## values, bit for bit, for any worker count: the float64 `hypot` decision
  ## is made once for the whole window before the jobs start, and each worker
  ## writes disjoint traces of the spectrum, then disjoint frequency rows of
  ## `amp`, with its own workspace. Raises `ValueError` as the serial form
  ## does, on this thread, before any job starts. A wrong `amp` length is an
  ## `AssertionDefect`. No `stop` (the call runs to the end). Returns the
  ## live rows used.
  doAssert p.state != nil, "a ProcessPool must come from newProcessPool"
  meta.checkShape(b)
  if not sameInterval(meta.dtMs, fk.dtMs(plan)):
    raise newException(ValueError, "the rows' interval " & $meta.dtMs &
      " ms is not the plan's " & $(fk.dtMs(plan)) & " ms")
  if firstCol < 0:
    raise newException(ValueError, "firstCol must be ≥ 0, got " & $firstCol)
  let nFreq = fk.nFreq(plan)
  let nK = fk.nK(plan)
  doAssert amp.len == nK * nFreq, "amp needs nK·nFreq values"
  let nSamples = fk.samples(plan)
  let entered = fk.fkRows(meta, b.cols, firstCol, nSamples, rows)
  if entered != fk.traces(plan):
    raise newException(ValueError, "the window has " & $entered &
      " live rows, the plan was built for " & $fk.traces(plan))
  var liveRows = newSeq[int](entered)
  var n = 0
  let lo = max(rows.a, 0)
  let hi = min(rows.b, meta.len - 1)
  for r in lo .. hi:
    if meta.isLive(r) and meta.liveSamples(r, b.cols) > firstCol:
      liveRows[n] = r
      inc n
  doAssert n == entered, "live rows changed under the check"
  var spec = newSeqUninit[T](2 * entered * nFreq)
  var ctx = FkCtx[T](plan: addr plan, src: b, meta: meta, firstCol: firstCol,
    live: cast[ptr UncheckedArray[int]](addr liveRows[0]),
    specRe: cast[ptr UncheckedArray[T]](addr spec[0]),
    specIm: cast[ptr UncheckedArray[T]](addr spec[entered * nFreq]),
    amp: cast[ptr UncheckedArray[float64]](addr amp[0]),
    extreme: fk.fkLeavesRange(b, meta, firstCol, nSamples, rows),
    scratch: fk.fkPoolScratch(plan))
  # fftLanes is a multiple of every lanesFor width, so this grain stays a
  # whole number of the batches fkTimeRun runs. Checked at each edge.
  static:
    doAssert fftLanes mod lanesFor(1, float32) == 0
    doAssert fftLanes mod lanesFor(65535, float64) == 0
    doAssert fftLanes mod lanesFor(65536, float64) == 0
    doAssert fftLanes mod lanesFor(262143, float32) == 0
    doAssert fftLanes mod lanesFor(262144, float32) == 0
    doAssert fftLanes mod lanesFor(262144, float64) == 0
  ctx.queue.reset(entered, nSamples, sizeof(T), fftLanes)
  acquire p.state.call
  run(p.state, fkTimeJob[T], addr ctx)
  ctx.queue.reset(nFreq, nK, sizeof(T), 1)
  run(p.state, fkFreqJob[T], addr ctx)
  release p.state.call
  entered

proc fkAmplitudeInto*[T: SampleType](p: ProcessPool, plan: FkPlan[T],
    samples: Tensor[T], meta: ChunkMeta, firstCol: int,
    amp: var openArray[float64], rows = 0 .. int.high): int =
  ## `fkAmplitudeInto` on a `[rows, cols]` tensor. Returns the live rows used.
  meta.checkShape(samples)
  p.fkAmplitudeInto(plan, rowBlock(samples), meta, firstCol, amp, rows)

proc applyOneSided[T](sp: SpectrumPlan[T], amp: var openArray[
    float64]) {.raises: [].} =
  ## `amp[k] *= sides(k)` after the shared mean, the one-sided scale the
  ## serial form applies with the square root.
  let nb = sp.bins
  {.push boundChecks: off, overflowChecks: off.}
  for k in 0 ..< nb:
    amp[k] = amp[k] * sp.sides(k)
  {.pop.}

type
  SpecCtx[T: SampleType] = object
    plan: ptr SpectrumPlan[T]
    src: RowBlock[T]
    meta: ChunkMeta
    firstCol, nb, lo, hi, batchRows: int
    firstBatch, nBatches: int
    partial: ptr UncheckedArray[float64]
    counts: ptr UncheckedArray[int]
    next: Atomic[int]

proc specJob[T](ctx: pointer, worker: int, ws: var Workspace) {.nimcall, gcsafe,
    raises: [].} =
  ## One wave: each claimed slot is one batch, written by this worker only.
  let c = cast[ptr SpecCtx[T]](ctx)
  try:
    ws.reserve(c.plan[].workspaceSize)
  except ValueError as e:
    raiseAssert "checked by averageAmplitudeInto: " & e.msg
  eachAvgSlot(c):
    if c.nb == 0:
      c.counts[slot] = 0
    else:
      c.counts[slot] = c.plan[].addPowerRows(c.src, c.meta, c.firstCol,
        row0, row1, dest.toOpenArray(0, c.nb - 1), ws)

proc averageAmplitudeInto*[T: SampleType](p: ProcessPool, sp: SpectrumPlan[T],
    b: RowBlock[T], meta: ChunkMeta, firstCol: int, amp: var openArray[float64],
    rows = 0 .. int.high): int =
  ## The power-averaged amplitude spectrum of the window
  ## `firstCol ..< firstCol + windowLen` over the live rows of `b` in `rows`
  ## (clipped to the block), the pool form of `averageAmplitudeInto`. Rows are
  ## cut into fixed batches of 16, not by worker count; each batch is summed
  ## in row order into its own partial, and this thread adds the partials in
  ## batch order, divides, and applies `sides`. One worker and many give the
  ## same bits. That grouped sum can differ from the serial form's single
  ## running sum in the last bits (within about 1e-12 of the peak). A row the
  ## serial form leaves out is left out here: not live, no live sample past
  ## `firstCol`, or a NaN or an infinity in the window. Returns the rows used;
  ## with none, `amp` is all zero. There is no `stop`: the pool runs the job
  ## to completion. Raises `ValueError`, before any job starts and before
  ## `amp` changes, when `b` does not match `meta`, the interval is not the
  ## plan's, or `firstCol` is negative. An `amp` of another length is an
  ## `AssertionDefect`. Partials live on the pool (at most two per worker at
  ## once, grown once) and are never allocated inside a job.
  doAssert p.state != nil, "a ProcessPool must come from newProcessPool"
  meta.checkShape(b)
  if not sameInterval(meta.dtMs, sp.dtMs):
    raise newException(ValueError, "the rows' interval " & $meta.dtMs &
      " ms is not the plan's " & $(sp.dtMs) & " ms")
  if firstCol < 0:
    raise newException(ValueError, "firstCol must be ≥ 0, got " & $firstCol)
  let nb = sp.bins
  doAssert amp.len == nb, "amp needs bins values"
  let lo = max(rows.a, 0)
  let hi = min(rows.b, b.len - 1)
  if nb > 0:
    zeroMem(addr amp[0], nb * sizeof(float64))
  if lo > hi: return 0
  let span = hi - lo + 1
  var ctx = SpecCtx[T](plan: addr sp, src: b, meta: meta, firstCol: firstCol,
    nb: nb, lo: lo, hi: hi, batchRows: avgBatchRows)
  var used = 0
  acquire p.state.call
  try:
    used = runAvgWaves(p.state, nb, span, amp):
      ctx.partial = p.state.partial
      ctx.counts = p.state.counts
      ctx.firstBatch = batch0
      ctx.nBatches = nWave
      ctx.next.store(0)
      run(p.state, specJob[T], addr ctx)
    if used > 0 and nb > 0:
      applyOneSided(sp, amp)
  finally:
    release p.state.call
  used

proc averageAmplitudeInto*[T: SampleType](p: ProcessPool, sp: SpectrumPlan[T],
    samples: Tensor[T], meta: ChunkMeta, firstCol: int,
    amp: var openArray[float64], rows = 0 .. int.high): int =
  ## `averageAmplitudeInto` on a `[rows, cols]` tensor. Returns the rows used.
  ## The plan stays usable.
  meta.checkShape(samples)
  p.averageAmplitudeInto(sp, rowBlock(samples), meta, firstCol, amp, rows)
