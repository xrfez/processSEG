## Stack one file with `bruteStack` or several with `bruteStackInto`.
## Use `writeStack` to save a stack as SEG-Y or `stackKeys` and
## `stackOverrides` to write it through parseSEG's writer.
##
## A brute stack reads the traces through parseSEG's prefetcher. The decode
## workers run these steps on each uniform run in a chunk while it is in
## cache, reading the header keys too if the file was opened without them.
##
## 1. Optional polarity and whole-sample shifts on the decoded traces.
## 2. Optional statics: a trace's own (`TraceCorrection.staticMs`) and the
##    datum statics (`DatumStatics`), added into one shift.
## 3. The pre-stack flow, a `Pipeline` (mutes, filters, gain).
## 4. NMO with a stretch mute, onto the stack's time axis.
##
## The calling thread takes chunks in selection order and stacks each trace
## into its bin. The fold covers the span between the trace's first and last
## non-zero samples, as in `addLive`.
##
## ```nim
## var f = openSeismic("line.sgy")
## var opts = initBruteStackOptions(flow = initPipeline([bandPassOp(
##   Corners(f1: 4, f2: 8, f3: 60, f4: 80))]))
## opts.workers = 4
## let res = bruteStack(f, float32, cdpBinning(firstCdp = 1, count = 800),
##   velocities, opts, progress = proc (done, total: int64): bool = true)
## let part = bruteStack(f, float32, 0 ..< 5000, binning, velocities, opts)
## let side = bruteStack(f, float32, picked, binning, velocities, opts) # a list
## # res.data: [bins, samples]; res.fold; res.binning.location(bin);
## # res.binTraces[bin]: a fold map; res.cmpX[bin], res.cmpY[bin]: its place
## ```
##
## **Velocities** are read at each bin's location (`Binning.location`): a
## 2D field by the bin's CDP number, a 3D field by its inline and
## crossline numbers. A `VelocityFunction` serves every bin. A field must
## reach the stack's last sample (`tMaxMs` ≥ `startMs + (samples − 1)·dtMs`;
## `ValueError` otherwise): past its end its velocities would stay constant.
##
## **Traces.** Only live traces are stacked (`ChunkMeta.isLive`). A live
## trace is skipped, and counted in `StackResult.skipped`, when it falls
## outside every bin, has a NaN offset or `t0Ms`, a non-finite sum of its own
## and datum statics, no sample interval in its headers, or a
## NaN or infinite sample, or when the mute, shift or static leaves nothing
## of it. Traces that could not be decoded are counted in `failed` (their
## diagnostics are dropped: read them with parseSEG if needed). The live
## traces with an interval must all have the same one (a mixed SEG-D record:
## select the traces of one channel set), and the stack and the flow are
## sized by the longest of them. In a file opened without stored keys the
## longest selected trace of any status sizes them, and a second interval is
## refused when its chunk is reached. Chunks without the stack's interval bypass
## trace corrections, statics and the flow. The traces need not be sorted. `traces` is
## a range of the file or a list of trace indices (a map selection, one
## component, one channel set), stacked in list order; a trace listed twice
## counts twice.
##
## **Reproducibility.** The traces are summed in the order of `traces`,
## whatever the number of workers (the workers correct the traces; one
## thread stacks them): a stack is the same bit for bit for 1 or 16
## workers, run after run. A `perPanel` normalization depends on the rows
## in each chunk.
##
## **Cost.** A `VelocityField` is read once per bin and worker, as long as
## the bins a worker is working on fit its cache of velocity columns
## (`velocityCacheBytes`, 8 MiB per worker by default: 698 bins of 1501
## samples, kept by bin number): CDP-sorted and shot-sorted input alike,
## the latter while a shot's traces fall in fewer bins than that. Beyond
## it a column is computed again when its bin comes back (`samples`
## interpolations): raise the cache for 3D shots that spread over
## thousands of bins. The cache never changes the result.
##
## **Threads.** Both stack calls block the caller. Run them on a background
## thread of your own. The job only reads the file (its map, index and
## keys). While it runs, other threads may read the same `SeismicFile`
## (`readTracesInto`, `traceKeys`, views, the prefetchers they have) and,
## with parseSEG 0.10.0 or later, create and close prefetchers on it. (A
## prefetcher pins the file's map, and the job has one of its own; before
## 0.10.0 the pin count is not thread-safe, so two threads must not create
## or close prefetchers on one file at the same time.) No thread may
## change or close the file until the call has returned or raised: no
## `applySurvey` or `applyGeometry`, no header edit, no `close`. Cancel
## through `progress` and wait for the call to end first.
##
## **Progress and cancel.** `progress(done, total)` is called on the
## calling thread after every chunk with the **traces** done and the total
## (parseSEG's `Progress` type, which elsewhere counts bytes), and
## once at the end with `done == total`. Without stored keys it is also
## called with `done == 0` after each portion of `chunkTraces` headers that
## holds no live trace with an interval. Returning false before completion
## stops the workers and raises parseSEG's `SegCancelledError`. The final
## callback reports completion.
##
## **Memory.** The job holds the stack once, `bins × samples × (sizeof(T)
## + 4)` bytes, whatever the number of workers: the sums are normalized in
## place and become the result. Besides it: the prefetch ring
## (`maxRingBytes`, at least `workers + 1` chunks, plus the chunk the
## consumer holds; a chunk is `chunkTraces` rows of the longer of the input
## trace and the stack), each worker's scratch and statics buffer, and, for
## a list selection, a copy of the list and a lookup table if corrections
## are supplied. Header reads without stored keys also hold one key buffer
## per in-flight chunk. `bruteStackMemory` estimates the total.

import std/[atomics, importutils, math, options, tables]
import parseSEG
import core/[basic, rows, timeshift, types, workspace]
import pipeline
import stack/[binning, nmo, stack]
import statics/elevation
import velocity/[model, moveout]

# For `BruteStackOptions.statics`: callers write `some(datumStatics(...))`.
export options

type
  BruteStackOptions* = object
    ## The processing and the job's resources. Start from
    ## `initBruteStackOptions` and change fields.
    flow*: Pipeline ## Pre-stack flow, after statics, before NMO. A
                      ## `perPanel` normalization works per prefetch chunk
                      ## or uniform run within it, so its factors depend on
                      ## the chunking. When intervals or channel sets vary, files
                      ## opened without stored keys may cut panels at different rows.
    statics*: Option[DatumStatics] ## Datum statics, applied before the flow:
                                     ## `some(datumStatics(...))`; `none`: no statics.
    staticsInterp*: ShiftInterp ## Interpolation of the statics shifts, datum
                                  ## statics and `TraceCorrection.staticMs`.
    nmo*: NmoParams ## NMO interpolation and stretch mute.
    norm*: FoldNorm ## Normalization of the stack.
    samples*: int ## Stack samples; 0: those of the longest live trace with an
                    ## interval, or of the longest selected trace in a file
                    ## opened without stored keys.
    startMs*: float64 ## Time of the stack's sample 0.
    workers*: int ## Threads for prefetch and processing.
    chunkTraces*: int ## Traces per prefetch chunk.
    maxRingBytes*: int ## Prefetch ring cap (parseSEG's default: 4 MiB).
    velocityCacheBytes*: int ## Each worker's cache of `VelocityField`
                               ## columns, one per bin it met last (8 MiB;
                               ## 0: one column). A bin’s column is reused while
                               ## it is cached. Cache size leaves results unchanged.
    meanMidpoints*: bool ## Use mean midpoints as the output positions of line
                           ## bins. `bruteStack` reads it; `bruteStackInto` ignores
                           ## it: pass `meanMidpoints` to `finishBruteStack`.

  TraceCorrection* = object
    ## One entry per selected trace. Polarity and whole-sample shift are applied
    ## first, on the recorded time axis, then the static, before the pre-stack
    ## flow and NMO with its stretch mute.
    polarity*: int = 1 ## +1 keeps the sign, -1 reverses it.
    shiftSamples*: int ## Whole samples, positive earlier, negative later, zero unchanged.
                         ## Samples shifted off the trace are lost. Gaps fill with zeros.
                         ## The sign is the other way round from `staticMs`.
    staticMs*: float64 = 0 ## The time in ms added to every event: the sample at t
                             ## moves to t + `staticMs`, so positive is later, the
                             ## other way round from `shiftSamples`. Added to the
                             ## trace's datum static, if any, into one shift by
                             ## `BruteStackOptions.staticsInterp`. A non-finite
                             ## sum skips the trace. An infinite correction in
                             ## ms or samples raises `ValueError`.

  StackResult*[T: SampleType] = object
    ## A brute stack: `data[bin, j]` at time `startMs + j·dtMs`.
    data*: Tensor[T]       ## `[bins, samples]`, normalized.
    fold*: Tensor[int32]   ## `[bins, samples]`, the per-sample fold.
    binning*: Binning      ## The bins (`location` gives each bin's numbers).
    dtMs*: float64         ## Sample interval, in ms.
    intervalUs*: float64   ## The same in µs, as the input's keys hold it, for
                           ## the writer (`stackKeys`): `dtMs · 1000` is not
                           ## always the whole microseconds `dtMs` came from.
                           ## 0 (a result built by hand): `dtMs · 1000` is used.
    startMs*: float64      ## Time of sample 0, in ms.
    binTraces*: seq[int32] ## Traces stacked into each bin: a fold map.
    cmpX*, cmpY*: seq[float64]
      ## The mean midpoint of the traces stacked into each bin: where a bin
      ## of header numbers lies on the map. NaN for a bin with no trace, or
      ## whose traces have no midpoint.
    stacked*: int ## Traces stacked.
    skipped*: int ## Live traces not stacked (see the module documentation).
    failed*: int ## Traces that could not be decoded.
    meanMidpoints: bool

func cacheSlots(cacheBytes, bins, samples: int): int =
  ## The velocity columns of a worker's cache: what `cacheBytes` holds, at
  ## least one, no more than there are bins.
  clamp(cacheBytes div max(samples, 1) div sizeof(float64), 1, max(bins, 1))

proc badSize(msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, msg)

func mulSize(a, b: int): int =
  # a · b of two sizes; a ValueError when it does not fit an int, in every
  # build mode (a danger build has no overflow checks).
  if b != 0 and a > high(int) div b: badSize("the size overflows")
  a * b

func addSize(a, b: int): int =
  if a > high(int) - b: badSize("the size overflows")
  a + b

proc initBruteStackOptions*(flow = initPipeline(), nmo = initNmoParams(),
    norm = fnFold, workers = 1): BruteStackOptions =
  ## Options with the flow `flow`, NMO `nmo`, normalization `norm` and
  ## `workers` threads; no statics, the input's length from 0 ms, chunks of
  ## 256 traces, a 4 MiB ring and 8 MiB of velocity columns per worker.
  BruteStackOptions(flow: flow, nmo: nmo, norm: norm, workers: workers,
    chunkTraces: 256, maxRingBytes: 4 shl 20, velocityCacheBytes: 8 shl 20,
    staticsInterp: siLinear)

func bruteStackMemory*(T: typedesc[SampleType], bins, samples, inSamples,
    workers: int, chunkTraces = 256, maxRingBytes = 4 shl 20,
    velocityCacheBytes = 8 shl 20, listedTraces = 0, withCorrections = false): int =
  ## Estimates the bytes a `bruteStack` or `bruteStackInto` call holds. Pass
  ## the largest list length per call as `listedTraces`, or 0 for a range.
  ## Set `withCorrections` when you pass corrections with the list.
  ##
  ## - The stack, once (`stackMemory`).
  ## - The prefetch ring and consumer's chunk, each chunk holding `chunkTraces`
  ##   rows of `max(inSamples, samples)` samples.
  ## - Per worker, the flow scratch (16 lane rows of a 4× padded input trace
  ##   and 1 MiB for a percentile histogram), one output trace, the velocity
  ##   column cache and `chunkTraces` float64 statics. The cache takes up to
  ##   `velocityCacheBytes` with at least one column and at most one per bin.
  ##   A velocity function takes one column.
  ## - Scratch for a file without stored keys: up to `workers + 3` chunks of
  ##   `chunkTraces` keys.
  ## - The list copy (one `int` per trace) and, with corrections, the table
  ##   mapping trace indices to positions (three `int`s per slot).
  ##
  ## Outside the estimate are the file index (24 bytes per trace, 208 with stored
  ## keys), the reader, and the ring's failed-row lists (24 bytes per row of each
  ## chunk). See the large-file memory measurements and worked estimate at
  ## https://github.com/xrfez/processSEG/blob/HEAD/docs/proof.md#larger-than-memory-stack
  ##
  ## A flow with several long filters may need more scratch. `plan.workspaceSize`
  ## gives the exact scratch for that flow. Raises `ValueError` for a negative
  ## size, non-positive `workers`, `chunkTraces` or `maxRingBytes`, or an overflow.
  if inSamples < 0 or workers <= 0 or chunkTraces <= 0 or maxRingBytes <= 0 or
      velocityCacheBytes < 0 or listedTraces < 0:
    badSize("inSamples, velocityCacheBytes and listedTraces must be ≥ 0 and workers, " &
      "chunkTraces and maxRingBytes positive")
  let stack = stackMemory(T, bins, samples)
  let chunk = mulSize(mulSize(chunkTraces, max(inSamples, samples)), sizeof(T))
  let ring = addSize(max(maxRingBytes, mulSize(addSize(workers, 1), chunk)), chunk)
  let cache = mulSize(mulSize(cacheSlots(velocityCacheBytes, bins, samples),
    samples), 8)
  let perWorker = addSize(addSize(addSize(mulSize(16 * 4 * 8, inSamples),
    1 shl 20), mulSize(8, samples)), cache)
  let workerBytes = mulSize(workers, addSize(perWorker, mulSize(sizeof(float64), chunkTraces)))
  let listBytes = mulSize(sizeof(int), listedTraces)
  var selectionBytes = listBytes
  if withCorrections and listedTraces > 0:
    # std/tables rounds this capacity up to a power of two. The list size
    # check above also bounds the argument to nextPowerOfTwo.
    let slots = nextPowerOfTwo(listedTraces + listedTraces div 2 + 4)
    selectionBytes = addSize(listBytes, mulSize(3 * sizeof(int), slots))
  let keyScratch = mulSize(addSize(workers, 3), mulSize(chunkTraces, sizeof(TraceKeys)))
  addSize(addSize(addSize(stack, ring), workerBytes), addSize(selectionBytes, keyScratch))

type
  VelKind = enum velFunction, velField
  WorkerError = enum workerOk, workerValueError, workerInterval, workerIoError,
    workerTruncated

  WorkerState[T] = object
    ws: Workspace
    # The cache of velocity columns: `job.slots` columns of `job.samples`
    # sloths (1/V²) on the stack's axis; slot i holds bin `slotBin[i]`.
    sloth: seq[float64]
    slotBin: seq[int]
    row: seq[T] # one NMO-corrected trace
    staticsMs: seq[float64] # the statics of a chunk's rows
    error: WorkerError
    failedAt: int # the selection position of the chunk that failed
    msg: array[240, char]
    msgLen: int
    cutOffset: int64

  Job[T] = object
    plan: ptr PipelinePlan[T]
    binning: ptr Binning
    velKind: VelKind
    fun: ptr VelocityFunction
    field: ptr VelocityField
    useStatics: bool
    statics: DatumStatics
    staticsInterp: ShiftInterp
    nmo: NmoParams
    dtMs, startMs: float64
    intervalUs: float64
    inSamples: int                           # the flow's row width: the longest input trace
    samples: int                             # the stack's
    slots: int                               # velocity columns each worker caches
    states: ptr UncheckedArray[WorkerState[T]]
    failedAt: Atomic[int]                    # the first failed chunk: the consumer stops there
    hasBin: Atomic[bool]                     # keys read from headers: a trace falls in the binning

    # Borrowed until the prefetcher closes.
    corrections: ptr UncheckedArray[TraceCorrection]
    correctionPositions: ptr Table[int, int] # List only, immutable while workers run.
    firstTrace: int                          # Range only, for indexing corrections.
    file: ptr SeismicFile                    # For on-demand keys only.
    selection: ptr UncheckedArray[int]
    keys: ptr UncheckedArray[TraceKeys]
    keyRows, keySlots: int

proc note[T](job: ptr Job[T], s: var WorkerState[T], msg: string,
    error = workerValueError, at = 0) {.raises: [].} =
  # `at`: the chunk's selection position, 0 to stop the consumer at once.
  var first = job.failedAt.load
  while at < first and not job.failedAt.compareExchange(first, at): discard
  s.error = error
  s.failedAt = at
  s.msgLen = min(msg.len, s.msg.len)
  for i in 0 ..< s.msgLen: s.msg[i] = msg[i]

proc releaseWorkerException() {.inline, gcsafe, raises: [].} =
  # ORC can leave its cycle roots allocated when the worker exits after a catch.
  when defined(gcOrc):
    GC_fullCollect()

proc slothOf[T](job: ptr Job[T], s: var WorkerState[T],
    bin: int): ptr UncheckedArray[float64] {.raises: [ValueError].} =
  # The bin's sloths on the stack's axis, from the worker's cache: its RMS
  # velocities, read and inverted once for every trace of the bin the
  # worker meets while the column stays in its slot. A column depends on
  # the bin only, so what the cache holds never shows in the result. A
  # function has one column for every bin.
  let key = if job.velKind == velFunction: 0 else: bin
  let slot = key mod job.slots
  result = cast[ptr UncheckedArray[float64]](addr s.sloth[slot * job.samples])
  if s.slotBin[slot] != key:
    template column: untyped = result.toOpenArray(0, job.samples - 1)
    case job.velKind
    of velFunction:
      job.fun[].vrmsInto(job.startMs, job.dtMs, column)
    of velField:
      let loc = job.binning[].location(bin)
      case job.field[].kind
      of fk2D: job.field[].vrmsInto(loc.cdp, job.startMs, job.dtMs, column)
      of fk3D: job.field[].vrmsInto(loc.inline, loc.crossline, job.startMs,
          job.dtMs, column)
    vrmsToSloth(column)
    s.slotBin[slot] = key

func stackable[T](job: ptr Job[T], k: TraceKeys, bin: int,
    staticMs: float64): bool {.inline.} =
  # A live trace is corrected and stacked: it has a bin, an offset, a start
  # time, the job's interval and a finite static (0 without statics).
  bin >= 0 and bin < job.binning[].len and not k.offset.isNaN and
    not k.t0Ms.isNaN and k.intervalUs == job.intervalUs and
    abs(staticMs) < Inf

proc correctRows[T](job: ptr Job[T], s: ptr WorkerState[T],
    data: ptr UncheckedArray[T], cols: int, meta: ChunkMeta, first = 0) {.inline, gcsafe.} =
  # Correct a uniform run in place.
  if job.samples == 0: return
  let samples = cast[ptr UncheckedArray[T]](addr data[first * cols])
  let rows = meta.len
  if meta.keys(0).intervalUs != job.intervalUs:
    for r in 0..<rows: zeroMem(addr samples[r * cols], job.samples * sizeof(T))
    return
  let n = job.inSamples
  # A stack longer than the input widens the rows (cols > n). The flow
  # sees what it was compiled for, rows of n samples: they are moved to
  # the front of the chunk first, and corrected from the last row down, so
  # that a wide output row never covers an input row still to come.
  if cols > n:
    for r in 1 ..< rows:
      moveMem(addr samples[r * n], addr samples[r * cols], n * sizeof(T))
  let b = rowBlock(samples.toOpenArray(0, rows * n - 1), rows, n)
  template rowStatics: untyped = s.staticsMs.toOpenArray(0, rows - 1)
  if job.useStatics: staticsInto(meta, job.statics, rowStatics)
  else:
    for r in 0..<rows: s.staticsMs[r] = 0
  if job.corrections != nil:
    for r in 0..<rows:
      let trace = meta.rows.traceOf(r)
      let pos = if job.correctionPositions != nil: job.correctionPositions[][trace]
        else: trace - job.firstTrace
      let edit = job.corrections[pos]
      let width = meta.liveSamples(r, n)
      if edit.polarity == -1: reversePolarity(b.row(r, width))
      timeShift(b.row(r, width), edit.shiftSamples)
      s.staticsMs[r] += edit.staticMs
  if job.useStatics or job.corrections != nil:
    applyStatics(b, meta, rowStatics, job.staticsInterp) # non-finite: untouched
  {.cast(gcsafe).}:
    job.plan[].apply(b, meta, s.ws)
  for r in countdown(rows - 1, 0):
    let dst = cast[ptr UncheckedArray[T]](addr samples[r * cols])
    let k = meta.keys(r)
    let bin = if meta.isLive(r): job.binning[].binOf(k) else: -1
    if job.stackable(k, bin, s.staticsMs[r]):
      var sloth: ptr UncheckedArray[float64]
      {.cast(gcsafe).}:
        sloth = slothOf(job, s[], bin)
      discard nmoSlothInto(b.row(r, meta.liveSamples(r, n)),
        meta.sampleTimeMs(r, 0), s.row, job.startMs, job.dtMs, k.offset,
        sloth.toOpenArray(0, job.samples - 1), job.nmo)
      copyMem(dst, addr s.row[0], job.samples * sizeof(T))
    else:
      zeroMem(dst, job.samples * sizeof(T))

proc correctChunk[T](worker: int, samples: ptr UncheckedArray[T], rows, cols: int,
    traces: TraceRows, failed: openArray[int], user: pointer) {.nimcall,
    gcsafe, raises: [].} =
  let job = cast[ptr Job[T]](user)
  let s = addr job.states[worker]
  if s.error == workerOk and rows > 0:
    try:
      correctRows(job, s, samples, cols, initChunkMeta(traces, job.dtMs, 0, failed))
      return
    except CatchableError as e:
      job.note(s[], e.msg)
    releaseWorkerException()

proc stackRows[T](acc: var StackAccumulator[T], b: RowBlock[T], meta: ChunkMeta,
    binning: Binning): bool {.inline.} =
  # On the calling thread: add the corrected rows in selection order.
  privateAccess(StackAccumulator[T])
  for r in 0 ..< meta.len:
    if meta.isLive(r):
      let bin = binning.binOf(meta.keys(r))
      var added = false
      # No key reaches `add` with a bin outside the stack: its Defect would
      # end the process.
      if bin >= 0 and bin < acc.bins:
        let span = liveSpan(b.row(r, acc.samples))
        added = span.len > 0 and acc.add(bin, b.row(r, acc.samples), span.a,
          span.b + 1)
      if added:
        acc.addMidpoint(bin, meta.keys(r).cmpX, meta.keys(r).cmpY)
        result = true
      else:
        inc acc.skipped

type TraceSel = object
  ## The traces of a job: a range of the file, or a list.
  listed: bool
  span: Slice[int]
  list: seq[int]

func len(sel: TraceSel): int =
  if sel.listed: sel.list.len else: max(sel.span.b - sel.span.a + 1, 0)

func hasInterval(k: TraceKeys): bool {.inline.} =
  # A live trace with an interval: the stack must have that interval.
  k.status in {tsLive, tsUnknown} and k.intervalUs > 0 and k.intervalUs < Inf

func mixedIntervals(us, other: float64, trace: int): string =
  "the live traces have different sample intervals (" & $us & " and " & $other &
    " µs, trace " & $trace & "): stack the traces of one interval (one channel set)"

proc raiseNoInterval() {.noinline, noreturn.} =
  raise newException(ValueError, "no live traces with a sample interval to stack")

proc liveTraces(rows: TraceRows): (float64, int) =
  # The one sample interval of the live traces (in µs) and their longest
  # length; traces without an interval are left out (and skipped later).
  var us = NaN
  var longest = 0
  for i in 0 ..< rows.len:
    if rows.keysAt(i).hasInterval:
      let x = rows.keysAt(i).intervalUs
      if us.isNaN: us = x
      elif x != us: raise newException(ValueError, mixedIntervals(us, x, rows.traceOf(i)))
      longest = max(longest, rows.numSamples(i))
  if us.isNaN: raiseNoInterval()
  (us, longest)

proc readKeys(f: SeismicFile, rows: TraceRows, dst: var openArray[TraceKeys]) =
  privateAccess(TraceRows)
  if rows.sel == nil:
    f.traceKeysInto(rows.first ..< rows.first + rows.len, dst)
  else:
    f.traceKeysInto(rows.sel.toOpenArray(0, rows.len - 1), dst)

proc reportChunk(progress: Progress, done, total: int64) {.inline.} =
  if progress != nil and done < total and not progress(done, total):
    raiseCancelled("bruteStack cancelled")

proc firstInterval(f: SeismicFile, rows: TraceRows, keys: var openArray[TraceKeys],
    progress: Progress): float64 =
  # The interval in µs of the first live trace that has one. It reads the
  # headers up to that trace only: a pass over all of them would read a large
  # file twice, with no stack to show meanwhile.
  var first = 0
  while first < rows.len:
    let count = min(keys.len, rows.len - first)
    f.readKeys(rows.sub(first ..< first + count), keys.toOpenArray(0, count - 1))
    for r in 0 ..< count:
      if keys[r].hasInterval: return keys[r].intervalUs
    first += count
    reportChunk(progress, 0, rows.len)
  raiseNoInterval()

func chunkKeys[T](job: ptr Job[T], position: int): ptr UncheckedArray[TraceKeys] {.inline.} =
  let base = (position div job.keyRows mod job.keySlots) * job.keyRows
  cast[ptr UncheckedArray[TraceKeys]](addr job.keys[base])

proc headerMeta(traces: TraceRows, keys: ptr UncheckedArray[TraceKeys], dtMs: float64,
    failed: openArray[int]): ChunkMeta {.inline.} =
  privateAccess(TraceRows)
  privateAccess(ChunkMeta)
  result = initChunkMeta(TraceRows(count: traces.len, keys: keys), dtMs, 0, failed)
  # Keep the file's trace numbers, lengths and channel sets alongside the keys.
  result.rows = traces
  result.rowKeys = keys

proc correctHeaderChunk[T](worker: int, samples: ptr UncheckedArray[T], rows, cols: int,
    traces: TraceRows, failed: openArray[int], user: pointer) {.nimcall,
    gcsafe, raises: [].} =
  privateAccess(TraceRows)
  let job = cast[ptr Job[T]](user)
  let s = addr job.states[worker]
  if s.error == workerOk:
    let position = if traces.sel == nil: traces.first - job.firstTrace
      else: int((cast[uint](traces.sel) - cast[uint](job.selection)) div uint(sizeof(int)))
    try:
      let keys = job.chunkKeys(position)
      # Each read uses the file's read-only map or its own cursor in the
      # locked cache. The prefetcher publishes the keys with the samples.
      job.file[].readKeys(traces, keys.toOpenArray(0, rows - 1))
      for r in 0 ..< rows:
        if keys[r].hasInterval and keys[r].intervalUs != job.intervalUs:
          job.note(s[], mixedIntervals(job.intervalUs, keys[r].intervalUs, traces.traceOf(r)),
            workerInterval, position)
          return
        if not job.hasBin.load(moRelaxed) and job.binning[].binOf(keys[r]) >= 0:
          job.hasBin.store(true, moRelaxed)
      let meta = headerMeta(traces, keys, job.dtMs, failed)
      var first = 0
      while first < rows:
        let interval = keys[first].intervalUs
        let channelSet = traces.channelSetIndex(first)
        var stop = first + 1
        while stop < rows:
          let next = keys[stop].intervalUs
          if traces.channelSetIndex(stop) != channelSet or
              (next != interval and not (next.isNaN and interval.isNaN)):
            break
          inc stop
        let run = first..<stop
        correctRows(job, s, samples, cols, meta.sub(run), first)
        first = stop
      return
    except SegTruncatedError as e:
      s.cutOffset = e.offset
      job.note(s[], e.msg, workerTruncated, position)
    except IOError as e:
      job.note(s[], e.msg, workerIoError, position)
    except CatchableError as e:
      job.note(s[], e.msg, at = position)
    releaseWorkerException()

proc checkOptions(o: BruteStackOptions) =
  if o.workers <= 0 or o.chunkTraces <= 0 or o.maxRingBytes <= 0:
    raise newException(ValueError, "workers, chunkTraces and maxRingBytes " &
      "must be positive")
  if o.velocityCacheBytes < 0:
    raise newException(ValueError, "velocityCacheBytes must be ≥ 0, got " &
      $o.velocityCacheBytes)
  if o.samples < 0:
    raise newException(ValueError, "samples must be ≥ 0, got " & $o.samples)
  if o.startMs.classify in {fcNan, fcInf, fcNegInf}:
    raise newException(ValueError, "startMs must be finite, got " & $o.startMs)
  if o.nmo.maxStretch.isNaN or o.nmo.maxStretch <= 0:
    raise newException(ValueError, "opts.nmo must come from initNmoParams")
  if o.statics.isSome and not (o.statics.get.vReplacement > 0):
    raise newException(ValueError, "opts.statics must hold a datumStatics(...)")

func sameCorrection(a, b: TraceCorrection): bool =
  # `==` would tell two NaN statics apart.
  a.polarity == b.polarity and a.shiftSamples == b.shiftSamples and
    (a.staticMs == b.staticMs or (a.staticMs.isNaN and b.staticMs.isNaN))

proc checkCovers(field: VelocityField, startMs, dtMs: float64, samples: int) =
  # Past its last grid time a field's velocity stays constant: a field
  # shorter than the stack would correct the deep part with the velocity of
  # its end (2749 instead of 3747 m/s at 6 s for one that stops at 4 s).
  let lastMs = startMs + float64(max(samples - 1, 0)) * dtMs
  if lastMs > field.tMaxMs + 1e-6 * dtMs:
    raise newException(ValueError, "the velocity field ends at " &
      $field.tMaxMs & " ms, the stack at " & $lastMs & " ms: build the field " &
      "with tMaxMs ≥ " & $lastMs & " (or stack fewer samples)")

proc checkFunction(velocity: VelocityFunction) =
  let v = velocity.vrmsAt(0)
  if v.isNaN or v <= 0:
    raise newException(ValueError, "the velocity function must come from " &
      "constantVelocity, gradientVelocity, rmsVelocity or intervalVelocity")

proc runStack[T](acc: var StackAccumulator[T], f: SeismicFile, sel: sink TraceSel,
    binning: Binning, velocity: VelocityField | VelocityFunction, opts: BruteStackOptions,
    corrections: openArray[TraceCorrection], progress: Progress) =
  when velocity is VelocityField:
    checkSuits(velocity, binning)
    var job = Job[T](velKind: velField, field: addr velocity)
  else:
    checkFunction(velocity)
    var job = Job[T](velKind: velFunction, fun: addr velocity)
  checkOptions(opts)
  # `rowsOf` refuses traces outside the file.
  let rows = if sel.listed: f.rowsOf(sel.list) else: f.rowsOf(sel.span)
  let stored = f.hasKeys
  var keys: seq[TraceKeys] = @[]
  let (intervalUs, inSamples) =
    if stored: liveTraces(rows)
    else:
      keys = newSeq[TraceKeys](min(opts.chunkTraces, min(f.len, rows.len)))
      (firstInterval(f, rows, keys, progress),
        if sel.listed: f.maxSamples(sel.list) else: f.maxSamples(sel.span))
  let dtMs = intervalUs / 1000
  let samples = if opts.samples > 0: opts.samples else: inSamples
  if corrections.len != 0 and corrections.len != sel.len:
    raise newException(ValueError, "expected one correction per selected trace")
  for i, edit in corrections:
    if edit.polarity != 1 and edit.polarity != -1:
      raise newException(ValueError, "trace polarity must be +1 or -1")
    # In samples: a shift that overflows there would leave the trace unmoved.
    if (edit.staticMs / dtMs).classify in {fcInf, fcNegInf}:
      raise newException(ValueError, "corrections[" & $i & "].staticMs is infinite, in ms or in " &
        "samples: " & $edit.staticMs)
  var positions = default(Table[int, int])
  if corrections.len > 0:
    job.corrections = cast[ptr UncheckedArray[TraceCorrection]](addr corrections[0])
    if sel.listed:
      # The transform sees trace indices. Keep the first position for each trace.
      positions = initTable[int, int](sel.list.len)
      for i, trace in sel.list:
        let first = positions.mgetOrPut(trace, i)
        if not sameCorrection(corrections[first], corrections[i]):
          raise newException(ValueError, "conflicting corrections for trace " & $trace)
      job.correctionPositions = addr positions
  if job.velKind == velField:
    checkCovers(job.field[], opts.startMs, dtMs, samples)
  let plan = opts.flow.compile(T, dtMs, max(inSamples, 1))
  var resetOnFailure = acc.dtMs == 0
  if resetOnFailure:
    acc = initStackAccumulator[T](binning.len, samples, dtMs, opts.startMs)
  elif acc.bins != binning.len or acc.samples != samples or
      not sameInterval(dtMs, acc.dtMs) or
      not (abs(opts.startMs - acc.startMs) <= 1e-9 * acc.dtMs):
    raise newException(ValueError, "bruteStackInto: bins, samples or time axis differ")
  defer:
    if resetOnFailure:
      acc = default(StackAccumulator[T])
  # Everything the workers use is allocated here, on the calling thread.
  job.slots =
    if job.velKind == velFunction: 1
    else: cacheSlots(opts.velocityCacheBytes, binning.len, samples)
  var states = newSeq[WorkerState[T]](opts.workers)
  for s in states.mitems:
    s.ws = initWorkspace()
    s.ws.reserve(plan)
    s.sloth = newSeq[float64](job.slots * samples)
    s.slotBin = newSeq[int](job.slots)
    for b in s.slotBin.mitems: b = -1
    s.row = newSeq[T](samples)
    s.staticsMs = newSeq[float64](min(opts.chunkTraces, sel.len))
  job.plan = addr plan
  job.binning = addr binning
  job.useStatics = opts.statics.isSome
  if job.useStatics: job.statics = opts.statics.get
  job.staticsInterp = opts.staticsInterp
  job.nmo = opts.nmo
  job.dtMs = dtMs
  job.intervalUs = intervalUs
  job.startMs = opts.startMs
  job.inSamples = inSamples
  job.samples = samples
  job.firstTrace = sel.span.a
  job.states = cast[ptr UncheckedArray[WorkerState[T]]](addr states[0])
  job.failedAt.store(high(int))
  # One accumulator, on this thread: corrected chunks are added in selection
  # order, so the sums are the same for any number of workers.
  # (An accumulator per worker, merged at the end, held
  # `workers + 1` stacks and was slower with 8 workers than with 1 on a
  # stack of 40 000 bins: 846 against 583 ms, 5.7 against 1.3 GB.)
  let total = int64(sel.len)
  let depth = addSize(opts.workers, 2)
  var done = 0'i64
  block run:
    if not stored:
      job.file = addr f
      job.keyRows = keys.len
      # Keyless chunks have fixed boundaries. The extra slot covers the
      # chunk the caller holds after parseSEG has released its ring slot.
      job.keySlots = min(addSize(depth, 1), 1 + (rows.len - 1) div job.keyRows)
      keys.setLen(mulSize(job.keySlots, job.keyRows))
      job.keys = cast[ptr UncheckedArray[TraceKeys]](addr keys[0])
      if sel.listed:
        job.selection = cast[ptr UncheckedArray[int]](addr sel.list[0])
    # The prefetcher takes ownership of the list; worker views borrow it.
    let transform = if stored: correctChunk[T] else: correctHeaderChunk[T]
    var p =
      if sel.listed:
        newPrefetcher[T](f, move sel.list,
          chunkTraces = opts.chunkTraces, depth = depth, cols = max(inSamples, samples),
          workers = opts.workers, maxRingBytes = opts.maxRingBytes,
          uniform = stored, transform = transform, user = addr job)
      else:
        newPrefetcher[T](f, sel.span, chunkTraces = opts.chunkTraces,
          depth = depth, cols = max(inSamples, samples),
          workers = opts.workers, maxRingBytes = opts.maxRingBytes,
          uniform = stored, transform = transform, user = addr job)
    defer: p.close()
    # Only now: a reader that does not open leaves a held stack as it was.
    privateAccess(StackAccumulator[T])
    acc.intervalUs = intervalUs
    var c: PrefetchChunk[T]
    # Up to the first failed chunk, so that neither the refusal nor the traces
    # kept depend on the number of workers when the keys come from the headers.
    while p.nextInto(c) and done < job.failedAt.load:
      acc.failed += c.failed
      let meta = if stored: initChunkMeta(c.rows, dtMs, 0, c.failedRows)
        else: headerMeta(c.rows, chunkKeys(addr job, int(done)), dtMs, c.failedRows)
      resetOnFailure = not stackRows(acc, rowBlock(c.samples), meta, binning) and resetOnFailure
      done += int64(c.count)
      reportChunk(progress, done, total)
  for s in states:
    if s.error != workerOk and s.failedAt == job.failedAt.load:
      var msg = newString(s.msgLen)
      for i in 0 ..< s.msgLen: msg[i] = s.msg[i]
      case s.error
      of workerOk: discard
      of workerValueError: raise newException(ValueError, "bruteStack: " & msg)
      of workerInterval: raise newException(ValueError, msg)
      of workerIoError: raise newException(IOError, msg)
      of workerTruncated: raise (ref SegTruncatedError)(msg: msg, offset: s.cutOffset)
  if not stored and not job.hasBin.load:
    raise newException(ValueError, "bruteStack: no selected trace falls in the binning " &
      "using its headers. If geometry is missing, open with keys = true and join the " &
      "survey with applySurvey")
  if progress != nil: discard progress(total, total)
  resetOnFailure = false

proc bruteStackInto*[T](acc: var StackAccumulator[T], f: SeismicFile,
    traces: openArray[int], binning: Binning, velocity: VelocityField | VelocityFunction,
    opts = initBruteStackOptions(), corrections: openArray[TraceCorrection] = [],
    progress: Progress = nil) =
  ## Adds the selected traces in list order. A default accumulator takes its
  ## shape from the first call. Keep the same binning for all calls.
  ## An empty `corrections` leaves traces unchanged. Otherwise pass one
  ## `TraceCorrection` per list position and keep the array unchanged until
  ## the call returns. Repeats with equal corrections count once per occurrence.
  ## Progress counts selected positions in this call, including repeats.
  ## Raises `ValueError` as `bruteStack`, also before adding for conflicting
  ## corrections to a repeated trace (two NaN statics agree), bad polarity, an
  ## infinite static, a bad correction count, or a different bin count,
  ## sample count, interval or start. If a first call
  ## is cancelled or raises before stacking a trace, a default accumulator
  ## stays unshaped. Otherwise cancellation or an error after reading starts
  ## keeps completed chunks. Without stored keys two refusals come that late:
  ## a second interval keeps the chunks before the one that holds it, and a
  ## selection with no trace in the binning keeps the sums already held and
  ## adds its traces to the skipped and failed counts. Discard the accumulator or start from a copy
  ## made before the call. Pass the normalization and line-bin position
  ## choice to `finishBruteStack`.
  runStack(acc, f, TraceSel(listed: true, list: @traces), binning, velocity,
    opts, corrections, progress)

proc bruteStackInto*[T](acc: var StackAccumulator[T], f: SeismicFile,
    traces: Slice[int], binning: Binning, velocity: VelocityField | VelocityFunction,
    opts = initBruteStackOptions(), corrections: openArray[TraceCorrection] = [],
    progress: Progress = nil) =
  ## As the list form, with corrections starting at the first trace of the range.
  runStack(acc, f, TraceSel(span: traces), binning, velocity, opts, corrections, progress)

proc finishBruteStack*[T](acc: var StackAccumulator[T], binning: Binning,
    norm = fnFold, meanMidpoints = false): StackResult[T] =
  ## Applies `norm` once across all accumulated files, allocates per-bin
  ## metadata and moves the tensors into the result. Resets `acc` for a new
  ## stack. Pass the binning used for every file. Raises `ValueError` for a
  ## different bin count. Line bins use their centres as output positions; with
  ## `meanMidpoints` enabled, `stackKeys` and `writeStack` use the mean midpoint
  ## of the traces stacked into each line bin. The mean of an empty bin is
  ## unknown (NaN), which `writeStack` writes as CDP X/Y 0, 0.
  if acc.bins != binning.len:
    raise newException(ValueError, "finishBruteStack: bin count differs")
  result = StackResult[T](binning: binning, dtMs: acc.dtMs, intervalUs: acc.intervalUs,
    startMs: acc.startMs, skipped: acc.skipped, failed: acc.failed, meanMidpoints: meanMidpoints)
  result.binTraces = newSeq[int32](acc.bins)
  result.cmpX = newSeq[float64](acc.bins)
  result.cmpY = newSeq[float64](acc.bins)
  for bin in 0 ..< acc.bins:
    result.binTraces[bin] = int32(acc.tracesAt(bin))
    result.stacked += int(result.binTraces[bin])
    result.cmpX[bin] = acc.cmpXAt(bin)
    result.cmpY[bin] = acc.cmpYAt(bin)
  acc.finishInto(result.data, result.fold, norm)
  acc = default(StackAccumulator[T])

proc bruteStack*(f: SeismicFile, T: typedesc[SampleType], traces: Slice[int],
    binning: Binning, velocity: VelocityField, opts = initBruteStackOptions(),
    progress: Progress = nil): StackResult[T] =
  ## A brute stack of the traces `traces` into the bins of `binning`, with
  ## NMO velocities from `velocity` at each bin (a 2D field by the bin's
  ## CDP, which a 2D binning gives; a 3D field by its inline and
  ## crossline). Enable `opts.meanMidpoints` for line bins to use their
  ## traces' mean midpoints as the output positions. Uses `opts.workers`
  ## prefetch threads to decode samples, read any unstored keys, and apply
  ## statics, the flow and NMO. The calling thread sums
  ## traces in selection order, so worker count leaves the result bit-identical.
  ## `progress(done, total)` counts traces on the calling thread. Returning
  ## false while `done < total` raises `SegCancelledError`.
  ## With keys read from headers, raises `ValueError` with survey-join advice
  ## after the last trace when none of the selected ones falls in the binning. Also raises
  ## `ValueError` when a trace is outside the file,
  ## the live traces have no single sample interval, the field does not
  ## suit the binning or ends before the stack's last sample
  ## (`field.tMaxMs`), an option is invalid or the flow does not compile.
  var acc: StackAccumulator[T]
  acc.bruteStackInto(f, traces, binning, velocity, opts, progress = progress)
  result = acc.finishBruteStack(binning, opts.norm, opts.meanMidpoints)

proc bruteStack*(f: SeismicFile, T: typedesc[SampleType], traces: Slice[int],
    binning: Binning, velocity: VelocityFunction,
    opts = initBruteStackOptions(), progress: Progress = nil): StackResult[T] =
  ## A brute stack with one velocity function for every bin; see the field
  ## form.
  var acc: StackAccumulator[T]
  acc.bruteStackInto(f, traces, binning, velocity, opts, progress = progress)
  result = acc.finishBruteStack(binning, opts.norm, opts.meanMidpoints)

proc bruteStack*(f: SeismicFile, T: typedesc[SampleType],
    traces: openArray[int], binning: Binning, velocity: VelocityField,
    opts = initBruteStackOptions(), progress: Progress = nil): StackResult[T] =
  ## A brute stack of a list of traces (a map selection, one component, one
  ## channel set), read and stacked in list order: `traces[i]` is a trace
  ## index, and a trace listed twice is stacked twice. `progress` counts
  ## list positions. The list is copied. Otherwise as the range form.
  var acc: StackAccumulator[T]
  acc.bruteStackInto(f, traces, binning, velocity, opts, progress = progress)
  result = acc.finishBruteStack(binning, opts.norm, opts.meanMidpoints)

proc bruteStack*(f: SeismicFile, T: typedesc[SampleType],
    traces: openArray[int], binning: Binning, velocity: VelocityFunction,
    opts = initBruteStackOptions(), progress: Progress = nil): StackResult[T] =
  ## A brute stack of a list of traces with one velocity function; see the
  ## other list form.
  var acc: StackAccumulator[T]
  acc.bruteStackInto(f, traces, binning, velocity, opts, progress = progress)
  result = acc.finishBruteStack(binning, opts.norm, opts.meanMidpoints)

proc bruteStack*(f: SeismicFile, T: typedesc[SampleType], binning: Binning,
    velocity: VelocityField, opts = initBruteStackOptions(),
    progress: Progress = nil): StackResult[T] =
  ## A brute stack of the whole file; see the form with `traces`.
  bruteStack(f, T, 0 ..< f.len, binning, velocity, opts, progress)

proc bruteStack*(f: SeismicFile, T: typedesc[SampleType], binning: Binning,
    velocity: VelocityFunction, opts = initBruteStackOptions(),
    progress: Progress = nil): StackResult[T] =
  ## A brute stack of the whole file with one velocity function.
  bruteStack(f, T, 0 ..< f.len, binning, velocity, opts, progress)

proc checkBin[T](res: StackResult[T], bin: int) =
  if res.data.rank != 2 or res.fold.shape != res.data.shape:
    raise newException(ValueError, "an inconsistent stack: data and fold differ in shape")
  if bin notin 0 ..< res.data.shape[0]:
    raise newException(ValueError, "bin " & $bin & " is outside 0 ..< " & $res.data.shape[0])

proc maxOf(x: ptr UncheckedArray[int32], n: int): int32 {.noinline, raises: [].} =
  ## The largest of `x[0 ..< n]`, 0 at least (an integer max: it vectorizes).
  {.push boundChecks: off.}
  for j in 0 ..< n: result = max(result, x[j])
  {.pop.}

proc maxFold*[T](res: StackResult[T], bin: int): int32 =
  ## The largest per-sample fold of bin `bin`; 0 for a bin nothing was
  ## stacked into. Raises `ValueError` for a bin outside the stack or an
  ## inconsistent result.
  checkBin(res, bin)
  let n = res.fold.shape[1]
  if res.fold.is_C_contiguous:
    # The fold's own buffer: through `Tensor.[]` this took 9.2 ms for 1396
    # bins of 1501 samples in a release build.
    let fold = cast[ptr UncheckedArray[int32]](res.fold.unsafe_raw_offset(
        aligned = false))
    result = maxOf(cast[ptr UncheckedArray[int32]](addr fold[bin * n]), n)
  else:
    for j in 0 ..< n: result = max(result, res.fold[bin, j])

proc keysOf[T](res: StackResult[T], bin: int, fold: int32): TraceKeys =
  # The keys of bin `bin`, whose largest fold is `fold`.
  let loc = res.binning.location(bin)
  result = initTraceKeys()
  result.ensemble = if loc.cdp.isNaN: float64(bin + 1) else: loc.cdp
  result.inline = loc.inline
  result.crossline = loc.crossline
  let useMean = loc.x.isNaN or (res.meanMidpoints and res.binning.kind == bnLine)
  if useMean and bin < res.cmpX.len and bin < res.cmpY.len:
    result.cmpX = res.cmpX[bin]
    result.cmpY = res.cmpY[bin]
  else:
    result.cmpX = loc.x
    result.cmpY = loc.y
  result.offset = 0
  result.t0Ms = res.startMs
  # The input's own microseconds: 1001 µs is 1.001 ms, and 1.001 · 1000 is
  # 1000.9999999999999.
  result.intervalUs = if res.intervalUs > 0: res.intervalUs else: res.dtMs * 1000
  result.status = if fold > 0: tsLive else: tsDead

func overridesOf(fold: int32): array[1, HeaderOverride] =
  [headerOverride("trace.numHorzStacked", min(fold, int32(high(int16))))]

proc stackKeys*[T](res: StackResult[T], bin: int): TraceKeys =
  ## The keys of bin `bin`'s stacked trace: the CDP number (or the
  ## 1-based bin index for 3D bins), inline and crossline. CDP X/Y is
  ## the bin centre for line and grid binnings by default. Header bins
  ## and line bins with `meanMidpoints` enabled use the mean of their
  ## traces' midpoints (`cmpX`, `cmpY`, NaN for an empty bin). Keys also
  ## include offset 0, `startMs` as `t0Ms`,
  ## `intervalUs` as the
  ## interval (`dtMs · 1000` when it is 0), and `tsDead` for a bin with no
  ## fold, else `tsLive`; every other key unknown. Pass them, with
  ## `stackOverrides`, to parseSEG's
  ## `writeTrace(w, keys, samples, overrides)` to write a stack your own way
  ## (other options, extra overrides, a selection of bins); `writeStack`
  ## does exactly that for every bin. Raises `ValueError` as `maxFold`.
  res.keysOf(bin, res.maxFold(bin))

proc stackOverrides*[T](res: StackResult[T], bin: int): array[1, HeaderOverride] =
  ## The SEG-Y header fields of bin `bin` that `TraceKeys` cannot hold: the
  ## fold, as the largest per-sample fold in `numHorzStacked` (bytes 33-34,
  ## clamped to int16). Raises `ValueError` as `maxFold`.
  overridesOf(res.maxFold(bin))

proc writeStack*[T](path: string, res: StackResult[T],
    opts = SegyOutputOptions(traceSorting: 4)): DiagLog =
  ## Writes a stack as SEG-Y at `path`, one trace per bin in bin order, for
  ## a stack of any input standard (parseSEG's writer of traces from
  ## `TraceKeys`; `opts` sets the revision, byte order, sample format and
  ## textual header). Each trace holds its bin's location (CDP number, or
  ## the 1-based bin index for 3D bins, inline and crossline), the CDP X/Y
  ## from `stackKeys`, offset 0, `startMs` as the delay, the interval
  ## (`intervalUs`, exact for the input's whole microseconds), and
  ## as the fold (`numHorzStacked`, bytes 33-34) the largest per-sample fold;
  ## a bin with no fold is a dead trace (code 2). The binary header's trace
  ## sorting is `opts.traceSorting`, and 4 (CDP stack) when that is 0 (so
  ## `SegyOutputOptions(revision: ...)` still says stack). `openSeismic`
  ## reads the keys back. Each trace is `stackKeys` with `stackOverrides`.
  ##
  ## By default writes SEG-Y Rev 2.1 with a 3,600-byte file header, one
  ## 3,200-byte extended text record and two 240-byte headers per trace,
  ## followed by big-endian IEEE float32 samples.
  ##
  ## Returns the writer's diagnostics, which hold warnings only: every failure
  ## raises. Raises `ValueError` for an empty or inconsistent stack, refused
  ## options, or a sample interval or count the selected revision cannot hold.
  ## Raises `SegFormatError` for a value the sample format cannot hold and
  ## `IOError` when the output cannot be created, written or moved into place.
  ## No output is left on a raise.
  if res.data.rank != 2 or res.data.size == 0 or res.fold.shape != res.data.shape:
    raise newException(ValueError, "writeStack: an empty or inconsistent stack")
  let bins = res.data.shape[0]
  let data = rowBlock(res.data)
  var o = opts
  if o.traceSorting == 0: o.traceSorting = 4
  var w = openSeismicWriter(path, o)
  for bin in 0 ..< bins:
    let fold = res.maxFold(bin) # once per bin, for the keys and the header
    w.writeTrace(res.keysOf(bin, fold), data.row(bin), overrides = overridesOf(fold))
  w.close()
