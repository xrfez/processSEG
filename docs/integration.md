# Integrating parseSEG, processSEG and the viewer

Status: written before the viewer exists, revised for parseSEG 0.7.0 and 0.8.0 and for each phase's
API since. It fixes who owns what, the data that crosses each boundary, and what processSEG
needs from parseSEG. Update it whenever an API it describes changes. The names below are the
real API as of the 0.1.0 release candidate (the pipeline, the pool, moveout ticks,
velocity models, statics, NMO, the brute stack and the QC modules); `tests/utils/viewersim.nim`
acts out the viewer loop it describes, as a test. Task-oriented guides with tested examples
are in [guide/](index.md), and every exported name is in [api.md](api.md).

## The three parts

| Part | Owns | Never does |
|---|---|---|
| **parseSEG** | Files: open, index, keys, headers, sample decode into tensors, prefetch, writers, journaled header edits, survey geometry joins (SPS, P1) | Signal processing; knows nothing of processSEG |
| **processSEG** | Numerics on traces: FFT and spectra, filters, gain, mutes, statics, velocities and moveout, NMO, stacking, geometry QC, first breaks | UI; owning the viewer's open files or caches |
| **viewer** | Sessions, open files, caches of decoded data, threads that keep the UI responsive, drawing (CPU or GPU), user parameters | Decoding formats or doing DSP itself |

Dependencies point one way: `viewer → processSEG → parseSEG`, and `viewer → parseSEG`
directly. processSEG imports parseSEG for its tensor type (Arraymancer `Tensor[T]`, which
parseSEG re-exports), for the per-trace data model (`TraceKeys` and the `TraceRows` view),
and, in its adapter and batch modules only, for `SeismicFile` and the prefetcher. The
`processSEG` umbrella does not re-export parseSEG: a viewer imports both
(`import parseSEG, processSEG`), and parseSEG never imports processSEG.
processSEG adds no C dependency: its FFT is pure Nim (mixed radix 2/3/4/5, batched across
traces).

## Who reads the file?

**The viewer does.** It opens the `SeismicFile` with parseSEG, runs the `Prefetcher`, and
keeps the decoded *raw* tensors. It hands processSEG a tensor plus a small metadata record
(`ChunkMeta`), and processSEG processes it in place or into a second buffer.

The processSEG core never opens a file, so it is testable on synthetic arrays and usable
on data from anywhere. Two thin layers sit on top of it:

- **Metadata adapters** (`processSEG/adapters`): `chunkMeta(c: PrefetchChunk)` and
  `chunkMeta(f, traces[, samples], failed = [])` for `readTracesInto` callers (`traces` a
  range or a list, `samples` the same sample window as the read). They copy nothing: a
  `ChunkMeta` wraps the chunk's `TraceRows` view, its interval (`intervalMs(rows)`, from
  the keys' `intervalUs`), its window origin (`c.firstSample` or `samples.a`) and its
  failed rows (`c.failedRows`, or the list filled by `readTracesInto(..., failedRows)`).
  Building one costs a single pass over the rows, to check that their intervals agree, and
  no allocation. Headers without
  an interval (SEG-Y leaves it 0 at times) raise `ValueError` asking for `dtMs`, which
  every `chunkMeta` takes as an override.

  **A raw cache keeps chunks after the prefetcher is closed or seeks.** That is safe:
  a chunk's `rows` view points into the file's index, so it stays valid while the file
  is open and its index unchanged (parseSEG documents it as "until the prefetcher's
  `close`" because the prefetcher keeps the index alive for a file closed under it).
  Moving a chunk, or a cache entry holding it, into a growing `seq` keeps its
  `failedRows` storage in place. A meta is cheap, so build it per apply
  (`chunkMeta(c)`) rather than storing it. After `applySurvey` or a header edit, rebuild
  the views (`c.rows = f.rowsOf(c.first ..< c.first + c.count)` for range-mode chunks;
  selection-mode chunks map `first` through the selection) and keep the raw samples.
- **Batch drivers** (`processSEG/batch`): jobs over selected traces, such as a brute stack or
  a first-break pass. They take a `SeismicFile` and run processing inside parseSEG's
  prefetcher, through its `transform` hook, with one `Workspace` per prefetch worker. They
  report progress through a `Progress`-style hook that can cancel, and return in-memory
  results.

## Shot times in GPS time; giving the leap-second table

Navigation and source-controller logs give the time break as microseconds since the
GPS epoch (1980-01-06T00:00:00 GPS), not as UTC. `initSliceShotGps` converts that with
the leap-second table in use and keeps the UTC microseconds (`timeUs`), so the cut
does not lose them in a float64 second (about a quarter microsecond coarse near today).
`initSliceShot` still takes UTC POSIX seconds and plans exactly as before.

The table is one process-wide table shared with parseSEG. `useLeapTable` installs a
`LeapTable`; `useLeapTableNif` installs the text of a `.nif` document and returns its
problems (this library does not read the file). `defaultLeapTable` is the shipped list.
Restore it when a tool is done: every converter in the process uses the table you
installed. Copies are not reclaimed, so do not swap in a loop.

## Cutting one record from a continuous trace

A viewer cutting one record from a long continuous trace should not read that row from
sample 0. `planSlices` names the columns; `pieceSource` is how many to read and where they
start (the alignment margin is already in the piece, clipped at the segment's ends, and a
clipped margin is a gap piece that `addPiece` zero-fills, the same fill as `extractInto`).
A data piece must be exactly that length. A row the caller marks failed is zero-filled too,
and recorded apart from coverage gaps. `addPiece` and `finishSliceTrace` take the same
output row. Pieces of one trace go in the iterator's order; traces may be cut in any order,
each thread with its own report. `finishSliceTrace` applies the shift and writes the output
row. The overlap tail of an earlier segment is not in any piece: compare it with
`checkSliceOverlap` only when both runs were read, or the check stays `osNotRead`.

```nim
let plan = planSlices(streams, shots, window)
var ws = initWorkspace()
ws.reserve(sliceWorkspace(float32, plan))
var report = initSliceReport(plan)
prepareSliceReport(plan, report)
var row = newSeq[float32](plan.samples)
for trace in 0 ..< plan.len:
  beginSliceTrace(plan, trace, report)
  for pc in plan.pieces(trace):
    let src = pieceSource(plan, pc, rowLen)   # margin included, clipped
    # read src.count samples at column src.first of that segment
    addPiece(plan, trace, pc, samples, row, report, ws)
  checkSliceOverlap(plan, i, earlier, later, report)  # optional
  finishSliceTrace(plan, trace, row, report, ws)
  for gap in report.gaps(trace): discard
  for miss in report.failedPieces(trace): discard
```

`saNearest` keeps the sub-sample remainder (`plan.fraction`): enough for a quick look.
`saLinear` and `saCubic` shift it out and attenuate the high end. Before correlation,
use `saSinc`: the same Kaiser-windowed sinc as `placedSinc` (`SincHalf` taps each side).
Where a segment does not cover that margin, the missing samples are zero, so the first
and last half-length output samples mix in those zeros.

## Data contract

**One data model, owned by parseSEG.** No header value is copied into a processSEG object.
Every per-trace value is read from parseSEG's `TraceRows` view when it is needed.

- **Samples:** `Tensor[float32]` (or `float64`) shaped `[traces, samples]`, row-major and
  C-contiguous, exactly what `readTraces`, `readTracesInto` and `PrefetchChunk.samples`
  return. Rows are zero-padded past a shorter trace's end. The kernels underneath take
  `var openArray[T]` rows, so a caller can also pass any contiguous buffer: `rowBlock`
  views a tensor (rank 2, C-contiguous, checked once) or a flat buffer as rows without
  copying, `b.row(r, n)` is the live head of a row, and `sub` splits a block for threads.
  Each kernel also has a block form on the tensor itself, in place (`samples.detrend(meta)`,
  `samples.muteTop(meta, lmoMute(1800, padMs = -20), taperMs = 30)`), that visits the live
  rows up to their live length.
- **One sample interval per call.** A chunk passed to a plan has a single `dt`. SEG-D
  records can mix intervals across channel sets, so the viewer prefetches with
  `uniform = true` (chunks never span two channel sets or intervals), or splits a range
  with `uniformRuns`. The adapter checks that the rows' `intervalUs` agree and raises
  `ValueError` on a mixed chunk.
- **`ChunkMeta`** is `{rows: TraceRows, dtMs, firstSample, failed}`, built and validated
  once by `initChunkMeta(rows, dtMs, firstSample = 0, failed = [], scales = [])` (the
  adapters call it), and may point at a caller's per-row `FileScale` column (`scales`, for
  a calibration: "Physical units" below).
  Its fields are read through accessors (`rows`, `len`, `dtMs`, `firstSample`,
  `failedCount`, `failedRow(i)`), so a meta cannot be changed after it was checked, and
  `checkShape(meta, samples)` checks a tensor against it:
  - `rows`: the chunk's view (`PrefetchChunk.rows`, or `rowsOf(f, traces)`, or
    `rowsOf(keys, numSamples)` for synthetics). It must have keys (`hasKeys`), which is
    checked once, when the meta is built; kernels then read keys without raising;
  - `dtMs`: from the rows' `intervalUs`;
  - `firstSample`: the window origin, 0 unless the rows were decoded with a sample window
    (`readTracesInto(..., samples)` or the prefetcher's `firstSample`);
  - `failed`: the rows that could not be decoded (parseSEG leaves them zero), from
    `PrefetchChunk.failedRows` or a caller's list, ascending. It is held as a pointer and a
    length, so the meta can be copied to another thread, and the list must outlive the
    meta. `isFailed(row)` looks a row up in O(log n).
- **Per-row values** come straight from the view. Kernels read them with
  `meta.keys(row)`, which is parseSEG's non-raising `keysAt` (the meta checked `hasKeys`
  once). `isLive(row)`, `liveSamples(row, cols)`, `t0Ms(row)` and `sampleTimeMs(row, col)`
  apply the rules below, and none of them raises:
  - `.offset`: as in the file. SEG-Y header offsets may be signed; offsets parseSEG derives
    from coordinates (SEG-D Rev 3, SEG-2, survey joins) are the unsigned source-receiver
    distance. Formulas use |x|; split-spread QC takes the side from the coordinates
    (`rcvX − srcX` along the line), not from the offset's sign;
  - `.t0Ms`: the time of the trace's sample 0;
  - `.srcX`, `.srcY`, `.srcZ`, `.rcvX`, `.rcvY`, `.rcvZ`, `.cmpX`, `.cmpY`, `.ensemble`
    (CDP), `.inline`, `.crossline`;
  - `numSamples(row)`: the trace's real length. The live length within the window is that
    minus `firstSample`, clamped to the row width; filters, AGC and padding stop there.
- **Live traces:** a row is live when its `status` is `tsLive` or `tsUnknown` and it is not
  a failed row. Unset SEG-Y trace codes are common, so unknown counts as live. Dead and
  auxiliary traces are passed through untouched and are left out of stacks and panel
  statistics.
- **Time axis:** sample `j` of row `r` is at `t0Ms[r] + (firstSample + j) · dtMs`. A NaN
  `t0Ms` (an unknown SEG-D channel set) gives NaN times: processSEG never substitutes a
  default for an unknown key.
- **Units:** time in ms, frequency in Hz, gain in dB, and velocity in distance units per
  second, with distance in the file's coordinate units (`summary.coordinateUnits`).
  processSEG never converts feet and metres silently. Samples are as recorded (counts, or
  what the file stores) until a calibration converts them; then they are SI: V, m/s,
  m/s², Pa or N (a vibrator's ground force), per row (`AmplitudeUnit`).
- **Errors:** as in parseSEG. A bad argument (an empty band, a negative window) raises
  `ValueError` when the plan is built, not per chunk; a bad `ChunkMeta` raises when it is
  built. Applying a valid plan does not raise. NaN or Inf in the input stays local to its
  trace and does not poison its neighbours.
- **Lifetimes** (parseSEG's rules, which `ChunkMeta` inherits):
  - `rowsOf(f, list)` keeps a pointer to the list: the list must outlive the view and the
    meta;
  - a view made before `ensureKeys` has no keys, so it cannot make a meta: make views after
    `ensureKeys`;
  - views, prefetchers and metas need their readers stopped before `applySurvey` or a
    `HeaderEditor` write, which rewrite the stored keys.

### Where the geometry comes from

All of it arrives through `TraceKeys`; processSEG never reads header bytes itself.

- **SEG-Y:** offsets and coordinates come from the trace headers. Inline and crossline are
  the keys' `inline` and `crossline`, taken from the layout's `iline` and `xline` fields
  (bytes 189 and 193 in Rev 1 and later, unless a Layout stanza or vendor map moves them).
- **SEG-D Rev 1/2:** the headers carry receiver and source line, point and index, but no
  coordinates, so the offset is NaN. The viewer joins SPS or P1 with `SurveyGeometry` and
  `applySurvey` on a file opened with `keys = true` (or after `ensureKeys`); the view then
  sees the joined keys. Without a join, moveout ticks, NMO and stacking have no offsets.
- **SEG-D Rev 3 and SEG-2:** coordinates when the file has them; offsets are derived from
  them, as distances (never negative).
- **Statics:** datum elevations, uphole times and the statics already applied are not in
  the keys. `traceStatics(f, traces)` reads them on demand, for elevation statics.
- **Weathering statics:** `stationStaticMs` (`processSEG/statics/weathering`) takes the
  datum and the replacement velocity as a `DatumStatics` (`datumStatics`), one station's
  first-break delay in ms, the weathering and refractor velocities, its surface elevation
  and, for a source in a hole, the hole depth. All lengths are in one unit (metres
  or feet) and all velocities in that unit per second. Pass `depth = 0` on the surface:
  parseSEG's unknown depth is NaN, which gives a NaN static. A source below the weathering
  has a measured delay of 0: its static is only the move from its own level to the datum.
  The caller adds the source's and the receiver's value into the trace's static in ms. There
  are two ways into the stack; mixed, they count the datum twice, and nothing reports it:
  - `stationStaticMs` for both ends, their sum in `TraceCorrection.staticMs`, and
    `opts.statics` left at `none`: the sum holds the datum already. This is the way for
    sources in holes. The same sum goes into `applyStatics` on samples, without
    `staticsInto` or the datum form beside it.
  - `weatheringStaticMs` for both ends, their sum in `TraceCorrection.staticMs`, and
    `opts.statics` set to the same `DatumStatics`. This is right only for sources
    on the surface, since the datum static of the stack does not know a hole's depth.

  Delays solved from first breaks are known only up to a constant in each connected part of
  a survey, added to every source and taken from every receiver: the trace's sum does not
  depend on it (with the same velocities at both ends), one station's static does, and
  `upholeCheckMs` is shifted alike for every hole of a part, so compare holes with each
  other, not with 0.
  Exact for flat layers; tried on synthetic numbers only. Where the base of the weathering
  changes level, that change times `1/vReplacement - 1/v2` is left in the event times at
  each end; with the replacement velocity equal to the refractor's nothing is left.
- **First-break delays (unreleased):** `solveTimeTerms` in
  [`statics/timeterms`](../src/processSEG/statics/timeterms.nim) fits source and receiver
  delays and a refractor velocity for each cell. Append the confident picks from one arrival
  branch to a single list in any shot order. Use zero-based station indices and assign each
  pick to its source-receiver midpoint cell. Budget the pick list plus `timeTermsMemory`.
  Read the residual RMS and verdicts, and add source and receiver terms within the same
  `part`. `residualMs` is NaN for a pick between two parts. `toleranceMs` defaults to 0.01 ms
  and has the same meaning whatever the number of picks. `converged` means the solve reached
  that tolerance and the selection settled. At the default tolerance, solving on is expected
  to move the delays very little. The flag cannot tell whether the delays are accurate or
  the ties are reliable. A block joined by a few picks takes its constant from them. With one
  to three ties, one wild pick can move the block's constant or split it off. Count the picks
  that join your own surveys or swaths. Treat them as unrelated when fewer than about 10 picks
  join them. On a line many times longer than its spread, pick noise alone can tilt source
  against receiver delays by several ms with a good RMS. A line shot from one end can give wrong
  delays even with a perfect fit. Release depends on detecting this ambiguity.
- **Changes:** `applySurvey` and `HeaderEditor` writes refresh the stored keys and bump
  `keysRevision(f)`. Anything derived from keys (moveout ticks, bins) records the revision
  it was made from and is recomputed when it changes.

### Measuring geographic positions

For longitudes and latitudes in degrees on a known ellipsoid, choose one
`GridDef` for the whole survey. Use `initGridDef` for a known origin or
`centredOn` for the extent of the valid positions, including surveys that cross
the antimeridian. Keep the same definition across chunks so their coordinates
share an origin. Save `origin`, `semiMajorAxis` and `inverseFlattening` to rebuild it.

Prepare `g = initMeasureGrid(d)` once. Call `g.toGridInto(lons, lats, x, y)` with
equal-length buffers for eastings and northings in metres. A point outside the
projection domain gives two NaNs without affecting its neighbours. For a single
point use `g.toGrid(p)` and invert with `g.toLonLat(x, y)`. Subtract
`g.convergence(p)` from a true bearing in degrees to express it on the grid.
Grid distances include scale distortion away from the central meridian.
Projection leaves the original keys and offsets unchanged.

## Plans and buffers: the interactive loop

A processing flow is a `Pipeline`: an ordered list of operations, held as plain data. The
viewer edits it when the user moves a slider. Compiling it for a `dt` and a trace length
gives a `PipelinePlan`, with filter responses, FFT plans and gain curves precomputed. A
plan is immutable after compilation and carries a `generation` id. Every thread that
applies a plan has its own `Workspace` (grow-only scratch that keeps `apply` from
allocating); a `ProcessPool` keeps one per worker, so pool users never see it.

```mermaid
flowchart LR
  F[SeismicFile] -->|Prefetcher| R[raw tensor cache<br/>viewer-owned]
  R -->|apply plan, src→dst| P[processed buffer]
  P -->|upload| D[display / GPU texture]
  U[user edits Pipeline] -->|compile| PL[PipelinePlan + generation]
  PL --> P
```

```nim
var flow = initPipeline([demeanOp(),
                         bandPassOp(Corners(f1: 4, f2: 8, f3: 60, f4: 80)),
                         agcOp(windowMs = 500)])
let plan = flow.compile(float32, dtMs = 2, samples = 2001) # validates; ValueError
var ws = initWorkspace()
ws.reserve(plan)                          # grow-only; a no-op when it fits
plan.apply(raw, processed, meta, ws)      # src → dst, the raw cache kept
plan.apply(samples, meta, ws)             # in place
flow[2].agc.windowMs = 300                # a slider moved: edit the op, recompile
```

- **Ops** are plain data: an `Op` variant built by `calibrateOp`, `uncalibrateOp`,
  `demeanOp`, `detrendOp`, `scaleOp`, `gainDbOp`, `clipOp`, `polarityOp`, `muteTopOp`,
  `muteBottomOp`, `filterOp` (`bandPassOp` for the common case), `iirOp`, `agcOp`,
  `normalizeOp`, `gainCurveOp`, `geophoneOp`, `deconOp` and `whitenOp`.
  Their parameters are grouped per kind (`op.agc.windowMs`, `op.filter.spec`,
  `op.mute.taperMs`) and edited in place; asking an op for another kind's parameters
  raises `ValueError` (test `op.kind` when the user can reorder the flow). A `Pipeline`
  supports `add`, `insert`,
  `delete`, `[]`, `[]=`, `len` and `items`. Nothing is checked until `compile`, whose
  `ValueError` names the op (`op 1 (opFilter): ...`). The rules of a `geophoneOp` are one
  per source trace, 0 to leave it alone: `apply` raises `ValueError`, before any row
  changes, when the list ends before a row's trace.
- **Order and cache.** `apply` runs every op on a tile of rows (about 256 KB) while it is
  in cache, then moves on. A per-panel normalization needs the whole panel, so it splits
  the plan into parts; its factor is applied at the start of the next part.
- **In place where possible.** `apply(plan, var x, meta, ws)` works in place. The viewer,
  though, must keep the raw data so that it can reprocess when a parameter changes, so it
  uses `apply(plan, src, var dst, meta, ws)`. That form costs one copy fused into the first
  operation (each tile is copied just before its first op), never a separate pass. `dst`
  is not resized: allocate it once per cached chunk. A batch job with no raw cache works in place.
- **Recompiling is cheap** (microseconds to a few ms), so the viewer can recompile on every
  slider event. A plan without deconvolution takes any block up to `plan.samples` wide,
  so a zoom window needs no recompile. Compiling for the window's width runs smaller FFTs.
  Supply the record length in `flow.compile(float32, dtMs, samples = cols,
  recordSamples = traceLen)`: a gain curve is tabulated on the trace's time axis, and a
  table made for the first `cols` samples does not reach a window further down (off its
  table the curve is still right, but 4 times slower for a block of rows with one time
  axis and 65 times for single rows). Keep one plan per sample interval: a uniform
  prefetch of a mixed SEG-D file gives chunks at several intervals. `ws.reserve(plan)` is a no-op when the workspace is already big enough;
  `apply` never grows it (an `AssertionDefect` if it is too small).
- **Stale buffers.** Tag each processed buffer with the plan's `generation` **and** the
  file's `keysRevision`, and reprocess it when either differs: mutes read offsets, gain
  curves read `t0Ms`, and every op reads the trace status, so a join or a header edit
  changes the output of an unchanged plan. Generations are never 0 and increase across
  every plan the process compiles, so 0 can mean "never processed".
- **What allocates:** `compile`, `newProcessPool`, `reserve` when it grows, and the first
  `pool.apply` after a plan needing more scratch than any before (each worker grows its
  workspace), and the first `pool.averageSpectrogramInto` or
  `pool.averageAmplitudeInto` that needs a larger partial buffer (grown once on the
  pool, shared by both; each worker also grows its workspace); for
  calibration, `fileScalesInto` (a few columns of scratch) and
  `scaleReport`; for vibrator QC, the plans, `initSweepReference`, `initSweepTrack` and the
  first `analyzeVibrators` into a `results` seq. Every other `apply`, `pool.apply`,
  `chunkMeta(c)`, stats, spectrum, moveout, `resolveInto`, `calibrate`, tracking,
  correlation and spectrogram call allocates nothing.
- **Threads.** processSEG offers three ways to run, from the simplest to the most control:
  1. **No threads.** `plan.apply(raw, processed, meta, ws)` on any thread. Kernels touch no
     globals, so several threads can each call `apply` with their own `Workspace`.
  2. **The pool.** `var pool = newProcessPool(workers = 4)` once, at viewer start-up, then
     `pool.apply(plan, raw, processed, meta)` per frame or chunk. The workers are started
     once and sleep between jobs, so a job costs a wake-up, not a thread start. A call
     splits the rows across the workers and returns when all are done. User code passes
     tensors and plans as usual: no pointers, no locks, no `Workspace` handling. One job
     runs at a time per pool, and a second caller waits. The pool cannot be copied, and
     destroying it stops and joins its workers. Each worker grows its own workspace on
     the first job that needs more, so the first frame after a plan that needs more
     scratch allocates once; later frames allocate nothing. Measured (bench/README "Process
     pool"): 6–13 µs per job, and a demean + band-pass + AGC flow over a 2000 × 2001
     panel takes 19 ms on one thread, 5.1 ms on 4 workers, 2.9 ms on 8.
  3. **Inside the prefetcher**, for batch jobs: the `transform` hook runs the plan on
     parseSEG's decode workers while the chunk is still in cache, with one `Workspace` per
     worker passed through the `user` pointer.

  No managed value crosses a thread: a tensor's storage is reference counted without
  atomics, and copying a seq (a plan holds some) allocates on the thread that copies it.
  The pool turns its arguments into raw pointers internally, and because `pool.apply`
  blocks until every worker is done, the data outlives the work. A viewer with its own job
  system uses the first form from each of its threads instead, on its own rows
  (`RowBlock.sub`, `ChunkMeta.sub`). A per-panel normalization needs the whole panel: such
  a viewer runs the plan part by part (`checkApply`, then per part `panelFactorOf` on
  one thread if `partNeedsPanel`, then `runPart` on every thread's rows), as the pool
  does.

## Node components

A bottom node's X, Y and Z traces can be shown as north, east, down or as radial,
transverse, down ([guide](guide/nodes.md)). Rotate when the user asks, with the
orientation they choose.

For a [heading estimate](guide/nodes.md#estimating-the-heading-from-first-arrivals),
call `motionOf` on each calibrated shot with the picked arrival and optional pressure.
Keep its `ShotMotion` and matching source-to-node bearing and offset across chunks,
then ask the user for the remaining tilt in degrees, the node position error in metres
and the larger horizontal sensitivity divided by the smaller. Pass the three sizes to
`fitHeading` for the node, by name. Never ask for the handedness: one call fits both.
Show both `frames` and `hand`: right-handed, left-handed (or one horizontal reversed), or
cannot tell. On `hwOpen` the frame of the stated handedness is the one to use. In each
frame show `turnDeg` beside the heading as the estimated turn from the stated sizes,
`errorDeg` for scatter, `why`, `used`, `steepShots` and any second heading, and for the fit
its own `why` and `leftOut`. Let the user compare those bearings with the stated one and
choose which orientation to apply, with the same handedness in `initRotation`. Sizes stated
too small make `turnDeg` too small and on one line can name the wrong hand: when the tilt is
not known, ask for the largest the deployment allows.

1. Put the three rows of a node in one block: a group split across two chunks lacks
   components and becomes NaN.
2. Calibrate the block first, and apply AGC, normalization or deconvolution only after
   the rotation.
3. `groups = groupComponents(meta, roles)`, with one `ComponentRole` per row from the
   user. Make them again when the keys change. Show each group whose `fault` is not
   `cfNone`.
4. Fill one `Rotation` per group. For radial and transverse use `toRadial` with the
   bearing from the source to the node, from the keys of one of `g.rows`.
5. `rowBlock(buffer).rotateInto(groups, turns)` on a copy of the recorded samples,
   never on rows already rotated. It allocates nothing.

## Sample windows and edge effects

Filters, geophone correction, whitening and AGC need context beyond the samples on screen.
A zoomed view that decodes only samples `a..b` can show artefacts at both ends.

- For a flow without deconvolution, `plan.requiredMargin` gives the extra samples to
  decode on each side: the sum of the
  filters' impulse-response lengths, the geophone corrections' margins (2.4 cycles at the
  lowest frequency) and the half AGC windows. For `whitenOp`, add its longest filter margin
  and half its AGC window. `flow.requiredMargin(dtMs)` gives the same number from the
  `Pipeline` before compilation.
- `decodeWindow(a .. b, m, traceLen)` is `max(0, a − m) .. min(traceLen − 1, b + m)`.
  The viewer decodes it (the prefetcher's `firstSample` and `cols`, or
  `readTracesInto`'s sample window; columns past a shorter trace's end come back zero
  and are outside its live length), builds the meta (`chunkMeta(c)` picks up
  `c.firstSample`), processes, and draws columns `a − w.a .. b − w.a`.

For a flow with `deconOp`, pass the record length to
`flow.requiredMargin(dtMs, recordSamples = traceLen)`. The margin is `traceLen`, so
`decodeWindow` returns the whole record. Compile for that width, apply the flow, and
draw the displayed columns. Serial and pool apply validate the whole-trace requirement
before changing any samples.

For per-row evidence, call `DeconPlan.designInto` with `dsTrace` on the whole traces
at the input to the step. Keep the `DeconOperators` and display their evidence beside
the result. To redraw a zoom
window, decode `plan.reach - 1` extra samples before the displayed interval, or as many as
exist before it at the trace start. Keep the row order and sample interval from design.
Pass the window's actual `firstSample` in
`ChunkMeta`, call `ops.apply`, and discard the leading context. See the
[predictive deconvolution guide](guide/deconvolution.md).

At the true ends of a trace, a filter does the edge handling itself (`geophoneOp` also
removes the line and pads with zeros, but does not add the line back):

1. remove the mean or a linear trend;
2. pad each end for as long as the filter's impulse response: with zeros under a low-cut
   or a band-pass (the trend is gone, and nothing is known beyond the trace), by a tapered
   odd reflection under a high-cut or a notch, which pass the level and slope it keeps
   continuous, and whenever the line was not removed (`trMean`, `trNone`);
3. choose an FFT size at which the response does not wrap (below −60 dB even for a spike
   on the last sample);
4. after filtering, add the trend back, scaled by the filter's gain at 0 Hz (a high-cut
   keeps a drift, a low-cut removes it).

So the first samples of a trace do not swing after a low-cut such as 1 Hz, and they are
what the same samples would be inside a longer trace, as far as the missing samples
allow: on white noise the first half impulse length is within 4 % (low-cut 2–4 Hz) to
15 % (4-8-60-80 Hz) of that. (A reflection under a low-cut would pin the end samples to 0
whatever the data; the IIR filters follow the same rule, starting from rest instead of
from a steady state.)

In a pipeline a filter is `filterOp(lowCut(0.5, 1))` (or `iirOp(butterLowCut(1))`).
A filter also runs on its own.

```nim
let plan = initFilterPlan(float32, lowCut(0.5, 1), dtMs = 2, samples = 2001)
var ws = initWorkspace()
ws.reserve(plan.workspaceSize)
plan.applyFilter(samples, meta, ws)   # in place, live rows to their live length
let m = plan.requiredMargin           # L samples: decode a zoom window with m each side
```

Cost (bench/README "Filters", Ryzen 3950X): a band-pass of a 2000 × 2001 float32 panel
takes about 3 ms on 4 workers and 12 ms on one thread; the IIR form costs about the same
(11 ms), a 0.5–1 Hz low-cut half as much again. Budget one filter at ~3 ms per frame with
the pool, and keep filtering off the draw thread without it.

The impulse length `L` holds 99.9 % of the energy of the response or of its complement
(a narrow low-cut ramp is long: 0.5–1 Hz at 2 ms is 881 samples, 1.8 s), each edge and
notch measured on its own, so the narrowest one sets it. A very low low-cut has an `L`
longer than the trace (0.02–0.04 Hz: 22 000 samples): its zero pads are cut to the trace's
length, which keeps it at about the cost of a band-pass (63 against 568 ms per 2000 × 2001
panel, one thread) and moves the output by under 0.4 % of its peak; the margin stays `L`,
so a zoom window of such a trace decodes the whole trace. A window decoded with `m`
samples each side matches the whole trace filtered to within about 0.5 % of the traces'
peak on broadband data, not the window's own (see below): 0.3 % measured on white noise
for a 4-8-60-80 Hz band-pass, 0.06 % for a 0.5–1 Hz low-cut, 0.4 % for a zero-phase IIR
4–60 Hz. The worst case is a steady sinusoid inside the narrowest ramp, whose tail beyond
`L` adds up coherently: about 2.5 % (1.5× the margin gives under 0.7 %). A high-cut alone
has a short `L` and more of the signal inside its ramp: 2.8 % on noise for 60–80 Hz at
2 ms, 0.3 % at 1.5× the margin. Tested for FFT and IIR filters, zero and minimum phase; a
minimum-phase margin holds 99.99 % of its causal impulse, since its whole error comes from
the history before the window. For a geophone correction, on synthetic white noise, the rms
error at the margin was 0.4 to 2.3 % with a 40 dB limit, up to 3.9 % from 1 Hz with no
limit, and under 0.5 % at twice the margin; a single short window can be further off.

What the margin does and does not promise:

- the error is relative to the **strongest signal near the window**, not to the window's
  own peak. A quiet window next to a strong event just outside the margin (noise 46 dB
  below it, in parseSEG's `survey.sgy`) is within 0.3 % of the traces' peak, but that is
  half of its own (0.008 % of the traces' peak at 1.5× the margin);
- a gain that equalizes (AGC, per-trace normalization) **after** a filter lifts that
  leak towards the level of the quiet window: there, a zoomed AGC picture differs from
  the whole trace's by 0.4 % of the window's peak in that file. More margin shrinks the
  filter's own leak fast, but after AGC the error depends on where in the quiet zone the
  leak lands, and it is not monotonic in the margin (0.3 % at 1.5×, 0.8 % at 2×, 0.03 % at
  3×, measured). Treat zooms of AGC data next to much stronger events as approximate;
- whole-trace ops (`demean`, `detrend`, per-trace normalization, the RMS that sets AGC's
  ε) use the statistics of the decoded window, so they cannot match the whole trace
  whatever the margin. Use the filters' trend removal instead of `demean` before a
  low-cut;
- a larger `epsilon` in `whitenOp` keeps quiet stretches quieter, and a zoom then differs
  from the whole trace when a stronger event lies outside it: with 0.01, a quiet window was
  off by 2.7, 9.4, 27 and 71 % rms for arrivals 30, 40, 50 and 60 dB stronger, and by under
  0.1 % with the default, that of `agcOp` (synthetic noise). Let the user mute after whitening
  and keep the band inside the signal: a stretch muted before it, and frequencies that hold
  only noise, are raised towards the signal's level.

## Physical units: calibration

Some recorders write counts and leave the sensor's sensitivity to be applied later. The
case this was built for is a marine node: a hydrophone and three geophones per unit, so the
factor differs by component within a unit, and one of them is a pressure sensor. Most files
need none of it, and **nothing changes for a viewer that does not calibrate**: the `scales`
arguments are optional, and a pipeline without `calibrateOp` has no calibration step and
gives the same samples, bit for bit (`tests/tmarinenode.nim`).

A calibration turns counts into volts or into ground motion and pressure, per row: `factor
= descale / (10^(gain/20) · sensitivity)` ([guide](guide/calibration.md),
`core/calibrate`). The factor is per row, resolved from:

- the user's **table**, a `Calibration` of rules by sensor type, component, channel set,
  channel or receiver station (one unit), the most specific winning, with a catch-all
  default; for marine nodes, one rule per component. Values are entered with their units (`sensitivity(22.5, suVPerMPerS)`: the
  figure as wired, which for a geophone is the damped one; `openCircuitSensitivity` from
  the coil and shunt resistances). The table is plain data, edited like any op;
- the **file's headers**: a `FileScale` per row (SEG-D MP factor or descale multiplier and
  Rev 3 Sensor Info, SEG-Y weighting factor, value unit and transduction constant, SEG-2
  DESCALING_FACTOR), which the meta points at. `fileFactors` ranks the two (`ffFallback`:
  the table's specific rules, then the file, then the catch-all); a row where they disagree
  is flagged, never silently resolved.

For the viewer:

- **On opening a file**, show `f.scaleReport(traces)` for one record's traces (what the
  headers say, grouped by channel set, header values and interpretation). Display
  `$g.outcome`, any `g.reason`, and the names in `g.unused` alongside their values from
  `g.fields`. Sum `g.count` by outcome when traces differ, or ask for `t..t` to inspect
  one trace. For `soVolts` with a descale of exactly 1, show “1 V per count, as the file
  states”. The outcome describes the file alone. Use `RowCalibration.descaleFrom`,
  `sensitivityFrom` and `conflict` to show the sources calibration chose and any
  disagreement.
  A SEG-Y trace whose value unit is Pa, m/s, m/s² or N contradicts itself when its
  transduction constant is finite, not zero, and in another of these units, or in the same unit and not 1: the
  report gives the reason and `fileScalesInto` supplies an unset `FileScale` for that
  trace. Calibration can still resolve the row from applicable table rules. A constant in
  V, mV or any other unit code leaves the trace's physical scale as it is.
  The report reads the headers of every trace it is given: ask for a record, not the whole file.
- **Per raw cache entry**, fill the column once, when the chunk arrives:
  `f.fileScalesInto(c.rows, entry.scales)`, and build metas with `chunkMeta(c, scales =
  entry.scales)`. Keep the column with the entry, like `failedRows`; refill it after a
  header edit. It costs column reads (SEG-Y, SEG-2, SEG-D Rev 1/2: well under a µs per
  trace) and, for SEG-D Rev 3 traces with extension blocks, parseSEG's header listing per
  trace: 2-5 µs per trace in a release build (20 ms for the 3957-trace Rev 3 shot of the
  example files, `tests/tfilescales.nim`). Fill it when a chunk enters the cache, not per
  frame.
- **Per panel**, put `calibrateOp(cal)` first in the panel's flow. `compile` refuses it after
  gain, AGC, normalization, scale, clipping, gain curves, deconvolution or whitening.
  Statistics and QC on calibrated output see physical values. The op processes the panel's
  traces. A table edit is a recompile (the rules are indexed in microseconds) and a
  reprocess of the panel's processed buffers (a new `generation`); the raw cache and its
  columns stay valid. Cost: a 2000 × 2001 float32 panel converts in about 1.4 ms `src →
  dst` on one thread (0.8 ms in place, the memory baseline), its rows' rules resolved
  included (bench/README, "Calibration").
- **Labels**: Use `plan.amplitudeUnits` for the amplitude axis, for input in recorded values.
  It gives `paRelative` after AGC, normalization or whitening sets the level, or after a
  scale, gain, clip, gain curve or deconvolution of calibrated amplitudes. Other flows give
  `paCalibrated` or `paRecorded` according to their calibration steps. For calibrated output,
  `initCalibrationPlan(flow[0].calibration).resolveInto(meta, rows)` gives each row
  its unit (V, m/s, m/s², Pa or recorded), its factor, where each factor came from, and the
  counts of unresolved rows, conflicts and sensor-type mismatches to warn about. It touches
  no sample (0.2 ms for 2000 rows), so a raw-amplitude readout can show `raw ·
  rows[r].factor` without processing, and a GPU path can upload the factors as a per-row
  uniform.
- **Rows without a factor**: a live row whose target cannot be reached becomes NaN (and is
  counted), never a row of counts among rows in m/s; panel statistics, spectra and stacks
  leave NaN rows out. Auxiliary rows go to volts when their descale is known; failed rows
  are untouched.
- **Batch jobs** (`bruteStack`) build their metas without a `FileScale` column. A
  calibration op in `opts.flow` uses the table, including channel set rules.
- One sensitivity holds in the sensor's flat band, above its natural frequency; no response
  correction is made below it.

## A generated reference through the recorder's filter

A generated reference holds no filter; a recorded one went through the recorder's. For a
generated reference that must match recorded data, `applyRecordingFilter(pilot, filter)`
(`vibroseis/recfilter`) passes it through a `RecordingFilter` the user types (linear-phase
taps and cutoffs, or minimum-phase coefficients or a Butterworth/Chebyshev family) and backs
out the bulk delay by `shiftSamples` whole samples. Nothing is taken from headers: a header's
cutoff and slope do not give a minimum-phase filter's type, order or delay. The result has
the pilot's samples and start time; `rfkNone` leaves it untouched. `suggestedShift` and
`shiftResidualDeg` help the user choose and judge the shift. Apply it only to a generated
reference: one stored from a record was filtered by the recorder already.

## Vibrator signature analysis

For start-up tests and QC of vibrator wirelines: per unit a reference (the pilot), ground
force (GF), reaction-mass (M) and baseplate (B) acceleration, which the user selects from a
record and assigns (by default the record's channels in the order Ref, GF, M, B; the viewer
keeps the assignment with the file). processSEG fills each plot's buffers, values and axes
([guide](guide/vibrator-qc.md), modules `vibroseis/sweeptrack`, `vibroseis/crosscorrelate`,
`vibroseis/vibqc`, `vibroseis/sweepshape`, `fft/spectrogram`, `fft/hilbert`):

| Plot | Call | Axis |
|---|---|---|
| Signal | the rows; `UnitSignature.weightedSum` (GF from M and B, `groundForceInto` for one pair) | `sampleTimeMs` |
| Spectrum: amplitude, phase | `SpectrumPlan.amplitudeInto` (phase from the window's start); against the reference: the correlation's `lagSpectrumInto` | `binHz` |
| Correlation: raw, envelope | `cp.crossCorrelateInto(x, reference, lags, envelope, ws)` | `cp.lagMs(i)` |
| Correlation: spectrum, phase | `cp.lagSpectrumInto(lags, amp, phaseDeg, ws)` | `cp.binHz(k)` |
| QC: phase, fundamental force, peak force, frequency | `track.phaseDeg`, `.amplitude[0]`, `.peak`, `.frequencyHz` beside `.referenceHz` | `track.timeMs` |
| Distortion: each harmonic, THD | `track.distortionInto(k, dst)`, `track.thdPct`; the harmonics THD sums per point: `track.thdCount` | `track.timeMs` |
| Distortion: time-variant spectrum | `sg.spectrogramInto(x, amp, ws)`, `toDbInto` per frame; overlay `k·track.referenceHz` | `sg.frameCol(i)`, `sg.binHz(k)` |
| Comparison against time | `compareTracksInto(a, b, phaseDeg, ratioDb)` | `track.timeMs` |
| Comparison against frequency | `cp.compareInto(a, b, ratioDb, phaseDeg, ws)` | `cp.binHz(k)` |
| Limits (optional) | `UnitSignature.flags[s][point]` (the set of limits a point exceeds), `.summaries[s]` (pass or fail per unit); `limitFlagsInto`, `summarize` for any track | `track.timeMs` |
| Judged part (every plot against time) | `UnitSignature.judged[point]`: false outside the part limits and summaries judge (the tapers by default): leave those points out or draw them dimmed; `judgedInto(track, limits, dst)` for a track alone | `track.timeMs` |
| Polarity used | `UnitSignature.reversed` (the signals reversed, given or automatic), `.summaries[s].reversed`: reverse the viewer's row copies of those signals before the per-plot calls (`reversePolarity` on the row); `weightedSum` is in its polarity already | |

- **Per record**, `tp.analyzeVibrators(samples, meta, units, limits, results, ws)` does
  every unit: its reference prepared once, each signal and the generated force tracked
  against it, summaries with the limits on the two ground forces. `results` is sized on the
  first call (it allocates the tracks) and refilled after without allocating; keep it with
  the record. One plan per sample interval and record length:
  `initSweepTrackPlan(float32, TrackParams(), dtMs, samples)`, `ws.reserve(vibratorWorkspace(tp))`.
- **Per plot**, the plans of the table are built once per record length (they hold FFT
  plans and tables) and called when the plot opens or its parameters change; a parameter
  change (cycles, minimum window, step, harmonics, THD's harmonics, lag window, frame
  length) is a new plan. The limits and the judged part are not in the plan: a change of
  them is `summarize`, `limitFlagsInto` and `judgedInto` on the kept tracks, no tracking.
- **Recorded versus reference sweep.** Validate the rate and select the common time range in
  the caller, then pass equal-length windows to `measureSweepMatch(reference, recorded, dtMs, ws)`.
  Use `outcome` before reading the results. `smMeasured` supplies delay, count left out,
  RMS difference, polarity and phase. `smTooLittleOverlap` supplies delay and count.
  `smNoClearMatch` is a finished search without a usable peak: another sweep, or a delay past
  the search. `smNotFinite` is a NaN or infinite sample on either side, reported before every
  other outcome: on samples as recorded, tell the user that the recording holds a damaged
  sample. Calibrated samples can also hold an `unresolved` row (`csUnresolved`), filled with
  NaN because it has no usable scale, so measure the samples as recorded, or look at the row's
  calibration first. `smCannotJudge` is not a verdict on the sweep: under eight
  samples, or amplitudes outside what float32 carries. Say that the row cannot be judged, not
  that it is the wrong sweep. `smSilent` is zero amplitude on one side. When only the aligned
  overlap is silent or unreadable, `smSilent` and `smCannotJudge` also supply the delay and
  count. Do not show a `phaseDeg` above 180: noise causes it.
  `envelopePeak` is the search evidence; `correlationPeak` is the signed coefficient over the
  aligned overlap before RMS matching. The caller supplies wording and decides pass or fail.
  Reuse a separate `Workspace` on each calling thread.
- **Units:** the rows as the caller says they are (`VibUnit.units`; calibrated rows from
  `resolveInto`), and per role an optional `Sensitivity` from volts. Roles do not depend on
  a row's trace status, but a calibration does (auxiliary rows to volts only, the
  others by the seismic rules, which would make a ground-force channel m/s): calibrate a
  vibrator record with its calibration's rules and `target = ctVolts`, so every row ends in
  volts whatever its marking, then give the roles their sensitivities (m/s², N). M and B
  must be in one unit for the generated force (refused otherwise). Masses are entered with
  their unit (`mass(2450, muKilogram)`); the generated force is in N when M and B are in
  m/s². `UnitSignature.units[s]` labels each signal's axis.
- **Polarity** per role (`VibUnit.polarity`): as recorded (default), reversed, or automatic
  (reversed when the mean phase over the judged part is beyond ±90°: the ground force on its
  own; M and B together, from the ground force they make, never apart; the reference as
  recorded or reversed only), applied before every measure and reported
  (`UnitSignature.reversed`). A viewer that wants "phase near 0 on any system" sets the
  ground force (and M, B) automatic and shows the reported polarity.
- **Judged part:** limits and summaries run over the sweep without a part at its start and
  end: the tapers by default, found from the pilot's envelope (`SweepTrack.extent`), or
  `VibLimits.skipStartMs`, `skipEndMs` in ms from the sweep's ends, within `fromMs .. toMs`.
  The measures there are returned and flagged per point (`UnitSignature.judged`). A
  summary counts the judged points with a phase and with a THD (`phasePoints`,
  `thdPoints`): a limit judges those alone, so show a count of 0 (a dead channel's phase,
  THD above 40 Hz at 2 ms) as "not judged", not as a pass.
- **Windowed statistics** (a controller's log: a mean per 500 ms window, then the
  average and the worst window): `windowStats(track, limits, windowMs = 500, minFill = 0.5)`:
  per window (aligned to the sweep's start, or `originMs`: the true start or time break) the mean |phase|, mean fundamental, largest
  peak and mean THD, and in `.summary` their average and worst window with its time. Judged
  points only, so `limits` leaves out the tapers or an empty tail; a window cut short by
  the judged range is kept when its points span `minFill` of it.
- **A trace shorter than its reference** can fail QC because the zero padding reads as
  zero force. Find the shortest of the unit's GF, M and B rows and pass its sample count
  to `shortEndMs`. It uses the local reference frequency to estimate the window length
  and returns the time of the last point whose estimated window fits. When the frequency
  changes, the actual window can still extend into the padding.
  For a finite cutoff, pass it as `VibLimits.toMs` to `analyzeVibrators`, `summarize`,
  `limitFlagsInto`, `judgedInto` and `windowStats`. `recordedPct` gives the share of the
  sweep that is then judged.
  If no window fits the shorter row, `shortEndMs` returns NaN. Skip QC for that row or
  judge an empty interval (`fromMs > toMs`). Passing NaN to `VibLimits.toMs` removes
  the upper bound. Show a row with no usable data as **not judged**. Never count it
  as a pass.
- **Recorded against formed GF** compares the recorded ground force with the one formed
  using the typed masses. Pass the two forces' `windowStats` and tracks on the same time
  grid to `forceAgreement`. It pairs windows by start time, skipping any window missing
  from either series. Only points judged in both tracks contribute to a window's phase
  difference. `mismatch` warns when the level ratio varies by more than 3 dB along the
  sweep or a window's phase differs by more than 10°.
- **The recorded pilot against the plan's sweep:** `measureShape` (module
  `vibroseis/sweepshape`) reads a reference's sweep from its samples and its own track: its
  first and last samples, the frequencies there and its length (`why`, a `ShapeReason`, when
  it cannot). The caller holds the plan beside its workspace, one of each per reference
  length:

  ```nim
  let hp = initHilbertPlan(float32, max(x.len, 1)) # once; an empty row reads as srNoSweep
  var ws = initWorkspace()
  ws.reserve(hp.shapeWorkspace)                    # sized off the plan, no allocation
  let shape = measureShape(x, track, dtMs, hp, ws) # allocates nothing
  ```

  `measureShape` only reads the plan. Keep the plan made for the reference's own length: one
  made for more samples reads the same sweep, but its last bits can differ. Neither holds
  anything reference-counted, so both may be moved to the thread that measures.
  `compareShapes(plan, pilot, traceEndMs)` says which of the length and the end frequencies
  differ beyond the `Sweep*` tolerances and whether the pilot `fails` (another sweep); pass
  the traces' end (the shortest of the pilot and the force traces), so that a pilot cut while
  it runs is not read as a short sweep. Two shapes not both read are not compared (all
  false). The words are the viewer's.
- **THD in the sweep's band:** `TrackParams(harmonicBandHz: edge)` makes THD the controller's
  distortion: give the edge in Hz **from the sweep's design** for QC. `harmonicBandAuto: true`
  sets it at `SweepReference.topFrequencyHz` inside `trackInto` instead (reported in
  `track.bandHz`), but that value is an ESTIMATE: within about 0.4 % on a clean reference with
  tapers to 0.5 s (6-220 Hz, 12 s: +0.19 % up, +0.38 % down), and wrong with noise after the
  sweep's end (a recorded pilot with listen time and 1-5 % noise reads 5-6 % high), an end
  taper over 1 s (4-8 % low), a short steep exponential sweep (several times too high), or a
  reference cut short (it follows the cut). Show it as an editable suggestion, and warn when it
  differs from `largestChordHz` (a lower bound of the top) by more than 2 %. `readTop`
  (module `vibroseis/sweepedge`) reads the top from the reference's samples; where it is
  marked uncertain, `markedTopHz` takes the median of the `plausible` ones of it,
  `lineTopHz` and a third estimate (such as `topFrequencyHz`), and `roundedTop` rounds the
  edge to a whole hertz or a tenth. THD sums the harmonics with `k·f` at or below
  the edge (up to 16, `harmonics` ignored), where the default sums 2-5 to 0.8 of Nyquist. It
  is 0 where no harmonic is in band (above half the edge) and NaN where harmonics are in band
  and none could be measured (past 0.8 of Nyquist; with `thAllThatFit` the measured ones are
  summed). The harmonic limit (`lkHarmonic`) judges the in-band harmonics only.
- **Where the fundamental stops:** (`maxHarmonicFraction` no longer limits it) it is measured to `maxFundamentalFraction` of Nyquist
  (0.8: at 2 ms a 6-220 Hz sweep to 200 Hz). `track.fundamentalCut` and
  `track.lastFundamentalMs` say so: do not read the end of the measures as the signal
  ending (compare with the reference's own `lastFundamentalMs`, not `extent.endMs`). A clean
  tone is accurate to about 0.9 of Nyquist, so the fraction may be raised.
- **Conventions** (the guide states them): phase is the signal's minus the reference's,
  positive when the signal leads; THD over harmonics 2-5 relative to the fundamental, each
  of them (`thFixed`: NaN where the 5th passes 0.8 of Nyquist, above 80 Hz at 1 ms, 40 Hz
  at 2 ms) or all that fit (`thAllThatFit`, with the count per point; up to 16 harmonics);
  peak force is the largest |GF| per period of the band-limited signal (within 3e-4 for
  a fundamental up to 0.8 of Nyquist); the window is 4
  periods of the fundamental but at least 100 ms (an even count of periods; `windowCycles`
  gives the count at a frequency, the same rule the track uses), points every 10 ms.
- **Where values are NaN:** outside the sweep (where the reference is more than 40 dB
  below its peak), within half a window of its ends, a harmonic above 0.8 of Nyquist (and
  THD, by default, where one of its harmonics is), a window holding a NaN or infinite
  sample, a failed row. The viewer draws gaps there.
- **Cost** (bench/README "Vibrator QC", one thread, float32, an 8 s sweep at 1 ms with a
  2 s listen time): see the table there; all of it is a few milliseconds per signal, so the
  viewer can compute on demand, on a worker thread when a plot opens. The minimum window
  adds a scan per window length the sweep passes through (three at 100 ms on an 8-80 Hz
  sweep), 2 % more instructions than 4 periods everywhere.

## Display gain: CPU or GPU

Viewers usually offer **fixed**, **normalized** and **AGC** display gain.

- **Fixed and normalized** gain are a scale factor per trace or per panel. processSEG
  computes the statistics (`processSEG/gain/stats`), and the viewer can apply the factor
  as a shader uniform, with no CPU pass over the samples:
  - `traceStatsInto(samples, meta, stats)`: RMS and max |x| per row (NaN for dead,
    auxiliary and failed rows), about 0.8 ms for a 2000 × 2001 panel;
  - `panelStats(samples, meta, ws, clipPercentile = 99, rows = a .. b)`: RMS, max and a
    percentile clip of |x| over the live rows (rows with a NaN or Inf are left out;
    `rows` counts the rows used), from a histogram with 0.4 % relative resolution (`ws` holds
    `panelStatsWorkspace`), about 4 ms for the same panel, so recompute it when the data
    or the selection changes, not per frame.
- **AGC, time-variant dB curves and filters** change sample values in a way that depends
  on time, so they run on the CPU, in the plan (`agcOp`, `normalizeOp`, `gainCurveOp`,
  `gainDbOp`). They also run on their own (`processSEG/gain/gain`):

  ```nim
  let gain = initAgcPlan(windowMs = 500, dtMs = 2, samples = 2001)  # agcRms or agcMeanAbs
  ws.reserve(gain.workspaceSize)
  gain.agc(samples, meta, ws)             # in place; or (..., gains, ws) to keep the gain
  let m = gain.requiredMargin             # half the window, for zoom windows
  ```

  A time-variant gain (`knotGain([GainKnot(tMs: 0, dB: 0), GainKnot(tMs: 3000, dB: 18)])`,
  `powerGain(2)` or `exponentialGain(dbPerS)`) is tabulated once per `dt` and record
  length (`initGainCurvePlan(float32, curve, dtMs, samples)`), then
  `plan.applyGainCurve(samples, meta)` multiplies each live row by the table at its own
  times (`t0Ms`, `firstSample`): 0.5 ms per panel. Widen the table (`tMinMs`, `tMaxMs`) for
  rows that start before 0 or windows past the record; times outside it are exact but
  slower.

  AGC costs 4.5–7 ms per 2000 × 2001 panel on one thread (100 ms to 2 s windows: only the
  windows cut by the trace ends cost more), so about 1.2–1.9 ms on 4 workers (the pool
  scales 3.7× on 4 workers for a whole flow). `normalize` (`initNormalizePlan(normRms | normMax |
  normPercentile, samples, perTrace | perPanel)`) and `scaleDb` are the CPU forms of the
  fixed and normalized display gains.

Both paths give the same picture: the CPU gain ops exist too, for exports and tests.

## Spectrum panel

`SpectrumPlan` (`processSEG/fft/spectrum`) gives the averaged amplitude spectrum of the
traces and time window a user selects. Make the plan once per window length and `dt`
(`initSpectrumPlan(float32, dtMs, windowLen, taperFraction = 0.1)`), reserve
`sp.workspaceSize`, then per selection:

```nim
let used = sp.averageAmplitudeInto(raw, meta, firstCol, amp, ws, rows = a .. b)
toDbInto(amp, db)                       # 0 dB at the peak (or dbAbsolute)
# x axis: sp.binHz(k), k in 0 ..< sp.bins
```

The window is demeaned, Tukey-tapered and zero-padded to the next power of two by default (a 60 s record at 1 ms, 60001 samples, gives nfft 65536, bins 0.015 Hz apart; pass `nfft` for another 2·3·5-smooth length); the average is over power across
the live rows (dead, auxiliary and failed rows and padding past a trace's end are left
out), and amplitudes are scaled so that a sinusoid of amplitude A on a bin reads A, also in a window shortened by a trace's end. The
window is given in columns of the block: the viewer converts its time selection with the
meta's time axis (`sampleTimeMs`). Rows with a NaN or Inf sample in the window are left out (the returned count says how many rows were used). It does not change the samples, so it runs on the raw
or the processed buffer. It allocates nothing once the workspace is reserved.
`pool.averageAmplitudeInto` is the same average with no workspace and no `stop`: rows
are summed in fixed batches, so the bits do not depend on the worker count. That grouped
sum can differ from this running sum in the last bits (within about 1e-12 of the peak).
The same rows are left out, and the count is the rows used.

## Overlays: moveout ticks for geometry checks

The viewer passes the chunk's rows and the user's velocity parameters, and processSEG
fills one time per trace for each curve, reading each offset from the view
(`processSEG/velocity/moveout`):

```nim
let first = linearMoveout(velocity = 1800, t0Ms = 20)
var ticks = newSeq[float64](meta.len)               # once per chunk, reused
moveoutTimesInto(meta.rows, first, ticks)           # ms, one per row
moveoutColumnsInto(meta, hyperbolicMoveout(2200, t0Ms = 800), ticks)  # block columns
let tag = f.keysRevision                            # stale when it changes
```

The column form applies each row's `t0Ms` and the window's `firstSample`, so the value
is where to draw the tick over the block. Offsets keep their sign in the keys; the
formulas use |x|, so both sides of a split spread get the same times. A NaN offset (no
geometry yet) gives a NaN tick.

- linear moveout, `t = t0 + |x| / v`, for first-break and refraction checks
  (`linearMoveout`, `lmoTime`);
- hyperbolic moveout, `t = sqrt(t0² + x² / v²)`, for reflections (`hyperbolicMoveout`,
  `nmoTime`);
- hyperbolas from a velocity model (`processSEG/velocity/model`): `hyperbolicMoveout(f,
  t0Ms)` takes a `VelocityFunction`'s RMS velocity at `t0Ms`, and
  `moveoutTimesInto(meta, field, t0Ms, ticks)` / `moveoutColumnsInto(meta, field, t0Ms,
  ticks)` take a `VelocityField`'s at each row's location (the keys' `ensemble` in 2D,
  `inline`/`crossline` in 3D; a `locations` overload takes distances along the line);
- the hyperbolas a stack will correct: `bruteStack` reads its field at each **bin's**
  numbers (`binning.location(bin)`), which are the traces' header numbers only for
  `cdpBinning` and `inlineCrosslineBinning`. With `lineBinning` or `gridBinning`, pass
  the binning: `moveoutTimesInto(meta, field, binning, t0Ms, ticks)` /
  `moveoutColumnsInto(meta, field, binning, t0Ms, ticks)` read the field at the location
  of each row's bin (`binning.locationOf(keys)`; NaN for a row in no bin), and
  `applyNmo(samples, meta, field, binning, p, ws)` previews the NMO itself.

Velocity picks load with `readVelocities(path)` (VELF cards, HANDVEL blocks or CSV,
detected) into `VelocityPick`s, and `initVelocityField(picks, dtMs, tMaxMs)` builds the
field once (it allocates nodes × grid samples × 8 bytes); queries allocate nothing.
Picks at map positions (`x`, `y`, from an `x,y,tMs,vrms` CSV) load too, but
`initVelocityField` refuses them with `ValueError`: a field goes by CDP or by inline and
crossline. `writeVelocities(path, picks, format)` writes picks back to a file: `vfCsv` any
kind of place with every digit, `vfHandvel` and `vfVelf` whole numbers for other programs.
Functions are interpolated in `V²·t`, so a knot at t = 0 sets only the value at 0 (see
the module doc). To flatten first breaks on the display, `applyLmo(samples, meta,
velocity, biasMs)` shifts each live row up by `|x|/v − biasMs` in place (`removeLmo`
undoes it, apart from what moved out of the row); it is a display transform on the
processed buffer, not a pipeline op.

The viewer draws these ticks
and tags them with `keysRevision(f)`: an `applySurvey` or header edit makes them stale. If
the ticks drift from the first breaks across a spread, the geometry is suspect.
processSEG's QC modules score this automatically (experimental for land data):

- `checkGeometryInto(meta, checks)` (`qc/geometry`): per-trace flags from the keys alone
  (header offset vs the source–receiver distance, zero, negative or missing offsets,
  missing coordinates, a midpoint off halfway); `flaggedRows(checks)` lists the bad ones.
- `positionUnitMismatch(header, survey)` and `commonShift(header, survey, tolerance)`
  (`qc/geometry`) compare paired station positions for a feet/metres mismatch or a common
  horizontal shift. In both results, `count` is the number of pairs that agree with the
  reported mismatch or shift, or zero when none is reported. `compared` is the total
  number of usable pairs, excluding pairs with a nonfinite or `(0, 0)` position.
- `initFirstBreakPlan(T, params, dtMs, samples)` and `plan.pickInto(samples, meta,
  picks, ws)` (`qc/firstbreak`): STA/LTA, modified energy ratio or modified Coppens, after an
  optional minimum-phase band-pass, in a fixed or LMO-guided window, with an SNR-based
  confidence per pick. Side lobes of a zero-phase wavelet ahead of a right pick can count
  as noise and leave that pick unsure. `FirstBreakParams()` selects STA/LTA with no velocity
  guide, even in a fixed window, and the energy ratio with a velocity guide. The plan resolves
  `pmAuto` once and reports the method in `plan.params.pickMethod`. Viewers that name both methods
  keep those methods and results. See [the two-round workflow](guide/qc.md#pick-a-record-without-a-velocity)
  to use a fitted line without supplying a velocity. A plan with a band-pass filters
  `iirLanes` (24) rows at a time into copies in the workspace (`plan.workspaceSize` holds
  them), one without picks from the rows in place. A plan is shareable, one `Workspace`
  per thread. Picks for the overlay are `picks[row].timeMs`. On a 2000-trace shot, picking
  guided by the refraction takes 1.0–5.2 ms on one thread, 2.9–16 ms with the band-pass
  (bench/README, measured without the search for earlier onsets of the next entry).
- `plan.pickInto(samples, meta, picks, earlier, ws)`, and `pool.pickInto(plan, samples, meta,
  picks, earlier)`: pass a second array of `meta.len` picks to get the onset before a pick on a
  later, stronger arrival. Where `earlier[row].col >= 0` the pick has confidence 0: show it as
  "cannot judge: earlier onset at X ms" with `earlier[row].timeMs`, and offer that onset beside
  the pick. Neither is known to be the first break; `chooseByLine` (next entry) chooses by the
  record's line. The forms without `earlier` give the same picks and confidences.
  **The default changes results:** `FirstBreakParams.earlierDb` is 10, so some picks that had a
  confidence now have 0, and `fitShot`, `fitBreakLine`, `trimmedModel`, the break rule and
  `noiseQc` leave them out. Times, columns and `snrDb` do not change. `earlierDb = Inf` gives
  the confidences of 0.23.0. The search adds up to about 20 % to the picking time without a
  search window; in a guided one up to about 12 % more instructions on lone arrivals with the
  picks on the guide, and up to 36 % (0.1 ms) with a burst behind every arrival (400 traces of
  2000 samples at 2 ms, one thread, -d:release, a loaded machine).
  What it misses is in
  [First breaks](guide/qc.md#first-breaks).
- `chooseByLine(meta, picks, earlier, mask, plan.params, prefer)` (`qc/breakline`): call it on
  each record after every `pickInto` with `earlier` (the unguided pass and the guided one),
  before `fitBreakLine`, `fitShot` and `applyRule`, with the mask `fitBreakLine` gets. It
  returns a `LineChoice`: the `verdict`, the number of traces `chosen`, and both lines
  (`laterLine`, `earlierLine`: `model`, `kept`, `used`, `sigmaMs`). Show a chosen pick as any other,
  with the time in `earlier[row]` as the one not chosen: it is the later one when
  `earlier[row].timeMs > picks[row].timeMs`. A pick that still has confidence 0 and an
  `earlier[row].col >= 0` stays "cannot judge", with both times. That includes a row where the
  line taken has no time.
  On `lvCompeting` nothing has changed: show "two lines compete" for the record, draw
  `laterLine.model` and `earlierLine.model` with their `used` and `sigmaMs`, and offer "take the
  later" and "take the earlier". Call again on the same arrays with `prefer = plLater` or
  `plEarlier` (the default is `plNone`); the verdict stays `lvCompeting`. A trace that was given a
  time keeps it, whatever a later call prefers. A trace that was left doubtful may be judged by a
  later call, from its own lines. `lvNoDoubt` comes only when no doubtful trace is left. Keep
  copies of `picks` and `earlier` from before the call, or pick again, to change or undo the
  choice. The choice is the user's, for this record and this picking pass: do not carry it to
  another record.
  To tell the user which traces were chosen, note the doubtful rows before the call. It can
  choose wrongly, with confidence ([First breaks](guide/qc.md#first-breaks)). It fits twice
  at a minimum confidence of 0.5, 7 to 13 ms on a record of 120 traces (one thread, -d:release, a
  loaded machine), up to about 1.7 times that when a line drops the picks near the shot and is
  fitted from a second start, and under 1 µs without a doubtful trace.
- `checkCycles(samples, meta, picks, modelMs, order, mask, params, dst)`
  (`qc/breakcycle`): optionally call after `chooseByLine` on each receiver line from
  `stationLines`, with the samples used for picking and the mask used for `fitBreakLine`.
  Pass a trusted model in ms or an empty model. Read `dst.verdict[row]` and map each run's
  inclusive `first` and `last` through `order`. Show `cvOther` as “on another cycle than
  its neighbours”, `cvOpposite` as “upside down”, `cvLate` as “late but alike” and
  `cvUnsure` as “cannot judge”. With reach above five, both the wide and near checks must
  agree to report `cvOther`. Jumps together, at line ends or beside dead traces can read
  “cannot judge”. A pick retains its time and confidence. A real delay and a whole lost
  cycle give the same evidence. When the stack at the picks has a
  period, the alignment search is held to half that period.
  See [cycle agreement](guide/qc.md#cycle-agreement-along-a-receiver-line).
- `waveSteps(rowBlock(samples), meta, modelMs, order, mask, params, steps)`
  (`qc/breakstep`) compares windows about the model times. Give the desired receiver, shot
  or CMP order, with `-1` at a gap. For two marked rows, pass those two indices and
  `WaveStepParams(places: 1)`. The step for the pair is in the first row's slot. In a gather,
  read row `r` at slots `r * params.places + place` for `place` in `0 ..< params.places`.
  Show `soStep` with its signed `stepMs` and likeness, `soOpposite` as “upside down”, and
  `soUnsure` as “cannot judge”. `soNone` marks an empty slot. Pass whole traces, not the
  samples in view: a search cut short by the block's edge reads `soUnsure`.
  Use `stepJumps(picks, modelMs, steps, dst = jumps)` to list the pairs of sure picks whose
  step departs from the wave's by more than 12 ms (`minJumpMs`), largest first. `modelMs` must
  be the array the steps were measured about. After a new fit, call `waveSteps` again first:
  another model can give false jumps without an error. Pairs that cannot be judged are not
  listed. For a positive `jumpMs`, offer the second pick
  earlier or the first later by that amount. Reuse both output sequences across calls.
  See [wave steps and pick jumps](guide/qc.md#where-two-neighbours-picks-jump-and-the-wave-does-not).
- `carryPicks(rowBlock(samples), meta, givenMs, modelMs, order, mask, params, carried, runs)`
  (`qc/breakcarry`) previews how the wave at a user's pick carries along the gather. Put the
  user's time in `givenMs[row]` and use NaN at rows without a given pick. Each mouse move can
  call it afresh with the current time. The viewer needs no saved state between moves and can
  reuse both output buffers. Show the source row and likeness with `coCarried`, and display
  `otherMs` and the run's signed `disagreeMs` when two carries meet. A carried time becomes a
  pick only when the user accepts it. The window must end on the peak of the wave's first big
  swing or up to 10 ms after it: the defaults suit a click on the first movement, `afterMs: 10`
  one on the peak. For a single-pick call with a `coGiven` result, start the last timed place
  at the pick and walk `order` in each direction, stopping before leaving the order, at a
  gap (`-1`) or at `coNone`, and ask for a pick farther along when more than `maxSkipped`
  visited places follow the last time. With several picks, scan `order` for stretches of more than `maxSkipped` places
  without a time and ask for a pick there.
  See [carry one pick along the line](guide/qc.md#carry-one-pick-along-the-line).
- `fitShot([samples,] meta, picks, params, fit)` (`qc/shotfit`), per shot (a `meta.sub`
  of its rows): a two-segment (crossover) L1 fit or an offset-binned one on the confident
  picks; residuals minus the neighbours' median along the spread (a laterally varying
  refractor bends them smoothly, a misplaced receiver jumps); with samples, the odd ones
  out by cross-correlation with the neighbours; `fit.suspect[row]` and `asymmetryMs` (a
  misplaced source).
- `fitBreakLine(meta, picks, mask, retryFrom)` (`qc/breakline`) returns the trimmed first-break
  model and its one- or two-segment fit. The mask selects which picks can influence the fit.
  Exclude dead and failed rows. The fit uses picks at or above 0.5 confidence. Leave `retryFrom`
  out unless the user says that the records are clean. Then pass 0.25, the measured value: where
  0.5 gives no trusted line, a second fit from 0.25 is taken if it is trusted and keeps more than
  half the masked traces. Do not pass it for records that may hold a later arrival stronger than
  the first: the second line can lie on that arrival, and nothing in the result says so
  ([measured](guide/qc.md#a-trimmed-model-of-the-picks)). A line at 0.5 can lie there too, more
  rarely. So a line at 0.25 can guide a second pick only on records known to be clean.
  A `retryFrom` that is NaN, 0 or less, or above 0.5 raises `ValueError`.
  Show `trimmed.minConfidence` as the cutoff of the line: 0.5, or the `retryFrom` you passed. When
  it is NaN there is no trusted line. Keep displaying each pick's own time, SNR and confidence.
  The line follows the picks' place on the wavelet, not the onset: its times carry the picker's
  lag ([how much](guide/qc.md#a-trimmed-model-of-the-picks)). `fitShot` uses its own
  `ShotFitParams.minConfidence`.
  Require `trimmed.trusted` and a finite `trimmed.model[row]` before
  opening a search window or judging a pick at that row. A row before the first pick the line kept,
  or in a 500 m band where it dropped most confident picks, has no time (NaN), and a trusted record
  may have none near the shot. Search such a row without the line's window, as in a record without
  a line, and draw no line there. `fit.modelMs` holds the same times, one entry per row. It is all
  NaN when the record is not trusted, and `noiseQc` then takes the fit as one without a model.
- `trimmedModel(offset, picks, confidence, fit)` (`qc/breakfit`) trims picks against a
  caller-supplied fit. Its `Trimmed.minConfidence` is NaN. It starts from the closer half of a
  robust line and drops picks farther than `max(12 ms, 3 σ)` from the fit, up to five rounds.
  If the first fit loses most confident picks within 500 m, it also starts from all confident
  picks with a capped cutoff and takes that fit if it has more weighted support, else it goes
  on from the first. `keepSecond` checks whether retained picks provide enough support for a
  second segment.
- [`qc/breakrule`](../src/processSEG/qc/breakrule.nim) compares a record's first-break picks
  with model times. See the module documentation for the rule and its inputs.

## Windowed SNR for a sensor unit

Use `windowPowersInto(samples, meta, params, refMs, powers)` with one first-break
reference time and one caller-owned `WindowPowers` slot per row. Pass NaN for a
missing reference. The calculation removes each window's mean by default and
requires at least `params.minSamples` live samples in each clipped window (4 by
default).

Pass the row indices of an unrotated node's geophones to
`unitSnrDb(powers, rows, params.estimator, params.floorDb)` for one value in dB.
Pass a hydrophone's row on its own. The library sums signal and noise powers
separately before converting to dB. If only one unit is needed,
`unitSnrDb(samples, meta, params, refMs, rows)` measures its rows directly.
Both calls return NaN for an empty unit, a component with an unavailable
window, or zero total noise power. The caller can show NaN as “not measured”
and apply its own QC limit to measured values.

## Noisy traces and the exclusion area

`recordAmplitude` judges every trace of a record against one median, so the loud traces near
the source of a shot read as noisy, and the components of a node or the hydrophone mix with
the geophones. `noiseQc` (`processSEG/qc/exclusion`) takes the exclusion area out of that
judgement; the viewer's record QC job calls it in place of `recordAmplitude`. One record
(a gather) at a time:

```nim
let domain = gatherDomainOf(meta)                      # or the gather kind parseSEG reports
var roles = newSeq[TraceRole](meta.len)
meta.traceRolesInto(domain, rotated, roles)            # rotated: from traceOrientation, or []
# picks and fit: the first-break overlay's, when it has them
var res: NoiseResult
ws.reserve(noiseWorkspace(meta.len))
noiseQc(meta, amps, picks, fit, roles, AmplitudeParams(), params, domain, res, ws)
echo res.rule, " ", res.reasons, " ", res.excluded, " not judged"
```

- **One pick and one fit.** The overlay's job keeps the record's `picks` (`pickInto`) and
  its `ShotFit` (`fitShot(meta, picks, ...)`); pass both to the `fit` overload so a record is
  neither picked nor fitted twice. Without a fit the other overload fits the shot itself.
  Picks made with the overlay's own settings (guided, band-passed) are fine: only picks of
  confidence 0.5 and more are used. Pass no picks for an uncorrelated vibroseis record (its
  picks are random), or those of its correlated version.
- **What to show.** `res.rule` and `res.reasons` say how the area was set and why the rules
  before it did not apply ("no first breaks", "too few coherent first breaks", "no header
  offsets for the model", "no offsets", "no source position along any line");
  `res.offsetOrigin` is what the caller told
  (`ooHeaders`, `ooSurvey`) for the wording. `res.edgeMs` (or `res.radius`, or
  `res.steps`), `res.lines` and `res.linesReached` give the numbers; `res.arrival` and
  `res.inside` draw the area; `res.state[row]` says "judged", "not judged: inside the
  exclusion area", "not judged: no usable samples", "not judged: node incomplete" or "not
  judged: sensor or station unknown" (unrotated geophones with no point number or
  coordinates): a trace that was not judged must not be shown as good. `res.louder` and
  `res.neighbourState` are the second finding, `res.earlyBreak` a note on a trace whose own
  pick is earlier than the area's edge (inside the area: than its own arrival; a burst
  before the break), `res.partial` a node judged on 2 of 3 components.
- **The automatic area** is the refraction model (refused when the fit is not physical:
  velocities not positive, times falling with offset), else a radius from the offsets
  (survey, header offsets or header coordinates), else station steps, else every trace
  judged, with the reasons. Picks with no offsets, coordinates or station numbers give no
  area. A record whose far ends are all at one station has none either ("every far end at
  one station").
- **The trend (experimental).** `acTrend` follows the picks along each line, without
  offsets, as a valley: earliest at the station nearest the source and later away from it
  on either side. It is never chosen automatically: a late confident noise pick at a
  flank's outer end makes it ramp up to that pick (the line's near traces then fall
  outside), a run of 6 or more burst picks just past the last visible break can take a
  flank and cut the true apex, and its vote between lines trusts station numbers that need
  not run along the line. Offer it only as an explicit choice.
- **Receiver gathers.** The same call with `gdCommonReceiver`: the far end is the source,
  lines are source lines, and the shots too close to the receiver are the excluded ones. The
  outliers within one receiver gather are shots; a noisy receiver raises its whole gather,
  which only a comparison across gathers shows: `res.groups[g].medianDb` is each gather's
  level for that comparison over a folder (NaN when the area covered the whole group).
- **Components.** The hydrophone is its own group; unrotated node geophones are judged per
  node on the energy of their motion traces (`res.groups`, `partial`); rotated geophones one
  group per component. Pass `rotated` from the file's orientation header (`traceOrientation`:
  rotated when `rotationApplied != 0`); SEG-Y codes 15-17 are rotated by definition.
- **Overrides.** `ExclusionParams.choice` is `acAuto` (model, radius, steps, none),
  `acFixedTime` (`edgeMs`, on the model's arrival), `acFixedRadius` (`radius`), `acSteps` (`steps` stations either
  side of the source on each line, those the shot reaches unless `stepsOnAllLines`) or
  `acOff` (every trace judged: `recordAmplitude`'s result), or `acTrend` (experimental).
- **Cost.** About 4 % of the first-break pick on a shot of 4000 traces (bench/bexclusion).

## Batch results: brute stack

`bruteStack(f, T, [traces,] binning, velocity, opts, progress)` (`processSEG/batch`) reads
the file through parseSEG's prefetcher. Pass a range or a list of trace indices (a map
selection, one component, one channel set), or omit `traces` for the whole file. The
decode workers process uniform runs with the stack's sample interval. They apply
optional `bruteStackInto` polarity and whole-sample corrections on the decoded samples,
then optional statics (the corrections' `staticMs` and the datum statics of
`opts.statics = some(datumStatics(datumZ, vReplacement))`, as one shift), the pre-stack flow
(`opts.flow`, a `Pipeline` of mutes, filters and gain), and NMO with a stretch mute
(`opts.nmo = initNmoParams(interp, maxStretch, taperMs)`) onto the stack's time axis. The
calling thread takes the corrected chunks in selection order and adds each live trace to its
bin. Stacking is linear and needs no sort; the fold is counted per sample, between each
trace's first and last non-zero samples, so muted zeros do not count.

- **Bins:** `cdpBinning` (header CDP), `lineBinning` (midpoints projected onto a line;
  `fitLineBinning` fits that line through the midpoints), `gridBinning` (a rotated 3D grid) or `inlineCrosslineBinning` (header numbers).
  To save a grid from `gridBinning` or `surveyGrid`, take its origin from `b.location(0)`,
  its counts from `b.inlines` and `b.crosslines`, and its geometry from
  `b.azimuthDeg`, `b.crosslineSpacing` and `b.inlineSpacing`. Pass those values to
  `gridBinning` to rebuild it, along with any custom handedness or numbering parameters.
- **Velocities:** a `VelocityFunction` for every bin, or a `VelocityField` read at each
  bin's location: its CDP number in 2D, its inline and crossline in 3D
  (`binning.location(bin)`). The field must reach the stack's last sample
  (`field.tMaxMs`; a `ValueError` otherwise, since past its end a field's velocities
  stay constant).
- **Threads:** The `opts.workers` decode workers read samples and any unstored keys,
  then correct traces with their own `Workspace`. A worker splits a chunk at changes
  in sample interval or channel set. This can change the panels used by `perPanel`
  normalization when keys are read from headers. The calling thread owns the one
  `StackAccumulator` and adds chunks in selection order.
- **Geometry:** Open without stored keys to stack from header geometry. If no selected trace
  falls in the binning, the call raises `ValueError` after the last trace: open with
  `keys = true` and join the survey with `applySurvey`.
- **Second interval:** Without stored keys, live traces of another sample interval raise
  `ValueError` when their chunk is reached; with stored keys, before any work.
- **Progress and cancel:** `progress(done, total)` (parseSEG's `Progress`) after every
  chunk, on the calling thread; returning false stops the workers and raises
  `SegCancelledError`. The last call, with `done == total`, only reports. Without stored keys
  it is also asked, with `done == 0`, after each `opts.chunkTraces` headers that hold no live
  trace with an interval.
- **Thread contract:** Both stack calls block the caller, so a viewer runs them on a background
  thread of its own (`progress` is called on that thread, and the result belongs to it
  until it hands it over). The job only reads the file: its map, its index and its keys.
  While it runs,
  - other threads may read the same `SeismicFile`: `readTracesInto`, `traceKeys`,
    `rowsOf` and metas, and the prefetchers they already have;
  - other threads may also create and close prefetchers on that file, with parseSEG
    0.10.0 or later. (A prefetcher pins the file's map, and the job creates and closes
    one of its own. Before 0.10.0 the pin count is not thread-safe: creating or closing
    a prefetcher on one thread while another does the same on that file is a data race.
    With an older parseSEG, create the viewer's prefetchers before the job starts and
    close them after it has returned.)
  - no thread may change or close the file until the call has returned or raised:
    no `applySurvey` or `applyGeometry`, no header edit, no assignment to `f.index`, no
    `close`. To do any of these, cancel the job through `progress` and wait for it.
- **Result:** a `StackResult`: `data` (`[bins, samples]`, normalized by fold, √fold or
  not), `fold` (`[bins, samples]`, int32), `binning`, `dtMs` (and `intervalUs`, the
  input's own microseconds, which is what `stackKeys` writes), `startMs`, per bin
  `binTraces` (the traces stacked into it: a fold map without reading `fold`) and
  `cmpX`, `cmpY` (their mean midpoint, NaN for an empty bin: where a bin of header
  CDP or inline/crossline numbers lies on the map), `stacked`,
  `skipped` (live traces outside every bin, with a NaN offset or t0, a non-finite
  static sum, no interval, non-finite samples, or a full stretch mute) and `failed`
  (traces that could not be decoded). Traces are summed in selection order, bit-identically
  across worker counts.
- **Memory:** one stack of bins × samples × (sizeof(T) + 4) bytes, whatever the number
  of workers (the sums are normalized in place and become the result), plus the prefetch
  ring, the consumer's chunk and each worker's scratch, velocity columns and
  `chunkTraces` float64 statics. The column budget is `opts.velocityCacheBytes`
  (8 MiB by default). A worker reuses field columns for its recently visited bins.
  Use 0 to size the one column a velocity function needs.
  For a list selection, give `bruteStackMemory` the maximum list length in one call
  as `listedTraces` and set `withCorrections` if the list has corrections. The estimate
  then includes one copy of the list and, with corrections, its trace-to-correction
  lookup table. The caller owns the corrections. For a range, use `listedTraces = 0`.
  The estimate includes the reusable key buffers for chunks read without stored keys.
  Add 24 bytes per trace for the file index (208 with stored keys) and the reader's share:
  [Larger-than-memory stack](proof.md#larger-than-memory-stack) has measured memory use and a
  worked estimate.

For **several files**, start with `var acc: StackAccumulator[float32]` or use
`initStackAccumulator` to choose the axis up front. Call
`bruteStackInto(acc, f, traces, binning, velocity, opts, corrections, progress)` once per file
on the same thread, then `finishBruteStack(acc, binning, opts.norm, opts.meanMidpoints)` once
(`bruteStackInto` itself ignores `opts.meanMidpoints`). This returns a
`StackResult` with the combined fold, midpoints and counts. It normalizes the sums in place
and moves the tensors out of `acc`, resetting it for a new stack. The stack is held once
across files. The storage needed on top of the held stack for each call is estimated by
`bruteStackMemory` less `stackMemory`.

- Keep the same bins in the same order. A default accumulator takes the first file's axis.
  A different bin count, output length (`opts.samples`, or the longest selected live trace
  with an interval when zero), interval or start time raises `ValueError` before any addition.
  Without stored keys, a zero `opts.samples` takes the longest selected trace of any status.
  Intervals agree by `sameInterval` and start times within 1e-9 of a sample.
- Omit `corrections` or pass one `TraceCorrection` per range or list position. Keep the
  array unchanged throughout the call. On the decode worker, before the statics, the
  flow and the NMO stretch mute, `polarity` keeps (+1, default) or reverses (−1) the sign.
  `shiftSamples` moves sample j to j − shiftSamples on the recorded time axis, so a
  positive shift moves events earlier. Samples shifted past either end of the recording
  are lost and exposed samples are zero. Repeated traces with equal corrections stack
  once per occurrence. Conflicting corrections for a repeated trace, invalid polarities
  and incorrect array lengths raise `ValueError` before any traces are added.
- `TraceCorrection.staticMs` (default 0) is a static of the trace in ms, a fraction of a
  sample included. It is added to the times: the sample at t moves to t + `staticMs`, so a
  positive static moves events later, the other way round from `shiftSamples`. It is
  applied after the polarity and the whole-sample shift and before the flow, together with
  the datum static of `opts.statics` as one shift, interpolated by `opts.staticsInterp`.
  A sum of `stationStaticMs` holds the datum already: leave `opts.statics` at `none` then.
  A trace with a non-finite static sum is counted in `skipped`. Two NaN statics for a
  repeated trace agree. An infinite `staticMs` in ms or samples raises `ValueError` before
  any trace is read and gives the zero-based position in `corrections`. With `staticMs` 0
  the stack keeps its bits.
- Calls add in file order and selection order, bit for bit across worker counts.
  A per-panel flow still depends on chunk boundaries, including file boundaries.
  Progress restarts for each file. If a first call is cancelled or raises before stacking
  a trace, a default accumulator stays unshaped. Otherwise cancellation or an error after
  reading starts keeps completed chunks. Without stored keys, so does the refusal of a second
  interval, and one for no trace in the binning adds to the skipped and failed counts.
  Discard the accumulator or start from a copy made before the call.

The viewer shows the result as an in-memory dataset; processSEG describes results and
parseSEG writes them: `stackKeys(res, bin)` and `stackOverrides(res, bin)` give each
bin's headers for parseSEG's `writeTrace`. Processed pre-stack traces go back out like
their input (`openSeismicWriter(path, like = f)`) with `writeTrace(w, f, i, samples, keys)`
(parseSEG 0.11.0): trace `i`'s headers with the geometry of the keys held in memory
(joined by `applySurvey`, or the viewer's own edits) written into them, in all three
standards; the guide has an example (velocity-and-stack, "Processed pre-stack traces"). As a convenience, `writeStack(path, res, opts)` saves
it as SEG-Y, whatever the input standard, one trace per bin (patch F3: headers built from
`TraceKeys`, no template trace): the bin's CDP number (3D: its 1-based index), inline and
crossline, as CDP X/Y its centre (line and grid binnings by default) or the mean
midpoint of its traces (header bins or line bins with `meanMidpoints` enabled; 0, 0 in
the file for such a bin with no trace),
offset 0, `startMs` and `dtMs`, the largest per-sample fold
in `numHorzStacked`, and a dead trace for a bin with no fold. `opts` is parseSEG's
`SegyOutputOptions` (revision, byte order, sample format, textual header; trace sorting 4
by default). `openSeismic` reads the keys back.

## What processSEG needed from parseSEG (0.7.0, 0.8.0)

The changes this doc first proposed (P1–P4) all landed in parseSEG 0.7.0, which processSEG
requires:

| Was | Now in parseSEG 0.7.0 |
|---|---|
| P1: the time of sample 0 | `TraceKeys.t0Ms`, and `startTimeMs` / `startTimeMsInto` |
| P2: a per-chunk prefetch transform | `newPrefetcher(..., transform: ChunkTransform[T], user: pointer)`, run on the worker with its index; `PrefetchChunk.rows` and `.failedRows` |
| P3: writing derived traces | `writeTrace(..., overrides = [headerOverride(...)])` with a template trace of the output's standard |
| P4: runs of one channel set and interval | `uniform = true` on the prefetcher, and `uniformRuns(f, range \| list)` |
| (new) one data model | `TraceRows` views, `TraceKeys` with `inline`, `crossline`, `intervalUs`, `traceCode`, `status`; `ensureKeys` and `keysRevision`; keys kept current by `HeaderEditor` writes; `traceStatics` |

What processSEG needed beyond that landed in parseSEG **0.8.0** (pull request #1), which
processSEG now requires:

| # | Change | Why |
|---|---|---|
| F1 | `keysAt(rows, row)`, the non-raising form of `traceKeys` for callers that checked `hasKeys` once (no keys is an `AssertionDefect` with bound checks on) | `traceKeys(rows, row)` raises `ValueError`, so a `{.raises: [].}` kernel or a `ChunkTransform` cannot call it |
| F2 | `readTracesInto(f, traces[, samples], dst, failedRows, row = 0)` fills a caller's `var seq[int]` (cleared, capacity kept, no log), as `PrefetchChunk.failedRows` | The other forms report failed traces only through a `DiagLog`, which allocates per failure |
| F4 | `PrefetchChunk.firstSample`, the prefetcher's window origin | `chunkMeta(c)` needs it, and a chunk did not record it |
| F3 | `openSeismicWriter(path, SegyOutputOptions(...))`, a SEG-Y file with no input to model, and `writeTrace(w, keys, samples, overrides)`, a trace whose headers come from `TraceKeys` (standard layout; `openSeismic` reads the same keys back) | A stack of SEG-D or SEG-2 input could not be written as SEG-Y: `writeTrace` needed a template trace of the output's standard |

Checked again for the pipeline, the pool and the viewer loop: nothing else is
missing. The `transform` hook is not given the prefetcher's `firstSample`;
`bruteStack` decodes whole traces (`firstSample = 0`), and a windowed batch driver would
pass it through `user`, with the workspaces.

## What the viewer calls for signal maths

The viewer does not build these itself. Each call fills a buffer the viewer already holds; axis units that depend on the display (cycles/km, which traces are on screen) stay in the viewer.

| Picture | Call |
|---|---|
| dB of an amplitude, 0 dB at a reference | `toDbInto(amp, db, dbAbsolute, refAmplitude = reference)` (peak-relative stays `toDbInto(amp, db)`; the reference argument is ignored then) |
| f-k of a gather | `fkRows` to size it, `initFkPlan`, `plan.fkAmplitudeInto`; then `toDbInto`. Pass `stop` to abandon between traces and between frequency passes (`Stopped` when abandoned, `amp` unspecified; otherwise the live rows used; nil never stops). `pool.fkAmplitudeInto` is the same bits with those two passes split across the pool's workers (no workspace, no stop; the call runs to the end). Positive k is later on later traces. `dkPerTrace` is cycles per live trace that entered |
| Dip filtering a gather | Get the trace span from `gathers(f)` and read the whole gather with whole traces. On a job, use `fanCut`, `initDipPlan` and `plan.filterDips(rowBlock(samples), meta, places, gatherTraces, ws)`. Pass the full trace count. For one receiver line and component, fill `places[r]` from `meta.keys(r).rcvPoint`, or use `channel` if the file has no station numbers. Usable traces that state two trace identification codes or two receiver lines are refused. With coordinates alone, round distance along the line divided by spacing. Use whole numbers in any row order. The plan's `spacing` is the distance in metres between two places whose numbers differ by one. Set its place count to the highest usable number minus the lowest plus one. When the plan covers the station span, a common step of two or more is refused because the call cannot infer metres per receiver. Give `(place - lowest) / step`, and plan with `(highest - lowest) / step + 1` places and the distance covered by `step` original station or channel intervals. The refusal names these numbers. With receivers on every second station of a 5 m line, synthetic ground roll fell 16.15 dB renumbered this way. On the station grid with the empty places filled, which the call refuses, it fell 16.20 dB. Leave dead, auxiliary, failed, zero and nonfinite rows in the block. They keep their samples, count in `left` and need no number. Reserve `plan.workspaceSize`. Cache by gather, plan and `keysRevision`, then take display windows from the filtered gather. Pipeline tiles and brute-stack chunks can split a gather. A displaced trace is filtered at its numbered place without resampling. At ±20% and ±40% scatter the synthetic example lost 0.81 and 1.73 dB of ground-roll attenuation. In 12 draws the mean losses were 0.29 and 0.57 dB and the worst were 0.84 and 1.67 dB. A separate study measured 0.4 and 1.2 dB. A fan is most useful at 1–10 m spacing. At 25 m, ground roll folds above `aliasHz(velocityMps, spacing)`, and a low cut did nearly as well on the public 25 m line. See the [dip-filter guide](guide/dip-filter.md). |
| Velocity panel of a gather | `semblanceInto(samples, meta, velocities, axis, windowMs, nmo, panel, ws, stop, minTraces)` on the gather as recorded, `[velocities, times]` of float32, NaN where it cannot be judged (a time of the window, from 0 on, with fewer than `minTraces` traces, 8 unless given; or no energy): draw nothing there. The axis' interval is a whole number of sample intervals. `stop` is asked once per velocity (`Stopped` when abandoned, `panel` unspecified; otherwise the rows used). 512 traces × 1500 samples × 51 velocities take about 0.11 s on one thread (bench/README): a job, not the UI thread. No pool form |
| The best velocities, to step through | `semblancePeaks(panel, velocities, axis, minValue, minDistanceMs, maxPeaks)`, from the largest value down. `peaks` have a judged value on both sides in velocity: step through these, as maxima, not as reflections; a peak on the trial next to an end may belong to an event beyond it, so try velocities there too. `unbracketed` lists the other maxima with the time, velocity and value of the cell: show them apart. Where `slower` or `faster` is `ssRangeEnd`, offer velocities beyond that end; where it is `ssNotJudged`, a looser mute or a lower `minTraces` (noise then reads higher: raise `minValue` too), or no pick. An empty `unbracketed` does not say that the range was wide enough. `maxPeaks` counts both lists. `minValue` goes with the window and the mute ([guide](guide/velocity-and-stack.md#which-velocity-flattens-a-gather)) |
| Envelope, phase and instantaneous Hz | `hp.analyticInto(x, dtMs, env, phaseDeg, hz, ws)` fills all three outputs from one Hilbert transform. Frequency is NaN at the ends and under the floor. |
| Windowed instantaneous Hz | Pass `FrequencyOptions(halfWidthSamples: 16, floorDb: -40, minAgreement: 0.95)` after `ws` for a centered window with a half-width of 16 samples. Draw finite frequency samples and leave gaps at NaN where the envelope or agreement falls below its threshold. The gate compares the ratio as computed, so for `minAgreement` above about 0.999999 rounding can decide which samples pass and gaps can differ between builds. |
| Mean of angles in degrees (phase difference, QC) | `circularMeanDeg(angles)`: `(meanDeg, resultant)`, NaN skipped, `(NaN, 0)` for none, `meanDeg` NaN when they cancel |
| Phase unwrapped along the bins on screen | `unwrapPhaseInto(phaseDeg, shown, dst)`. A hidden bin is not crossed |
| Linear phase taken off, delay in ms | `removeDelayInto(unwrapped, hz, shown, dst)` |
| Spectrum averaged over several blocks | `initSpectrumAccumulator`, `acc.add` per block, `acc.amplitudesInto`. Same scale as `averageAmplitudeInto` |
| Spectrum averaged over traces | `sp.averageAmplitudeInto` (`workspaceSize`), or `pool.averageAmplitudeInto` (no workspace; same rows left out; the grouped sum can differ from the serial running sum in the last bits, within about 1e-12 of the peak) |
| Spectrogram averaged over traces | `sg.averageSpectrogramInto` (`averageWorkspace`), or `pool.averageSpectrogramInto` (no workspace, no `stop`; same rows dropped; the grouped sum can differ from the serial running sum in the last bits). A float64 row outside the safe range, or a NaN or infinity in the spectrogram, drops that trace. Pass `stop` to the serial form to abandon between traces (`Stopped` when abandoned, `amp` unspecified; otherwise the rows used; nil never stops) |
| Response of the flow as applied, edges included | `appliedResponseInto(flow, float32, dtMs, samples, hz, gain, ws)`. Not `response()`, the designed response of an individual filter. For a flow with deconvolution or whitening the curve is that of an operator or gains derived from an impulse and says nothing about the data: do not draw it as the flow's response |
| Gain held flat after a time | `heldGain(curve, untilMs)` then `gainCurveOp` |
| Shift a trace by whole samples, length kept | `timeShift` or `timeShiftInto`. `shift` is a whole number of samples; `wholeSamples` snaps milliseconds (round to nearest, ties away from zero). What leaves one end is clipped; the vacated end is zeros. `shiftSamples` remains the interpolator statics and LMO use |
| Peak at N ms | `timeShift` the trace later by N snapped to a sample (`wholeSamples(-N, dtMs)`), then `CorrelationPlan.correlateInto` against the unshifted reference. Identical traces peak at that sample. Both lags around zero are already `CrossCorrelationPlan` |

With `minTraces` 4, noise reached up to about 0.7 at 24 ms and 0.9 at 10 ms in these
measurements. A `minValue` of 0.7 still lets noise in; set it above the measured noise.

**Peak at N ms.** Snap N to a whole number of samples with `wholeSamples` (round to nearest, ties away from zero) and shift the trace later by that many samples with `timeShift` (a negative shift moves the event later), then correlate that shifted trace with the unshifted reference using the existing `CorrelationPlan` — its windows and scale unchanged. Identical traces peak at the snapped sample. `CrossCorrelationPlan` already returns both lags around zero when the lag itself is what is wanted.

## Viewer checklist

1. Open with `openSeismic`, using an index cache and a `progress` hook, with `keys = true`
   (or call `ensureKeys` before making any view). Join SPS or P1 geometry with
   `applySurvey` if needed (SEG-D Rev 1/2), before any reader starts.
2. Prefetch raw chunks with `uniform = true`, and keep them in a raw cache.
3. Make a `ChunkMeta` per chunk with `chunkMeta(c)`: it wraps `c.rows`, the interval,
   `c.firstSample` and `c.failedRows`, and copies nothing. For a direct read, pass a reused
   `var seq[int]` to `readTracesInto` and build the meta with the same arguments,
   `chunkMeta(f, traces[, samples], failed)`.
4. Edit a `Pipeline` and `compile` it, once per sample interval and row width in the
   cache. To show physical units, fill each raw cache entry's `FileScale` column once
   (`fileScalesInto`), pass it to its metas (`chunkMeta(c, scales = ...)`), put
   `calibrateOp(cal)` first, and label the axis from `plan.amplitudeUnits`, and rows from
   `resolveInto` when it is `paCalibrated` ("Physical units").
5. Create one `ProcessPool` at start-up (`newProcessPool(workers)`), then
   `pool.apply(plan, raw, processed, meta)` into a processed buffer allocated once per
   cached chunk, tag the result with `plan.generation`, and draw. (Or call `plan.apply` from your own threads,
   each with its own `Workspace` and `reserve(plan)`.) Apply fixed or normalized gain as a
   shader uniform from `traceStatsInto` or `panelStats` (or `panelFactor`), if the GPU
   is used.
6. For zoom windows, decode `decodeWindow(shown, flow.requiredMargin(dtMs, traceLen), traceLen)`
   (the prefetcher's `firstSample` and `cols`; `chunkMeta(c)` picks up `c.firstSample`),
   process, and draw the shown columns. See "Sample windows" for what the margin promises.
7. For overlays, fill moveout columns with `moveoutColumnsInto(meta, curve, ticks)`, tag
   them with `f.keysRevision`, and draw the ticks (`moveoutTimesInto(meta, ...)` gives ms).
8. Before `applySurvey` or a header edit, stop the prefetcher and any processing; after
   it, rebuild views and metas, and recompute anything tagged with an older revision:
   ticks, bins and processed buffers (the raw samples stay valid).
9. For a brute stack, run `bruteStack` on a background thread, with a `progress` hook
   that returns false to cancel. Other threads may keep reading the file meanwhile, but
   none may edit or close it ("Batch results", thread contract).
10. For vibrator QC of a wireline record, calibrate it to volts (`target = ctVolts`: its
   channels may be marked auxiliary or not), assign each unit's rows to their roles (a
   `VibUnit` per unit, `vibUnitsInOrder` for the usual Ref, GF, M, B layout), with the
   sensitivities, masses and polarities, call `analyzeVibrators` once per record into a
   kept `seq[UnitSignature]`, and fill the other plots from the table in "Vibrator
   signature analysis" when they open, dimming the points outside `judged`.

## Open questions

- Will 3D CMP binning come from the file (the keys' `inline` and `crossline`), from a
  user-defined grid, or both? Both exist (`inlineCrosslineBinning`, `gridBinning`). The
  viewer decides the UI.
- Does the viewer want an asynchronous `submit` / `wait` pair on the pool, so a frame can
  be abandoned before it finishes? It is added only if the viewer asks for it.
- Is the zoom margin's worst case good enough on screen? A window decoded with
  `requiredMargin` is within about 0.5 % of the whole trace's filtered result on broadband
  data, and about 2.5 % for a steady sinusoid inside a filter's ramp ("Sample windows");
  1.5× the margin gives under 0.7 % there, at 50 % more decoded samples per zoom edge. A
  viewer that sees the difference can decode `ceil(1.5 · requiredMargin)` without any
  library change; if it always does, the library's margin should grow instead.

Settled: the pool is public API (`ProcessPool`, decided 2026-11-09).
