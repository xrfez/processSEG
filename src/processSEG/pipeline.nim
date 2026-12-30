## Processing flows: `Op`, `Pipeline`, `compile` and `PipelinePlan`.
##
## A `Pipeline` is an ordered list of operations held as plain data, which a
## viewer edits when the user moves a slider. `compile` validates every op
## for one sample interval and trace length, and precomputes what each needs
## (filter responses and FFT plans, AGC tables, gain curves), giving an
## immutable `PipelinePlan`. Applying a plan allocates nothing once a
## `Workspace` holds `plan.workspaceSize`, and never raises for data.
##
## ```nim
## var flow = initPipeline([demeanOp(),
##                          bandPassOp(Corners(f1: 4, f2: 8, f3: 60, f4: 80)),
##                          agcOp(windowMs = 500)])
## let plan = flow.compile(float32, dtMs = 2, samples = 2001) # ValueError if invalid
## var ws = initWorkspace()
## ws.reserve(plan)                       # grow-only; a no-op when it fits
## plan.apply(raw, processed, meta, ws)   # src → dst (raw kept), copy fused
## plan.apply(samples, meta, ws)          # in place
## let m = plan.requiredMargin            # samples each side, for zoom windows
##
## flow[2].agc.windowMs = 300             # a slider moved: edit, recompile
## let plan2 = flow.compile(float32, dtMs = 2, samples = 2001)
## assert plan2.generation > plan.generation
## ```
##
## **Ops and builders.** Each op kind has a builder named after it with an
## `Op` suffix (`demeanOp()`, while `demean(x)` is the kernel). An op's
## parameters are grouped per kind (`op.agc.windowMs`, `op.filter.spec`) and
## can be edited in place; their values are not checked until `compile` (the
## specs and curves an op holds, such as `bandPass` or `lmoMute`, check
## themselves when they are built). Asking an op for the parameters of
## another kind (`flow[0].agc` on a filter) raises `ValueError`, in every
## build mode: test `flow[i].kind` when the flow's order is the user's.
##
## **Stale buffers.** A processed buffer is stale when the plan changed (its
## `generation`) **or the keys did**: mutes read offsets, gain curves read
## `t0Ms`, and every op reads the trace status. Tag buffers with both the
## plan's generation and the file's `keysRevision`.
##
## **Rows.** As everywhere: every op processes the live rows, each up to its
## live length (`ChunkMeta`); dead, auxiliary and failed rows and the
## padding past a trace's end are left as they are (the `src → dst` form
## copies them unchanged). The calibration ops are the exception: they also
## convert dead rows, and auxiliary rows to volts (`core/calibrate`).
##
## **Calibration.** `calibrateOp(cal)` converts recorded values (counts) to
## volts or physical units per row (`core/calibrate`); the file's own
## factors come through the meta (`scales`). It must come before every op
## that changes amplitudes (scale, gain, clip, AGC, normalization, gain
## curve, deconvolution, whitening), so that they, and statistics on the output,
## see physical values:
## `compile` refuses it after one, and a second calibration op.
## `plan.amplitudeUnits` says how to label the output.
##
## **Geophone correction.** `geophoneOp` selects a geophone by source trace
## index. Use it before other filters and mutes. Its list has an entry for
## every row, 0 to leave one alone; `apply` refuses a list that ends before
## a row's trace. Identified hydrophones, accelerometers and auxiliary
## traces are left alone whatever their entry.
##
## **Predictive deconvolution.** `deconOp` designs one operator per live trace
## from the samples reaching that step. It takes whole traces and preserves
## the bits of rows where design is refused. For evidence, call `designInto`
## with the same spec and the samples reaching the step.
##
## **Spectral whitening.** `whitenOp` splits a band into zero-phase band-passes,
## levels each with an AGC and sums them. It takes zoom windows. The output is
## `paRelative`, with or without a calibration: the AGC sets the level.
##
## **Order and cache.** `apply` runs the ops on tiles of rows (about 256 KB
## of samples, a multiple of 8 rows): every op runs on one tile while it is
## in cache, then the next tile. For `src → dst`, a tile is copied into
## `dst` just before its first op, so the copy is not a separate pass over
## the panel. A per-panel normalization needs the whole panel first: it
## splits the flow there, and its factor is applied, fused, at the start of
## the next part.
##
## **Margins.** `requiredMargin` gives the record length for a flow with
## deconvolution. Otherwise it sums the filter and geophone margins, the
## half AGC windows and, for whitening, its longest filter margin plus half
## its AGC window. Each op widens the context the next one sees.
##
## **Windows.** For a flow that takes zoom windows, compile for the window's
## width (smaller FFTs) with the record's length beside it,
## `flow.compile(float32, dtMs, samples = cols, recordSamples = traceLen)`,
## so that gain curves are tabulated over the whole record and not over the
## first `cols` samples of it.
##
## **Generations.** Every compiled plan gets a new `generation`, increasing
## across all plans of the process (an atomic counter, the one global here;
## it only numbers plans). A viewer tags each processed buffer with the
## generation that made it and reprocesses buffers whose tag is stale.
##
## **Threads.** A plan is immutable: any number of threads may apply one
## plan at once, each with its own `Workspace` and disjoint output rows (see
## `ProcessPool` for a pool that does this). A plan holds seqs: share it by
## reference or pointer, never copy it into a thread (a copy allocates on
## that thread).

import std/[atomics, math]
import parseSEG
import core/[basic, calibrate, mute, rows, types, workspace]
import decon/[predictive, whiten]
import fft/plan
import filter/[apply, design, geophone, iir]
import gain/[curves, gain]

type
  OpKind* = enum
    ## The kind of an `Op`.
    opDemean      ## remove the mean (`demeanOp`)
    opDetrend     ## remove a least-squares line (`detrendOp`)
    opScale       ## multiply by a factor (`scaleOp`)
    opGainDb      ## a fixed gain in dB (`gainDbOp`)
    opClip        ## clip to `lo .. hi` (`clipOp`)
    opPolarity    ## reverse the polarity (`polarityOp`)
    opMuteTop     ## a top mute (`muteTopOp`)
    opMuteBottom  ## a bottom mute (`muteBottomOp`)
    opFilter      ## a zero-phase FFT filter (`filterOp`, `bandPassOp`)
    opIir         ## a Butterworth biquad filter (`iirOp`)
    opAgc         ## automatic gain control (`agcOp`)
    opNormalize   ## normalization per trace or panel (`normalizeOp`)
    opGainCurve   ## a time-variant gain (`gainCurveOp`)
    opCalibrate   ## recorded values to volts or physical units (`calibrateOp`)
    opUncalibrate ## the inverse, back to recorded values (`uncalibrateOp`)
    opGeophone    ## per-trace geophone correction (`geophoneOp`)
    opDecon       ## per-trace predictive deconvolution (`deconOp`)
    opWhiten      ## spectral whitening by bands (`whitenOp`)

  PlanAmplitude* = enum
    ## What a plan's output amplitudes are (`amplitudeUnits`), for input in
    ## recorded values.
    paRecorded = "recorded" ## No calibration in effect and no op that sets the level. A scale,
                              ## gain, clip, gain curve or deconvolution may have changed the values.
    paCalibrated = "calibrated" ## In the per-row units of the calibration (`resolveInto`).
    paRelative = "relative" ## After an op that sets the level (AGC, normalization, whitening), or
                              ## a scale, gain, clip, gain curve or deconvolution of calibrated
                              ## amplitudes.

  ClipParams* = object
    ## The limits of an `opClip`.
    lo*, hi*: float64 ## Lower and upper amplitude limits in the input sample units.

  MuteParams* = object
    ## An `opMuteTop` or `opMuteBottom`: the mute time per offset and the
    ## taper length on the muted side.
    curve*: MuteCurve ## Mute cutoff time by offset.
    taperMs*: float64 ## Length of the transition on the muted side, in milliseconds.

  FilterParams* = object
    ## An `opFilter`: the response and the trend removed before filtering.
    spec*: FilterSpec    ## Frequency response to apply.
    trend*: TrendRemoval ## Trend removed before FFT filtering.

  IirParams* = object
    ## An `opIir`: a Butterworth spec, the phase and the trend removal.
    spec*: FilterSpec    ## Butterworth filter design.
    phase*: IirPhase     ## Selects zero-phase or minimum-phase filtering.
    trend*: TrendRemoval ## Trend removed before IIR filtering.

  AgcParams* = object
    ## An `opAgc`; see `initAgcPlan`.
    windowMs*: float64 ## Centred AGC window length in milliseconds.
    mode*: AgcMode     ## Selects RMS or mean absolute amplitude for the window level.
    target*: float64   ## Desired level of the selected amplitude statistic after AGC.
    epsilon*: float64  ## Multiplier of the trace RMS added to the window level to limit gain.

  WhitenParams* = object
    ## An `opWhiten`; see `initWhitenPlan`.
    band*: Corners     ## Whitening band edges in Hz, with both cuts.
    bands*: int        ## Number of overlapping band-passes.
    windowMs*: float64 ## Centred RMS AGC window length in milliseconds.
    epsilon*: float64 = DefaultAgcEpsilon
      ## Multiplier of each band's trace RMS used to limit gain.

  NormalizeParams* = object
    ## An `opNormalize`; see `initNormalizePlan`.
    stat*: NormStat      ## Amplitude statistic that the normalization scales to the target.
    scope*: NormScope    ## Computes one statistic per trace or one for the live traces in the panel.
    target*: float64     ## Desired level of the selected amplitude statistic after normalization.
    percentile*: float64 ## Percentile on a 0 to 100 scale, used with the percentile statistic.

  GainCurveParams* = object
    ## An `opGainCurve`; see `initGainCurvePlan` (`tMaxMs = NaN`: the end of
    ## the record).
    curve*: GainCurve ## Time-varying gain curve in dB.
    tMinMs*, tMaxMs*: float64
      ## Endpoints in milliseconds on the trace axis. NaN upper end uses the record end.

  GeophoneParams* = object
    ## A table of sensors, indexed from 1 by the trace's correction choice.
    geophones*: seq[Geophone]
    rowRules*: seq[uint8] ## By `meta.rows.traceOf(row)`. 0 leaves the trace alone.
    lowestHz*, limitDb*: float64

  Op* = object
    ## One operation of a `Pipeline`. Build it with the operation builders and
    ## edit its parameters through the matching accessors, for example
    ## `flow[2].agc.windowMs = 300`. Accessing parameters for another kind raises
    ## `ValueError` in every build mode. Builders defer parameter validation to
    ## `compile`, except that `bandPassOp` validates its corners.
    ##
    ## - `factor` is the finite, unitless multiplier for `opScale`.
    ## - `dB` is the finite gain in decibels for `opGainDb`.
    ## - `clip` holds ordered, non-NaN amplitude limits in input sample units for `opClip`.
    ## - `mute` holds the cutoff time by offset and a nonnegative taper in ms for either mute.
    ## - `filter` selects the frequency response and trend removal for the zero-phase FFT filter.
    ## - `iir` selects the Butterworth response, phase and trend removal for `opIir`.
    ## - `agc` sets the centred window in ms and the target level for `opAgc`.
    ## - `norm` sets the statistic, target and trace or panel scope for `opNormalize`.
    ## - `gainCurve` sets the time-variant gain in dB for `opGainCurve` and the interval in ms
    ##   to tabulate. The curve also applies outside it.
    ## - `calibration` specifies the per-row conversion for `opCalibrate` and `opUncalibrate`.
    ## - `geophone` sets the sensor table, per-trace selection, low cutoff in Hz and limit in dB.
    ## - `decon` holds the predictive deconvolution design for `opDecon`.
    ## - `whiten` sets the band edges in Hz, band count and AGC window in ms for `opWhiten`.
    case tag: OpKind
    of opDemean, opDetrend, opPolarity: discard
    of opScale: scaleFactor: float64
    of opGainDb: gainDb: float64
    of opClip: clipParams: ClipParams
    of opMuteTop, opMuteBottom: muteParams: MuteParams
    of opFilter: filterParams: FilterParams
    of opIir: iirParams: IirParams
    of opAgc: agcParams: AgcParams
    of opNormalize: normParams: NormalizeParams
    of opGainCurve: curveParams: GainCurveParams
    of opCalibrate, opUncalibrate: calibrationParams: Calibration
    of opGeophone: geophoneParams: GeophoneParams
    of opDecon: deconSpec: DeconSpec
    of opWhiten: whitenParams: WhitenParams

  Pipeline* = object
    ## An ordered list of `Op`s; see the module documentation.
    ops: seq[Op]

  StepKind = enum
    stDemean, stDetrend, stScale, stClip, stPolarity, stMuteTop, stMuteBottom,
    stFilter, stIir, stAgc, stNormTrace, stNormPanel, stGainCurve, stCalibrate,
    stUncalibrate, stGeophone, stDecon, stWhiten

  GeophoneStep[T: SampleType] = object
    plans: seq[GeophonePlan[T]]
    rowRules: seq[uint8]

  Step[T: SampleType] = object
    case kind: StepKind
    of stDemean, stDetrend, stPolarity: discard
    of stScale: factor: float64
    of stClip: lo, hi: float64
    of stMuteTop, stMuteBottom:
      mute: MuteCurve
      taperMs: float64
    of stFilter: filter: FilterPlan[T]
    of stIir: iir: IirPlan[T]
    of stAgc: agc: AgcPlan
    of stNormTrace, stNormPanel: norm: NormalizePlan
    of stGainCurve: curve: GainCurvePlan[T]
    of stCalibrate, stUncalibrate: calib: CalibrationPlan
    of stGeophone: geophone: GeophoneStep[T]
    of stDecon: decon: DeconPlan[T]
    of stWhiten: whiten: WhitenPlan[T]

  PipelinePlan*[T: SampleType] = object
    ## A compiled `Pipeline` for one `dtMs` and trace length; see the module
    ## documentation. Build it with `compile`.
    steps: seq[Step[T]]
    parts: seq[Slice[int]] # step ranges; a stNormPanel only ever starts one
    dtMs: float64
    samples: int
    recordSamples: int
    margin: int
    ws: WorkspaceSize
    generation: uint64
    units: PlanAmplitude
    wholeTraces: bool

var lastGeneration: Atomic[uint64] # numbers plans; see "Generations"

# ---------------------------------------------------------------- accessors --
#
# An `Op` is a variant, and a variant's fields are checked only with field
# checks on: in `-d:danger`, `flow[0].agc.windowMs = 300` on a filter op wrote
# into the filter's spec and `compile` crashed. So the fields are private and
# these accessors check the kind in every build mode.

proc wrongKind(have: OpKind, want: string) {.noinline, noreturn.} =
  raise newException(ValueError, "the op is " & $have & ": it has no " & want &
    " (check `op.kind` first)")

func kind*(op: Op): OpKind {.inline, raises: [].} =
  ## The kind of the op, set by its builder.
  op.tag

template accessors(name, field: untyped, T: typedesc, kinds: set[OpKind],
    what: string) =
  func name*(op: Op): lent T {.inline.} =
    ## The op's parameters of this name, to read. Raises `ValueError` for an
    ## op of another kind, in every build mode. `Op` lists each accessor's
    ## meaning and unit.
    if op.tag notin kinds: wrongKind(op.tag, what)
    op.field

  func name*(op: var Op): var T {.inline.} =
    ## The same, to edit in place (`flow[2].agc.windowMs = 300`); nothing is
    ## validated until `compile`.
    if op.tag notin kinds: wrongKind(op.tag, what)
    op.field

accessors(factor, scaleFactor, float64, {opScale}, "factor")
accessors(dB, gainDb, float64, {opGainDb}, "gain in dB")
accessors(clip, clipParams, ClipParams, {opClip}, "clip limits")
accessors(mute, muteParams, MuteParams, {opMuteTop, opMuteBottom}, "mute")
accessors(filter, filterParams, FilterParams, {opFilter}, "FFT filter")
accessors(iir, iirParams, IirParams, {opIir}, "IIR filter")
accessors(agc, agcParams, AgcParams, {opAgc}, "AGC")
accessors(norm, normParams, NormalizeParams, {opNormalize}, "normalization")
accessors(gainCurve, curveParams, GainCurveParams, {opGainCurve}, "gain curve")
accessors(calibration, calibrationParams, Calibration, {opCalibrate, opUncalibrate},
  "calibration")
accessors(geophone, geophoneParams, GeophoneParams, {opGeophone}, "geophone correction")
accessors(decon, deconSpec, DeconSpec, {opDecon}, "deconvolution spec")
accessors(whiten, whitenParams, WhitenParams, {opWhiten}, "whitening parameters")

# ----------------------------------------------------------------- builders --

func demeanOp*(): Op =
  ## Removes each trace's mean.
  Op(tag: opDemean)

func detrendOp*(): Op =
  ## Removes each trace's least-squares line.
  Op(tag: opDetrend)

func scaleOp*(factor: float64): Op =
  ## Multiplies by `factor` (finite).
  Op(tag: opScale, scaleFactor: factor)

func gainDbOp*(dB: float64): Op =
  ## A fixed gain of `dB` (finite).
  Op(tag: opGainDb, gainDb: dB)

func clipOp*(lo, hi: float64): Op =
  ## Clips to `lo .. hi` (`lo ≤ hi`, not NaN).
  Op(tag: opClip, clipParams: ClipParams(lo: lo, hi: hi))

func polarityOp*(): Op =
  ## Reverses the polarity.
  Op(tag: opPolarity)

func muteTopOp*(curve: MuteCurve, taperMs = 0.0): Op =
  ## Zeroes each trace before its `curve` time, with a taper of `taperMs`
  ## on the muted side (`muteTop`).
  Op(tag: opMuteTop, muteParams: MuteParams(curve: curve, taperMs: taperMs))

func muteBottomOp*(curve: MuteCurve, taperMs = 0.0): Op =
  ## Zeroes each trace after its `curve` time (`muteBottom`).
  Op(tag: opMuteBottom, muteParams: MuteParams(curve: curve, taperMs: taperMs))

func filterOp*(spec: FilterSpec, trend = trLinear): Op =
  ## A zero-phase FFT filter with the padding and trend handling of `FilterPlan`.
  Op(tag: opFilter, filterParams: FilterParams(spec: spec, trend: trend))

proc bandPassOp*(corners: Corners, trend = trLinear): Op =
  ## `filterOp(bandPass(corners))`. Raises `ValueError` for corners that
  ## `bandPass` rejects.
  filterOp(bandPass(corners), trend)

func iirOp*(spec: FilterSpec, phase = ipZero, trend = trLinear): Op =
  ## A Butterworth biquad filter (`IirPlan`; `spec` from `butterBandPass`,
  ## `butterLowCut` or `butterHighCut`).
  Op(tag: opIir, iirParams: IirParams(spec: spec, phase: phase, trend: trend))

func agcOp*(windowMs: float64, mode = agcRms, target = 1.0,
    epsilon = DefaultAgcEpsilon): Op =
  ## AGC over a centred window of about `windowMs` (`AgcPlan`).
  Op(tag: opAgc, agcParams: AgcParams(windowMs: windowMs, mode: mode,
    target: target, epsilon: epsilon))

func normalizeOp*(stat: NormStat, scope = perTrace, target = 1.0,
    percentile = 99.0): Op =
  ## Brings `stat` of each trace, or of the panel, to `target`
  ## (`NormalizePlan`).
  Op(tag: opNormalize, normParams: NormalizeParams(stat: stat, scope: scope,
    target: target, percentile: percentile))

func gainCurveOp*(curve: GainCurve, tMinMs = 0.0, tMaxMs = NaN): Op =
  ## A time-variant gain (`GainCurvePlan`), tabulated over `tMinMs ..
  ## tMaxMs` (NaN: to the end of the record).
  Op(tag: opGainCurve, curveParams: GainCurveParams(curve: curve,
    tMinMs: tMinMs, tMaxMs: tMaxMs))

func calibrateOp*(cal: Calibration): Op =
  ## Converts recorded samples to volts or physical units per row using `cal`
  ## and the file factors in `meta.scales`. Converts dead rows and converts
  ## auxiliary rows to volts. Compile at most one calibration and one inverse
  ## calibration, both before scale, gain, clip, AGC, normalization, gain curve,
  ## deconvolution or whitening.
  Op(tag: opCalibrate, calibrationParams: cal)

func uncalibrateOp*(cal: Calibration): Op =
  ## Converts rows from the calibration units back to recorded values, using the
  ## file factors in `meta.scales`. Dead and auxiliary rows are also converted.
  ## Compile at most one inverse calibration, before scale, gain, clip, AGC,
  ## normalization, gain curve, deconvolution or whitening.
  Op(tag: opUncalibrate, calibrationParams: cal)

func geophoneOp*(geophones: openArray[Geophone], rowRules: openArray[uint8],
    lowestHz: float64, limitDb = 40.0): Op =
  ## Corrects the selected geophone traces. Each entry in `rowRules` selects
  ## a sensor from 1 to `geophones.len`, or 0 to leave the trace alone.
  ## Entries are in source trace order (`TraceRows.traceOf`) and must reach
  ## every row the plan is applied to: `checkApply` and `apply` raise
  ## `ValueError` for a row whose trace lies past the end of the list. A
  ## longer list is fine. Auxiliary, dead, failed, identified hydrophone and
  ## identified accelerometer rows are left alone whatever their entry. The
  ## least-squares line of a corrected trace is removed and not restored.
  Op(tag: opGeophone, geophoneParams: GeophoneParams(geophones: @geophones,
    rowRules: @rowRules, lowestHz: lowestHz, limitDb: limitDb))

func deconOp*(spec: DeconSpec): Op =
  ## Designs and applies predictive deconvolution per row, on whole traces.
  ## `compile` validates `spec` for the interval and record length. Rows where
  ## design is refused retain the samples they had at the start of the step.
  Op(tag: opDecon, deconSpec: spec)

func whitenOp*(band: Corners; bands = 6; windowMs = 500.0;
    epsilon = DefaultAgcEpsilon): Op =
  ## Whitens live traces within `band` using complementary zero-phase filters
  ## and a centred RMS AGC per band. The summed amplitudes have a relative scale.
  ## Keep `band` inside the signal and mute after this op: frequencies that hold
  ## only noise, and a stretch muted before, are raised towards the signal's level.
  ## A larger `epsilon` keeps quiet stretches quieter, and a zoom then differs
  ## from the whole trace when a stronger event lies outside it. `compile`
  ## validates the parameters; see `initWhitenPlan`.
  Op(tag: opWhiten, whitenParams: WhitenParams(band: band, bands: bands,
    windowMs: windowMs, epsilon: epsilon))

# ----------------------------------------------------------------- pipeline --

func initPipeline*(ops: openArray[Op] = []): Pipeline =
  ## A pipeline running `ops` in order.
  Pipeline(ops: @ops)

func len*(p: Pipeline): int {.inline.} =
  ## The number of ops.
  p.ops.len

func `[]`*(p: Pipeline, i: int): lent Op {.inline.} =
  ## Op `i`.
  p.ops[i]

func `[]`*(p: var Pipeline, i: int): var Op {.inline.} =
  ## Op `i`, to edit in place (`flow[2].agc.windowMs = 300`).
  p.ops[i]

func `[]=`*(p: var Pipeline, i: int, op: sink Op) {.inline.} =
  ## Replaces op `i`.
  p.ops[i] = op

func add*(p: var Pipeline, op: sink Op) =
  ## Appends `op`.
  p.ops.add op

func insert*(p: var Pipeline, op: sink Op, i: int) =
  ## Inserts `op` before op `i` (`i = len` appends).
  p.ops.insert(op, i)

func delete*(p: var Pipeline, i: int) =
  ## Removes op `i`, keeping the order of the rest.
  p.ops.delete(i)

func clear*(p: var Pipeline) =
  ## Removes every op.
  p.ops.setLen(0)

iterator items*(p: Pipeline): lent Op =
  ## The ops, in order.
  for op in p.ops: yield op

iterator pairs*(p: Pipeline): tuple[key: int, val: lent Op] =
  ## The ops with their indices.
  for i in 0 ..< p.ops.len: yield (i, p.ops[i])

# ------------------------------------------------------------------ compile --

proc badOp(i: int, kind: OpKind, msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, "op " & $i & " (" & $kind & "): " & msg)

proc badApply(msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, msg)

func finite(x: float64): bool {.inline.} = x.classify notin {fcNan, fcInf, fcNegInf}

proc compileOp[T](op: Op, dtMs: float64, samples, recordSamples: int): Step[T] =
  case op.kind
  of opDemean: Step[T](kind: stDemean)
  of opDetrend: Step[T](kind: stDetrend)
  of opPolarity: Step[T](kind: stPolarity)
  of opScale:
    if not op.factor.finite:
      raise newException(ValueError, "the factor must be finite, got " & $op.factor)
    if not float64(T(op.factor)).finite:
      raise newException(ValueError, "a factor of " & $op.factor &
        " overflows " & $T)
    Step[T](kind: stScale, factor: op.factor)
  of opGainDb:
    if not op.dB.finite:
      raise newException(ValueError, "the gain must be finite, got " & $op.dB & " dB")
    let f = dbToFactor(op.dB)
    if not f.finite or not float64(T(f)).finite:
      raise newException(ValueError, "a gain of " & $op.dB & " dB overflows " & $T)
    Step[T](kind: stScale, factor: f)
  of opClip:
    let c = op.clip
    if c.lo.isNaN or c.hi.isNaN or c.lo > c.hi:
      raise newException(ValueError, "clip limits must satisfy lo ≤ hi, got " &
        $c.lo & " .. " & $c.hi)
    Step[T](kind: stClip, lo: c.lo, hi: c.hi)
  of opMuteTop, opMuteBottom:
    let m = op.mute
    if not m.taperMs.finite or m.taperMs < 0:
      raise newException(ValueError, "a mute taper must be finite and ≥ 0 ms, got " &
        $m.taperMs)
    if op.kind == opMuteTop: Step[T](kind: stMuteTop, mute: m.curve,
        taperMs: m.taperMs)
    else: Step[T](kind: stMuteBottom, mute: m.curve, taperMs: m.taperMs)
  of opFilter:
    Step[T](kind: stFilter, filter: initFilterPlan(T, op.filter.spec, dtMs,
      samples, op.filter.trend))
  of opIir:
    Step[T](kind: stIir, iir: initIirPlan(T, op.iir.spec, dtMs, samples,
      op.iir.phase, op.iir.trend))
  of opAgc:
    let a = op.agc
    Step[T](kind: stAgc, agc: initAgcPlan(a.windowMs, dtMs, samples, a.mode,
      a.target, a.epsilon))
  of opNormalize:
    let n = op.norm
    let plan = initNormalizePlan(n.stat, samples, n.scope, n.target, n.percentile)
    if n.scope == perPanel: Step[T](kind: stNormPanel, norm: plan)
    else: Step[T](kind: stNormTrace, norm: plan)
  of opGainCurve:
    let g = op.gainCurve # tabulated to the end of the record, not of a window
    Step[T](kind: stGainCurve, curve: initGainCurvePlan(T, g.curve, dtMs,
      recordSamples, g.tMinMs, g.tMaxMs))
  of opCalibrate:
    Step[T](kind: stCalibrate, calib: initCalibrationPlan(op.calibration))
  of opUncalibrate:
    Step[T](kind: stUncalibrate, calib: initCalibrationPlan(op.calibration))

  of opGeophone:
    let params = op.geophone
    for trace, rule in params.rowRules:
      if int(rule) > params.geophones.len:
        raise newException(ValueError, "geophone rule " & $rule & " for trace " & $trace &
          " is outside the table of " & $params.geophones.len & " geophones")
    var plans = newSeqOfCap[GeophonePlan[T]](params.geophones.len)
    for g in params.geophones:
      plans.add initGeophonePlan(T, g, dtMs, samples, params.lowestHz, params.limitDb)
    Step[T](kind: stGeophone, geophone: GeophoneStep[T](plans: plans, rowRules: params.rowRules))
  of opDecon:
    Step[T](kind: stDecon, decon: initDeconPlan(T, op.decon, dtMs, recordSamples))
  of opWhiten:
    let w = op.whiten
    Step[T](kind: stWhiten, whiten: initWhitenPlan(T, w.band, dtMs, samples, w.bands,
      w.windowMs, w.epsilon))

func margin[T](s: Step[T]): int =
  case s.kind
  of stFilter: s.filter.requiredMargin
  of stIir: s.iir.requiredMargin
  of stAgc: s.agc.requiredMargin
  of stWhiten: s.whiten.requiredMargin
  of stGeophone:
    # All sensors in the stage share one cutoff and therefore one margin.
    var padding = 0
    for plan in s.geophone.plans:
      padding = plan.requiredMargin
      break
    padding
  else: 0

func workspaceSize[T](s: Step[T]): WorkspaceSize =
  case s.kind
  of stFilter: s.filter.workspaceSize
  of stIir: s.iir.workspaceSize
  of stAgc: s.agc.workspaceSize
  of stNormTrace: s.norm.workspaceSize
  of stNormPanel: s.norm.workspaceSize # panelStatsWorkspace for a percentile
  of stGainCurve: s.curve.workspaceSize
  of stDecon: s.decon.workspaceSize
  of stWhiten: s.whiten.workspaceSize
  of stGeophone:
    var scratch = WorkspaceSize()
    for plan in s.geophone.plans:
      scratch = max(scratch, plan.workspaceSize)
    scratch
  else: WorkspaceSize()

proc compile*(p: Pipeline, T: typedesc[SampleType], dtMs: float64,
    samples: int, recordSamples = 0): PipelinePlan[T] =
  ## Validates every op of `p` for blocks of up to `samples` samples at
  ## `dtMs` and precomputes them, giving a plan with a new `generation`.
  ##
  ## `recordSamples` is the length of the traces when `samples` is the width
  ## of a window of them (a zoom; 0: the blocks are whole traces). Tables on
  ## the trace's time axis (the gain curves) then reach the end of the
  ## record: a window lies at `t0Ms + firstSample·dtMs`, far past a table
  ## made for its width alone, and off its table a gain curve costs a `pow`
  ## per sample (45 times the table's cost, measured).
  ## A `deconOp` is validated for the record length and can only apply to
  ## blocks that hold the entire record.
  ##
  ## Raises `ValueError` for `dtMs` not finite and positive, `samples < 1`,
  ## a `recordSamples` that is negative or (when given) below `samples`, or
  ## any invalid op; the message starts with the op's index and kind
  ## (`op 1 (opFilter): ...`). An empty pipeline compiles: it copies
  ## (`src → dst`) or does nothing (in place).
  if not dtMs.finite or dtMs <= 0:
    raise newException(ValueError, "dtMs must be finite and positive, got " & $dtMs)
  if samples < 1:
    raise newException(ValueError, "a pipeline needs samples ≥ 1, got " & $samples)
  if recordSamples != 0 and recordSamples < samples:
    raise newException(ValueError, "recordSamples (" & $recordSamples &
      ") must be 0 or ≥ samples (" & $samples & "): it is the length of the traces " &
      "a window of `samples` is cut from")
  let record = max(samples, recordSamples)
  result.dtMs = dtMs
  result.samples = samples
  result.recordSamples = record
  result.steps = newSeqOfCap[Step[T]](p.ops.len)
  const changesAmplitudes = {opScale, opGainDb, opClip, opAgc, opNormalize, opGainCurve, opDecon,
    opWhiten}
  var changedAt = -1
  var seen: array[opCalibrate .. opUncalibrate, int] = [-1, -1]
  for i, op in p.ops:
    if op.kind in {opCalibrate, opUncalibrate}:
      if changedAt >= 0:
        badOp(i, op.kind, "a calibration must come before every op that changes " &
          "amplitudes; op " & $changedAt & " (" & $p.ops[changedAt].kind & ") does")
      if seen[op.kind] >= 0:
        badOp(i, op.kind, "one per pipeline: op " & $seen[op.kind] & " is one too")
      seen[op.kind] = i
      result.units = (if op.kind == opCalibrate: paCalibrated else: paRecorded)
    elif op.kind in changesAmplitudes:
      if changedAt < 0: changedAt = i
      if result.units == paCalibrated or op.kind in {opAgc, opNormalize, opWhiten}:
        result.units = paRelative
    try:
      result.steps.add compileOp[T](op, dtMs, samples, record)
    except ValueError as e:
      badOp(i, op.kind, e.msg)
  var start = 0
  for i, s in result.steps:
    if s.kind == stDecon:
      result.wholeTraces = true
    result.margin += s.margin
    result.ws = max(result.ws, s.workspaceSize)
    if s.kind == stNormPanel and i > start:
      result.parts.add start ..< i
      start = i
  if result.wholeTraces:
    result.margin = record
  result.parts.add start ..< result.steps.len # one part even when empty
  result.generation = lastGeneration.fetchAdd(1) + 1

proc requiredMargin*(p: Pipeline, dtMs: float64, recordSamples = 0): int =
  ## Gives the margin before compiling, so a viewer can size a zoom decode.
  ## A flow with deconvolution needs whole traces and gives `recordSamples`.
  ## Supply the record length in samples for these flows. Other flows give
  ## the sum of their margins independently of record length.
  ## Raises `ValueError` for a nonpositive record length with deconvolution
  ## or an invalid op that sets a margin, as in `compile`. For geophone
  ## correction only the interval and lowest frequency determine the margin.
  ## With an `epsilon` above the default, a stronger event outside the window
  ## changes whitening whatever the margin (see `whitenOp`).
  if not dtMs.finite or dtMs <= 0:
    raise newException(ValueError, "dtMs must be finite and positive, got " & $dtMs)
  var wholeMargin = 0
  for i, op in p.ops:
    try:
      case op.kind
      of opFilter:
        op.filter.spec.validate(dtMs)
        result += op.filter.spec.impulseLength(dtMs)
      of opIir:
        result += initIirPlan(float64, op.iir.spec, dtMs, 1, op.iir.phase,
          op.iir.trend).requiredMargin
      of opGeophone:
        if op.geophone.geophones.len > 0:
          result += geophoneMargin(dtMs, op.geophone.lowestHz)
      of opAgc:
        let a = op.agc
        result += initAgcPlan(a.windowMs, dtMs, 1, a.mode, a.target,
          a.epsilon).requiredMargin
      of opDecon:
        wholeMargin = initDeconPlan(float64, op.decon, dtMs, recordSamples).requiredMargin
      of opWhiten:
        let w = op.whiten
        result += initWhitenPlan(float64, w.band, dtMs, 1, w.bands, w.windowMs,
          w.epsilon).requiredMargin
      else: discard
    except ValueError as e:
      badOp(i, op.kind, e.msg)
  if wholeMargin != 0:
    result = wholeMargin

func decodeWindow*(shown: Slice[int], margin, traceLen: int): Slice[int] {.
    raises: [].} =
  ## The samples to decode for a zoom that shows samples `shown` of traces
  ## `traceLen` samples long: `shown` widened by `margin` on each side and
  ## clamped to `0 ..< traceLen`. Decode it (as the prefetcher's
  ## `firstSample` and `cols`, or `readTracesInto`'s sample window), process
  ## it, and draw columns `shown.a − result.a .. shown.b − result.a`.
  ## `shown` must lie in `0 ..< traceLen` (else the result does not hold
  ## it); a negative `margin` counts as 0.
  let m = clamp(margin, 0, max(traceLen, 0)) # no overflow for a huge margin
  max(0, shown.a - m) .. min(traceLen - 1, shown.b + m)

func generation*[T](plan: PipelinePlan[T]): uint64 {.inline, raises: [].} =
  ## The plan's id: never 0, and larger for every later `compile` in the
  ## process, so 0 can mean "never processed".
  plan.generation

func dtMs*[T](plan: PipelinePlan[T]): float64 {.inline, raises: [].} =
  ## The sample interval the plan was compiled for.
  plan.dtMs

func amplitudeUnits*[T](plan: PipelinePlan[T]): PlanAmplitude {.inline, raises: [].} =
  ## What the output amplitudes are for input in recorded values. Returns
  ## `paRelative` after an op that sets the level (AGC, normalization,
  ## whitening) or a scale, gain, clip, gain curve or deconvolution of
  ## calibrated amplitudes. Otherwise returns `paCalibrated` while a
  ## calibration is in effect (label each row with `resolveInto`'s unit), and
  ## `paRecorded` without one.
  plan.units

func samples*[T](plan: PipelinePlan[T]): int {.inline, raises: [].} =
  ## The widest block the plan takes. A flow with deconvolution requires
  ## whole traces. Other flows also take narrower blocks (a zoom window with
  ## its margin), with the cost of FFTs sized for `samples`.
  plan.samples

func recordSamples*[T](plan: PipelinePlan[T]): int {.inline, raises: [].} =
  ## The trace length the plan's time-axis tables cover: `compile`'s
  ## `recordSamples`, or `samples` when it was not given.
  plan.recordSamples

func len*[T](plan: PipelinePlan[T]): int {.inline, raises: [].} =
  ## The number of compiled ops.
  plan.steps.len

func requiredMargin*[T](plan: PipelinePlan[T]): int {.inline, raises: [].} =
  ## The samples a zoom window needs on each side. A flow with deconvolution
  ## gives the record length. Other flows give the sum of the ops' margins.
  plan.margin

func workspaceSize*[T](plan: PipelinePlan[T]): WorkspaceSize {.inline,
    raises: [].} =
  ## Scratch required by `apply`. Call `ws.reserve(plan)` before applying the plan.
  plan.ws

# -------------------------------------------------------------------- apply --
#
# The parts API below is what `ProcessPool` uses, and what a caller that splits
# the rows over its own threads uses to keep per-panel normalizations right:
# `checkApply` once on the caller's thread, then per part: `panelFactorOf` over
# the whole block (one thread) if `partNeedsPanel`, then `runPart` on each
# thread's rows (`RowBlock.sub`, `ChunkMeta.sub`).

const tileBytes = 256 * 1024

func tileRows(cols, size: int): int =
  ## Rows per tile: about `tileBytes` of samples, a multiple of `fftLanes`.
  let r = tileBytes div max(1, cols * size)
  max(fftLanes, r div fftLanes * fftLanes)

proc checkApply*[T](plan: PipelinePlan[T], src, dst: RowBlock[T],
    meta: ChunkMeta) =
  ## Checks that `plan` can be applied from `src` (no rows: in place) into
  ## `dst` with `meta`, as `apply` does before touching a sample: the shapes,
  ## `dtMs`, the width, that `src` and `dst` are the same block or do not
  ## overlap, and that the rules of a `geophoneOp` reach every row's trace.
  ## Deconvolution requires whole traces: a live row's trace may not be longer
  ## than the block. Rows that are not live may be of any length.
  ## Raises `ValueError` otherwise.
  if plan.parts.len == 0:
    badApply("a PipelinePlan must come from compile")
  meta.checkShape(dst)
  if src.len > 0:
    if src.len != dst.len or src.cols != dst.cols:
      badApply("src is " & $src.len & " × " & $src.cols & ", dst " & $dst.len &
        " × " & $dst.cols)
    let bytes = dst.len * dst.cols * sizeof(T)
    let s0 = cast[uint](src.rowPtr(0))
    let d0 = cast[uint](dst.rowPtr(0))
    if s0 != d0 and s0 < d0 + uint(bytes) and d0 < s0 + uint(bytes):
      badApply("src and dst overlap without being the same block")
  if not sameInterval(meta.dtMs, plan.dtMs):
    badApply("the plan is for dtMs = " & $plan.dtMs & ", the rows have " & $meta.dtMs)
  if dst.cols > plan.samples:
    badApply("the block has " & $dst.cols & " columns, the plan takes " &
      $plan.samples & " samples")
  if plan.wholeTraces:
    if meta.firstSample != 0 or dst.cols != plan.recordSamples:
      badApply("deconvolution needs whole traces of the planned record length")
    for row in 0 ..< dst.len:
      if meta.isLive(row) and meta.rows.numSamples(row) > dst.cols:
        badApply("deconvolution needs whole traces: trace " & $meta.rows.traceOf(row) & " has " &
          $meta.rows.numSamples(row) & " samples, the block " & $dst.cols)
  for s in plan.steps:
    if s.kind == stGeophone:
      for row in 0 ..< dst.len:
        let trace = meta.rows.traceOf(row)
        if trace >= s.geophone.rowRules.len:
          badApply("row " & $row & " is trace " & $trace & ", past the end of the geophone " &
            "op's list of " & $s.geophone.rowRules.len & " rules (0 leaves a trace alone)")

func partCount*[T](plan: PipelinePlan[T]): int {.inline, raises: [].} =
  ## Number of sequential stages, split before each per-panel normalization
  ## after the first op. To process rows on caller-managed threads, start with
  ## `checkApply`. For each part, compute `panelFactorOf` over the whole block if
  ## `partNeedsPanel`, then call `runPart` on disjoint row ranges. Complete one
  ## part before starting the next.
  plan.parts.len

func partNeedsPanel*[T](plan: PipelinePlan[T], part: int): bool {.inline,
    raises: [].} =
  ## Part `part` starts with a per-panel normalization, whose factor
  ## (`panelFactorOf`) must be computed over the whole block first.
  let r = plan.parts[part]
  r.len > 0 and plan.steps[r.a].kind == stNormPanel

proc panelFactorOf*[T](plan: PipelinePlan[T], b: RowBlock[T], meta: ChunkMeta, part: int,
    ws: var Workspace): float64 {.raises: [].} =
  ## The factor of part `part`'s per-panel normalization over the whole
  ## block `b` (the data as the previous parts left it), or NaN when it
  ## leaves the block alone. Needs `checkApply` first; an
  ## `AssertionDefect` for a part that does not start with a per-panel
  ## normalization, or a `ws` smaller than `plan.workspaceSize`.
  doAssert part >= 0 and part < plan.parts.len and plan.partNeedsPanel(part),
    "part " & $part & " has no per-panel normalization"
  doAssert ws.fits(plan.ws), "reserve the workspace for the plan first"
  try:
    plan.steps[plan.parts[part].a].norm.panelFactor(b, meta, ws)
  except ValueError as e:
    raiseAssert "checked by checkApply: " & e.msg

proc runStep[T](s: Step[T], b: RowBlock[T], meta: ChunkMeta,
    ws: var Workspace) {.raises: [ValueError].} =
  case s.kind
  of stDemean: demean(b, meta)
  of stDetrend: detrend(b, meta)
  of stPolarity: reversePolarity(b, meta)
  of stScale: scale(b, meta, s.factor)
  of stClip: clip(b, meta, s.lo, s.hi)
  of stMuteTop: muteTop(b, meta, s.mute, s.taperMs)
  of stMuteBottom: muteBottom(b, meta, s.mute, s.taperMs)
  of stFilter: applyFilter(s.filter, b, meta, ws)
  of stIir: applyFilter(s.iir, b, meta, ws)
  of stAgc: agc(s.agc, b, meta, ws)
  of stNormTrace: normalize(s.norm, b, meta, ws)
  of stNormPanel: discard # its factor is applied by runPart
  of stGainCurve: applyGainCurve(s.curve, b, meta, ws)
  of stCalibrate: discard calibrate(s.calib, b, meta)
  of stUncalibrate: discard uncalibrate(s.calib, b, meta)
  of stDecon: s.decon.deconvolve(b, meta, ws)
  of stWhiten: s.whiten.whiten(b, meta, ws)
  of stGeophone:
    for row in 0 ..< b.len:
      let trace = meta.rows.traceOf(row)
      doAssert trace < s.geophone.rowRules.len, "a row without a geophone rule: use checkApply"
      let rule = int(s.geophone.rowRules[trace])
      if rule != 0:
        let keys = meta.keys(row)
        if meta.isLive(row) and keys.sensorType notin 6'u8 .. 9'u8 and
            keys.sensorClass != scHydrophone:
          s.geophone.plans[rule - 1].applyGeophone(b.row(row, meta.liveSamples(row, b.cols)), ws)

proc runPart*[T](plan: PipelinePlan[T], src, dst: RowBlock[T], meta: ChunkMeta, part: int,
    factor: float64, ws: var Workspace) {.raises: [].} =
  ## Runs part `part` of `plan` on the rows of `dst`, tile by tile. When
  ## `src` has rows, each tile is first copied from `src` (the same shape as
  ## `dst`), so pass it for the first part of a `src → dst` apply only. A
  ## finite `factor` (from `panelFactorOf`) scales the live rows first. `ws`
  ## must hold `plan.workspaceSize` (an `AssertionDefect` otherwise, as for
  ## a part outside `0 ..< partCount`). Needs `checkApply` first.
  doAssert part >= 0 and part < plan.parts.len, "no part " & $part
  doAssert ws.fits(plan.ws), "reserve the workspace for the plan first"
  let r = plan.parts[part]
  let first = (if plan.partNeedsPanel(part): r.a + 1 else: r.a)
  let copy = src.len > 0
  let n = dst.len
  if n == 0: return
  let step = tileRows(dst.cols, sizeof(T))
  try:
    var a = 0
    while a < n:
      let rows = a .. min(n, a + step) - 1
      let tb = dst.sub(rows)
      let tm = meta.sub(rows)
      if copy:
        let sp = src.rowPtr(a)
        let dp = dst.rowPtr(a)
        if sp != dp:
          copyMem(dp, sp, rows.len * dst.cols * sizeof(T))
      if not factor.isNaN:
        scale(tb, tm, factor)
      for i in first .. r.b:
        runStep(plan.steps[i], tb, tm, ws)
      a += step
  except ValueError as e:
    raiseAssert "checked by checkApply: " & e.msg

proc applyBlocks[T](plan: PipelinePlan[T], src, dst: RowBlock[T],
    meta: ChunkMeta, ws: var Workspace) =
  plan.checkApply(src, dst, meta)
  doAssert ws.fits(plan.ws), "reserve the workspace for the plan first"
  for part in 0 ..< plan.parts.len:
    let from0 = part == 0 and src.len > 0
    var factor = NaN
    if plan.partNeedsPanel(part):
      factor = plan.panelFactorOf((if from0: src else: dst), meta, part, ws)
    plan.runPart((if from0: src else: RowBlock[T]()), dst, meta, part, factor, ws)

proc apply*[T: SampleType](plan: PipelinePlan[T], b: RowBlock[T],
    meta: ChunkMeta, ws: var Workspace) =
  ## Runs `plan` on the block `b` in place. `ws` must hold
  ## `plan.workspaceSize` (`ws.reserve(plan)`; an `AssertionDefect`
  ## otherwise). Raises `ValueError`, before any sample changes, when `b`
  ## does not match `meta`, is wider than `plan.samples`, the rows' `dtMs` is
  ## not the plan's, a `geophoneOp` has no rule for a row's trace, or a block
  ## with deconvolution does not hold whole traces.
  ## Allocates nothing.
  plan.applyBlocks(RowBlock[T](), b, meta, ws)

proc apply*[T: SampleType](plan: PipelinePlan[T], src, dst: RowBlock[T],
    meta: ChunkMeta, ws: var Workspace) =
  ## Runs `plan` on `src` into `dst` (the same shape; raises `ValueError`
  ## otherwise), leaving `src` as it is. Rows that are not live are copied
  ## unchanged (a calibration op converts dead and auxiliary rows too). The copy is fused into the first op, tile by tile. `src` and
  ## `dst` must not overlap, unless they are the same block (then it runs in
  ## place: raises `ValueError` for a partial overlap). Raises as the
  ## in-place form. The caller reserves `ws`: `apply` never grows it.
  if src.len != dst.len or src.cols != dst.cols:
    badApply("src is " & $src.len & " × " & $src.cols & ", dst " & $dst.len &
      " × " & $dst.cols)
  plan.applyBlocks(src, dst, meta, ws)

proc apply*[T: SampleType](plan: PipelinePlan[T], samples: var Tensor[T],
    meta: ChunkMeta, ws: var Workspace) =
  ## `apply` in place on a `[rows, cols]` tensor (C-contiguous; raises
  ## `ValueError` otherwise).
  meta.checkShape(samples)
  plan.apply(rowBlock(samples), meta, ws)

proc apply*[T: SampleType](plan: PipelinePlan[T], src: Tensor[T],
    dst: var Tensor[T], meta: ChunkMeta, ws: var Workspace) =
  ## `apply` from the tensor `src` into `dst`, a tensor of the same shape
  ## (both C-contiguous; raises `ValueError` otherwise). `dst` is not
  ## resized: allocate it once and reuse it.
  meta.checkShape(src)
  meta.checkShape(dst)
  plan.apply(rowBlock(src), rowBlock(dst), meta, ws)

func responseModuli[T: SampleType](x: openArray[T]; hz: openArray[float64];
    dt: float64; gain: var openArray[float64]) =
  ## `|Σ x[j] exp(−2πi·f·j·dt)|`. A phasor rotates and snaps onto that angle
  ## each sample; state stays in registers. No heap.
  let n = x.len
  let m = hz.len
  var i = 0
  const B = 16
  {.push boundChecks: off, overflowChecks: off.}
  while i + B <= m:
    var c, s, pt, re, im, a, w, cw, sw: array[B, float64]
    for k in 0 ..< B:
      c[k] = 1
      a[k] = (-2.0 * PI) * hz[i + k]
      w[k] = a[k] * dt
      cw[k] = cos(w[k])
      sw[k] = sin(w[k])
    for j in 0 ..< n:
      let v = float64(x[j])
      let jf1 = float64(j + 1)
      for k in 0 ..< B:
        re[k] = re[k] + v * c[k]
        im[k] = im[k] + v * s[k]
        let p1 = (a[k] * jf1) * dt
        let dw = p1 - pt[k]
        let eps = dw - w[k]
        let rcw = cw[k] - sw[k] * eps
        let rsw = sw[k] + cw[k] * eps
        let nc = c[k] * rcw - s[k] * rsw
        let ns = c[k] * rsw + s[k] * rcw
        let delta = p1 - (pt[k] + dw)
        c[k] = nc - ns * delta
        s[k] = ns + nc * delta
        pt[k] = p1
    for k in 0 ..< B:
      gain[i + k] = hypot(re[k], im[k])
    i += B
  while i < m:
    var c = 1.0
    var s = 0.0
    var pt = 0.0
    var re = 0.0
    var im = 0.0
    let aa = (-2.0 * PI) * hz[i]
    let ww = aa * dt
    let ccw = cos(ww)
    let ssw = sin(ww)
    for j in 0 ..< n:
      let v = float64(x[j])
      re = re + v * c
      im = im + v * s
      let p1 = (aa * float64(j + 1)) * dt
      let dw = p1 - pt
      let eps = dw - ww
      let rcw = ccw - ssw * eps
      let rsw = ssw + ccw * eps
      let nc = c * rcw - s * rsw
      let ns = c * rsw + s * rcw
      let delta = p1 - (pt + dw)
      c = nc - ns * delta
      s = ns + nc * delta
      pt = p1
    gain[i] = hypot(re, im)
    i += 1
  {.pop.}

proc appliedResponseInto*(flow: Pipeline, T: typedesc[SampleType],
    dtMs: float64, samples: int, hz: openArray[float64],
    gain: var openArray[float64], ws: var Workspace) =
  ## The response of `flow` as applied, not the design response: a unit
  ## impulse at sample `samples div 2` is run through `compile` and `apply`,
  ## and `gain[i]` is the modulus of that output's DFT at `hz[i]` Hz,
  ## `|Σ x[j] exp(−2πi·f·j·dt)|`, at arbitrary frequencies, not only bin
  ## centres. The sum is a complex rotation per sample, snapped onto that
  ## angle (Θ(`samples` · `hz.len`) arithmetic, one sine and cosine per
  ## frequency, not per sample). FFT and IIR ops are applied with `trNone`,
  ## so a trend removal does not bend the impulse; the caller's flow is not
  ## changed. Edges are in the result (a short trace's stop band is not
  ## `response()`).
  ##
  ## The impulse row is live, at `t0Ms = 0` and offset 0, with no file
  ## scales: a calibration uses the table alone, a mute sees offset 0, a gain
  ## curve sees time from 0. A geophone correction uses trace 0's rule. It and
  ## whitening remove the fitted line. Raises `ValueError` when the flow will not
  ## compile (`dtMs`, `samples`, or an op) or a `geophoneOp` has an empty list
  ## of rules. `hz` and `gain` have the same length (an `AssertionDefect`
  ## otherwise).
  ##
  ## For a flow with deconvolution, the curve is that of an operator designed
  ## from the impulse as the preceding ops leave it. It says nothing about the
  ## data, whose rows each get their own operator: do not draw it as the
  ## flow's response. With whitening the curve represents per-band AGC on
  ## that impulse and depends on the input trace in the same way.
  ##
  ## This compiles a plan on every call, so it allocates the plan and the
  ## impulse trace. The rotation state stays in registers. `ws` is grown to the
  ## plan when it does not already hold it; a second call with a workspace
  ## that fits does not grow it, but the plan is still built.
  doAssert gain.len == hz.len, "hz and gain need the same length"
  var copy = flow
  for i in 0 ..< copy.len:
    if copy[i].kind == opFilter: copy[i].filter.trend = trNone
    elif copy[i].kind == opIir: copy[i].iir.trend = trNone
  let plan = copy.compile(T, dtMs, samples)
  ws.reserve(plan)
  var x = newSeq[T](samples)
  x[samples div 2] = 1
  var keys = [initTraceKeys()]
  keys[0].status = tsLive
  keys[0].t0Ms = 0
  keys[0].offset = 0
  var counts = [samples]
  let meta = initChunkMeta(rowsOf(keys, counts), dtMs)
  plan.apply(rowBlock(x, 1, samples), meta, ws)
  responseModuli(x, hz, dtMs / 1000, gain)
