## Designs and applies causal Wiener prediction filters to seismic traces.

import std/math
from parseSEG import numSamples, traceOf
import ../core/[mute, rows, types, workspace]

type
  WaveletPhase* = enum
    ## The wavelet phase stated by the caller.
    wpMinimum ## Minimum phase, as assumed for an uncorrelated impulsive source.
    wpZero    ## Zero phase, as with correlated sweeps. Spiking is refused.

  DeconScope* = enum
    ## The rows used to estimate a prediction filter.
    dsTrace ## One operator per row, from that row's window.
    dsBlock ## One shared operator, from the mean of normalized autocorrelations.

  DeconReason* = enum
    ## The outcome of design for a row.
    drDesigned    ## An operator was made.
    drNotLive     ## A dead, auxiliary or failed row.
    drNoWindow    ## The start time is unknown or the window misses the live samples.
    drShortWindow ## The window has fewer than 10 times the reach in samples.
    drNoEnergy    ## The window is all zeros.
    drNonFinite
      ## A NaN or Inf in the window, or a solve that failed on finite samples. Raise
      ## `prewhitenPercent` when the samples are finite.

  DeconSpec* = object
    ## A Wiener prediction filter subtracted at a specified lag.
    phase*: WaveletPhase       ## The caller's wavelet phase assumption.
    gapMs*: float64
      ## Prediction gap in ms, rounded to the first lag, at least one sample (spiking).
      ## For ringing, use whole multiples of the sample interval or see `predictiveSpec`.
    lengthMs*: float64
      ## Operator length in ms, rounded to a tap count of at least one.
      ## For ringing, use whole multiples of the sample interval or see `predictiveSpec`.
    prewhitenPercent*: float64 ## Stabilization added as a percentage of zero-lag energy.
    windowStart*: MuteCurve ## Start time in ms as a function of offset.
    windowMs*: float64 ## Window duration in ms. NaN means through the last live sample.

  DeconEvidence* = object
    ## Design evidence for one row.
    reason*: DeconReason ## Whether the row received an operator, and why.
    window*: Slice[int]  ## Inclusive columns used for design. An empty slice means no window.
    errorRatio*: float64 ## Residual energy fraction of the design autocorrelation, or NaN.
    waveletMs*: float64
      ## Second zero crossing of the autocorrelation in ms, searched only as far as gap
      ## plus length. NaN if there is none by then: `autocorrelationInto` with more lags
      ## looks further.

  DeconPlan*[T: SampleType] = object
    ## Predictive deconvolution parameters for a whole record and sample type.
    spec: DeconSpec
    dtMs: float64
    samples, gap, length: int

  DeconOperators*[T: SampleType] = object
    ## Operators and evidence for the rows in a design block, in row order.
    evidence: seq[DeconEvidence]
    coefficients: seq[T]
    gap, length, samples: int
    dtMs: float64
    scope: DeconScope

func predictiveSpec*(phase: WaveletPhase; gapMs, lengthMs: float64; windowStart: MuteCurve;
    windowMs = NaN; prewhitenPercent = 0.1): DeconSpec =
  ## Specifies a filter. Enter `gapMs` and `lengthMs` in ms, as whole multiples of the
  ## sample interval (at 2 ms: 56, not 57 or 28).
  ## A ringing period `P` is covered if `gapMs <= P` and
  ## `gapMs + lengthMs >= P + dtMs`, where `dtMs` is the sample interval in ms.
  ## For arbitrary settings, set `k = round(P / dtMs)` and check
  ## `max(1, round(gapMs / dtMs)) <= k <= plan.reach - 1`. Round halfway values up.
  ## The same millisecond settings can cover different lags at a different sample
  ## interval. Suppression requires covering the lag. Compare the autocorrelation
  ## before and after filtering to see how much ringing remains.
  DeconSpec(phase: phase, gapMs: gapMs, lengthMs: lengthMs,
    windowStart: windowStart, windowMs: windowMs, prewhitenPercent: prewhitenPercent)

func evidence*[T](ops: DeconOperators[T]): lent seq[DeconEvidence] {.inline, raises: [].} =
  ## Borrows the design outcomes in row order.
  ops.evidence

proc badDecon(msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, msg)

func finite(x: float64): bool {.inline.} =
  x.classify notin {fcNan, fcInf, fcNegInf}

proc lagSamples(ms, dtMs: float64; samples: int; name: string): int =
  let n = round(ms / dtMs)
  if not (ms >= 0 and n < float64(samples)):
    badDecon(name & " must be finite, nonnegative and shorter than the record")
  result = max(1, int(n))

proc initDeconPlan*(T: typedesc[SampleType]; spec: DeconSpec; dtMs: float64;
    samples: int): DeconPlan[T] =
  ## Builds a plan for `samples` columns and a positive finite interval in ms.
  ## Raises `ValueError` for a nonpositive record length, a negative or non-finite
  ## gap or length, a reach beyond the record, a window duration other than
  ## positive finite or NaN, or prewhitening outside 0 .. 100 percent.
  ## Also refuses one-sample gaps on zero-phase data.
  if samples <= 0:
    badDecon("deconvolution needs a positive record length")
  if not (finite(dtMs) and dtMs > 0):
    badDecon("deconvolution needs a finite positive sample interval")
  if not (spec.windowMs.isNaN or (finite(spec.windowMs) and spec.windowMs > 0)):
    badDecon("windowMs must be positive and finite or NaN")
  if not (spec.prewhitenPercent >= 0 and spec.prewhitenPercent <= 100):
    badDecon("prewhitening must be in 0 .. 100 percent")
  let gap = lagSamples(spec.gapMs, dtMs, samples, "gapMs")
  let length = lagSamples(spec.lengthMs, dtMs, samples, "lengthMs")
  if length > samples - gap:
    badDecon("deconvolution reach exceeds the record length")
  if spec.phase == wpZero and gap == 1:
    badDecon("spiking on zero-phase data shifts events. Use zero-phase spectral whitening")
  result = DeconPlan[T](spec: spec, dtMs: dtMs, samples: samples, gap: gap, length: length)

func reach*[T](plan: DeconPlan[T]): int {.raises: [].} =
  ## Gap plus length in samples. The largest lag is `reach - 1`.
  plan.gap + plan.length

func requiredMargin*[T](plan: DeconPlan[T]): int {.raises: [].} =
  ## The full record length in samples, since design may read anywhere in the record.
  plan.samples

proc accumulateLags[T: SampleType](x: openArray[T]; anchor: float64;
    r: var openArray[float64]) {.inline, raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  for k in 0..<r.len:
    r[k] += anchor * float64(x[k])
  {.pop.}

proc autocorrelationInto*[T: SampleType](x: openArray[T];
    r: var openArray[float64]) {.raises: [].} =
  ## Sums products at lags 0 ..< r.len in float64. Both samples are inside `x`.
  ## Lags at or beyond the input length are zero. The inputs and output must be disjoint.
  for k in 0..<r.len:
    r[k] = 0
  let lags = min(r.len, x.len)
  if lags > 0:
    let full = x.len - lags
    for i in 0..full:
      accumulateLags(x.toOpenArray(i, i + lags - 1), float64(x[i]),
        r.toOpenArray(0, lags - 1))
    for i in full + 1..<x.len:
      accumulateLags(x.toOpenArray(i, x.high), float64(x[i]), r.toOpenArray(0, x.high - i))

proc subtractPrediction[T: SampleType](x: openArray[T]; coefficient: T;
    y: var openArray[T]) {.noinline, raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  for i in 0..<y.len:
    y[i] -= coefficient * x[i]
  {.pop.}

proc applyRow[T, F: SampleType](x: var openArray[T]; coefficients: openArray[F]; gap: int;
    original: var openArray[T]) {.raises: [].} =
  for i in 0..<x.len:
    original[i] = x[i]
  for k, f in coefficients:
    let lag = gap + k
    if lag < x.len:
      subtractPrediction(original.toOpenArray(0, x.high - lag), T(f),
        x.toOpenArray(lag, x.high))

proc solve(r: openArray[float64]; gap: int; loading: float64;
    f, a: var openArray[float64]): float64 {.raises: [].} =
  # Levinson recursion for R f = g. The reflection coefficients update a
  # forward prediction polynomial, and the reversed polynomial extends f.
  var variance = r[0] + loading
  a[0] = 1
  f[0] = r[gap] / variance
  {.push boundChecks: off, overflowChecks: off.}
  for m in 1..<f.len:
    var correlation = r[m]
    for j in 1..<m:
      correlation += a[j] * r[m - j]
    let reflection = -correlation / variance
    variance *= 1 - reflection * reflection
    if not (variance > 0):
      return NaN
    for j in 1..<(m + 1) div 2:
      let opposite = a[m - j]
      a[m - j] += reflection * a[j]
      a[j] += reflection * opposite
    if m mod 2 == 0:
      a[m div 2] *= 1 + reflection
    a[m] = reflection
    var residual = r[gap + m]
    for j in 0..<m:
      residual -= f[j] * r[m - j]
    let correction = residual / variance
    for j in 0..<m:
      f[j] += correction * a[m - j]
    f[m] = correction
  var removed = 0.0
  for j in 0..<f.len:
    removed += f[j] * (r[gap + j] + loading * f[j])
  {.pop.}
  clamp(1 - removed / r[0], 0.0, 1.0)

func secondCrossing(r: openArray[float64]; dtMs: float64): float64 {.raises: [].} =
  result = NaN
  var previous = 0
  var crossings = 0
  for lag in 1..<r.len:
    if r[lag] != 0:
      if (r[lag] < 0) != (r[previous] < 0):
        inc crossings
        if crossings == 2:
          let fraction = abs(r[previous]) / (abs(r[previous]) + abs(r[lag]))
          result = (float64(previous) + fraction * float64(lag - previous)) * dtMs
          break
      previous = lag

func window[T](plan: DeconPlan[T]; meta: ChunkMeta; row, live: int): Slice[int] =
  let start = plan.spec.windowStart.muteTimeMs(meta.keys(row).offset)
  let t0 = meta.t0Ms(row)
  let first = (start - t0) / plan.dtMs
  let last = if plan.spec.windowMs.isNaN: float64(live)
    else: (start + plan.spec.windowMs - t0) / plan.dtMs
  if not finite(start) or not finite(t0):
    result = 0 .. -1
  else:
    let a = int(ceil(clamp(first, 0.0, float64(live))))
    let b = int(ceil(clamp(last, 0.0, float64(live)))) - 1
    result = a..b

proc estimate[T: SampleType](plan: DeconPlan[T]; b: RowBlock[T]; meta: ChunkMeta;
    row: int; r: var openArray[float64]): DeconEvidence =
  result = DeconEvidence(window: 0 .. -1, errorRatio: NaN, waveletMs: NaN)
  if not meta.isLive(row):
    result.reason = drNotLive
  else:
    let span = plan.window(meta, row, meta.liveSamples(row, b.cols))
    result.window = span
    if span.b < span.a:
      result.reason = drNoWindow
    elif (span.b - span.a + 1) div 10 < plan.reach:
      result.reason = drShortWindow
    else:
      let x = b.rowPtr(row)
      var peak = 0.0
      for i in span.a..span.b:
        let magnitude = abs(float64(x[i]))
        if not finite(magnitude):
          result.reason = drNonFinite
          return
        peak = max(peak, magnitude)
      if peak == 0:
        result.reason = drNoEnergy
      else:
        autocorrelationInto(x.toOpenArray(span.a, span.b), r)
        if r[0] < 1e-200 or r[0] > 1e200:
          # Float64 products can underflow or overflow. Re-estimate after
          # scaling the inputs, leaving the reported energy ratio unchanged.
          for lag in 0..<r.len:
            r[lag] = 0
          for i in span.a..span.b:
            let anchor = float64(x[i]) / peak
            for lag in 0..min(r.high, span.b - i):
              r[lag] += anchor * (float64(x[i + lag]) / peak)
        result.reason = drDesigned
        result.waveletMs = secondCrossing(r, plan.dtMs)

proc checkDesign[T: SampleType](plan: DeconPlan[T]; b: RowBlock[T]; meta: ChunkMeta) =
  meta.checkShape(b)
  if meta.firstSample != 0 or b.cols != plan.samples:
    badDecon("deconvolution design needs whole traces of the planned width")
  if not sameInterval(meta.dtMs, plan.dtMs):
    badDecon("deconvolution design sample interval does not match the plan")
  for i in 0..<b.len:
    if meta.isLive(i) and meta.rows.numSamples(i) > b.cols:
      badDecon("deconvolution design needs whole traces: trace " & $meta.rows.traceOf(i) &
        " has " & $meta.rows.numSamples(i) & " samples, the block " & $b.cols)

func applySpace(T: typedesc[SampleType]; cols: int): WorkspaceSize =
  when T is float32: WorkspaceSize(f32: cols)
  else: WorkspaceSize(f64: cols)

func designShape[T](plan: DeconPlan[T]; cols: int): tuple[order, lags: int] =
  if plan.reach <= cols div 10:
    result = (plan.length, plan.reach + 1)

func workspaceSize*[T](plan: DeconPlan[T]): WorkspaceSize {.raises: [].} =
  ## Scratch for `deconvolve` on whole traces. Reserve it to avoid growing `ws` on apply.
  let (order, lags) = plan.designShape(plan.samples)
  WorkspaceSize(f64: lags + 2 * order) + applySpace(T, plan.samples)

proc design[T: SampleType](plan: DeconPlan[T]; b: RowBlock[T]; meta: ChunkMeta;
    scope: DeconScope; ops: var DeconOperators[T]; ws: var Workspace;
    store: static bool) =
  checkDesign(plan, b, meta)
  # An empty block or a record shorter than the minimum design window
  # needs no solver scratch. estimate still reports the reason for each row.
  let (order, lags) = plan.designShape(min(b.len, 1) * b.cols)
  let shared = scope == dsBlock
  let designSize = lags + 2 * order + (if shared: lags else: 0)
  var size = WorkspaceSize(f64: designSize)
  when not store:
    size = size + applySpace(T, min(b.len, 1) * b.cols)
  ws.reserve(size)
  when store:
    let filters = if shared: min(b.len, 1) else: b.len
    ops.evidence.setLen(b.len)
    ops.coefficients.setLen(filters * order)
    ops.gap = plan.gap
    ops.length = order
    ops.dtMs = plan.dtMs
    ops.samples = plan.samples
    ops.scope = scope
  let scratch = ws.scratch(float64, designSize)
  let fStart = lags
  let aStart = fStart + order
  let sumStart = aStart + order
  var count = 0
  if shared:
    for k in 0..<lags:
      scratch[sumStart + k] = 0
  let load = plan.spec.prewhitenPercent / 100
  for row in 0..<b.len:
    var evidence = plan.estimate(b, meta, row, scratch.toOpenArray(0, lags - 1))
    if evidence.reason == drDesigned:
      if shared:
        let energy = scratch[0]
        for k in 0..<lags:
          scratch[sumStart + k] += scratch[k] / energy
        inc count
      else:
        evidence.errorRatio = solve(scratch.toOpenArray(0, lags - 1), plan.gap,
          scratch[0] * load, scratch.toOpenArray(fStart, aStart - 1),
          scratch.toOpenArray(aStart, sumStart - 1))
        if not finite(evidence.errorRatio):
          evidence.reason = drNonFinite
        else:
          when store:
            for k in 0..<order:
              ops.coefficients[row * order + k] = T(scratch[fStart + k])
          else:
            let n = meta.liveSamples(row, b.cols)
            let offset = when T is float64: designSize else: 0
            let original = ws.scratch(T, b.cols, offset)
            applyRow(b.row(row, n), scratch.toOpenArray(fStart, aStart - 1),
              plan.gap, original.toOpenArray(0, n - 1))
    when store:
      ops.evidence[row] = evidence
  when store:
    if shared and count > 0:
      for k in 0..<lags:
        scratch[sumStart + k] /= float64(count)
      let error = solve(scratch.toOpenArray(sumStart, designSize - 1), plan.gap, load,
        scratch.toOpenArray(fStart, aStart - 1), scratch.toOpenArray(aStart, sumStart - 1))
      for evidence in ops.evidence.mitems:
        if evidence.reason == drDesigned:
          evidence.errorRatio = error
          if not finite(error):
            evidence.reason = drNonFinite
      for k in 0..<order:
        ops.coefficients[k] = T(scratch[fStart + k])

proc designInto*[T: SampleType](plan: DeconPlan[T]; b: RowBlock[T]; meta: ChunkMeta;
    scope: DeconScope; ops: var DeconOperators[T]; ws: var Workspace) =
  ## Designs operators and fills per-row evidence without changing samples.
  ## Raises `ValueError` for a sample window, a live trace longer than the block, or a block
  ## that does not match the plan or metadata. Rows that are not live may be of any length.
  ## In block scope, the error ratio describes the shared design.
  design(plan, b, meta, scope, ops, ws, true)

proc apply*[T: SampleType](ops: DeconOperators[T]; b: RowBlock[T]; meta: ChunkMeta;
    ws: var Workspace) =
  ## Subtracts predictions in place for the same rows and interval as design.
  ## Other rows of the same count are not detected.
  ## Raises `ValueError` for an incompatible shape, time interval or column range.
  ## Samples outside the live portion and rows without operators retain their bits.
  ## Supply `reach - 1` leading samples for an exact window result and discard them
  ## after applying. Each call treats the samples before its first column as zero.
  meta.checkShape(b)
  if ops.evidence.len != b.len or not sameInterval(meta.dtMs, ops.dtMs) or
      b.cols > ops.samples - meta.firstSample:
    badDecon("deconvolution operators do not match the block")
  let cols = min(b.len, 1) * b.cols
  ws.reserve(applySpace(T, cols))
  let original = ws.scratch(T, cols)
  for row in 0..<b.len:
    let n = meta.liveSamples(row, b.cols)
    if ops.evidence[row].reason == drDesigned and meta.isLive(row) and n > 0:
      let begin = if ops.scope == dsTrace: row * ops.length else: 0
      applyRow(b.row(row, n), ops.coefficients.toOpenArray(begin, begin + ops.length - 1),
        ops.gap, original.toOpenArray(0, n - 1))

proc deconvolve*[T: SampleType](plan: DeconPlan[T]; b: RowBlock[T]; meta: ChunkMeta;
    ws: var Workspace) =
  ## Designs and applies one operator per row in place on whole traces.
  ## Use `designInto` to retrieve the evidence and retain the operators.
  var unused: DeconOperators[T]
  design(plan, b, meta, dsTrace, unused, ws, false)
