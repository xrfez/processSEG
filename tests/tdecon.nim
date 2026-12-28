## Predictive deconvolution on deterministic synthetic traces.
## Seen to fail with argument and whole-record checks bypassed individually,
## with the row and window refusals bypassed, with unnormalized block correlations,
## and with prediction writes or live bounds removed. `ringingSum` failed with one lag more
## (a sum of 80 ms removed the ringing) and with one lag less (82 ms left it). `reused` failed
## with operators that only grow, with block sums that are not cleared, and with solver
## scratch reserved for an empty block.
## `untouchedRows` failed with rows that are not live held to the block's length, and
## `applyContracts` with an exact interval in the design or in `apply`.
## `windows` failed when the whole-trace error named the block row instead of the trace.
## The lag sweep and the 4 ms ringing check failed with the unqualified millisecond sum rule.

import std/[assertions, math, random]
import processSEG/core/[mute, rows, types, workspace]
import processSEG/decon/predictive
import parseSEG
import utils/[allocs, synth]

func bits[T: SampleType](x: T): uint64 =
  when T is float32: uint64(cast[uint32](x))
  else: cast[uint64](x)

proc arTrace[T: SampleType](x: var openArray[T]; seed: int) =
  var rng = initRand(seed)
  let a = 1.8 * cos(2 * PI * 30 * 0.002)
  for i in 2..<x.len:
    x[i] = T(a * float64(x[i - 1]) - 0.81 * float64(x[i - 2]) +
      rand(rng, -1.0..1.0))

proc checkError(message: string; body: proc()) =
  try:
    body()
    doAssert false, "missing ValueError for " & message
  except ValueError as e:
    doAssert e.msg == message, e.msg

proc arguments() =
  const dt = 2.0
  const n = 400
  let spec = predictiveSpec(wpMinimum, 0, 20, timeMute(0))
  let plan = initDeconPlan(float32, spec, dt, n)
  doAssert plan.reach == 11 and plan.requiredMargin == n
  doAssert spec.prewhitenPercent == 0.1 and spec.windowMs.isNaN
  for bad in [-1.0, NaN, Inf, NegInf, 802.0]:
    let value = bad
    var s = spec
    s.gapMs = value
    checkError("gapMs must be finite, nonnegative and shorter than the record", proc() =
      discard initDeconPlan(float32, s, dt, n))
    s = spec
    s.lengthMs = value
    checkError("lengthMs must be finite, nonnegative and shorter than the record", proc() =
      discard initDeconPlan(float32, s, dt, n))
  var s = spec
  s.lengthMs = 798
  s.gapMs = 4
  checkError("deconvolution reach exceeds the record length", proc() =
    discard initDeconPlan(float32, s, dt, n))
  for bad in [NaN, Inf, NegInf, -1.0, 101.0]:
    s = spec
    s.prewhitenPercent = bad
    checkError("prewhitening must be in 0 .. 100 percent", proc() =
      discard initDeconPlan(float32, s, dt, n))
  for bad in [Inf, NegInf, -1.0, 0.0]:
    s = spec
    s.windowMs = bad
    checkError("windowMs must be positive and finite or NaN", proc() =
      discard initDeconPlan(float32, s, dt, n))
  for bad in [NaN, Inf, NegInf, 0.0, -1.0]:
    let value = bad
    checkError("deconvolution needs a finite positive sample interval", proc() =
      discard initDeconPlan(float32, spec, value, n))
  for bad in [0, -1]:
    let value = bad
    checkError("deconvolution needs a positive record length", proc() =
      discard initDeconPlan(float32, spec, dt, value))
  s = spec
  s.phase = wpZero
  for gap in [0.0, dt]:
    s.gapMs = gap
    checkError("spiking on zero-phase data shifts events. Use zero-phase spectral whitening",
      proc() = discard initDeconPlan(float32, s, dt, n))
  s.gapMs = 4
  doAssert initDeconPlan(float32, s, dt, n).reach == 12

proc correlations() =
  var r: array[5, float64]
  autocorrelationInto([1'f32, -2, 3], r)
  doAssert r == [14.0, -8, 3, 0, 0], "pairs must stay inside the input"
  autocorrelationInto(newSeq[float32](), r)
  doAssert r == default(typeof(r))
  autocorrelationInto([1.0, -2, 3], r.toOpenArray(0, 1))
  doAssert r == [14.0, -8, 0, 0, 0]
  var empty: seq[float64]
  autocorrelationInto([1.0, -2, 3], empty)

proc wavelet[T: SampleType]() =
  const n = 1800
  const order = 10
  const windowSamples = 1500
  let a = 1.8 * cos(2 * PI * 30 * 0.002)
  var g = cmpGather[T](0, [10.0], n, 2)
  let b = rowBlock(g.data)
  arTrace(b.row(0), 685)
  b.row(0, 1)[0] = T(-0.0)
  let meta = initChunkMeta(g.rows, g.dtMs)
  let plan = initDeconPlan(T, predictiveSpec(wpMinimum, 0, 20, timeMute(0),
    windowMs = windowSamples * 2, prewhitenPercent = 0), 2, n)
  var ops: DeconOperators[T]
  var ws = initWorkspace()
  plan.designInto(b, meta, dsTrace, ops, ws)
  let evidence = ops.evidence[0]
  doAssert evidence.reason == drDesigned
  doAssert evidence.window == (0..<windowSamples)
  doAssert evidence.errorRatio in 0.0..1.0
  doAssert evidence.waveletMs.isNaN # The second crossing is beyond the computed lags.
  var x = zeroSignal[T](n)
  x.addSpike(0)
  x[1] = T(a)
  for i in 2..<n:
    x[i] = T(a * float64(x[i - 1]) - 0.81 * float64(x[i - 2]))
  ops.apply(rowBlock(x, 1, n), meta, ws)
  var offSpike = 0.0
  for i in 1..<n:
    offSpike += float64(x[i]) * float64(x[i])
  let fraction = offSpike / (offSpike + 1)
  doAssert x[0] == T(1)
  doAssert fraction <= 3.0 * order / windowSamples, "energy left off the spike: " & $fraction
  echo "  ", T, " energy off spike: ", fraction * 100, " %"

proc extremeEnergy() =
  const n = 160
  var g = cmpGather[float64](0, [10.0], n, 2)
  let meta = initChunkMeta(g.rows, 2)
  let plan = initDeconPlan(float64, predictiveSpec(wpMinimum, 2, 10, timeMute(0)), 2, n)
  var ops: DeconOperators[float64]
  var ws = initWorkspace()
  let pattern = [1.0, 0.0, -1.0, 0.0]
  var reference = 0.0
  for amplitude in [1.0, 1e-290, 1e290]:
    for j in 0..<n:
      g.data[0, j] = pattern[j mod pattern.len] * amplitude
    plan.designInto(rowBlock(g.data), meta, dsTrace, ops, ws)
    let info = ops.evidence[0]
    doAssert info.reason == drDesigned, "finite signal with energy must receive an operator"
    doAssert info.waveletMs > 5.9 and info.waveletMs < 6.1, "expected the second crossing"
    if amplitude == 1:
      reference = info.errorRatio
    else:
      doAssert abs(info.errorRatio - reference) < 1e-12, "extreme amplitude changed the solve"

proc illConditioned() =
  const n = 720
  var g = cmpGather[float64](0, [10.0], n, 2)
  for j in 0..<n:
    let x = float64(j - n div 2) / 18
    g.data[0, j] = exp(-x * x)
  let before = g.clone()
  let blockView = rowBlock(g.data)
  let meta = initChunkMeta(g.rows, 2)
  let spec = predictiveSpec(wpMinimum, 0, 128, timeMute(0), prewhitenPercent = 0)
  let plan = initDeconPlan(float64, spec, 2, n)
  var ops: DeconOperators[float64]
  var ws = initWorkspace()
  for scope in [dsTrace, dsBlock]:
    plan.designInto(blockView, meta, scope, ops, ws)
    doAssert ops.evidence[0].reason == drNonFinite, "unstable solve must refuse the operator"
    ops.apply(blockView, meta, ws)
    for j in 0..<n:
      doAssert bits(g.data[0, j]) == bits(before.data[0, j])
  var stabilized = spec
  stabilized.prewhitenPercent = 0.1
  let remedy = initDeconPlan(float64, stabilized, 2, n)
  for scope in [dsTrace, dsBlock]:
    remedy.designInto(blockView, meta, scope, ops, ws)
    doAssert ops.evidence[0].reason == drDesigned, "prewhitening must rescue the solve"

func coversRingingLag(gapMs, periodMs, dtMs: float64; reach: int): bool =
  let k = int(round(periodMs / dtMs))
  max(1, int(round(gapMs / dtMs))) <= k and k <= reach - 1

proc ringingLags() =
  const maxMs = 124
  let windowStart = timeMute(0)
  # Work in half milliseconds and add half an interval before integer division.
  for interval in [1, 2, 4, 8]:
    let dtMs = interval / 2
    let twiceInterval = 2 * interval
    for gapMs in 0..maxMs:
      let firstTap = max(1, (4 * gapMs + interval) div twiceInterval)
      for lengthMs in 0..maxMs:
        let tapCount = max(1, (4 * lengthMs + interval) div twiceInterval)
        let wholeIntervals = (2 * gapMs) mod interval == 0 and
          (2 * lengthMs) mod interval == 0
        let spec = predictiveSpec(wpMinimum, gapMs.float64, lengthMs.float64, windowStart)
        let reach = initDeconPlan(float32, spec, dtMs, 5000).reach
        for periodMs in 20..120:
          let tap = (4 * periodMs + interval) div twiceInterval - firstTap
          let counted = 0 <= tap and tap < tapCount
          let covered = coversRingingLag(gapMs.float64, periodMs.float64, dtMs, reach)
          template settings: string =
            " at dt " & $dtMs & " ms, gap " & $gapMs & " ms, length " & $lengthMs &
              " ms, period " & $periodMs & " ms"
          doAssert covered == counted, "lag rule disagrees with tap count" & settings()
          let plain = wholeIntervals and gapMs <= periodMs and
            gapMs.float64 + lengthMs.float64 >= periodMs.float64 + dtMs
          doAssert not plain or counted, "whole-interval rule missed the ringing lag" & settings()

proc ringingSum(dtMs, periodMs, gapMs: float64; lengthsMs: array[2, float64]) =
  const n = 1600
  let period = int(round(periodMs / dtMs))
  var g = cmpGather[float32](0, [0.0], n, dtMs)
  var rng = initRand(284)
  for i in 0..<n:
    g.data[0, i] = rand(rng, -1.0..1.0).float32
    if i >= period:
      g.data[0, i] -= 0.6'f32 * g.data[0, i - period]
  let meta = initChunkMeta(g.rows, dtMs)
  var before = newSeq[float64](period + 1)
  var after = newSeq[float64](period + 1)
  autocorrelationInto(rowBlock(g.data).row(0), before)
  var ops: DeconOperators[float32]
  var ws = initWorkspace()
  for lengthMs in lengthsMs:
    let output = g.clone()
    let b = rowBlock(output.data)
    let spec = predictiveSpec(wpMinimum, gapMs, lengthMs, timeMute(0))
    let plan = initDeconPlan(float32, spec, dtMs, n)
    plan.designInto(b, meta, dsTrace, ops, ws)
    doAssert ops.evidence[0].reason == drDesigned
    ops.apply(b, meta, ws)
    autocorrelationInto(b.row(0), after)
    let normalized = after[period] / after[0]
    let left = abs(normalized / (before[period] / before[0]))
    let covered = coversRingingLag(gapMs, periodMs, dtMs, plan.reach)
    let expected = if covered: 0.0..0.1 else: 0.9..1.1
    doAssert left in expected, "gap " & $gapMs & " ms and length " & $lengthMs &
      " ms left " & $left & " of the ringing (autocorrelation " & $normalized & ")"
    echo "  ", gapMs, " + ", lengthMs, " ms at ", dtMs, " ms, lag ", period, ": ", normalized

proc ringing() =
  const
    n = 1600
    period = 40
    gap = 28
  var g = cmpGather[float32](0, [0.0], n, 2)
  var rng = initRand(284)
  var x = zeroSignal[float32](n)
  # A centered symmetric wavelet followed by a periodic echo.
  for i in 1..<x.high:
    let reflection = rand(rng, -1.0..1.0).float32
    x[i - 1] += 0.25'f32 * reflection
    x[i] += reflection
    x[i + 1] += 0.25'f32 * reflection
  for i in period..<n:
    x[i] -= 0.6'f32 * x[i - period]
  let before = x
  let b = rowBlock(x, 1, n)
  let meta = initChunkMeta(g.rows, 2)
  let plan = initDeconPlan(float32, predictiveSpec(wpZero, gap * 2, 60, timeMute(0),
    windowMs = 3000), 2, n)
  var ws = initWorkspace()
  plan.deconvolve(b, meta, ws)
  for j in 0..<gap:
    doAssert bits(x[j]) == bits(before[j]), "first gap samples must pass unchanged"
  doAssert x[^1] != before[^1], "last live sample was not predicted"
  var a, r: array[period + 1, float64]
  autocorrelationInto(before, a)
  autocorrelationInto(x, r)
  let ratio = abs((r[period] / r[0]) / (a[period] / a[0]))
  doAssert ratio < 0.05, "ringing left at its period: " & $ratio
  echo "  ringing left: ", ratio * 100, " %"

proc reasons() =
  const n = 500
  const badRows = [drNotLive, drNotLive, drNotLive, drNoWindow, drNoWindow,
    drShortWindow, drNoEnergy, drNonFinite, drNonFinite, drNoWindow]
  var g = cmpGather[float32](0, [10.0, 10, 10, NaN, 1000, 10, 10, 10, 10, 10, 10, 10],
    n, 2)
  let b = rowBlock(g.data)
  for row in 0..<g.len:
    if row != 6:
      arTrace(b.row(row), 21 + row)
  b.row(6, 6)[5] = -0.0'f32
  g.keys[0].status = tsDead
  g.keys[1].status = tsAuxiliary
  let failed = [2]
  g.setLive(5, 64) # start column 10 leaves only 54 samples
  g.setLive(11, 150)
  g.keys[9].t0Ms = NaN
  g.data[7, 20] = NaN.float32
  g.data[8, 20] = Inf.float32
  g.data[11, 150] = Inf.float32 # Padding past this row's live data.
  let meta = initChunkMeta(g.rows, 2, failed = failed)
  let curve = tableMute([10.0, 1000], [20.0, 1000])
  let plan = initDeconPlan(float32, predictiveSpec(wpMinimum, 2, 10, curve,
    windowMs = 400), 2, n)
  var ops: DeconOperators[float32]
  var ws = initWorkspace()
  for scope in [dsTrace, dsBlock]:
    var outg = g.clone()
    let dst = rowBlock(outg.data)
    plan.designInto(dst, meta, scope, ops, ws)
    for row, reason in badRows:
      doAssert ops.evidence[row].reason == reason, "reason at row " & $row & ": " &
        $ops.evidence[row].reason
      doAssert ops.evidence[row].errorRatio.isNaN
    doAssert ops.evidence[5].window == (10..63)
    doAssert ops.evidence[10].reason == drDesigned
    doAssert ops.evidence[11].reason == drDesigned
    doAssert ops.evidence[11].window == (10..149), "window must clip to live samples"
    ops.apply(dst, meta, ws)
    for row in 0..<g.len:
      let unchangedFrom = if row < badRows.len: 0 else: g.numSamples[row]
      for j in unchangedFrom..<n:
        doAssert bits(outg.data[row, j]) == bits(g.data[row, j]),
          "untouched samples changed at row " & $row & ", column " & $j
    doAssert outg.data[10, 120] != g.data[10, 120]
    doAssert outg.data[11, 149] != g.data[11, 149]

  # A time-only window can be designed for a trace whose offset is unknown.
  let fixed = initDeconPlan(float32, predictiveSpec(wpMinimum, 2, 10, timeMute(-20),
    windowMs = 140), 2, n)
  fixed.designInto(b, meta, dsTrace, ops, ws)
  doAssert ops.evidence[3].reason == drDesigned
  doAssert ops.evidence[3].window == (0..59), "both ends must clip to live samples"

proc allShort() =
  const n = 60
  var g = cmpGather[float32](0, [10.0], n, 2)
  let b = rowBlock(g.data)
  arTrace(b.row(0), 84)
  let meta = initChunkMeta(g.rows, 2)
  let plan = initDeconPlan(float32, predictiveSpec(wpMinimum, 0, 20, timeMute(0)), 2, n)
  var ws = initWorkspace()
  var ops: DeconOperators[float32]
  for scope in [dsTrace, dsBlock]:
    plan.designInto(b, meta, scope, ops, ws)
    doAssert ops.evidence[0].reason == drShortWindow
  doAssert ws.capacity.f64 == 0, "no solver scratch is needed for all-short records"
  let tail = g.data[0, n - 1]
  ops.apply(b, meta, ws)
  doAssert bits(tail) == bits(g.data[0, n - 1])

proc windows() =
  const n = 600
  const shown = 210
  var g = cmpGather[float64](0, [25.0, 35.0], n, 2)
  arTrace(rowBlock(g.data).row(0), 54)
  arTrace(rowBlock(g.data).row(1), 55)
  let meta = initChunkMeta(g.rows, 2)
  let plan = initDeconPlan(float64, predictiveSpec(wpMinimum, 6, 10, timeMute(0)), 2, n)
  var ws = initWorkspace()
  var ops: DeconOperators[float64]
  let original = g.clone()
  plan.designInto(rowBlock(g.data), meta, dsTrace, ops, ws)
  let oldEvidence = ops.evidence[0]
  for first in [0, shown]:
    let windowed = original.window(first, n - shown)
    let blockView = rowBlock(windowed.data)
    let windowMeta = initChunkMeta(windowed.rows, 2, firstSample = first)
    checkError("deconvolution design needs whole traces of the planned width", proc() =
      plan.designInto(blockView, windowMeta, dsBlock, ops, ws))
    let unchanged = ops.evidence[0]
    doAssert unchanged.reason == oldEvidence.reason and unchanged.window == oldEvidence.window
    doAssert bits(unchanged.waveletMs) == bits(oldEvidence.waveletMs)
    doAssert bits(unchanged.errorRatio) == bits(oldEvidence.errorRatio)
    doAssert bits(windowed.data[0, 3]) == bits(original.data[0, first + 3])
    checkError("deconvolution design needs whole traces of the planned width", proc() =
      plan.deconvolve(blockView, windowMeta, ws))
  var longer = original.clone()
  longer.numSamples[1] = n + 1
  let longerBlock = rowBlock(longer.data).sub(1..1)
  let longerMeta = initChunkMeta(longer.rows.sub(1..1), 2)
  const tooLong = "deconvolution design needs whole traces: trace 1 has 601 samples, the block 600"
  checkError(tooLong, proc() = plan.designInto(longerBlock, longerMeta, dsTrace, ops, ws))
  checkError(tooLong, proc() = plan.deconvolve(longerBlock, longerMeta, ws))
  for j in 0..<n:
    doAssert bits(longer.data[1, j]) == bits(original.data[1, j]), "refused after a change"
  ops.apply(rowBlock(g.data), meta, ws)
  for missing in 0..1:
    let lead = plan.reach - 1 - missing
    let first = shown - lead
    let windowed = original.window(first, n - first)
    let windowMeta = initChunkMeta(windowed.rows, 2, firstSample = first)
    ops.apply(rowBlock(windowed.data), windowMeta, ws)
    doAssert (bits(windowed.data[0, lead]) == bits(g.data[0, shown])) == (missing == 0),
      "exact window history needs the largest lag"
    for j in shown + 1..<n:
      doAssert bits(windowed.data[0, j - first]) == bits(g.data[0, j])

proc untouchedRows() =
  # Dead, auxiliary and failed traces may be longer than the block.
  const n = 600
  const failed = [2]
  var g = cmpGather[float32](0, [25.0, 35, 45, 55], n, 2)
  for row in 0..<g.len:
    arTrace(rowBlock(g.data).row(row), 90 + row)
  g.keys[0].status = tsDead
  g.keys[1].status = tsAuxiliary
  let plan = initDeconPlan(float32, predictiveSpec(wpMinimum, 6, 10, timeMute(0)), 2, n)
  var ws = initWorkspace()
  var ops: DeconOperators[float32]
  let want = g.clone()
  plan.deconvolve(rowBlock(want.data), initChunkMeta(g.rows, 2, failed = failed), ws)
  doAssert bits(want.data[3, n - 1]) != bits(g.data[3, n - 1])
  for longer in 0..2:
    g.numSamples[longer] = n + 500
    let meta = initChunkMeta(g.rows, 2, failed = failed)
    let direct = g.clone()
    plan.deconvolve(rowBlock(direct.data), meta, ws)
    let stored = g.clone()
    plan.designInto(rowBlock(stored.data), meta, dsTrace, ops, ws)
    doAssert ops.evidence[longer].reason == drNotLive
    doAssert ops.evidence[3].reason == drDesigned
    ops.apply(rowBlock(stored.data), meta, ws)
    for row in 0..<g.len:
      for j in 0..<n:
        doAssert bits(direct.data[row, j]) == bits(want.data[row, j])
        doAssert bits(stored.data[row, j]) == bits(want.data[row, j])
    g.numSamples[longer] = n

proc applyContracts() =
  const n = 180
  var g = cmpGather[float32](0, [25.0], n, 2)
  arTrace(rowBlock(g.data).row(0), 18)
  let before = g.clone()
  let b = rowBlock(g.data)
  let meta = initChunkMeta(g.rows, 2)
  let plan = initDeconPlan(float32, predictiveSpec(wpMinimum, 4, 10, timeMute(0)), 2, n)
  var ops: DeconOperators[float32]
  var ws = initWorkspace()
  let otherDt = initChunkMeta(g.rows, 4)
  let first = initChunkMeta(g.rows, 2, firstSample = 1)
  checkError("deconvolution design sample interval does not match the plan", proc() =
    plan.designInto(b, otherDt, dsTrace, ops, ws))
  checkError("deconvolution design needs whole traces of the planned width", proc() =
    plan.designInto(b, first, dsTrace, ops, ws))
  plan.designInto(b, meta, dsTrace, ops, ws)
  checkError("deconvolution operators do not match the block", proc() =
    ops.apply(b, otherDt, ws))
  checkError("deconvolution operators do not match the block", proc() =
    ops.apply(b, first, ws))
  let lastBits = initChunkMeta(g.rows, 2 + 1e-10)
  let want = g.clone()
  plan.deconvolve(rowBlock(want.data), meta, ws)
  let direct = g.clone()
  plan.deconvolve(rowBlock(direct.data), lastBits, ws)
  let stored = g.clone()
  plan.designInto(rowBlock(stored.data), lastBits, dsTrace, ops, ws)
  ops.apply(rowBlock(stored.data), lastBits, ws)
  for j in 0..<n:
    doAssert bits(direct.data[0, j]) == bits(want.data[0, j]), "interval equal but for last bits"
    doAssert bits(stored.data[0, j]) == bits(want.data[0, j]), "interval equal but for last bits"
  var more = cmpGather[float32](0, [25.0, 35], n, 2)
  let moreMeta = initChunkMeta(more.rows, 2)
  checkError("deconvolution operators do not match the block", proc() =
    ops.apply(rowBlock(more.data), moreMeta, ws))
  let failed = [0]
  let masked = initChunkMeta(g.rows, 2, failed = failed)
  ops.apply(b, masked, ws)
  for j in 0..<n:
    doAssert bits(g.data[0, j]) == bits(before.data[0, j]), "apply must honor failed rows"
  let tiny = g.window(n - 1, 1)
  let tinyMeta = initChunkMeta(tiny.rows, 2, firstSample = n - 1)
  ops.apply(rowBlock(tiny.data), tinyMeta, ws)
  doAssert bits(tiny.data[0, 0]) == bits(before.data[0, n - 1])
  g.numSamples[0] = 0
  ops.apply(b, meta, ws)
  doAssert bits(g.data[0, 0]) == bits(before.data[0, 0])

proc contamination() =
  const n = 300
  const hit = 225
  var g = cmpGather[float64](0, [10.0], n, 2)
  arTrace(rowBlock(g.data).row(0), 59)
  let meta = initChunkMeta(g.rows, 2)
  let plan = initDeconPlan(float64, predictiveSpec(wpMinimum, 0, 12, timeMute(0),
    windowMs = 400), 2, n)
  var ws = initWorkspace()
  var ops: DeconOperators[float64]
  let clean = g.clone()
  for bad in [NaN, Inf]:
    var contaminated = clean.clone()
    contaminated.data[0, hit] = bad
    let b = rowBlock(contaminated.data)
    plan.designInto(b, meta, dsTrace, ops, ws)
    doAssert ops.evidence[0].reason == drDesigned, "nonfinite sample is outside design window"
    ops.apply(b, meta, ws)
    for j in 0..<n:
      doAssert (classify(contaminated.data[0, j]) in {fcNan, fcInf, fcNegInf}) ==
        (j in hit..<hit + plan.reach), "nonfinite sample spread outside the reach"

proc blockScope() =
  const n = 340
  const nRows = 32
  const span = 160
  var g = cmpGather[float32](0, newSeq[float64](nRows), n, 2)
  let b = rowBlock(g.data)
  var rng = initRand(735)
  for row in 0..<nRows:
    arTrace(b.row(row), 154 + row)
    for j in 0..<span:
      g.data[row, j] += rand(rng, -1.25..1.25).float32
  let meta = initChunkMeta(g.rows, 2)
  let plan = initDeconPlan(float32, predictiveSpec(wpMinimum, 0, 28, timeMute(0),
    windowMs = span * 2), 2, n)
  var ws = initWorkspace()
  var ops: DeconOperators[float32]
  var scatter, worst: array[DeconScope, float64]
  for scope in [dsTrace, dsBlock]:
    plan.designInto(b, meta, scope, ops, ws)
    var impulses = zeroSignal[float32](n * nRows)
    for row in 0..<g.len:
      impulses.addSpike(row * n)
      doAssert ops.evidence[row].reason == drDesigned
    ops.apply(rowBlock(impulses, nRows, n), meta, ws)
    for row in 0..<nRows:
      var squaredError = 0.0
      for j in 1..<plan.reach:
        let actual = float64(impulses[row * n + j])
        let ideal = case j
          of 1: -1.8 * cos(2 * PI * 30 * 0.002)
          of 2: 0.81
          else: 0.0
        squaredError += (actual - ideal) ^ 2
        scatter[scope] += (actual - float64(impulses[j])) ^ 2
      worst[scope] = max(worst[scope], sqrt(squaredError))
  doAssert scatter[dsBlock] == 0 and scatter[dsTrace] > 0.01, "shared operator varies by row"
  doAssert worst[dsBlock] < worst[dsTrace] * 0.95, "block must reduce worst operator error"
  echo "  worst inverse coefficient error: ", worst[dsTrace], " -> ", worst[dsBlock]
  # Rescale one member of the gather by 8. Its normalized autocorrelation is unchanged.
  var reference = zeroSignal[float32](n * nRows)
  reference.addSpike(0)
  ops.apply(rowBlock(reference, nRows, n), meta, ws)
  for j in 0..<span:
    g.data[0, j] *= 8
  plan.designInto(b, meta, dsBlock, ops, ws)
  var scaled = zeroSignal[float32](n * nRows)
  scaled.addSpike(0)
  ops.apply(rowBlock(scaled, nRows, n), meta, ws)
  doAssert reference == scaled, "block correlation must give each trace equal weight"

proc warmed[T: SampleType]() =
  const n = 300
  var g = cmpGather[T](0, [10.0, 20], n, 2)
  let b = rowBlock(g.data)
  arTrace(b.row(0), 54)
  arTrace(b.row(1), 55)
  let meta = initChunkMeta(g.rows, 2)
  let plan = initDeconPlan(T, predictiveSpec(wpMinimum, 0, 12, timeMute(0)), 2, n)
  var ws = initWorkspace()
  var ops: DeconOperators[T]
  for scope in [dsTrace, dsBlock]:
    plan.designInto(b, meta, scope, ops, ws)
    ops.apply(b, meta, ws)
    doAssert allocsIn(plan.designInto(b, meta, scope, ops, ws)) == 0
    doAssert allocsIn(ops.apply(b, meta, ws)) == 0
  let expected = g.clone()
  let output = g.clone()
  plan.designInto(b, meta, dsTrace, ops, ws)
  ops.apply(rowBlock(expected.data), meta, ws)
  plan.deconvolve(rowBlock(output.data), meta, ws)
  for row in 0..<g.len:
    for j in 0..<n:
      doAssert bits(expected.data[row, j]) == bits(output.data[row, j])
  doAssert allocsIn(plan.deconvolve(rowBlock(output.data), meta, ws)) == 0

proc reused() =
  ## Operators and workspace kept over blocks of other row counts give the bits of fresh ones.
  const n = 300
  let plan = initDeconPlan(float32, predictiveSpec(wpMinimum, 0, 12, timeMute(0)), 2, n)
  var ops: DeconOperators[float32]
  var ws = initWorkspace()
  for scope in [dsTrace, dsBlock]:
    for rows in [3, 1, 0, 4]:
      var g = cmpGather[float32](0, newSeq[float64](rows), n, 2)
      var x = newSeq[float32](rows * n)
      let b = rowBlock(x, rows, n)
      for row in 0..<rows:
        arTrace(b.row(row), 90 + row)
      var y = x
      let expected = rowBlock(y, rows, n)
      let meta = initChunkMeta(g.rows, 2)
      plan.designInto(b, meta, scope, ops, ws)
      doAssert ops.evidence.len == rows, "evidence of an earlier block is left"
      ops.apply(b, meta, ws)
      var freshOps: DeconOperators[float32]
      var freshWs = initWorkspace()
      if rows > 0:
        # New storage is not cleared and can hold the sums of an earlier workspace.
        freshWs.reserve(WorkspaceSize(f64: 64))
        let scratch = freshWs.scratch(float64, 64)
        for k in 0..<64:
          scratch[k] = 0
      plan.designInto(expected, meta, scope, freshOps, freshWs)
      freshOps.apply(expected, meta, freshWs)
      for j in 0..<x.len:
        doAssert bits(x[j]) == bits(y[j]), "reuse changed sample " & $j & " of " & $rows &
          " rows, " & $scope
      if rows == 0:
        plan.deconvolve(expected, meta, freshWs)
        doAssert freshWs.capacity.f64 == 0 and freshWs.capacity.f32 == 0,
          "an empty block needs no scratch"

proc main*() =
  arguments()
  correlations()
  wavelet[float32]()
  wavelet[float64]()
  extremeEnergy()
  illConditioned()
  ringingLags()
  ringingSum(2, 80, 56, [24.0, 26.0])
  ringingSum(4, 50, 33, [21.0, 25.0])
  ringing()
  reasons()
  allShort()
  windows()
  untouchedRows()
  applyContracts()
  contamination()
  blockScope()
  warmed[float32]()
  warmed[float64]()
  reused()

when isMainModule: main()
