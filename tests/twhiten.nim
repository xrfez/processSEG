## Whitening by bands on synthetic traces. Seen fail with the whitening step
## disabled, the last band's stop moved, the AGC skipped for later bands, the
## window half-width omitted from the margin, an allocated row buffer, and
## whitening skipped in the impulse response. Removed each validation guard alone.
## The ends failed with `trNone` in the bank, the zoom beside a stronger event and
## the shared default with an `epsilon` of 0.01.

import std/[assertions, importutils, math, random, strutils]
import processSEG
import processSEG/decon/whiten
import utils/[allocs, synth]

const
  Dt = 2.0
  Band = Corners(f1: 6, f2: 12, f3: 68, f4: 76)

template refuses(message, prefix: string; body: untyped) =
  try:
    body
    doAssert false, "missing ValueError for " & message
  except ValueError as e:
    doAssert e.msg.startsWith(prefix) and message in e.msg, e.msg

template refuses(message: string; body: untyped) =
  refuses(message, ""): body

func bits[T: SampleType](x: T): uint64 =
  when T is float32: uint64(cast[uint32](x))
  else: cast[uint64](x)

proc sameRow[T: SampleType](a, b: Tensor[T]; r: int; first = 0): bool =
  result = true
  for i in first..<a.shape[1]:
    if bits(a[r, i]) != bits(b[r, i]):
      return false

proc sameBits[T: SampleType](a, b: Tensor[T]): bool =
  result = true
  for r in 0..<a.shape[0]:
    if not sameRow(a, b, r):
      return false

proc narrowing(x: var openArray[float64]) =
  var rng = initRand(9301)
  for hz in countup(10, 70, 2):
    let phase = rng.rand(2 * PI)
    for i in 0..<x.len:
      let late = clamp((float64(i) - 1400) / 500, 0.0, 1.0)
      let slope = 6.7 + late * (19.2 - 6.7)
      let amp = pow(10.0, -slope * float64(hz - 12) / (56 * 20))
      x[i] += amp * cos(2 * PI * float64(i * hz) * Dt / 1000 + phase)

proc level(x: openArray[float64]; span: Slice[int]; hz: int): float64 =
  var re, im: float64
  for i in span:
    let a = 2 * PI * float64(i * hz) * Dt / 1000
    re += x[i] * cos(a)
    im += x[i] * sin(a)
  20 * log10(2 * hypot(re, im) / float64(span.len))

proc spread(x: openArray[float64]; span: Slice[int]): float64 =
  var lo = Inf
  var hi = NegInf
  for hz in countup(12, 68, 2):
    let db = x.level(span, hz)
    lo = min(lo, db)
    hi = max(hi, db)
  hi - lo

proc spectrum() =
  var g = cmpGather[float64](0, [0.0], 4000, Dt)
  let b = rowBlock(g.data)
  b.row(0).narrowing()
  let late = 2500..2999
  let rangeIn = b.row(0).spread(late)
  doAssert abs(rangeIn - 19.2) < 0.01
  let plan = initPipeline([whitenOp(Band)]).compile(float64, Dt, g.cols)
  let meta = initChunkMeta(g.rows, Dt)
  var ws = initWorkspace()
  ws.reserve(plan)
  plan.apply(g.data, meta, ws)
  let rangeOut = b.row(0).spread(late)
  doAssert rangeOut < 6, "late passband range: " & $rangeOut & " dB"
  for hz in [2, 86, 100, 120]:
    let db = b.row(0).level(late, hz) - b.row(0).level(late, 40)
    doAssert db < -45, $hz & " Hz leaked at " & $db & " dB relative to 40 Hz"

  var noisy = cmpGather[float64](0, [0.0], 4000, Dt)
  let input = rowBlock(noisy.data)
  input.row(0).narrowing()
  input.row(0).addSinusoid(Dt, 110, amp = 0.04)
  let noisyMeta = initChunkMeta(noisy.rows, Dt)
  let before = input.row(0).level(late, 110) - input.row(0).level(late, 40)
  var outData = noisy.data.clone()
  plan.apply(outData, noisyMeta, ws)
  let matched = rowBlock(outData)
  doAssert matched.row(0).level(late, 110) - matched.row(0).level(late, 40) < before - 40,
    "out-of-band noise was not suppressed"
  let wide = Corners(f1: 6, f2: 12, f3: 124, f4: 140)
  let widePlan = initPipeline([whitenOp(wide)]).compile(float64, Dt, noisy.cols)
  ws.reserve(widePlan)
  widePlan.apply(noisy.data, noisyMeta, ws)
  let noise = input.row(0).level(late, 110) - input.row(0).level(late, 40)
  doAssert noise > before + 30, "the overly wide band should raise the noise"

proc partition() =
  privateAccess(WhitenPlan[float64])
  let original = bandPass(Band)
  for count in [1, 3, 6, 12]:
    let plan = initWhitenPlan(float64, Band, Dt, 2001, bands = count)
    doAssert plan.filters.len == count
    var margin = 0
    for f in plan.filters:
      margin = max(margin, f.requiredMargin)
    doAssert plan.requiredMargin == margin + 125, "filter margin plus half the AGC window"
    for k in 0..2500:
      let hz = float64(k) / 10
      var sum = 0.0
      for f in plan.filters:
        sum += f.spec.response(hz, Dt)
      doAssert abs(sum - original.response(hz, Dt)) < 1e-12,
        "band responses do not partition the original at " & $hz & " Hz"

proc peakAndWindow[T: SampleType]() =
  let flow = initPipeline([whitenOp(Band)])
  var g = cmpGather[T](0, [0.0, 1.0], 2001, Dt)
  let b = rowBlock(g.data)
  b.row(0).addSpike(1000)
  b.row(1).addNoise(0.1, seed = 3456)
  let margin = flow.requiredMargin(Dt)
  let shown = 950..1050
  b.row(1).addRicker(Dt, float64(shown.a - margin div 2 - 5) * Dt, 36, amp = 1)
  let full = flow.compile(T, Dt, g.cols)
  doAssert full.requiredMargin == margin
  let meta = initChunkMeta(g.rows, Dt)
  var ws = initWorkspace()
  ws.reserve(full)
  var whole = g.data.clone()
  full.apply(whole, meta, ws)
  var peak = 0
  for i in 1..<g.cols:
    if abs(whole[0, i]) > abs(whole[0, peak]):
      peak = i
  doAssert peak == 1000, "whitening moved the reflector peak"
  doAssert abs(whole[0, 1000]) > 1, "reflector was not levelled"

  for padding in [margin, margin div 2]:
    let span = decodeWindow(shown, padding, g.cols)
    var cut = g.window(span.a, span.len)
    let cutMeta = initChunkMeta(cut.rows, Dt, firstSample = span.a)
    let plan = flow.compile(T, Dt, cut.cols, recordSamples = g.cols)
    ws.reserve(plan)
    let input = cut.data.clone()
    plan.apply(cut.data, cutMeta, ws)
    if padding == margin:
      for workers in [1, 2, 4]:
        let pool = newProcessPool(workers)
        var output = input.clone()
        pool.apply(plan, output, cutMeta)
        doAssert sameBits(output, cut.data), "pool zoom in place"
        output = zeros[T](cut.len, cut.cols)
        pool.apply(plan, input, output, cutMeta)
        doAssert sameBits(output, cut.data), "pool zoom from src to dst"
    for r in 0..<g.len:
      var err, energy: float64
      for j in shown:
        let want = float64(whole[r, j])
        let got = float64(cut.data[r, j - span.a])
        err += (got - want) ^ 2
        energy += want ^ 2
      let relative = sqrt(err / energy)
      if padding == margin:
        doAssert relative < 0.01, "full margin zoom RMS error: " & $relative
      elif r == 1:
        doAssert relative > 0.01, "half margin zoom RMS error: " & $relative

proc processed(flow: Pipeline; g: SynthGather[float64]; firstSample = 0;
    recordSamples = 0): Tensor[float64] =
  let plan = flow.compile(float64, Dt, g.cols, recordSamples = recordSamples)
  var ws = initWorkspace()
  ws.reserve(plan)
  result = g.data.clone()
  plan.apply(result, initChunkMeta(g.rows, Dt, firstSample = firstSample), ws)

proc misfit(part: Tensor[float64]; first: int; whole: Tensor[float64];
    span: Slice[int]): float64 =
  ## RMS difference over `span` of all rows, relative to `whole`. Column 0 of
  ## `part` is column `first` of `whole`.
  var err, energy: float64
  for r in 0..<whole.shape[0]:
    for j in span:
      err += (part[r, j - first] - whole[r, j]) ^ 2
      energy += whole[r, j] ^ 2
  sqrt(err / energy)

proc ends() =
  const
    First = 2000
    Cols = 2001
  var longer = cmpGather[float64](0, newSeq[float64](8), 6001, Dt)
  let b = rowBlock(longer.data)
  for r in 0..<b.len:
    b.row(r).addNoise(0.1, seed = 700 + r)
  let whiten = initPipeline([whitenOp(Band)])
  let filter = initPipeline([bandPassOp(Band)])
  let wholeWhite = whiten.processed(longer)
  let wholeFilter = filter.processed(longer)
  var cut = cmpGather[float64](0, newSeq[float64](8), Cols, Dt)
  for r in 0..<b.len:
    for j in 0..<Cols:
      cut.data[r, j] = longer.data[r, First + j]
  let white = whiten.processed(cut)
  let filtered = filter.processed(cut)
  for span in [First..First + 49, First + Cols - 50..First + Cols - 1]:
    let error = misfit(white, First, wholeWhite, span)
    let reference = misfit(filtered, First, wholeFilter, span)
    doAssert error < 2 * reference, "whitening is off by " & $error & " at the end " & $span &
      ", the filter alone by " & $reference
  for r in 0..<b.len:
    rowBlock(cut.data).row(r).addDc(100)
  let offset = whiten.processed(cut)
  for span in [0..49, Cols - 50..Cols - 1]:
    let error = misfit(offset, 0, white, span)
    doAssert error < 1e-6, "an offset changed the end " & $span & " by " & $error

proc quietZoom() =
  ## A window over quiet noise, with an arrival and its coda outside the margin.
  const
    Cols = 4001
    At = 900
  let shown = 2200..2500
  for stronger in [40.0, 60.0]:
    var g = cmpGather[float64](0, [0.0], Cols, Dt)
    let x = rowBlock(g.data)
    let amp = 0.1 * pow(10.0, stronger / 20)
    x.row(0).addNoise(0.1, seed = 41)
    x.row(0).addRicker(Dt, float64(At) * Dt, 30, amp = amp)
    var rng = initRand(141)
    for i in 0..<400:
      x.row(0)[At + i] += 0.5 * amp * exp(-float64(i) / 60) * rng.gauss()
    proc zoomError(op: Op): float64 =
      let flow = initPipeline([op])
      let window = decodeWindow(shown, flow.requiredMargin(Dt), Cols)
      doAssert window.a > At + 400, "the arrival reaches the decoded window"
      let zoom = flow.processed(g.window(window.a, window.len), window.a, Cols)
      misfit(zoom, window.a, flow.processed(g), shown)
    let error = zoomError(whitenOp(Band))
    doAssert error < 0.01, "zoom beside an arrival " & $stronger & " dB stronger: " & $error
    let limited = zoomError(whitenOp(Band, epsilon = 0.01))
    doAssert limited > 0.05, "a larger epsilon should make the zoom differ: " & $limited

proc gather[T: SampleType](rows, cols: int): SynthGather[T] =
  result = cmpGather[T](0, newSeq[float64](rows), cols, Dt)
  let b = rowBlock(result.data)
  for r in 0..<rows:
    b.row(r).addNoise(0.2, seed = 31 + r)
    b.row(r).addSinusoid(Dt, 16 + float64(r mod 31), amp = 2)

proc applyPaths[T: SampleType]() =
  const
    Rows = 73
    Cols = 2001
    Failed = [2]
  var raw = gather[T](Rows, Cols)
  raw.keys[0].status = tsDead
  raw.keys[1].status = tsAuxiliary
  raw.data[0, 0] = T(-0.0)
  raw.data[1, 0] = T(NaN)
  raw.setLive(3, 2)
  raw.data[3, 2] = T(-0.0)
  raw.setLive(4, 0)
  raw.data[4, 0] = T(-0.0)
  for j in 0..<Cols:
    raw.data[5, j] = T(0)
  raw.data[6, 1] = T(NaN)
  let src = raw.data.clone()
  let meta = initChunkMeta(raw.rows, Dt, failed = Failed)
  var ws = initWorkspace()
  for count in [1, 6]:
    let flow = initPipeline([whitenOp(Band, bands = count)])
    let plan = flow.compile(T, Dt, Cols)
    let direct = initWhitenPlan(T, Band, Dt, Cols, bands = count)
    ws.reserve(plan)
    doAssert plan.workspaceSize == direct.workspaceSize
    var serial = raw.data.clone()
    doAssert allocsIn(plan.apply(serial, meta, ws)) == 0, "serial apply allocated"
    var output = zeros[T](Rows, Cols)
    doAssert allocsIn(plan.apply(raw.data, output, meta, ws)) == 0, "serial copy allocated"
    doAssert sameBits(output, serial), "serial source/destination"
    output = src.clone()
    direct.whiten(rowBlock(output), meta, ws)
    doAssert sameBits(output, serial), "pipeline and standalone whitening differ"

    for r in [0, 1, 2, 4, 5]:
      doAssert sameRow(serial, src, r),
        "whitening changed dead, auxiliary, failed or zero row " & $r
    doAssert sameRow(serial, src, 3, 2), "whitening touched columns past the short row"
    doAssert serial[3, 0].classify notin {fcNan, fcInf, fcNegInf}, "nonfinite short row"
    doAssert not sameRow(serial, src, 7), "whitening did not change a live row"
    var nanRow = src.clone()
    let b = rowBlock(nanRow)
    let filter = initFilterPlan(T, bandPass(Band), Dt, Cols)
    filter.applyFilter(b.row(6), ws)
    initAgcPlan(500, Dt, Cols).agc(b.row(6), ws)
    for j in 0..<Cols:
      doAssert serial[6, j].isNaN and nanRow[6, j].isNaN, "NaN propagation in one row"
    var clean = raw.data.clone()
    clean[6, 1] = T(0)
    plan.apply(clean, meta, ws)
    for r in 0..<Rows:
      if r != 6:
        doAssert sameRow(clean, serial, r), "NaN propagated to another row"

    for workers in [1, 2, 4]:
      let pool = newProcessPool(workers)
      output = raw.data.clone()
      pool.apply(plan, output, meta)
      doAssert sameBits(output, serial), "pooled in-place, " & $workers & " workers"
      output = zeros[T](Rows, Cols)
      doAssert allocsIn(pool.apply(plan, raw.data, output, meta)) == 0, "warmed pool allocated"
      doAssert sameBits(output, serial), "pooled source/destination, " & $workers & " workers"
  doAssert sameBits(raw.data, src), "out-of-place apply changed source bits"

proc order[T: SampleType]() =
  let raw = gather[T](4, 1201)
  let meta = initChunkMeta(raw.rows, Dt)
  let band = bandPassOp(Corners(f1: 5, f2: 10, f3: 75, f4: 95))
  let decon = deconOp(predictiveSpec(wpMinimum, 0, 16, timeMute(0), windowMs = 500))
  let gain = agcOp(300)
  let whiten = whitenOp(Band)
  var ws = initWorkspace()
  let pool = newProcessPool(2)
  for ops in [[band, whiten], [decon, whiten], [whiten, gain], [band, gain]]:
    let flow = initPipeline(ops)
    let plan = flow.compile(T, Dt, raw.cols)
    let first = initPipeline([ops[0]]).compile(T, Dt, raw.cols)
    let second = initPipeline([ops[1]]).compile(T, Dt, raw.cols)
    let margin = if ops[0].kind == opDecon: raw.cols
                 else: first.requiredMargin + second.requiredMargin
    doAssert flow.requiredMargin(Dt, raw.cols) == margin and plan.requiredMargin == margin
    ws.reserve(plan)
    var expected = raw.data.clone()
    first.apply(expected, meta, ws)
    second.apply(expected, meta, ws)
    var actual = raw.data.clone()
    plan.apply(actual, meta, ws)
    doAssert sameBits(actual, expected), "serial pipeline operation order " & $ops[0].kind
    pool.apply(plan, raw.data, actual, meta)
    doAssert sameBits(actual, expected), "pooled pipeline operation order " & $ops[0].kind
    if ops[1].kind == opAgc and ops[0].kind == opFilter:
      var baseline = raw.data.clone()
      let filter = initFilterPlan(T, band.filter.spec, Dt, raw.cols)
      filter.applyFilter(rowBlock(baseline), meta, ws)
      initAgcPlan(300, Dt, raw.cols).agc(rowBlock(baseline), meta, ws)
      doAssert sameBits(actual, baseline), "filter and gain without whitening changed bits"

proc impulseResponse() =
  var g = cmpGather[float64](0, [0.0], 2001, Dt)
  let b = rowBlock(g.data)
  b.row(0).addSpike(g.cols div 2)
  let flow = initPipeline([whitenOp(Band)])
  let plan = flow.compile(float64, Dt, g.cols)
  var ws = initWorkspace()
  ws.reserve(plan)
  plan.apply(g.data, initChunkMeta(g.rows, Dt), ws)
  let frequencies = [12.0, 40.0, 68.0, 100.0]
  var gain: array[4, float64]
  flow.appliedResponseInto(float64, Dt, g.cols, frequencies, gain, ws)
  for i, hz in frequencies:
    let db = b.row(0).level(0..<g.cols, int(hz))
    let expected = pow(10.0, db / 20) * float64(g.cols) / 2
    doAssert abs(gain[i] - expected) < 1e-8, "response differs from the whitened impulse"

proc contracts() =
  var flow = initPipeline([scaleOp(2), whitenOp(Band)])
  let readOnly = flow[0]
  refuses("no whitening parameters"): discard readOnly.whiten
  refuses("no whitening parameters"): flow[0].whiten.bands = 2
  flow[1].whiten.bands = 3
  let op = flow[1]
  doAssert op.kind == opWhiten and op.whiten.bands == 3
  privateAccess(WhitenPlan[float64])
  let epsilon = agcOp(500).agc.epsilon
  doAssert op.whiten.epsilon == epsilon and WhitenParams().epsilon == epsilon and
    initWhitenPlan(float64, Band, Dt, 2001).agc.epsilon == epsilon and
    initAgcPlan(500, Dt, 2001).epsilon == epsilon, "whitening and AGC share the default epsilon"
  let cal = calibrateOp(initCalibration())
  refuses("a calibration must come before"):
    discard initPipeline([op, cal]).compile(float32, Dt, 2001)
  doAssert initPipeline([cal, op]).compile(float32, Dt, 2001).amplitudeUnits == paRelative
  doAssert flow.compile(float32, Dt, 2001).amplitudeUnits == paRelative, "whitening units"
  for (bad, message) in [
      (whitenOp(Band, bands = 0), "at least one band"),
      (whitenOp(Corners(f1: 0, f2: 0, f3: 60, f4: 90)), "both a low cut and a high cut"),
      (whitenOp(Corners(f1: 5, f2: 10, f3: Inf, f4: Inf)), "both a low cut and a high cut"),
      (whitenOp(Corners(f1: 5, f2: 10, f3: 60, f4: 251)), "above Nyquist"),
      (whitenOp(Corners(f1: 5, f2: 60, f3: 10, f4: 80)),
        "needs f2 ≤ f3, got (f1: 5.0, f2: 60.0, f3: 10.0, f4: 80.0)"),
      (whitenOp(Corners(f1: 5, f2: 10, f3: 10, f4: 60)),
        "whitening in 6 bands needs f2 < f3, got 10.0 Hz for both"),
      (whitenOp(Corners(f1: 5, f2: 10, f3: 10.001, f4: 60)),
        "6 whitening bands are too many between f2 = 10.0 and f3 = 10.001 Hz"),
      (whitenOp(Corners(f1: 5, f2: 5.0001, f3: 60, f4: 80)), "impulse response is longer"),
      (whitenOp(Band, windowMs = 0.1), "under 3 samples"),
      (whitenOp(Band, epsilon = NaN), "epsilon must be finite and positive")]:
    let invalid = initPipeline([scaleOp(2), bad])
    refuses(message, "op 1 (opWhiten): "): discard invalid.compile(float32, Dt, 2001)
    refuses(message, "op 1 (opWhiten): "): discard invalid.requiredMargin(Dt)

  discard initWhitenPlan(float32, Corners(f1: 5, f2: 10, f3: 10, f4: 60), Dt, 2001, bands = 1)

  var raw = gather[float32](2, 20)
  let one = gather[float32](1, 20)
  let before = raw.data.clone()
  let b = rowBlock(raw.data)
  let plan = initWhitenPlan(float32, Band, Dt, 20)
  let short = initWhitenPlan(float32, Band, Dt, 19)
  var ws = initWorkspace()
  ws.reserve(plan)
  doAssertRaises ValueError: plan.whiten(rowBlock(one.data), initChunkMeta(raw.rows, Dt), ws)
  refuses("sample interval does not match"):
    plan.whiten(b, initChunkMeta(raw.rows, Dt + 1), ws)
  refuses("the whitening plan takes 19 samples"):
    short.whiten(b, initChunkMeta(raw.rows, Dt), ws)
  doAssert sameBits(raw.data, before), "standalone validation modified a sample"
  var empty = gather[float32](1, 20)
  empty.setLive(0, 0)
  var unused = initWorkspace()
  plan.whiten(rowBlock(empty.data), initChunkMeta(empty.rows, Dt), unused)

proc main*() =
  spectrum()
  partition()
  peakAndWindow[float32]()
  peakAndWindow[float64]()
  ends()
  quietZoom()
  applyPaths[float32]()
  applyPaths[float64]()
  order[float32]()
  order[float64]()
  impulseResponse()
  contracts()

when isMainModule: main()
