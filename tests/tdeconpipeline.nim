## Predictive deconvolution through whole-trace processing flows on synthetic data.
## Seen fail before deconOp, and with the kind, margin, whole-trace, calibration
## and specification checks removed individually. Also failed with the step
## disabled, a shared operator, undersized scratch, reversed steps, and
## refused rows overwritten. `untouchedRows` failed with rows that are not live held
## to the block's length, and `invalidBlock` with an exact interval, with no check of
## the interval or of a live row's length, and with a message naming the row in the block.

import std/[assertions, math, strutils]
import processSEG
import parseSEG
import utils/[allocs, synth]

const
  Dt = 2.0
  Cols = 1800
  Rows = 99
  Failed = [2]

func spec(): DeconSpec =
  predictiveSpec(wpMinimum, 2, 14, timeMute(40), windowMs = 600)

func bits[T: SampleType](x: T): uint64 =
  when T is float32: uint64(cast[uint32](x))
  else: cast[uint64](x)

proc sameBits[T: SampleType](a, b: Tensor[T]): bool =
  for row in 0..<a.shape[0]:
    for col in 0..<a.shape[1]:
      if bits(a[row, col]) != bits(b[row, col]):
        return false
  result = true

proc gather[T: SampleType](rows: int; mixed = false): SynthGather[T] =
  result = cmpGather[T](0, newSeq[float64](rows), Cols, Dt)
  let b = rowBlock(result.data)
  for row in 0..<rows:
    b.row(row).addNoise(1, seed = 21 + row)
    b.row(row).addSinusoid(Dt, 20 + 3 * float64(row mod 31), amp = 2)
  if mixed:
    result.keys[0].status = tsDead
    result.keys[1].status = tsAuxiliary
    result.setLive(3, 30)
    result.setLive(6, Cols div 2)
    result.data[3, 30] = T(-0.0)
    for j in 0..<Cols:
      result.data[4, j] = T(-0.0)
    result.data[5, 30] = T(NaN)

template refuses(message: string; body: untyped) =
  try:
    body
    doAssert false, "missing ValueError for " & message
  except ValueError as e:
    doAssert message in e.msg, e.msg

proc matchesStandalone[T: SampleType]() =
  let raw = gather[T](Rows, mixed = true)
  let meta = initChunkMeta(raw.rows, Dt, failed = Failed)
  let original = raw.data.clone()
  let flow = initPipeline([deconOp(spec())])
  let plan = flow.compile(T, Dt, Cols)
  let decon = initDeconPlan(T, spec(), Dt, Cols)
  var ws = initWorkspace()
  ws.reserve(plan)
  var output = raw.data.clone()
  doAssert allocsIn(plan.apply(output, meta, ws)) == 0, "reserved serial apply allocated"
  var expected = raw.data.clone()
  decon.deconvolve(rowBlock(expected), meta, ws)
  doAssert not sameBits(original, expected), "standalone deconvolution changes live rows"
  doAssert sameBits(output, expected), "pipeline differs from deconvolve in place"
  doAssert sameBits(raw.data, original), "standalone changed its input copy's source"

  var ops: DeconOperators[T]
  decon.designInto(rowBlock(raw.data), meta, dsTrace, ops, ws)
  doAssert ops.evidence[0].reason == drNotLive
  doAssert ops.evidence[1].reason == drNotLive
  doAssert ops.evidence[2].reason == drNotLive
  doAssert ops.evidence[3].reason == drShortWindow
  doAssert ops.evidence[4].reason == drNoEnergy
  doAssert ops.evidence[5].reason == drNonFinite
  doAssert ops.evidence[6].reason == drDesigned
  var stored = raw.data.clone()
  ops.apply(rowBlock(stored), meta, ws)
  doAssert sameBits(stored, output), "per-row designInto and apply differ from the flow"

  for chunks in [1, 11, 32]:
    var first = 0
    while first < Rows:
      let span = first..<min(first + chunks, Rows)
      plan.apply(rowBlock(raw.data).sub(span), rowBlock(output).sub(span), meta.sub(span), ws)
      first += chunks
    doAssert sameBits(output, expected), "pipeline varies with the caller's row chunks"

  let src = rowBlock(raw.data)
  for workers in [1, 2, 4]:
    let pool = newProcessPool(workers)
    var dst = raw.data.clone()
    pool.apply(plan, rowBlock(dst), meta)
    doAssert sameBits(dst, expected), "pool differs in place with " & $workers & " workers"
    dst = zeros[T](Rows, Cols)
    doAssert allocsIn(pool.apply(plan, src, rowBlock(dst), meta)) == 0,
      "warmed pool apply allocated"
    doAssert sameBits(dst, expected), "pool differs out of place with " & $workers & " workers"
  doAssert sameBits(raw.data, original), "src to dst changed source samples"

proc order[T: SampleType]() =
  let raw = gather[T](9)
  let meta = initChunkMeta(raw.rows, Dt)
  let op = deconOp(spec())
  let decon = initDeconPlan(T, spec(), Dt, Cols)
  let gain = gainCurveOp(knotGain([GainKnot(tMs: 0, dB: 0), GainKnot(tMs: 500, dB: 18)]))
  let filter = bandPassOp(Corners(f1: 5, f2: 10, f3: 70, f4: 90))
  let geophone = geophoneOp([initGeophone(15, 0.7)],
    [1'u8, 0, 1, 1, 1, 1, 1, 0, 1], lowestHz = 5)
  var ws = initWorkspace()
  for other in [filter, gain, geophone, normalizeOp(normRms, perPanel)]:
    let one = initPipeline([other]).compile(T, Dt, Cols)
    let before = initPipeline([op, other]).compile(T, Dt, Cols)
    let after = initPipeline([other, op]).compile(T, Dt, Cols)
    ws.reserve(before)
    ws.reserve(after)
    var wantBefore = raw.data.clone()
    decon.deconvolve(rowBlock(wantBefore), meta, ws)
    one.apply(wantBefore, meta, ws)
    var wantAfter = raw.data.clone()
    one.apply(wantAfter, meta, ws)
    decon.deconvolve(rowBlock(wantAfter), meta, ws)
    doAssert not sameBits(wantBefore, wantAfter), $other.kind & " and deconvolution order"
    var actual = raw.data.clone()
    before.apply(actual, meta, ws)
    doAssert sameBits(actual, wantBefore), "decon before " & $other.kind
    let pool = newProcessPool(4)
    pool.apply(after, raw.data, actual, meta)
    doAssert sameBits(actual, wantAfter), "decon after " & $other.kind

  let plan = initPipeline([op]).compile(T, Dt, Cols)
  var want = raw.data.clone()
  var shifted = raw.data.clone()
  decon.deconvolve(rowBlock(want), meta, ws)
  for row in 0..<raw.len:
    rowBlock(want).row(row).timeShift(11)
    rowBlock(shifted).row(row).timeShift(11)
  var actual = raw.data.clone()
  plan.apply(actual, meta, ws)
  for row in 0..<raw.len:
    rowBlock(actual).row(row).timeShift(11)
  doAssert sameBits(actual, want), "decon before a standalone time shift"
  var expected = shifted.clone()
  decon.deconvolve(rowBlock(expected), meta, ws)
  plan.apply(shifted, meta, ws)
  doAssert sameBits(shifted, expected), "decon after a standalone time shift"
  doAssert not sameBits(actual, shifted), "time shift and deconvolution order"

proc refusedRows() =
  let raw = gather[float32](Rows, mixed = true)
  let meta = initChunkMeta(raw.rows, Dt, failed = Failed)
  let prefix = initPipeline([scaleOp(2)]).compile(float32, Dt, Cols)
  let plan = initPipeline([scaleOp(2), deconOp(spec())]).compile(float32, Dt, Cols)
  var ws = initWorkspace()
  ws.reserve(plan)
  var preceding = raw.data.clone()
  prefix.apply(preceding, meta, ws)
  let scaled = raw.data.clone()
  scale(rowBlock(scaled), meta, 2)
  doAssert sameBits(preceding, scaled), "plain scale flow differs from standalone scale"
  var dst = zeros[float32](Rows, Cols)
  plan.apply(raw.data, dst, meta, ws)
  doAssert bits(preceding[3, 0]) != bits(raw.data[3, 0]), "prefix should change short live row"
  for row in 0..5:
    for col in 0..<Cols:
      doAssert bits(dst[row, col]) == bits(preceding[row, col]), "refused row " & $row
  for col in Cols div 2..<Cols:
    doAssert bits(dst[6, col]) == bits(preceding[6, col]), "changed padding of a designed row"

proc untouchedRows[T: SampleType]() =
  # Dead, auxiliary and failed traces may be longer than the block.
  var raw = gather[T](Rows, mixed = true)
  let plan = initPipeline([scaleOp(2), deconOp(spec())]).compile(T, Dt, Cols)
  var ws = initWorkspace()
  ws.reserve(plan)
  var want = raw.data.clone()
  plan.apply(want, initChunkMeta(raw.rows, Dt, failed = Failed), ws)
  doAssert not sameBits(want, raw.data), "the flow changes the live rows"
  let pool = newProcessPool(4)
  for row in 0..2:
    let length = raw.numSamples[row]
    raw.numSamples[row] = Cols + 500
    let meta = initChunkMeta(raw.rows, Dt, failed = Failed)
    var actual = raw.data.clone()
    plan.apply(actual, meta, ws)
    doAssert sameBits(actual, want), "in place with a longer row " & $row
    actual = zeros[T](Rows, Cols)
    plan.apply(raw.data, actual, meta, ws)
    doAssert sameBits(actual, want), "src to dst with a longer row " & $row
    actual = raw.data.clone()
    pool.apply(plan, actual, meta)
    doAssert sameBits(actual, want), "pool in place with a longer row " & $row
    actual = zeros[T](Rows, Cols)
    pool.apply(plan, raw.data, actual, meta)
    doAssert sameBits(actual, want), "pool src to dst with a longer row " & $row
    raw.numSamples[row] = length

proc contracts() =
  var flow = initPipeline([scaleOp(2), deconOp(spec())])
  doAssert flow[1].kind == opDecon
  flow[1].decon.lengthMs = 18
  let op = flow[1]
  doAssert op.decon.lengthMs == 18
  let readOnly = flow[0]
  refuses("no deconvolution"): discard readOnly.decon
  refuses("no deconvolution"): flow[0].decon.lengthMs = 4

  refuses("positive record length"): discard flow.requiredMargin(Dt)
  refuses("positive record length"): discard flow.requiredMargin(Dt, recordSamples = -1)
  refuses("lengthMs must be"): discard flow.requiredMargin(Dt, recordSamples = 9)
  doAssert flow.requiredMargin(Dt, Cols) == Cols, "whole record margin before compile"
  doAssert flow.requiredMargin(Dt, Cols + 1) == Cols + 1
  doAssert decodeWindow(200..400, flow.requiredMargin(Dt, Cols), Cols) == 0..<Cols
  let band = bandPassOp(Corners(f1: 5, f2: 10, f3: 70, f4: 90))
  let mixed = initPipeline([band, op, agcOp(windowMs = 300), op])
  doAssert mixed.requiredMargin(Dt, Cols) == Cols, "decon replaces additive margins"
  doAssert mixed.compile(float32, Dt, Cols).requiredMargin == Cols, "compiled full margin"
  let plain = initPipeline([scaleOp(2)])
  doAssert plain.requiredMargin(Dt) == 0 and plain.requiredMargin(Dt, Cols) == 0
  let plainPlan = plain.compile(float32, Dt, Cols)
  doAssert plainPlan.requiredMargin == 0, "compiled margin without deconvolution"
  doAssert plainPlan.workspaceSize == WorkspaceSize()
  doAssert initPipeline([band]).requiredMargin(Dt, Cols) == band.filter.spec.impulseLength(Dt),
    "precompile filter margin without deconvolution"

  flow[1].decon.phase = wpZero
  refuses("op 1 (opDecon): spiking on zero-phase"):
    discard flow.compile(float32, Dt, Cols)
  flow[1].decon.phase = wpMinimum
  flow[1].decon.gapMs = 4
  refuses("op 1 (opDecon): deconvolution reach exceeds"):
    discard flow.compile(float32, Dt, 10)
  let cal = calibrateOp(initCalibration())
  refuses("a calibration must come before"):
    discard initPipeline([op, cal]).compile(float32, Dt, Cols)
  doAssert initPipeline([cal, op]).compile(float32, Dt, Cols).amplitudeUnits == paRelative
  var short = gather[float32](9).window(0, 30)
  for row in 0..<short.len:
    short.setLive(row, short.cols)
  let shortMeta = initChunkMeta(short.rows, Dt)
  let shortPlan = flow.compile(float32, Dt, short.cols)
  doAssert shortPlan.workspaceSize == WorkspaceSize(f32: short.cols), "short record scratch"
  var ws = initWorkspace()
  ws.reserve(shortPlan)
  let shortBefore = short.data.clone()
  var shortExpected = short.data.clone()
  plain.compile(float32, Dt, short.cols).apply(shortExpected, shortMeta, ws)
  doAssert allocsIn(shortPlan.apply(short.data, shortMeta, ws)) == 0
  doAssert not sameBits(shortBefore, shortExpected)
  doAssert sameBits(short.data, shortExpected), "whole record too short to design"

proc invalidBlock() =
  var raw = gather[float32](Rows)
  let flow = initPipeline([scaleOp(2), deconOp(spec())])
  let pool = newProcessPool(4)
  let plan = flow.compile(float32, Dt, Cols)
  var ws = initWorkspace()
  ws.reserve(plan)
  template unchanged(p, meta: untyped; input: Tensor[float32]; message: string) =
    block:
      var samples = input.clone()
      let snapshot = input.clone()
      var dst = zeros[float32](input.shape[0], input.shape[1])
      let before = dst.clone()
      refuses(message): p.apply(samples, meta, ws)
      refuses(message): p.apply(samples, dst, meta, ws)
      refuses(message): pool.apply(p, samples, meta)
      refuses(message): pool.apply(p, samples, dst, meta)
      doAssert sameBits(samples, snapshot), "preflight changed source or in-place samples"
      doAssert sameBits(dst, before), "preflight changed destination samples"

  let window = raw.window(0, Cols div 2)
  let head = initChunkMeta(window.rows, Dt)
  unchanged(plan, head, window.data, "whole traces")
  let windowPlan = flow.compile(float32, Dt, window.cols, recordSamples = Cols)
  doAssert windowPlan.requiredMargin == Cols
  unchanged(windowPlan, head, window.data, "whole traces")
  let shortRows = cmpGather[float32](0, [0.0], window.cols, Dt)
  let shortHeaders = initChunkMeta(shortRows.rows, Dt)
  unchanged(plan, shortHeaders, shortRows.data, "whole traces")
  let displaced = initChunkMeta(raw.rows, Dt, firstSample = 1)
  unchanged(plan, displaced, raw.data, "whole traces")
  let otherInterval = initChunkMeta(raw.rows, Dt + 1e-6)
  unchanged(plan, otherInterval, raw.data, "the rows have")
  var want = raw.data.clone()
  plan.apply(want, initChunkMeta(raw.rows, Dt), ws)
  let lastBits = initChunkMeta(raw.rows, Dt + 1e-10)
  var actual = raw.data.clone()
  plan.apply(actual, lastBits, ws)
  doAssert sameBits(actual, want), "an interval equal but for its last bits"
  pool.apply(plan, raw.data, actual, lastBits)
  doAssert sameBits(actual, want), "pool with an interval equal but for its last bits"
  raw.numSamples[^1] = Cols + 1
  let truncated = initChunkMeta(raw.rows, Dt)
  unchanged(plan, truncated, raw.data, "whole traces: trace 98 has 1801 samples, the block 1800")
  let tail = 90..<Rows
  refuses("whole traces: trace 98 has 1801 samples, the block 1800"):
    plan.apply(rowBlock(raw.data).sub(tail), truncated.sub(tail), ws)
  let plain = initPipeline([scaleOp(2)]).compile(float32, Dt, Cols)
  var zoom = window.data.clone()
  plain.apply(zoom, head, ws)
  doAssert not sameBits(zoom, window.data), "a flow without deconvolution takes a window"

proc impulseResponse() =
  const Hz = 25.0
  let filter = bandPassOp(Corners(f1: 5, f2: 10, f3: 70, f4: 90), trend = trNone)
  let spec = predictiveSpec(wpMinimum, 2, 14, timeMute(0))
  let flow = initPipeline([filter, deconOp(spec)])
  var ws = initWorkspace()
  var gain: array[1, float64]
  flow.appliedResponseInto(float64, Dt, Cols, [Hz], gain, ws)

  var data = cmpGather[float64](0, [0.0], Cols, Dt)
  let b = rowBlock(data.data)
  b.row(0).addSpike(Cols div 2)
  let meta = initChunkMeta(data.rows, Dt)
  let prefix = initPipeline([filter]).compile(float64, Dt, Cols)
  ws.reserve(prefix)
  prefix.apply(b, meta, ws)
  let filtered = data.data.clone()
  initDeconPlan(float64, spec, Dt, Cols).deconvolve(b, meta, ws)
  doAssert not sameBits(data.data, filtered), "the filtered impulse should deconvolve"
  var re, im: float64
  for j, sample in b.row(0):
    let phase = 2 * PI * Hz * float64(j) * Dt / 1000
    re += sample * cos(phase)
    im += sample * sin(phase)
  doAssert abs(gain[0] - hypot(re, im)) < 1e-12, "the flow response missed deconvolution"

proc main*() =
  contracts()
  invalidBlock()
  matchesStandalone[float32]()
  matchesStandalone[float64]()
  order[float32]()
  order[float64]()
  refusedRows()
  untouchedRows[float32]()
  untouchedRows[float64]()
  impulseResponse()

when isMainModule: main()
