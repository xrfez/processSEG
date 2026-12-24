## Geophone response and restoration on synthetic traces.
## Seen fail with unity response, disabled correction, stale padding, and no row dispatch;
## with rules missing for some rows skipped instead of refused; and with the
## accelerometer types narrowed to 6.

import std/[assertions, complex, math, os, strutils]
import processSEG
import utils/[allocs, demo, synth]

const
  NaturalHz = 15.0
  Damping = 0.70

func model(hz: float64): Complex64 =
  let r = hz / NaturalHz
  complex(-r * r, 0.0) / complex(1 - r * r, 2 * Damping * r)

proc recorded(x: openArray[float64], dtMs: float64): seq[float64] =
  # Put the synthetic velocity trace through the independent analytic H.
  let n = nextFastLen(2 * x.len)
  let fft = initFftPlan(float64, n)
  var ws = initWorkspace()
  ws.reserve(fft.workspaceSize(batched = false))
  var padded = newSeq[float64](n)
  var re = newSeq[float64](fft.bins)
  var im = newSeq[float64](fft.bins)
  for i, v in x: padded[i] = v
  fft.forward(padded, re, im, ws)
  for k in 0 ..< fft.bins:
    let v = complex(re[k], im[k]) * model(float64(k) * 1000 / (dtMs * float64(n)))
    re[k] = v.re
    im[k] = v.im
  fft.inverse(re, im, padded, ws)
  padded.setLen(x.len)
  result = padded

proc checkSweep(lowestHz, topHz: float64, after: bool) =
  const
    DtMs = 2.0
    Count = 12500
    Arrival = 2000
  let pilot = generatePilot(linearSweep(lowestHz, topHz, 12000, DtMs,
    taper = initSweepTaper(700, 500)))
  var velocity = newSeq[float64](Count)
  for i, v in pilot.samples: velocity[i + Arrival] = v
  var x = recorded(velocity, DtMs)
  let corr = initCorrelationPlan(float64, pilot, DtMs, Count)
  let plan = initGeophonePlan(float64, initGeophone(NaturalHz, Damping), DtMs,
    (if after: corr.outSamples else: Count), lowestHz, limitDb = Inf)
  var ws = initWorkspace()
  ws.reserve(max(corr.workspaceSize, plan.workspaceSize))
  var y = newSeq[float64](corr.outSamples)
  if after:
    corr.correlateInto(x, y, ws)
    plan.applyGeophone(y, ws)
  else:
    plan.applyGeophone(x, ws)
    corr.correlateInto(x, y, ws)
  var peak = 0
  for i, v in y:
    if abs(v) > abs(y[peak]): peak = i
  let name = $(lowestHz, topHz, after)
  doAssert peak == Arrival, "restored sweep peak time " & name & ": " & $peak
  let lower = if lowestHz == 2: 0.995 else: 0.99
  doAssert y[peak] >= lower and y[peak] < 1.005,
    "restored sweep peak and sign " & name & ": " & $y[peak]

proc toneGain(lowestHz, hz, limitDb: float64): Complex64 =
  const DtMs = 2.0
  const N = 8000
  let omega = 2 * PI * hz * DtMs / 1000
  var x = newSeq[float64](N)
  for i in 0 ..< N: x[i] = cos(omega * float64(i))
  let plan = initGeophonePlan(float64, initGeophone(NaturalHz, Damping),
    DtMs, N, lowestHz, limitDb)
  var ws = initWorkspace()
  ws.reserve(plan)
  plan.applyGeophone(x, ws)
  for i in 2000 ..< 6000:
    let phase = omega * float64(i)
    result += complex(cos(phase), -sin(phase)) * (x[i] / 2000)

template rejects(phrase: string, body: untyped) =
  block:
    var reason = ""
    try:
      body
    except ValueError as e:
      reason = e.msg
    doAssert phrase in reason, "expected ValueError mentioning " & phrase & ", got " & reason

proc sameBits(a, b: float32): bool =
  cast[uint32](a) == cast[uint32](b)

proc checkPipeline() =
  const
    DtMs = 2.0
    N = 1001
    Rows = 145
  let sensors = [initGeophone(15, 0.7), initGeophone(10, 0.2)]
  var raw = cmpGather[float32](0, newSeq[float64](Rows), N, dtMs = DtMs)
  var rule: array[Rows, uint8]
  for row in 0 ..< Rows:
    for col in 0 ..< N:
      raw.data[row, col] = float32(3 + sin(0.025 * float64(col) + float64(row)))
    rule[row] = uint8(row mod 3)
  raw.keys[1].status = tsAuxiliary
  raw.keys[4].sensorType = 1
  raw.keys[7].sensorType = 6
  raw.keys[10].status = tsDead
  raw.keys[13].traceCode = 11
  raw.keys[25].sensorType = 9
  raw.setLive(19, 521)
  raw.setLive(22, 0)
  let failed = [16]
  for r in [0, 1, 4, 7, 10, 13, 16, 25, Rows - 1]:
    raw.data[r, 0] = cast[float32](0x7fc01001'u32)
    raw.data[r, 1] = -0.0'f32
  let meta = initChunkMeta(raw.rows, DtMs, failed = failed)
  var flow = initPipeline([geophoneOp(sensors, rule, 2)])
  doAssert flow[0].kind == opGeophone
  flow[0].geophone.limitDb = 20
  let plan = flow.compile(float32, DtMs, N)
  let first = initGeophonePlan(float32, sensors[0], DtMs, N, 2, 20)
  let second = initGeophonePlan(float32, sensors[1], DtMs, N, 2, 20)
  doAssert flow.requiredMargin(DtMs) == first.requiredMargin, "geophone margin before compile"
  doAssert plan.requiredMargin == first.requiredMargin, "geophone margin after compile"
  var ws = initWorkspace()
  ws.reserve(plan)
  var expected = raw.data.clone()
  let reference = rowBlock(expected)
  for r in 0 ..< rule.len:
    if r notin [1, 4, 7, 10, 13, 16, 25]:
      let n = meta.liveSamples(r, N)
      case rule[r]
      of 1: first.applyGeophone(reference.row(r, n), ws)
      of 2: second.applyGeophone(reference.row(r, n), ws)
      else: discard
  doAssert abs(expected[2, 500] - raw.data[2, 500]) > 0.1, "reference row is corrected"

  var serial = zeros[float32](Rows, N)
  doAssert allocsIn(plan.apply(raw.data, serial, meta, ws)) == 0, "mixed pipeline allocated"
  for r in 0 ..< Rows:
    for j in 0 ..< N:
      doAssert sameBits(serial[r, j], expected[r, j]), "mixed row " & $r & ", sample " & $j

  let pool = newProcessPool(4)
  var parallel = raw.data.clone()
  pool.apply(plan, parallel, meta)
  for r in 0 ..< Rows:
    for j in 0 ..< N:
      doAssert sameBits(parallel[r, j], expected[r, j]), "pool row " & $r & ", sample " & $j

  let span = 67 .. 73
  let inPlace = rowBlock(raw.data).sub(span)
  plan.apply(inPlace, meta.sub(span), ws)
  for r in span:
    for j in 0 ..< N:
      doAssert sameBits(raw.data[r, j], expected[r, j]), "subset uses source trace index"

  var file = openSeismic(demoDir() / "survey.sgy", keys = true)
  defer: file.close()
  let selection = [5, 0, 2]
  let selectedMeta = initChunkMeta(rowsOf(file, selection), DtMs)
  var selected = zeros[float32](selection.len, N)
  for row, trace in selection:
    for j in 0 ..< N: selected[int(row), j] = raw.data[trace, j]
  plan.apply(selected, selectedMeta, ws)
  for row, trace in selection:
    for j in 0 ..< N:
      doAssert sameBits(selected[int(row), j], expected[trace, j]), "reordered source trace index"

  let hz = [5.0]
  var gain = [0.0]
  appliedResponseInto(flow, float32, DtMs, N, hz, gain, ws)
  doAssert abs(gain[0] - 1) < 1e-10, "response skips trace 0 with rule 0"
  let responseFlow = initPipeline([geophoneOp(sensors, [1'u8], 2)])
  appliedResponseInto(responseFlow, float32, DtMs, N, hz, gain, ws)
  doAssert gain[0] > 2, "response uses trace 0's correction"

  let empty = initPipeline([geophoneOp([], [], 2)])
  doAssert empty.requiredMargin(DtMs) == 0, "no margin without geophones"
  let noPlan = empty.compile(float32, DtMs, N)
  doAssert noPlan.requiredMargin == 0

  var bad = geophoneOp(sensors, [3'u8], 2)
  rejects("geophone rule 3 for trace 0"):
    discard initPipeline([bad]).compile(float32, DtMs, N)
  bad = demeanOp()
  rejects("geophone correction"): discard bad.geophone
  let ordinary = demeanOp()
  rejects("geophone correction"): discard ordinary.geophone

proc checkRuleList() =
  # The list covers every row, whatever way the plan is applied. The demean
  # ahead of the correction shows a refusal that comes too late.
  const
    DtMs = 2.0
    N = 101
    Rows = 6
  let sensors = [initGeophone(15, 0.7)]
  var raw = cmpGather[float32](0, newSeq[float64](Rows), N, dtMs = DtMs)
  for row in 0 ..< Rows:
    for col in 0 ..< N:
      raw.data[row, col] = float32(3 + sin(0.1 * float64(col) + float64(row)))
  let meta = initChunkMeta(raw.rows, DtMs)

  proc flowOf(rules: openArray[uint8]): Pipeline =
    initPipeline([demeanOp(), geophoneOp(sensors, rules, 5)])

  proc planOf(rules: openArray[uint8]): PipelinePlan[float32] =
    flowOf(rules).compile(float32, DtMs, N)

  let short = planOf([1'u8, 1, 1])
  var ws = initWorkspace()
  ws.reserve(short)
  let pool = newProcessPool(2)
  var x = raw.data.clone()
  var dst = zeros[float32](Rows, N)

  template refuses(where, phrase: string, body: untyped) =
    block:
      rejects(phrase):
        body
      for r in 0 ..< Rows:
        for j in 0 ..< N:
          doAssert sameBits(x[r, j], raw.data[r, j]), where & " changed row " & $r
          doAssert sameBits(dst[r, j], 0), where & " wrote row " & $r

  const Uncovered = "row 3 is trace 3, past the end of the geophone op's list of 3 rules"
  refuses("checkApply", Uncovered): short.checkApply(rowBlock(x), rowBlock(dst), meta)
  refuses("block", Uncovered): short.apply(rowBlock(x), meta, ws)
  refuses("block to block", Uncovered): short.apply(rowBlock(x), rowBlock(dst), meta, ws)
  refuses("tensor", Uncovered): short.apply(x, meta, ws)
  refuses("tensor to tensor", Uncovered): short.apply(x, dst, meta, ws)
  refuses("pool block", Uncovered): pool.apply(short, rowBlock(x), meta)
  refuses("pool block to block", Uncovered): pool.apply(short, rowBlock(x), rowBlock(dst), meta)
  refuses("pool tensor", Uncovered): pool.apply(short, x, meta)
  refuses("pool tensor to tensor", Uncovered): pool.apply(short, x, dst, meta)
  let none = planOf([])
  refuses("empty list", "row 0 is trace 0, past the end of the geophone op's list of 0 rules"):
    none.apply(x, meta, ws)
  let span = 2 .. 4
  refuses("slice", "row 1 is trace 3"):
    short.apply(rowBlock(x).sub(span), meta.sub(span), ws)
  raw.keys[3].status = tsDead
  raw.keys[4].status = tsAuxiliary
  raw.keys[5].sensorType = 1
  refuses("dead row", Uncovered): short.apply(x, initChunkMeta(raw.rows, DtMs), ws)

  var file = openSeismic(demoDir() / "survey.sgy", keys = true)
  defer: file.close()
  let picked = initChunkMeta(rowsOf(file, [0, 5, 2]), DtMs)
  let head = rowBlock(x).sub(0 .. 2)
  refuses("picked order", "row 1 is trace 5"): short.apply(head, picked, ws)

  let hz = [10.0]
  var gain = [0.0]
  rejects("row 0 is trace 0"):
    appliedResponseInto(flowOf([]), float32, DtMs, N, hz, gain, ws)
  none.apply(rowBlock(x).sub(0 .. -1), meta.sub(0 .. -1), ws) # no rows, nothing to cover
  doAssertRaises AssertionDefect:
    short.runPart(RowBlock[float32](), rowBlock(x).sub(3 .. 5), meta.sub(3 .. 5), 0, NaN, ws)

  short.apply(head, meta.sub(0 .. 2), ws)
  var long = raw.data.clone()
  planOf([1'u8, 1, 1, 0, 0, 0, 1, 1]).apply(rowBlock(long).sub(0 .. 2), meta.sub(0 .. 2), ws)
  for r in 0 .. 2:
    doAssert abs(long[r, 50] - raw.data[r, 50]) > 0.1, "a covered row is corrected"
    for j in 0 ..< N:
      doAssert sameBits(x[r, j], long[r, j]), "a list longer than the rows"

proc main*() =
  let g = initGeophone(NaturalHz, Damping)
  block responseFormula:
    for hz in [2.0, 5, 15, 30]:
      let want = model(hz)
      let got = g.response(hz)
      doAssert abs(got.gain - abs(want)) < 1e-12, "velocity gain at " & $hz
      doAssert abs(got.phaseRad - phase(want)) < 1e-12, "velocity phase at " & $hz
      doAssert abs(g.correctionLiftDb(hz, 2, Inf) + 20 * log10(abs(want))) < 1e-12,
        "live lift at " & $hz
    doAssert g.response(0).gain == 0 and g.response(0).phaseRad == PI
    doAssert abs(initGeophone(15, 0.2).response(15).gain - 2.5) < 1e-12
    doAssert abs(initGeophone(15, 2).response(15).gain - 0.25) < 1e-12
  block cutAndLimit:
    doAssert g.correctionLiftDb(0, 2, Inf) == -Inf
    doAssert g.correctionLiftDb(1, 2, Inf) == -Inf
    doAssert abs(toneGain(4, 1, Inf)) < 0.002, "below half the cutoff"
    let half = toneGain(4, 3, Inf)
    doAssert abs(half * model(3) - complex(0.5, 0.0)) < 0.002, "sin-squared transition"
    for limit in [0.0, 20, 40, Inf]:
      let got = toneGain(2, 2, limit)
      let want = min(pow(10.0, limit / 20), 1 / abs(model(2)))
      doAssert abs(abs(got) / want - 1) < 0.005, "applied correction limit " & $limit
      doAssert abs(phase(got) + phase(model(2))) < 0.005, "phase under limit " & $limit
      doAssert abs(g.correctionLiftDb(2, 2, limit) - 20 * log10(want)) < 1e-12,
        "live lift limit " & $limit
    doAssert abs(abs(toneGain(1, 1, 40)) / 100 - 1) < 0.005, "40 dB cap at 1 Hz"
    doAssert abs(g.correctionLiftDb(1, 1, 40) - 40) < 1e-12, "live 40 dB cap"
    doAssert abs(toneGain(15, 15, Inf) * model(15) - complex(1.0, 0.0)) < 0.004,
      "cutoff at resonance"
    doAssert abs(toneGain(20, 20, Inf) * model(20) - complex(1.0, 0.0)) < 0.004,
      "cutoff above resonance"
  block sweepCorrelation:
    for after in [false, true]:
      checkSweep(2, 80, after)
      checkSweep(1, 11, after)
  block tracesAndWorkspace:
    let plan = initGeophonePlan(float32, g, 1.25, 173, 0.05)
    doAssert plan.requiredMargin == 38400 and plan.marginMs == 48000, "margin at low cutoff"
    var ws = initWorkspace()
    ws.reserve(plan)
    var previous: array[173, float32]
    previous[87] = 1
    plan.applyGeophone(previous, ws)
    var x: array[173, float32]
    doAssert allocsIn(plan.applyGeophone(x, ws)) == 0, "restoration allocated"
    for v in x: doAssert v == 0, "zero trace"
    var short = [10.0'f32]
    plan.applyGeophone(short, ws)
    doAssert short == [0.0'f32], "one sample is entirely trend"
    var empty: array[0, float32]
    plan.applyGeophone(empty, ws)
    let highCutoff = initGeophonePlan(float32, initGeophone(15, 2), 5, 131, 99.9)
    ws.reserve(highCutoff)
    for i in 0 ..< 131: x[i] = (if i mod 2 == 0: 1.0'f32 else: -1.0'f32)
    highCutoff.applyGeophone(x.toOpenArray(0, 130), ws)
    doAssert abs(x[65]) > 0.5, "cutoff near Nyquist"
    for bad in [NaN, Inf, -Inf]:
      x[40] = float32(bad)
      highCutoff.applyGeophone(x.toOpenArray(0, 130), ws)
      for i in 0 ..< 131: doAssert x[i].isNaN, "nonfinite sample affects its row"
    var plain, sloped: array[512, float64]
    let p = initGeophonePlan(float64, g, 4, plain.len, 5)
    ws.reserve(p)
    for i in 0 ..< plain.len:
      plain[i] = cos(float64(i) * 0.2)
      sloped[i] = plain[i] + 12 + 0.04 * float64(i)
    p.applyGeophone(sloped, ws)
    p.applyGeophone(plain, ws)
    for i in 0 ..< plain.len:
      doAssert abs(sloped[i] - plain[i]) < 1e-10, "remove offset and slope before padding"
  block validation:
    rejects("natural frequency"): discard initGeophone(NaN, 0.7)
    rejects("0.70 for 70%"): discard initGeophone(15, 70)
    rejects("damping"): discard initGeophone(15, 0)
    rejects("initGeophone"): discard default(Geophone).response(2)
    rejects("finite and nonnegative"): discard g.response(-1)
    rejects("lowest frequency"): discard g.correctionLiftDb(2, 0)
    rejects("lift limit"): discard g.correctionLiftDb(2, 2, NaN)
    rejects("sample interval"): discard initGeophonePlan(float32, g, 0, 10, 2)
    rejects("above Nyquist"): discard initGeophonePlan(float32, g, 4, 10, 126)
    rejects("trace length"): discard initGeophonePlan(float32, g, 4, 0, 2)
    rejects("zero padding"): discard initGeophonePlan(float32, g, 4, 10, 1e-100)
    rejects("gain overflows"): discard initGeophonePlan(float32, initGeophone(1e40, 0.7),
      4, 10, 2, Inf)
    var ws = initWorkspace()
    var x = [1.0'f32, 0]
    doAssertRaises AssertionDefect:
      var empty: array[0, float32]
      default(GeophonePlan[float32]).applyGeophone(empty, ws)
    let p = initGeophonePlan(float32, g, 4, 1, 2)
    ws.reserve(p)
    doAssertRaises AssertionDefect:
      p.applyGeophone(x, ws)

  checkPipeline()
  checkRuleList()

when isMainModule: main()
