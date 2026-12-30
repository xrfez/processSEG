## Removing the model window, caller order, pair limits, liveness, polarity,
## edge, likeness or margin decisions changes the measured steps below.
## Bypassing argument checks, dropping residual terms or signed jumps, filtering
## just one pick, skipping the sort or allocating on reuse breaks the jump tests.
## With `>=` for `>` in `stepJumps`, the 12 ms jump was listed. With the lags cut to the
## samples at the end instead of refused, a true 20 ms step read `soOpposite` and a 24 ms one
## -16 ms. Cut at the start, a true -20 ms step read `soOpposite`.

import std/[assertions, math]
import processSEG
import processSEG/qc/breakstep
import utils/[allocs, synth]

const
  Cols = 401
  FirstSample = 20
  Bend = 30

type Scene[T] = object
  gather: SynthGather[T]
  model: seq[float64]
  picks: seq[FirstBreakPick]
  order: seq[int]
  mask: seq[bool]
  dt: float64

proc scene[T: SampleType](n = 60; dt = 2.0; bendMs = 0.0; noiseOnly = false): Scene[T] =
  result.gather = shotGather[T](0, endOn(n, 20, 100), Cols, dt)
  result.dt = dt
  let b = rowBlock(result.gather.data)
  for r in 0..<n:
    let onset = (130 + (r mod 30) * 3).float64 * dt
    let t0 = (15 + r mod 3).float64 * dt
    let time = onset + t0 + FirstSample.float64 * dt
    result.gather.keys[r].t0Ms = t0
    result.gather.numSamples[r] = Cols + FirstSample
    result.model.add time
    result.picks.add FirstBreakPick(timeMs: time, col: int(onset / dt), confidence: 0.9)
    result.order.add r
    result.mask.add true
    b.row(r).addNoise(if noiseOnly: 1.0 else: 0.001, 3200'i64 + r)
    if not noiseOnly:
      b.row(r).addOnset(dt, onset + (if r >= Bend: bendMs else: 0.0), 17, decayMs = 40)

proc measure[T: SampleType](s: Scene[T]; dst: var seq[WaveStep]; p = WaveStepParams(places: 1)) =
  let meta = initChunkMeta(s.gather.rows, s.dt, FirstSample)
  waveSteps(rowBlock(s.gather.data), meta, s.model, s.order, s.mask, p, dst)

proc sameBits(a, b: openArray[WaveStep]): bool =
  result = a.len == b.len
  for i in 0..<a.len:
    result = result and a[i].other == b[i].other and a[i].outcome == b[i].outcome and
      cast[uint64](a[i].stepMs) == cast[uint64](b[i].stepMs) and
      cast[uint64](a[i].likeness) == cast[uint64](b[i].likeness)

proc checkBend[T: SampleType](dt: float64) =
  let bendMs = if dt == 4.0: 8.0 else: 6.0
  let s = scene[T](dt = dt, bendMs = bendMs)
  var steps: seq[WaveStep]
  s.measure(steps)
  doAssert steps.len == s.order.len, "one slot per row"
  for r in 0..<steps.high:
    let step = steps[r]
    doAssert step.outcome == soStep and step.other == r + 1, "adjacent wave step at " & $r
    let expected = if r == Bend - 1: bendMs else: 0.0
    doAssert abs(step.stepMs - expected) <= 1, "only the bend steps at " & $r & ": " & $step
    doAssert step.likeness > 0.99 and step.likeness <= 1
  doAssert steps[^1].outcome == soNone and steps[^1].other == -1, "line end"

proc main*() =
  for dt in [1.0, 2.0, 4.0]:
    checkBend[float32](dt)
    checkBend[float64](dt)

  var steps: seq[WaveStep]
  var jumps: seq[StepJump]
  block pickedRun:
    var s = scene[float32](bendMs = 6)
    for r in Bend..<s.picks.len: s.picks[r].timeMs += 6
    s.measure(steps)
    stepJumps(s.picks, s.model, steps, minJumpMs = 1, dst = jumps)
    doAssert jumps.len == 0, "the pick residual step follows the wave"
    for r in 24..27: s.picks[r].timeMs += 20
    var after: seq[WaveStep]
    s.measure(after)
    doAssert sameBits(steps, after), "changing picks preserves every step bit"
    stepJumps(s.picks, s.model, steps, dst = jumps)
    doAssert jumps.len == 2, "only the ends of four picks moved together"
    for jump in jumps:
      doAssert (jump.first, jump.second, jump.jumpMs) in [(23, 24, 20.0), (27, 28, -20.0)],
        "pair and signed jump at the run end"
    s.picks[24].confidence = 0.49
    s.picks[27].confidence = NaN
    stepJumps(s.picks, s.model, steps, dst = jumps)
    doAssert jumps.len == 0, "both picks must be sure"

  block jumpRanking:
    let p = FirstBreakPick(confidence: 0.5)
    var picks = [p, p, p, p, p, p]
    for r, t in [0.0, 12, -4, 20, -10, 3]: picks[r].timeMs = t
    let model = [0.0, 0, 0, 0, 0, 0]
    let pairs = [WaveStep(other: 1, outcome: soStep, stepMs: 0, likeness: 0.9),
      WaveStep(other: 2, outcome: soStep, stepMs: 0),
      WaveStep(other: 3, outcome: soOpposite, stepMs: 0),
      WaveStep(other: 4, outcome: soStep, stepMs: 0),
      WaveStep(other: 5, outcome: soStep, stepMs: 0), WaveStep()]
    stepJumps(picks, model, pairs, dst = jumps)
    doAssert jumps.len == 3, "inclusive confidence, jumps over 12 ms, upright pairs only"
    for i, expected in [-30.0, -16, 13]:
      doAssert jumps[i].jumpMs == expected, "descending jump magnitude"
    picks[1].timeMs = 14
    stepJumps(picks, model, pairs, dst = jumps)
    doAssert jumps.len == 4 and jumps[2].jumpMs == 14 and jumps[2].likeness == 0.9,
      "14 ms is over the threshold"
    let allocated = allocsIn:
      stepJumps(picks, model, pairs, dst = jumps)
    doAssert allocated == 0, "ranking reuses output storage"
    picks[1].timeMs = Inf
    stepJumps(picks, model, pairs, dst = jumps)
    doAssert jumps.len == 2, "non-finite pick times give no jump"

  block polarity:
    let s = scene[float32](2)
    for v in rowBlock(s.gather.data).row(1).mitems: v = -v
    s.measure(steps)
    doAssert steps[0].outcome == soOpposite and steps[0].likeness > 0.99 and
      steps[0].stepMs.isNaN, "reversed wave agrees upside down"
    s.measure(steps, WaveStepParams(places: 1, margin: 1))
    doAssert steps[0].outcome == soUnsure, "ambiguous polarity at requested margin"

  block inconclusive:
    let noise = scene[float64](2, noiseOnly = true)
    noise.measure(steps, WaveStepParams(places: 1, margin: 0))
    doAssert steps[0].outcome == soUnsure, "unrelated noise has insufficient likeness"
    let s = scene[float32](bendMs = 32)
    s.measure(steps)
    doAssert steps[Bend - 1].outcome == soUnsure, "best fit at the search edge"
    let silent = scene[float32](2)
    for v in rowBlock(silent.gather.data).row(1).mitems: v = 0
    silent.measure(steps)
    doAssert steps[0].outcome == soUnsure, "zero energy cannot judge"

  block clippedSearch:
    # A live end or a block start that cuts the lags hides the true step, while the wave
    # one cycle or half a cycle away still fits within the lags that are left.
    proc pairOutcome(col, live: int; period, stepMs, overtone: float64): WaveStep =
      var s = scene[float32](2)
      s.gather.numSamples[1] = FirstSample + live
      let b = rowBlock(s.gather.data)
      for r in 0..1:
        let onset = float64(col) * s.dt + float64(r) * stepMs - 20
        for v in b.row(r).mitems: v = 0
        b.row(r).addOnset(s.dt, onset, 1000 / period, decayMs = 1000)
        b.row(r).addOnset(s.dt, onset, 2000 / period, amp = overtone, decayMs = 1000)
        s.model[r] = float64(col + FirstSample) * s.dt + s.gather.keys[r].t0Ms
      s.measure(steps)
      result = steps[0]
    for (period, stepMs, overtone) in [(50.0, 20.0, 0.0), (40.0, 24.0, 0.5)]:
      doAssert pairOutcome(130, Cols, period, stepMs, overtone).stepMs == stepMs
      doAssert pairOutcome(130, 185, period, stepMs, overtone).outcome == soUnsure,
        "lags cut at the end of the trace, true step " & $stepMs
    doAssert pairOutcome(30, Cols, 60, -20, 0).outcome == soUnsure,
      "lags cut at the start of the block"
    doAssert pairOutcome(130, 195, 50, 20, 0).stepMs == 20, "the lags just fit before the end"
    doAssert pairOutcome(40, Cols, 60, -20, 0).stepMs == -20, "the lags just fit at the start"

  block equalPolarityFits:
    let s = scene[float64](2)
    let b = rowBlock(s.gather.data)
    for r in 0..<2:
      for v in b.row(r).mitems: v = 0
    b.row(0).addSpike(130)
    b.row(1).addSpike(131)
    b.row(1).addSpike(135, -1)
    s.measure(steps, WaveStepParams(places: 1, minLikeness: 0.6, margin: 0))
    doAssert steps[0].outcome == soUnsure, "equal polarity fits are inconclusive at zero margin"

  block verySmallWave:
    let s = scene[float64](2)
    for r in 0..<2:
      for v in rowBlock(s.gather.data).row(r).mitems: v *= 1e-100
    s.measure(steps)
    doAssert steps[0].outcome == soStep, "normalization handles small nonzero energies"

  block underflowedEnergy:
    let s = scene[float64](2)
    let b = rowBlock(s.gather.data)
    for r in 0..<2:
      for v in b.row(r).mitems: v = 0
    b.row(0).addSpike(130, 1e-170)
    b.row(1).addSpike(133)
    s.measure(steps)
    doAssert steps[0].outcome == soUnsure, "underflowed energy gives no correlation"

  block modelRounding:
    var s = scene[float64](2)
    s.model[0] -= s.gather.keys[0].t0Ms
    s.gather.keys[0].t0Ms = NaN
    s.model[1] += 0.5
    s.measure(steps)
    doAssert steps[0].outcome == soStep and steps[0].stepMs == -0.5,
      "fractional model time and unknown trace start"

  block windowBounds:
    var s = scene[float32](2)
    s.measure(steps, WaveStepParams(places: 1, beforeMs: 1e200))
    doAssert steps[0].outcome == soNone, "oversized pre-model window has no pair"
    s.measure(steps, WaveStepParams(places: 1, afterMs: 1e200))
    doAssert steps[0].outcome == soNone, "oversized post-model window has no pair"
    s.model[0] = -20
    s.measure(steps)
    doAssert steps[0].outcome == soNone, "model window before the block has no pair"
    s.model[0] = 330
    s.model[1] = -20
    s.measure(steps)
    doAssert steps[0].outcome == soNone, "later model window before the block has no pair"

  block gatherOrders:
    var s = scene[float32](n = 8)
    let p = WaveStepParams()
    for order in [@[0, 1, 2, 3], @[3, 2, 1, 0], @[4, 0, 6, 2]]:
      s.order = order
      s.measure(steps, p)
      doAssert steps.len == 16
      doAssert steps[order[0] * 2].other == order[1] and
        steps[order[0] * 2 + 1].other == order[2], "receiver, shot and CMP caller orders"
      doAssert steps[order[^1] * 2].outcome == soNone, "last ordered row has no pair"
      for r in 0..<s.model.len:
        if r notin order: doAssert steps[r * 2].outcome == soNone, "omitted rows stay empty"
    s.order = @[-1, 0, 1, -1, -1, 3, 4, 5, 6, 7, -1]
    s.gather.keys[4].status = tsDead
    s.mask[5] = false
    s.measure(steps, p)
    doAssert steps[0].other == 1 and steps[1].other == -1 and
      steps[2].outcome == soNone, "no pair crosses a gap"
    doAssert steps[6].other == 6 and steps[7].other == 7, "skip dead and masked neighbours"
    doAssert steps[8].outcome == soNone and steps[10].outcome == soNone, "skip inactive sources"
    s.model[6] = NaN
    s.gather.numSamples[7] = FirstSample + 4
    s.order = @[3, 6, 7, 0]
    s.measure(steps, p)
    doAssert steps[6].outcome == soNone and steps[12].outcome == soNone, "missing model"
    doAssert steps[7].outcome == soNone and steps[14].outcome == soNone, "short live trace"
    s.order = @[]
    s.measure(steps, p)
    doAssert steps[0].other == -1, "reuse clears steps after an empty order"

  block storage:
    let large = scene[float32](n = 4000)
    let p = WaveStepParams()
    large.measure(steps, p)
    doAssert steps.len == 8000 and steps[7996].other == 3999 and steps[7997].other == -1,
      "four thousand rows"
    let allocated = allocsIn:
      large.measure(steps, p)
    doAssert allocated == 0, "second waveSteps call allocates nothing"

  block arguments:
    let s = scene[float32](2)
    let b = rowBlock(s.gather.data)
    let meta = initChunkMeta(s.gather.rows, s.dt, FirstSample)
    let p = WaveStepParams()
    doAssertRaises ValueError:
      waveSteps(b.sub(0..0), meta, [s.model[0]], [0], [true], p, steps)
    doAssertRaises ValueError:
      waveSteps(b, meta, [], s.order, s.mask, p, steps)
    doAssertRaises ValueError:
      waveSteps(b, meta, s.model, s.order, [], p, steps)
    for order in [@[-2], @[2], @[0, -1, 0]]:
      doAssertRaises ValueError:
        waveSteps(b, meta, s.model, order, s.mask, p, steps)
    for bad in [WaveStepParams(places: 0), WaveStepParams(places: high(int)),
        WaveStepParams(beforeMs: NaN), WaveStepParams(afterMs: 0), WaveStepParams(maxStepMs: Inf),
        WaveStepParams(minLikeness: -0.1), WaveStepParams(margin: 1.1)]:
      doAssertRaises ValueError:
        s.measure(steps, bad)
    doAssertRaises ValueError:
      stepJumps(s.picks, [], steps, dst = jumps)
    doAssertRaises ValueError:
      stepJumps(s.picks, s.model, [WaveStep()], dst = jumps)
    doAssertRaises ValueError:
      stepJumps(s.picks, s.model, [], dst = jumps)
    let blanks = [WaveStep(), WaveStep()]
    doAssertRaises ValueError:
      stepJumps(s.picks, s.model, blanks, minConfidence = NaN, dst = jumps)
    doAssertRaises ValueError:
      stepJumps(s.picks, s.model, blanks, minJumpMs = -1, dst = jumps)
    for partner in [-1, 2, 0]:
      let pairs = [WaveStep(other: partner, outcome: soStep), WaveStep()]
      doAssertRaises ValueError:
        stepJumps(s.picks, s.model, pairs, dst = jumps)

when isMainModule: main()
