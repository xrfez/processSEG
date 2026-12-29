## Synthetic cycle checks. Clearing verdicts, bypassing the shape, order,
## parameter, live-window and neighbour checks, skipping run assembly, dropping
## polarity or timing decisions, and allocating on reuse break these tests.
## So do rounding the near lag up, leaving the found lag in the residual, keeping
## every shift, one sweep, shifts not centred, no margin or near limit on an upside
## down wave, the line's median for the local one, an unknown trace start left NaN,
## and a run that goes on past a trace that cannot be judged.
## Removing the half-period sweep cap leaves 27 right picks unjudged where arrivals
## cross, against 7 with the cap. Using zero lag when the picks' stack has no period
## loses the verdicts.
## Skipping confirmation or reusing wide windows names right picks and a 15-pick jump.
## Confirming at reach 4 can erase a verdict. Erasing every candidate loses genuine
## swaps, and applying confirmation to other verdicts erases late ones.

import std/[assertions, math]
import processSEG
import utils/[allocs, synth]

const
  Dt = 2.0
  Cols = 240
  T0 = 120.0
  FirstSample = 50
  HalfCycle = 18.0

type Scene[T] = object
  dt: float64
  samples: Tensor[T]
  keys: seq[TraceKeys]
  counts, order: seq[int]
  picks: seq[FirstBreakPick]
  model: seq[float64]
  mask: seq[bool]

proc scene[T: SampleType](n = 60; shifted = 0.0; delayed = 0.0; dt = Dt): Scene[T] =
  result.dt = dt
  result.samples = zeros[T](n, Cols)
  let b = rowBlock(result.samples)
  for r in 0..<n:
    let onset = 140.0 + dt * float64(r)
    let origin = T0 + dt * FirstSample.float64
    let affected = r in 26..29
    var keys = stationKeys(0, 100 + 20 * r.float64, 0, 0, dt)
    keys.t0Ms = T0
    result.keys.add keys
    result.counts.add Cols + FirstSample
    result.order.add r
    result.mask.add true
    result.model.add origin + onset
    let time = onset + (if affected: shifted + delayed else: 0.0)
    result.picks.add FirstBreakPick(timeMs: origin + time, col: int(time / dt),
      confidence: 0.9, snrDb: 24)
    b.row(r).addOnset(dt, onset + (if affected: delayed else: 0.0), 27, decayMs = 65)

proc addCrossing(s: Scene[float32]; slope, amp: float64) =
  let b = rowBlock(s.samples)
  for r in s.order:
    let onset = float64(s.picks[r].col) * Dt
    b.row(r).addOnset(Dt, onset + slope * float64(r), 27, amp = amp, decayMs = 65)

proc shiftPick[T: SampleType](s: var Scene[T]; r: int; ms = HalfCycle) =
  s.picks[r].timeMs += ms
  s.picks[r].col += int(ms / s.dt)

proc check[T: SampleType](s: Scene[T]; dst: var CycleCheck; params = CycleParams()) =
  let meta = initChunkMeta(rowsOf(s.keys, s.counts), s.dt, FirstSample)
  checkCycles(rowBlock(s.samples), meta, s.picks, s.model, s.order, s.mask, params, dst)

proc sameBits(a, b: openArray[FirstBreakPick]): bool =
  result = a.len == b.len
  for i in 0..<a.len:
    result = result and a[i].col == b[i].col and
      cast[uint64](a[i].timeMs) == cast[uint64](b[i].timeMs) and
      cast[uint64](a[i].snrDb) == cast[uint64](b[i].snrDb) and
      cast[uint64](a[i].confidence) == cast[uint64](b[i].confidence)

proc main*() =
  var dst: CycleCheck
  block clean:
    let s = scene[float32]()
    s.check(dst)
    doAssert dst.verdict.len == 60 and dst.runs.len == 0, "clean record dimensions"
    for v in dst.verdict: doAssert v == cvSame, "clean record is cvSame"
    doAssert abs(dst.periodMs - 1000 / 27) < 6, "stack period"

  block crossingArrival:
    let s = scene[float32]()
    s.addCrossing(1, 1.5)
    s.check(dst)
    var other, unsure = 0
    for v in dst.verdict:
      if v == cvOther: inc other
      elif v == cvUnsure: inc unsure
    # Ties near the limit may move a count by one or two, so the bounds leave room.
    doAssert other <= 5, "crossing arrival names " & $other & " right picks"
    doAssert unsure <= 14, "crossing arrival leaves " & $unsure & " right picks unjudged"

  block crossingConfirmation:
    let s = scene[float32]()
    s.addCrossing(1.5, 1.2)
    let meta = initChunkMeta(rowsOf(s.keys, s.counts), Dt, FirstSample)
    checkCycles(s.samples, meta, s.picks, s.model, s.order, s.mask, CycleParams(reach: 5), dst)
    doAssert dst.periodMs == 36, "period of the five-place check"
    for r in 12..14: doAssert dst.verdict[r] == cvSame, "near neighbours agree with the pick"
    s.check(dst)
    doAssert dst.periodMs == 38, "confirmation keeps the wide period"
    for r in 12..14:
      doAssert dst.verdict[r] == cvUnsure, "crossing disagreement at right pick " & $r
    for run in dst.runs:
      doAssert run.verdict != cvOther or run.last < 12 or run.first > 14,
        "a run cannot include retracted verdicts"

  block longSwap:
    var s = scene[float32]()
    for r in 23..37: s.shiftPick(r)
    s.check(dst)
    var unsure = 0
    for r in 23..37:
      doAssert dst.verdict[r] != cvSame, "a group that jumped cannot read same"
      if dst.verdict[r] == cvUnsure: inc unsure
    doAssert unsure >= 12, "most of a 15-pick jump cannot be judged"

  block shortReach:
    var s = scene[float32](23)
    for r in 6..11: s.shiftPick(r)
    s.shiftPick(16)
    s.check(dst, CycleParams(reach: 5))
    doAssert dst.verdict[11] == cvUnsure, "five places give a different verdict"
    s.check(dst, CycleParams(reach: 4))
    doAssert dst.verdict[11] == cvOther, "a four-place check is final"

  block singleSwapWithLate:
    var s = scene[float64](delayed = 30)
    s.shiftPick(42)
    let meta = initChunkMeta(rowsOf(s.keys, s.counts), Dt, FirstSample)
    let params = CycleParams(reach: high(int))
    checkCycles(s.samples, meta, s.picks, s.model, s.order, s.mask, params, dst)
    doAssert dst.verdict[42] in {cvOther, cvOpposite}, "an isolated swap is detected"
    for r in 26..29: doAssert dst.verdict[r] == cvLate, "confirmation keeps late verdicts"
    let period = dst.periodMs
    checkCycles(s.samples, meta, s.picks, [], s.order, s.mask, params, dst)
    doAssert dst.verdict[42] in {cvOther, cvOpposite} and dst.periodMs == period,
      "an empty model keeps the swap and wide period"
    for r in 26..29: doAssert dst.verdict[r] == cvSame, "no model gives agreement"

  block noPeriodAtPicks:
    var s = scene[float32]()
    s.samples = zeros[float32](s.order.len, Cols)
    let b = rowBlock(s.samples)
    for r in s.order:
      let onset = float64(s.picks[r].col) * Dt
      b.row(r).addOnset(Dt, onset, 20, decayMs = 65)
      let shift = [0, 20, 0, -20][r mod 4]
      s.picks[r].timeMs += float64(shift)
      s.picks[r].col += shift div int(Dt)
    s.check(dst)
    var counts: array[CycleVerdict, int]
    for v in dst.verdict: inc counts[v]
    doAssert counts[cvSame] == 30 and counts[cvOther] == 27 and counts[cvUnsure] == 3,
      "at-picks stack without a period needs full sweep lag: " & $counts

  block halfCycle:
    var s = scene[float32](shifted = HalfCycle)
    s.picks[4].snrDb = NaN
    s.picks[4].confidence = -0.0
    var before: array[60, FirstBreakPick]
    for r, pick in s.picks: before[r] = pick
    s.check(dst)
    for r in 26..29:
      doAssert dst.verdict[r] in {cvOther, cvOpposite}, "half-cycle shift is detected"
    doAssert dst.runs == @[CycleRun(first: 26, last: 29, verdict: dst.verdict[26])],
      "half-cycle run"
    doAssert sameBits(before, s.picks), "the check leaves every pick bit-identical"
    let meta = initChunkMeta(rowsOf(s.keys, s.counts), Dt, FirstSample)
    var reused: CycleCheck
    checkCycles(s.samples, meta, s.picks, [], [], s.mask, CycleParams(), reused)
    let allocated = allocsIn:
      checkCycles(s.samples, meta, s.picks, s.model, s.order, s.mask, CycleParams(), reused)
      s.check(reused)
    doAssert allocated == 0, "second call allocates nothing, even after an empty order"

  block late:
    var s = scene[float64](delayed = 30)
    s.check(dst)
    for r in 26..29: doAssert dst.verdict[r] == cvLate, "late but alike"
    doAssert dst.runs == @[CycleRun(first: 26, last: 29, verdict: cvLate)], "late run"
    s.model[27] = Inf
    s.check(dst)
    doAssert dst.verdict[27] == cvSame, "no finite model at the pick"
    let meta = initChunkMeta(rowsOf(s.keys, s.counts), Dt, FirstSample)
    checkCycles(s.samples, meta, s.picks, [], s.order, s.mask, CycleParams(), dst)
    for r in 26..29: doAssert dst.verdict[r] == cvSame, "no model gives cvSame"

  block coarseSamples:
    # At 4 ms the period is 9 samples and 0.3 of it is 2.7: two samples are the same
    # cycle and three are not. The timing test counts what the found lag leaves over.
    var near: CycleCheck
    for (shifted, delayed, verdict) in [(12.0, 0.0, cvOther), (30.0, 0.0, cvOther),
        (0.0, 30.0, cvLate), (8.0, 4.0, cvSame), (-8.0, 12.0, cvLate)]:
      let s = scene[float32](shifted = shifted, delayed = delayed, dt = 4)
      s.check(dst)
      doAssert dst.periodMs == 36, "nine samples a period"
      # The near alignment of the 12 ms run varies with floating-point rounding.
      # Check confirmation against a separate five-place call in the same build.
      if shifted == 12: s.check(near, CycleParams(reach: 5))
      for r in 26..29:
        let expected = if shifted == 12 and near.verdict[r] != cvOther: cvUnsure else: verdict
        doAssert dst.verdict[r] == expected, "4 ms, pick moved " & $shifted & " ms, wave " &
          $delayed & " ms: " & $dst.verdict[r]
      for r in 0..25: doAssert dst.verdict[r] == cvSame, "4 ms, right picks"

    var single = scene[float32](dt = 4)
    single.shiftPick(28, 12)
    single.check(dst)
    doAssert dst.verdict[28] == cvOther, "three samples are more than 0.3 of nine"

  block reverse:
    let s = scene[float64]()
    let b = rowBlock(s.samples)
    for x in b.row(28).mitems: x = -x
    s.check(dst)
    doAssert dst.verdict[28] == cvOpposite, "reversed trace is cvOpposite"

  block manySwapped:
    # Rows 0..15 and 50..59 of 60 are swapped. Without the search, with one sweep, or
    # with the shifts not centred on their median, some of them pass as cvSame.
    var s = scene[float32]()
    for r in 0..<60:
      if r notin 16..49:
        s.picks[r].timeMs += HalfCycle
        s.picks[r].col += int(HalfCycle / Dt)
    s.check(dst)
    for r in 0..<60:
      if r in 16..49: doAssert dst.verdict[r] == cvSame, "right pick at row " & $r
      elif r in 11..15 or r in 50..52:
        doAssert dst.verdict[r] == cvOther, "both checks see the swap at row " & $r
      else:
        doAssert dst.verdict[r] == cvUnsure, "the near check cannot confirm the swap at row " & $r

  block oppositeRules:
    var s = scene[float32]()
    for x in rowBlock(s.samples).row(28).mitems: x = -x
    s.check(dst, CycleParams(margin: 1))
    doAssert dst.verdict[28] == cvUnsure, "upside down needs a correlation advantage"
    s.picks[28].timeMs += HalfCycle
    s.picks[28].col += int(HalfCycle / Dt)
    s.check(dst, CycleParams())
    doAssert dst.verdict[28] == cvLate, "upside down only near the pick; it fits off the line"

  block tiltedModel:
    var s = scene[float32]()
    for r, ms in s.model.mpairs: ms += float64(r)
    s.check(dst)
    for r, v in dst.verdict: doAssert v == cvSame, "local residual, not the line's, at row " & $r

  block unknownStart:
    var s = scene[float32]()
    for r in 0..<60:
      s.keys[r].t0Ms = NaN
      s.picks[r].timeMs -= T0
    s.check(dst)
    for v in dst.verdict: doAssert v == cvSame, "an unknown trace start is 0 ms"

  block unsureEndsRun:
    let s = scene[float32](shifted = HalfCycle)
    for x in rowBlock(s.samples).row(27).mitems: x = 0
    s.check(dst)
    let v = dst.verdict[26]
    doAssert dst.verdict[27] == cvUnsure
    doAssert dst.runs == @[CycleRun(first: 26, last: 26, verdict: v),
      CycleRun(first: 28, last: 29, verdict: v)], "a trace that cannot be judged ends a run"

  block thresholds:
    let shifted = scene[float32](shifted = HalfCycle)
    shifted.check(dst, CycleParams(margin: 1))
    doAssert dst.verdict[26] == cvUnsure, "another cycle needs a correlation advantage"
    var noisy = scene[float32]()
    noisy.samples.addNoise(0.015, seed = 21)
    noisy.check(dst, CycleParams(minCoherence: 1))
    doAssert dst.verdict[30] == cvUnsure, "coherence below the threshold cannot be judged"

  block noPeriod:
    var s = scene[float32]()
    s.samples = zeros[float32](s.order.len, Cols)
    let b = rowBlock(s.samples)
    for r, p in s.picks: b.row(r).addSpike(p.col)
    s.check(dst)
    doAssert dst.periodMs.isNaN and dst.verdict[30] == cvUnsure,
      "a single impulse supplies no period"

  block fewerAndMore:
    let small = scene[float32](6)
    small.check(dst)
    doAssert dst.verdict == @[cvUnsure, cvUnsure, cvUnsure, cvUnsure, cvUnsure, cvUnsure],
      "six traces cannot be judged"
    doAssert dst.runs.len == 0 and dst.periodMs.isNaN, "smaller call resets the result"
    let large = scene[float32](70, shifted = HalfCycle)
    large.check(dst)
    doAssert dst.verdict.len == 70 and dst.verdict[69] == cvSame and dst.periodMs > 0,
      "larger call fills the result"
    for r in 26..29:
      doAssert dst.verdict[r] in {cvOther, cvOpposite}, "the larger call confirms swaps"

  block neighbourhood:
    let s = scene[float32]()
    s.check(dst, CycleParams(reach: 7))
    doAssert dst.verdict[0] == cvUnsure and dst.verdict[59] == cvUnsure,
      "seven usable neighbours cannot be judged"
    doAssert dst.verdict[1] == cvSame and dst.verdict[58] == cvSame, "eight neighbours suffice"

  block unavailable:
    var s = scene[float32](shifted = HalfCycle)
    let b = rowBlock(s.samples)
    s.keys[2].status = tsDead
    s.picks[3] = FirstBreakPick()
    s.picks[4].col = -1
    s.picks[5].timeMs = NaN
    s.counts[6] = FirstSample + s.picks[6].col + 3
    s.picks[7].timeMs = T0 + Dt * FirstSample.float64 + 4
    for x in b.row(8).mitems: x = 0
    for x in b.row(9).mitems: x = 1
    b.rowPtr(10)[s.picks[10].col] = NaN
    s.mask[27] = false
    s.picks[28] = FirstBreakPick()
    s.check(dst)
    for r in 2..5: doAssert dst.verdict[r] == cvNone, "dead or missing pick at row " & $r
    for r in 6..10: doAssert dst.verdict[r] == cvUnsure, "unusable window at row " & $r
    doAssert dst.verdict[27] == cvNone and dst.verdict[28] == cvNone, "run holes are cvNone"
    doAssert dst.runs == @[CycleRun(first: 26, last: 29, verdict: dst.verdict[26])],
      "masked and missing picks do not break a run"
    doAssert dst.verdict[11] == cvSame, "unusable windows stay out of the stack"

  block unavailableNear:
    var s = scene[float32]()
    s.shiftPick(0)
    s.shiftPick(10)
    s.keys[7].status = tsDead
    s.mask[8] = false
    s.picks[9].timeMs = NaN
    s.check(dst)
    doAssert dst.verdict[0] == cvUnsure, "an end pick has too few near neighbours"
    doAssert dst.verdict[10] == cvUnsure, "dead, masked and untimed rows leave seven near neighbours"
    for r in 7..9: doAssert dst.verdict[r] == cvNone, "unavailable near neighbour"
    doAssert dst.runs.len == 0, "unconfirmed swaps form no runs"

  block constantWithDc:
    let s = scene[float32]()
    let b = rowBlock(s.samples)
    for r in s.order:
      for x in b.row(r).mitems: x += 0.1
    for x in b.row(28).mitems: x = 0.1
    s.check(dst, CycleParams(maxLagMs: 0, minCoherence: 0.1))
    doAssert dst.verdict[29] == cvSame and dst.verdict[28] == cvUnsure,
      "constant trace cannot vote"

  block receiverOrder:
    var s = scene[float32](shifted = HalfCycle)
    var line, point: array[60, float64]
    for i in 0..<point.len: point[i] = float64(59 - i)
    s.mask[59] = false
    s.order = stationLines(line, point, s.mask)[0]
    s.mask[59] = true
    doAssert s.order[0] == 58 and s.order.len == 59
    s.check(dst)
    doAssert dst.verdict[59] == cvNone, "omitted row"
    doAssert dst.runs == @[CycleRun(first: 29, last: 32, verdict: dst.verdict[26])],
      "run endpoints are positions in order"
    s.order.setLen 0
    s.check(dst)
    for v in dst.verdict: doAssert v == cvNone, "empty order"
    doAssert dst.runs.len == 0 and dst.periodMs.isNaN, "empty order resets the result"

  block pickerPaths:
    var s = scene[float32]()
    s.samples.addNoise(0.005, seed = 19)
    let meta = initChunkMeta(rowsOf(s.keys, s.counts), Dt, FirstSample)
    var ws = initWorkspace()
    for meth in PickMethod:
      for guided in [false, true]:
        var p = FirstBreakParams(pickMethod: meth)
        if guided:
          p.guideVelocity = 10000
          p.guideT0Ms = 350
          p.beforeMs = 54
          p.afterMs = 54
        let plan = initFirstBreakPlan(float32, p, Dt, Cols)
        ws.reserve(plan.workspaceSize)
        var picks, earlier = newSeq[FirstBreakPick](s.order.len)
        plan.pickInto(s.samples, meta, picks, earlier, ws)
        checkCycles(s.samples, meta, picks, [], s.order, s.mask, CycleParams(), dst)
        doAssert dst.verdict[30] == cvSame, $meth & " pickInto, guided = " & $guided
        earlier[29] = picks[29]
        earlier[29].col -= 3
        earlier[29].timeMs -= 3 * Dt
        picks[29].confidence = 0
        # The line leaves this pair doubtful because neither time has enough SNR.
        picks[30].confidence = 0
        picks[30].snrDb = 0
        earlier[30] = picks[30]
        earlier[30].col -= 3
        earlier[30].timeMs -= 3 * Dt
        let choice = chooseByLine(meta, picks, earlier, s.mask, p)
        doAssert choice.chosen == 1, "one doubtful pick chosen by the line"
        doAssert picks[30].confidence == 0
        let fit = fitBreakLine(meta, picks, s.mask)
        doAssert fit.trimmed.trusted
        let before = picks
        checkCycles(s.samples, meta, picks, fit.trimmed.model, s.order, s.mask,
          CycleParams(), dst)
        doAssert dst.verdict[30] == cvSame, "doubtful pick after chooseByLine"
        doAssert sameBits(before, picks), "tensor call leaves picks bit-identical"

  block arguments:
    let s = scene[float32]()
    let b = rowBlock(s.samples)
    let meta = initChunkMeta(rowsOf(s.keys, s.counts), Dt, FirstSample)
    doAssertRaises ValueError:
      checkCycles(b.sub(0..10), meta, s.picks.toOpenArray(0, 10), [], [0],
        s.mask.toOpenArray(0, 10), CycleParams(), dst)
    doAssertRaises ValueError:
      checkCycles(b, meta, [], [], s.order, s.mask, CycleParams(), dst)
    doAssertRaises ValueError:
      checkCycles(b, meta, s.picks, [], s.order, [], CycleParams(), dst)
    doAssertRaises ValueError:
      checkCycles(b, meta, s.picks, [0.0], s.order, s.mask, CycleParams(), dst)
    for order in [@[-1], @[s.order.len], @[0, 0]]:
      doAssertRaises ValueError:
        checkCycles(b, meta, s.picks, [], order, s.mask, CycleParams(), dst)
    for p in [CycleParams(reach: 0), CycleParams(beforeMs: NaN), CycleParams(afterMs: 0),
        CycleParams(maxLagMs: Inf), CycleParams(minCoherence: -0.1), CycleParams(margin: 1.1)]:
      doAssertRaises ValueError:
        s.check(dst, p)

when isMainModule: main()
