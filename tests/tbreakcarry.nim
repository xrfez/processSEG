## Removing the model step, the fixed reference, the short window, the skip or gap
## stop, or the likeness, polarity and search-edge checks changes the results below.
## Skipping input validation, replacing a given time, or averaging two carries
## also fails the corresponding checks. The 4 ms bend checks need a 12 ms reach: the
## default stops them. So do the median or the spread of the offsets
## between two carries (`pairedVarying`), the likeness of an upside-down fit
## (`weakOpposite`), dividing the projected step by the traces stepped over
## (`noModelDead`), and the nearer pick's refusal between two picks (`refusedBetween`).

import std/[assertions, math]
import processSEG
import processSEG/qc/breakcarry
import utils/[allocs, synth]

const
  Cols = 401
  FirstSample = 5
  Middle = 29

type Scene[T] = object
  gather: SynthGather[T]
  times, given, model: seq[float64]
  order, failed: seq[int]
  mask: seq[bool]
  dt: float64

proc scene[T: SampleType](dt = 2.0; n = 60; bend = 6.0; slope = 2.0): Scene[T] =
  result.dt = dt
  result.gather = shotGather[T](0, endOn(n, 25, 100), Cols, dt)
  let b = rowBlock(result.gather.data)
  for row in 0..<n:
    let t0 = float64(row mod 3) * dt
    let time = 200 + float64(row) * slope
    let local = time - t0 - FirstSample.float64 * dt
    let delay = if row > Middle: bend else: 0.0
    result.gather.keys[row].t0Ms = t0
    result.gather.numSamples[row] = Cols + FirstSample
    result.times.add time + delay + 0.5
    result.model.add time
    result.given.add NaN
    result.order.add row
    result.mask.add true
    b.row(row).addNoise(0.0001, 5310'i64 + row)
    b.row(row).addOnset(dt, local + delay - 8, 40, decayMs = 120)

func gapMs(row: int): float64 =
  ## Second onset's delay after the first: 40 ms at row 10, two more per row. At the
  ## 2 ms sampling of these tests that is one sample a row, so carries step in whole samples.
  40 + 2 * float64(row - 10)

proc measure[T: SampleType](s: Scene[T]; dst: var seq[CarriedPick]; runs: var seq[CarryRun];
    p = CarryParams()) =
  let meta = initChunkMeta(s.gather.rows, s.dt, FirstSample, failed = s.failed)
  carryPicks(rowBlock(s.gather.data), meta, s.given, s.model, s.order, s.mask, p, dst, runs)

proc checkBend[T: SampleType](dt: float64; reachMs = 10.0) =
  var s = scene[T](dt = dt)
  s.model[Middle - 1] = NaN
  s.model[Middle + 2] = NaN
  var carried: seq[CarriedPick]
  var runs: seq[CarryRun]
  for seed in [Middle, 0, s.order.high]:
    s.given[seed] = s.times[seed]
    s.measure(carried, runs, CarryParams(places: 60, maxStepMs: reachMs))
    doAssert runs.len == 0, "a single pick has no pair"
    for row, pick in carried:
      let expected = if row == seed: coGiven else: coCarried
      doAssert pick.outcome == expected and pick.source == seed,
        "carry both ways from " & $seed & " at " & $dt & " ms, row " & $row & ": " & $pick
      doAssert abs(pick.timeMs - s.times[row]) <= 2, "follow the bend at row " & $row
    s.given[seed] = NaN

proc main*() =
  for dt in [1.0, 2.0]:
    checkBend[float32](dt)
    checkBend[float64](dt)
  checkBend[float32](4.0, 12)
  checkBend[float64](4.0, 12)

  var carried: seq[CarriedPick]
  var runs: seq[CarryRun]

  block fourMsReach:
    # At 4 ms the default reach of 10 ms is 2 samples, and a step must be under that:
    # an 8 ms bend is out of reach, so the carry stops at the bend.
    var s = scene[float32](dt = 4.0, bend = 8)
    s.model[Middle - 1] = NaN
    s.model[Middle + 2] = NaN
    s.given[0] = s.times[0]
    s.measure(carried, runs, CarryParams(places: 60))
    doAssert abs(carried[Middle].timeMs - s.times[Middle]) <= 4, "carry up to the bend"
    doAssert carried[Middle + 1].outcome == coUnlike,
      "an 8 ms step is beyond the default reach at 4 ms"
    s.measure(carried, runs, CarryParams(places: 60, maxStepMs: 12))
    doAssert carried[59].outcome == coCarried and abs(carried[59].timeMs - s.times[59]) <= 4,
      "12 ms reaches the bend at 4 ms"

  block noModel:
    var s = scene[float32](bend = 0, slope = 12)
    s.given[5] = s.times[5]
    s.model.setLen(0)
    s.measure(carried, runs)
    doAssert carried[25].timeMs == s.times[25], "project the last step without a model"
    s.measure(carried, runs, CarryParams(firstStepMs: 10, maxSkipped: 0))
    doAssert carried[6].outcome == coUnlike and carried[7].outcome == coNone,
      "first search has its own reach"

  block modelStep:
    var s = scene[float32](n = 2, slope = 20, bend = 0)
    s.given[0] = s.times[0]
    s.measure(carried, runs, CarryParams(firstStepMs: 4))
    doAssert carried[1].timeMs == s.times[1], "the expected step comes from the model"

  block fixedReference:
    var s = scene[float32](bend = 0)
    s.given[0] = s.times[0]
    rowBlock(s.gather.data).row(1).addNoise(0.15, 6799)
    s.measure(carried, runs)
    doAssert carried[1].outcome == coCarried and carried[2].likeness > 0.999,
      "likeness is to the picked wave, even after a noisy neighbour"

  block windowAndLevel:
    var s = scene[float32](bend = 0)
    let b = rowBlock(s.gather.data)
    for row in s.order:
      let local = s.model[row] - s.gather.keys[row].t0Ms - FirstSample.float64 * s.dt
      b.row(row).addOnset(s.dt, local + 20 + 2 * row.float64, 35, amp = 5, decayMs = 65)
    s.given[0] = s.times[0]
    s.measure(carried, runs)
    doAssert abs(carried[50].timeMs - s.times[50]) <= 2, "short window follows the picked wave"
    doAssert carried[51].outcome == coNone, "places bounds the carry"
    s.measure(carried, runs, CarryParams(afterMs: 60))
    doAssert carried[50].timeMs.isNaN or abs(carried[50].timeMs - s.times[50]) > 2,
      "a longer window follows the later arrival"

    s = scene[float32](bend = 0)
    s.given[0] = s.times[0] + 25
    s.measure(carried, runs)
    doAssert carried[50].timeMs == s.times[50] + 25, "carry a pick one period later"

  block stopReasons:
    var s = scene[float32]()
    let b = rowBlock(s.gather.data)
    s.given[0] = s.times[0]
    for x in b.row(4).mitems: x = -x
    s.gather.keys[6].status = tsDead
    s.mask[8] = false
    s.gather.numSamples[12] = FirstSample
    s.failed = @[14]
    for x in b.row(16).mitems: x = 0
    for x in b.row(10).mitems: x = 0
    b.row(10).addNoise(1, 4411)
    for row in 20..25: s.mask[row] = false
    s.measure(carried, runs)
    doAssert carried[4].outcome == coOpposite and carried[4].likeness > 0.99 and
      carried[4].timeMs.isNaN and carried[5].outcome == coCarried, "reversed wave carries no time"
    doAssert carried[6].outcome == coDead and carried[7].outcome == coCarried, "dead row is skipped"
    doAssert carried[8].outcome == coDead and carried[9].outcome == coCarried,
      "masked row is skipped"
    doAssert carried[10].outcome == coUnlike and carried[10].timeMs.isNaN, "noise has low likeness"
    doAssert carried[12].outcome == coDead and carried[13].outcome == coCarried,
      "short trace has no fitting window"
    doAssert carried[14].outcome == coDead and carried[15].outcome == coCarried,
      "failed row is skipped"
    doAssert carried[16].outcome == coDead and carried[17].outcome == coCarried,
      "a silent window has no energy"
    doAssert carried[25].outcome == coDead and carried[26].outcome == coNone,
      "six consecutive skips stop the run"

  block edge:
    var s = scene[float64](bend = 0)
    s.given[0] = s.times[0]
    s.model[1] -= 10
    s.measure(carried, runs)
    doAssert carried[1].outcome == coUnlike and carried[1].timeMs.isNaN,
      "a fit on the search edge gives no time"
    s.model[1] = s.model[0] + 12
    s.measure(carried, runs)
    doAssert carried[1].outcome == coUnlike and carried[1].timeMs.isNaN,
      "a fit on the other search edge gives no time"
    s.model[1] = s.model[0] - 12
    s.measure(carried, runs)
    doAssert carried[1].outcome == coUnlike and carried[1].timeMs.isNaN,
      "step beyond the reach gives no time"

  block cutSearch:
    var s = scene[float32](n = 2)
    let b = rowBlock(s.gather.data)
    for row, time in [80.0, 44.0]:
      s.gather.keys[row].t0Ms = 0
      for x in b.row(row).mitems: x = 0
      b.row(row).addRicker(s.dt, time - FirstSample.float64 * s.dt, 18)
    s.given[0] = 80
    s.model = @[80.0, 36.0]
    s.measure(carried, runs)
    doAssert carried[1].outcome == coDead and carried[1].timeMs.isNaN,
      "the expected window leaves the samples near the start"

  block orderAndUnusable:
    var s = scene[float32](n = 12, bend = 0)
    s.given[0] = s.times[0]
    s.given[2] = s.times[2]
    s.given[3] = s.times[3]
    s.given[4] = s.times[4]
    s.given[5] = -1
    s.given[7] = s.times[7]
    s.given[9] = s.times[9]
    s.given[11] = s.times[11]
    s.gather.keys[3].status = tsDead
    s.mask[4] = false
    s.gather.numSamples[7] = 0
    for x in rowBlock(s.gather.data).row(2).mitems: x = 0
    s.order = @[0, 1, 2, 3, 4, 5, 6, 7, 8, -1, 10, 11]
    s.measure(carried, runs)
    for row in [2, 3, 4, 5, 7]:
      doAssert carried[row].outcome == coDead and carried[row].timeMs.isNaN,
        "unusable given pick on row " & $row
    doAssert carried[6].outcome == coCarried and carried[8].outcome == coCarried,
      "unusable given picks never seed a carry"
    doAssert carried[9].outcome == coNone and carried[9].timeMs.isNaN, "omitted pick has no time"
    doAssert carried[10].source == 11 and runs.len == 0, "separate pieces behind the gap"
    s.given[11] = NaN
    s.measure(carried, runs)
    doAssert carried[10].outcome == coNone, "no carry beyond a gap"
    s.given[0] = NaN
    s.measure(carried, runs)
    doAssert carried[1].outcome == coNone, "unusable given picks never start a run"

  block paired:
    var s = scene[float32](bend = 0)
    s.given[10] = s.times[10]
    s.given[30] = s.times[30]
    s.measure(carried, runs)
    doAssert runs.len == 1 and runs[0].overlap == 21 and runs[0].disagreeMs == 0 and
      runs[0].spreadMs == 0, "matching carries meet, including both picked rows"
    s.given[30] += 25
    s.measure(carried, runs)
    doAssert runs[0].disagreeMs == 25 and runs[0].spreadMs == 0, "signed disagreement stays intact"
    doAssert carried[20].source == 10 and carried[20].timeMs == s.times[20] and
      carried[20].otherMs == s.times[20] + 25, "tie keeps the earlier pick and both times"
    doAssert carried[21].source == 30 and carried[21].timeMs == s.times[21] + 25 and
      carried[21].otherMs == s.times[21], "nearer pick keeps its own time"
    doAssert carried[30].outcome == coGiven and carried[30].timeMs == s.given[30] and
      carried[30].otherMs == s.times[30], "given time stays bit-identical and keeps its alternative"
    let allocated = allocsIn:
      s.measure(carried, runs)
    doAssert allocated == 0, "second call with overlap allocates nothing"
    s.measure(carried, runs, CarryParams(places: 4))
    doAssert runs[0].overlap == 0 and runs[0].disagreeMs.isNaN and runs[0].spreadMs.isNaN and
      carried[20].outcome == coNone, "separate carries give no disagreement"
    s.given[50] = s.times[50] + 0.25
    s.measure(carried, runs)
    doAssert carried[30].otherMs == s.times[30], "equal-distance alternatives keep the earlier one"
    s.given[50] = NaN
    s.given[31] = s.times[31] + 0.25
    s.measure(carried, runs)
    doAssert runs.len == 2 and runs[1].first == 30 and runs[1].second == 31 and
      runs[1].overlap == 2 and runs[1].disagreeMs == -24.75, "side-by-side picks and signed overlap"
    doAssert carried[30].otherMs == s.times[30] + 0.25, "picked row shows the nearer alternative"
    doAssert carried[32].source == 31, "carries stop at the next usable pick"

  block pairedVarying:
    # Each row has a second onset gapMs(row) after the first. The pick on row 30 sits
    # on the second onset, the pick on row 10 on the first, so the two carries differ
    # by that row's gap: 40 to 80 ms over rows 10 to 30, with a median of 60 and a first
    # difference (row 30's own gap) of 80. The 15 ms decay keeps the first wave's tail
    # out of the second one's window.
    var s = scene[float32](bend = 0)
    let b = rowBlock(s.gather.data)
    for row in s.order:
      let local = s.model[row] - s.gather.keys[row].t0Ms - FirstSample.float64 * s.dt
      for x in b.row(row).mitems: x = 0
      b.row(row).addOnset(s.dt, local - 8, 40, decayMs = 15)
      b.row(row).addOnset(s.dt, local + gapMs(row) - 8, 40, decayMs = 15)
    s.given[10] = s.times[10]
    s.given[30] = s.times[30] + gapMs(30)
    s.measure(carried, runs)
    doAssert runs.len == 1 and runs[0].overlap == 21, "both carries meet on rows 10 to 30"
    doAssert abs(runs[0].disagreeMs - 60) <= 2,
      "the median of the offsets, not the first one: " & $runs[0]
    doAssert runs[0].spreadMs >= 8, "the spread of the offsets: " & $runs[0]

  block weakOpposite:
    # Row 3 holds the reversed wave under noise: its upside-down fit beats the upright
    # one, but its likeness is below the minimum that a time needs.
    var s = scene[float32](bend = 0)
    let b = rowBlock(s.gather.data)
    s.given[0] = s.times[0]
    for x in b.row(3).mitems: x = 0
    b.row(3).addOnset(s.dt, s.model[3] - s.gather.keys[3].t0Ms - FirstSample.float64 * s.dt - 8,
      40, amp = -1, decayMs = 120)
    b.row(3).addNoise(1.5, 7721)
    s.measure(carried, runs)
    doAssert carried[3].outcome == coUnlike and carried[3].timeMs.isNaN,
      "a weak upside-down fit gives no time: " & $carried[3]

  block noModelDead:
    # Without a model the projected step is per trace: across the dead row 6 the
    # carry must divide the 24 ms it finds over two traces, or row 8 misses its window.
    var s = scene[float32](bend = 0, slope = 12)
    s.given[5] = s.times[5]
    s.gather.keys[6].status = tsDead
    s.model.setLen(0)
    s.measure(carried, runs)
    for row in [7, 8, 9]:
      doAssert carried[row].outcome == coCarried and abs(carried[row].timeMs - s.times[row]) <= 2,
        "projected step over a dead trace at row " & $row

  block refusedBetween:
    # Row 25 is nearer to the pick on row 30 (shifted 25 ms), whose window does not fit
    # this short trace. The pick on row 10 fits, but row 25 holds only noise there, so it
    # is refused: the nearer pick's refusal stands.
    var s = scene[float32](bend = 0)
    let b = rowBlock(s.gather.data)
    s.given[10] = s.times[10]
    s.given[30] = s.times[30] + 25
    for x in b.row(25).mitems: x = 0
    b.row(25).addNoise(1, 4411)
    s.gather.numSamples[25] = FirstSample + 130
    s.measure(carried, runs)
    doAssert carried[25].outcome == coDead, "the nearer pick's outcome stands: " & $carried[25]

  block storage:
    var s = scene[float32](n = 4000, slope = 0, bend = 0)
    let b = rowBlock(s.gather.data)
    s.given[2000] = s.times[2000]
    let samplesBefore = s.gather.data.clone()
    let givenBefore = s.given
    let p = CarryParams(places: high(int))
    s.measure(carried, runs, p)
    doAssert carried.len == 4000 and carried[0].outcome == coCarried and
      carried[^1].outcome == coCarried, "four thousand rows"
    let allocated = allocsIn:
      s.measure(carried, runs, p)
    doAssert allocated == 0, "second single-pick call allocates nothing"
    for r in s.order:
      doAssert cast[uint64](s.given[r]) == cast[uint64](givenBefore[r]), "given times retain bits"
      for c in 0..<Cols:
        doAssert cast[uint32](b.row(r)[c]) == cast[uint32](samplesBefore[r, c]), "samples retain bits"
    s.given[2000] = NaN
    s.measure(carried, runs)
    for pick in carried:
      doAssert pick.outcome == coNone and pick.timeMs.isNaN and pick.source == -1,
        "no given picks clears the previous carry"

  block finiteTime:
    var s = scene[float64](n = 2)
    s.gather.keys[1].t0Ms = 0
    let b = rowBlock(s.gather.data)
    for r in 0..1:
      for x in b.row(r).mitems: x = 0
      b.row(r).addSpike(4 + r)
      b.row(r).addSpike(5 + r, 0.3)
    let meta = initChunkMeta(s.gather.rows, 4e307)
    carryPicks(b, meta, [1.6e308, NaN], [], s.order, s.mask,
      CarryParams(beforeMs: 0, firstStepMs: 1.5e308), carried, runs)
    doAssert carried[1].outcome == coUnlike and carried[1].timeMs.isNaN,
      "an unrepresentable carried time is never returned"

  block arguments:
    var s = scene[float64](n = 2)
    s.given[0] = s.times[0]
    let b = rowBlock(s.gather.data)
    let meta = initChunkMeta(s.gather.rows, s.dt, FirstSample)
    doAssertRaises ValueError:
      carryPicks(b.sub(0..0), meta, [s.given[0]], [], [0], [true],
        CarryParams(), carried, runs)
    for (given, model, mask) in [(@[], s.model, s.mask), (s.given, @[0.0], s.mask),
        (s.given, s.model, @[])]:
      doAssertRaises ValueError:
        carryPicks(b, meta, given, model, s.order, mask, CarryParams(), carried, runs)
    for order in [@[-2], @[2], @[0, -1, 0]]:
      doAssertRaises ValueError:
        carryPicks(b, meta, s.given, s.model, order, s.mask, CarryParams(), carried, runs)
    for p in [CarryParams(places: -1), CarryParams(maxSkipped: -1), CarryParams(afterMs: 0),
        CarryParams(beforeMs: NaN), CarryParams(maxStepMs: Inf), CarryParams(firstStepMs: -1),
        CarryParams(minLikeness: 1.1)]:
      doAssertRaises ValueError:
        s.measure(carried, runs, p)
    s.measure(carried, runs, CarryParams(beforeMs: 1e200))
    doAssert carried[0].outcome == coDead and carried[1].outcome == coNone,
      "oversized window is unusable data"
    s.measure(carried, runs, CarryParams(places: 0))
    doAssert carried[0].outcome == coGiven and carried[1].outcome == coNone, "zero places"
    s.measure(carried, runs)
    doAssert carried[1].outcome == coCarried, "both rows are usable"

when isMainModule: main()
