## Removing the model step, the fixed reference, the short window, the skip or gap
## stop, or the likeness, polarity and search-edge checks changes the results below.
## Skipping input validation, replacing a given time, or averaging two carries
## also fails the corresponding checks. A default `maxStepMs` of 10 misses the 4 ms
## bend, a `firstStepMs` of 30 the wide first step, an `afterMs` of 10 the first swing
## and a `beforeMs` of 30 takes the earlier wiggle. An `afterMs` of 60 follows the later
## arrival. Without `coUnlike`'s likeness weak fits and edge fits look alike. Misreading
## the last visited or carried place confuses a skip stop, a gap and the place limit.
## So do the median or the spread of the offsets
## between two carries (`pairedVarying`), the likeness of an upside-down fit
## (`weakOpposite`), dividing the projected step by the traces stepped over
## (`noModelDead`), and the nearer pick's refusal between two picks (`refusedBetween`).
## Removing the guide helper's gap check or counting exactly maxSkipped as a stop
## fails at a gap after two misses. Dropping the order bound or the seed as the last
## time fails at the order boundary or when the first three traces are unusable.

import std/[assertions, macros, math, strutils]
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

proc checkBend[T: SampleType](dt: float64) =
  var s = scene[T](dt = dt)
  s.model[Middle - 1] = NaN
  s.model[Middle + 2] = NaN
  var carried: seq[CarriedPick]
  var runs: seq[CarryRun]
  for seed in [Middle, 0, s.order.high]:
    s.given[seed] = s.times[seed]
    s.measure(carried, runs, CarryParams(places: 60))
    doAssert runs.len == 0, "a single pick has no pair"
    for row, pick in carried:
      let expected = if row == seed: coGiven else: coCarried
      doAssert pick.outcome == expected and pick.source == seed,
        "carry both ways from " & $seed & " at " & $dt & " ms, row " & $row & ": " & $pick
      doAssert abs(pick.timeMs - s.times[row]) <= 2, "follow the bend at row " & $row
    s.given[seed] = NaN

proc addLobe(x: var openArray[float32]; dtMs, startMs, lengthMs, amp: float64) =
  ## Adds half a sine from `startMs` on, `lengthMs` long.
  for i in 0..<x.len:
    let t = (float64(i) * dtMs - startMs) / lengthMs
    if t > 0 and t < 1:
      x[i] += float32(amp * sin(PI * t))

macro documentedCarryEnd(): untyped =
  let guide = staticRead("../docs/guide/qc.md").replace("\r\n", "\n")
  let start = guide.find("\nfunc carryEnd(") + 1
  let stop = guide.find("\n\n", start)
  doAssert start > 0 and stop > start, "cannot find carryEnd in docs/guide/qc.md"
  result = parseStmt(guide[start..<stop])

proc main*() =
  documentedCarryEnd()
  for dt in [1.0, 2.0, 4.0]:
    checkBend[float32](dt)
    checkBend[float64](dt)

  var carried: seq[CarriedPick]
  var runs: seq[CarryRun]

  block fourMsReach:
    # At 4 ms the default reaches five samples. An 8 ms step lies inside it.
    var s = scene[float32](dt = 4.0, bend = 8)
    s.model[Middle - 1] = NaN
    s.model[Middle + 2] = NaN
    s.given[0] = s.times[0]
    s.measure(carried, runs, CarryParams(places: 60))
    doAssert abs(carried[Middle].timeMs - s.times[Middle]) <= 4, "carry up to the bend"
    doAssert carried[59].outcome == coCarried and abs(carried[59].timeMs - s.times[59]) <= 4,
      "the default reaches an 8 ms bend at 4 ms"
    s.measure(carried, runs, CarryParams(places: 60, maxStepMs: 10))
    doAssert carried[Middle + 1].outcome == coUnlike, "an 8 ms edge fit gives no time at 4 ms"

  block noModel:
    var s = scene[float32](bend = 0, slope = 36)
    s.given[5] = s.times[5]
    s.model.setLen(0)
    s.measure(carried, runs)
    doAssert carried[15].timeMs == s.times[15], "project the wide first step without a model"
    s.measure(carried, runs, CarryParams(firstStepMs: 30, maxSkipped: 0, minLikeness: 0.95))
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

  block firstMovementAndPeak:
    # The picked swing rises from the first movement (the model's time) to its peak in
    # 10 ms, or in 20 ms for the longer wave. A weak swing ends where it starts, 6 ms
    # earlier on the second trace; a strong late one follows 8 ms later there.
    for rise in [10.0, 20.0]:
      var s = scene[float32](n = 2, bend = 0)
      let b = rowBlock(s.gather.data)
      for row in s.order:
        let movement = s.model[row] - s.gather.keys[row].t0Ms - FirstSample.float64 * s.dt
        for x in b.row(row).mitems: x = 0
        b.row(row).addLobe(s.dt, movement - 10 - 6 * row.float64, 10, -0.35)
        b.row(row).addLobe(s.dt, movement, 2 * rise, 1)
        b.row(row).addLobe(s.dt, movement + 2 * rise + 8 + 8 * row.float64, 20, 3)
      let longer = CarryParams(afterMs: 25)
      for offset in [-2.0, 0.0, 2.0, rise - 2, rise, rise + 2]:
        let onPeak = offset >= rise - 2
        s.given[0] = s.model[0] + offset
        s.measure(carried, runs, if onPeak: CarryParams(afterMs: 10)
          elif rise == 20: longer else: CarryParams())
        doAssert abs(carried[1].timeMs - s.model[1] - offset) <= s.dt,
          "the guide's window carries the first swing: " & $(rise, offset, carried[1])
        if not onPeak:
          s.measure(carried, runs, CarryParams(afterMs: rise - offset - 5))
          doAssert not (abs(carried[1].timeMs - s.model[1] - offset) <= s.dt),
            "a window ending before the peak loses it: " & $(rise, offset, carried[1])

  block earlierArrival:
    # A strong wiggle of another slope ends 22 ms or more before the pick.
    var s = scene[float32](n = 2, bend = 0)
    let b = rowBlock(s.gather.data)
    for row in s.order:
      let local = s.model[row] - s.gather.keys[row].t0Ms - FirstSample.float64 * s.dt
      b.row(row).addRicker(s.dt, local - 28 - 6 * row.float64, 120, amp = 5)
    s.given[0] = s.times[0]
    s.measure(carried, runs)
    doAssert abs(carried[1].timeMs - s.times[1]) <= s.dt,
      "the default window starts after the earlier wiggle: " & $carried[1]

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
    doAssert carried[10].outcome == coUnlike and carried[10].timeMs.isNaN and
      carried[10].likeness >= 0 and
      carried[10].likeness < CarryParams().minLikeness, "noise reports low likeness"
    doAssert carried[12].outcome == coDead and carried[13].outcome == coCarried,
      "short trace has no fitting window"
    doAssert carried[14].outcome == coDead and carried[15].outcome == coCarried,
      "failed row is skipped"
    doAssert carried[16].outcome == coDead and carried[17].outcome == coCarried,
      "a silent window has no energy"
    doAssert carried[25].outcome == coDead and carried[26].outcome == coNone,
      "six consecutive skips stop the run"

  block endOfCarry:
    var s = scene[float32](n = 12, bend = 0)
    s.given[0] = s.times[0]
    let p = CarryParams(places: 8, maxSkipped: 2)
    for row in 3..5: s.mask[row] = false
    s.measure(carried, runs, p)
    doAssert carryEnd(carried, s.order, 0, 1, p) == (5, 2, true), "find the skip stop"
    s.order[5] = -1
    s.measure(carried, runs, p)
    doAssert carryEnd(carried, s.order, 0, 1, p) == (4, 2, false), "find the gap after two skips"
    s.order[5] = 5
    for row in 3..5: s.mask[row] = true
    s.measure(carried, runs, p)
    doAssert carryEnd(carried, s.order, 0, 1, p) == (8, 8, false), "find the place limit"
    doAssert carryEnd(carried, s.order, 0, -1, p) == (0, 0, false), "find the line end"

    s.given[0] = NaN
    s.given[6] = s.times[6]
    s.mask[5] = false
    for row in [3, 4, 10, 11]: s.gather.keys[row].status = tsDead
    s.measure(carried, runs, p)
    doAssert carryEnd(carried, s.order, 6, -1, p) == (3, 6, true),
      "keep the given pick as the last time when the first traces are unusable"
    doAssert carryEnd(carried, s.order, 6, 1, p) == (11, 9, false),
      "find the line end after two dead traces"

  block edge:
    var s = scene[float64](bend = 0)
    s.given[0] = s.times[0]
    s.model[1] -= 20
    s.measure(carried, runs)
    doAssert carried[1].outcome == coUnlike and carried[1].timeMs.isNaN and
      carried[1].likeness in CarryParams().minLikeness..1.0, "an edge fit reports high likeness"
    s.model[1] = s.model[0] + 22
    s.measure(carried, runs)
    doAssert carried[1].outcome == coUnlike and carried[1].timeMs.isNaN,
      "a fit on the other search edge gives no time"
    s.model[1] = s.model[0] - 22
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
    s.model = @[80.0, 26.0]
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
    # carry must divide the 24 ms over two traces, or row 8 misses the 10 ms reach.
    var s = scene[float32](bend = 0, slope = 12)
    s.given[5] = s.times[5]
    s.gather.keys[6].status = tsDead
    s.model.setLen(0)
    s.measure(carried, runs, CarryParams(maxStepMs: 10))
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
