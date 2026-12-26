## Seen to fail with the step and round limits, pick selection, part centring, input checks,
## and stop checks removed in turn, with bare results, and with a buffer allocated per CG step.
## `tiltedLine` and `weakTie` failed with a default `toleranceMs` of 0.001 (stations 13.2 ms off,
## 10 joining picks left out), `settling` with `div 100` for `div 10_000`, and the residuals between
## parts with the comparison of `part` removed from `residualMs`.
## The single-tie tests failed with `rho / kept` under the square root and the old default.
## `defaultTolerance` failed with 1e-5 ms or with the step loop's tolerance check removed.

import std/[assertions, math, random]
import processSEG/core/types
import processSEG/statics/timeterms
import utils/[allocs, synth]

type Survey = object
  picks: seq[TimePick]
  sources, receivers, slowness: seq[float64]

proc exactSurvey(): Survey =
  # Different source and receiver means and different sizes in the two parts.
  result.sources = @[10.0, 11.25, 13.5, 28.0, 41.75]
  result.receivers = @[5.25, 6.0, 9.5, 15.0, 20.25]
  result.slowness = @[451 / 1024, 387 / 1024]
  for s in 0..<result.sources.len:
    for r in 0..<result.receivers.len:
      if (s < 3) == (r < 2):
        for j in 0..<16:
          let c = j mod 2
          let x = float64(300 + j * 137 + 23 * r + 99 * s)
          let ms = result.sources[s] + result.receivers[r] + x * result.slowness[c]
          doAssert float64(float32(ms)) == ms, "fixture is exact in float32"
          result.picks.add TimePick(source: int32(s), receiver: int32(r), cell: int32(c),
            offset: float32(x), ms: float32(ms))

proc addNoisyPick(v: var Survey; rng: var Rand; s, r, c: int; offset: float64;
    wild, late: float64; noise = 2.0) =
  var ms = v.sources[s] + v.receivers[r] + offset * v.slowness[c] + rng.gauss(0, noise)
  let chance = rng.rand(1.0)
  if chance < wild:
    let sign = if rng.rand(1.0) < 0.5: -1.0 else: 1.0
    ms += sign * rng.rand(20.0..200.0)
  elif chance < wild + late:
    ms += 25
  v.picks.add TimePick(source: int32(s), receiver: int32(r), cell: int32(c),
    offset: float32(offset), ms: float32(ms))

proc wideSurvey(wild = 0.05; late = 0.0): Survey =
  var rng = initRand(18)
  for i in 0..<2000: result.sources.add 30 + 12 * sin(float64(i) / 45) + rng.gauss(0, 4)
  for i in 0..<1800: result.receivers.add 30 + 8 * cos(float64(i) / 29) + rng.gauss(0, 4)
  for i in 0..<9: result.slowness.add 1000 / (2400 + 300 * sin(float64(i)))
  for s in 0..<result.sources.len:
    for j in 0..<50:
      result.addNoisyPick(rng, s, rng.rand(result.receivers.high), rng.rand(result.slowness.high),
        rng.rand(300.0..3000.0), wild, late)

proc lineSurvey(cellCount: int): Survey =
  var rng = initRand(2)
  for i in 0..<2000:
    result.receivers.add 38 + 12 * sin(float64(i) * 25 / 3000) + rng.gauss(0, 4)
  for i in 0..<1000:
    result.sources.add 38 + 12 * sin((float64(i) * 50 + 12.5) / 3000) + rng.gauss(0, 4)
  for i in 0..<cellCount:
    result.slowness.add 1000 / (2400 + 200 * sin(float64(i) / float64(cellCount) * 7))
  let ahead = endOn(96, 25, 612.5)
  let behind = endOn(8, 25, 612.5)
  for s in 0..<result.sources.len:
    let shot = 50 * float64(s) + 12.5
    for j in countdown(behind.high, 0):
      let offset = behind[j]
      let receiver = shot - offset
      if receiver >= 0:
        let cell = int((shot + receiver) / 100_000 * float64(cellCount))
        result.addNoisyPick(rng, s, int(receiver / 25), cell, offset, 0.05, 0)
    for offset in ahead:
      let receiver = shot + offset
      if receiver < 50_000:
        let cell = int((shot + receiver) / 100_000 * float64(cellCount))
        result.addNoisyPick(rng, s, int(receiver / 25), cell, offset, 0.05, 0)

proc longLine(): Survey =
  # 200 km with 2 cells, sources every 200 m, receivers every 100 m, 600 to 3,000 m ahead and 600
  # to 800 m behind. No noise, so any error of the terms is an unfinished solve.
  const length = 200_000.0
  var rng = initRand(2)
  for i in 0..<2000: result.receivers.add 38 + 12 * sin(float64(i) / 30) + rng.gauss(0, 4)
  for i in 0..<1000: result.sources.add 38 + 12 * sin(float64(i) / 15) + rng.gauss(0, 4)
  result.slowness = @[1000 / 2400, 1000 / 2470]
  for s in 0..<result.sources.len:
    let shot = 200 * float64(s) + 50
    for r in max(0, 2 * s - 8)..min(result.receivers.high, 2 * s + 31):
      let receiver = 100 * float64(r)
      let offset = abs(receiver - shot)
      if offset >= 600 and offset <= (if receiver > shot: 3000.0 else: 800.0):
        result.addNoisyPick(rng, s, r, int(shot + receiver >= length), offset, 0, 0, noise = 0)

const joiningPicks = 10

proc joinedBlocks(): Survey =
  # Two blocks of 20 by 20 stations, 200,000 exact picks each, and at the end of the list
  # `joiningPicks` exact picks between them. Source and receiver means are swapped, so the blocks
  # solved apart miss the joining picks by about 20 ms.
  const stations = 20
  var rng = initRand(7)
  for i in 0..<2 * stations:
    result.sources.add (if i < stations: 10.0 else: 30.0) + float64(rng.rand(-64..64)) / 64
    result.receivers.add (if i < stations: 30.0 else: 10.0) + float64(rng.rand(-64..64)) / 64
  result.slowness = @[400 / 1024, 427 / 1024]
  for i in 0..<400_000:
    let first = if i < 200_000: 0 else: stations
    result.addNoisyPick(rng, first + rng.rand(stations - 1), first + rng.rand(stations - 1),
        i mod 2,
      float64(rng.rand(300..3000)), 0, 0, noise = 0)
  for i in 0..<joiningPicks:
    result.addNoisyPick(rng, rng.rand(stations - 1), stations + rng.rand(stations - 1), i mod 2,
      float64(rng.rand(300..3000)), 0, 0, noise = 0)

proc joinedGrids(side, pickCount: int; contrastMs: float64): Survey =
  # Two square grids at 50 m spacing, with offsets from 600 to 3,000 m. Opposite shifts of
  # source and receiver delays are visible only to the single pick joining the two grids.
  let stations = side * side
  var rng = initRand(81039)
  result.picks = newSeqOfCap[TimePick](pickCount)
  result.slowness = @[400 / 1024]
  for blockIndex in 0..<2:
    let shift = if blockIndex == 0: contrastMs / 2 else: -contrastMs / 2
    for i in 0..<stations:
      result.sources.add 20 + shift + float64(rng.rand(-64..64)) / 64
      result.receivers.add 20 - shift + float64(rng.rand(-64..64)) / 64
    let first = blockIndex * stations
    for s in 0..<stations:
      for r in 0..<stations:
        let dx = s mod side - r mod side
        let dy = s div side - r div side
        let distanceSquared = dx * dx + dy * dy
        if distanceSquared in 12 * 12..60 * 60:
          let offset = round(50 * sqrt(float64(distanceSquared)))
          result.addNoisyPick(rng, first + s, first + r, 0, offset, 0, 0, noise = 0)
  result.addNoisyPick(rng, side - 1, stations, 0, 1000, 0, 0, noise = 0)
  doAssert result.picks.len == pickCount

proc solve(v: Survey; params = TimeTermParams(); stop: StopCheck = nil): TimeTerms =
  result = solveTimeTerms(v.picks, v.sources.len, v.receivers.len, v.slowness.len, params, stop)

func stationError(v: Survey; t: TimeTerms): float64 =
  # Remove the arbitrary source/receiver split from the true terms in each connected part.
  var deltas = newSeq[float64](t.parts)
  var counts = newSeq[int](t.parts)
  for i, s in t.sources:
    if s.why == twSolved:
      deltas[s.part] += s.ms - v.sources[i]
      inc counts[s.part]
  var squares = 0.0
  var count = 0
  for i, s in t.sources:
    if s.why == twSolved:
      let error = s.ms - v.sources[i] - deltas[s.part] / float64(counts[s.part])
      squares += error * error
      inc count
  for i, r in t.receivers:
    if r.why == twSolved:
      let error = r.ms - v.receivers[i] + deltas[r.part] / float64(counts[r.part])
      squares += error * error
      inc count
  result = sqrt(squares / float64(count))

proc exact() =
  let v = exactSurvey()
  let params = TimeTermParams(toleranceMs: 1e-9)
  let t = v.solve(params)
  doAssert t.converged and t.steps > 0, "exact solve reached tolerance"
  doAssert t.parts == 2, "kept picks connect two parts, even with shared cells"
  doAssert t.rmsMs < 1e-6
  doAssert t.sources[0].part == t.receivers[0].part
  doAssert t.sources[0].part != t.receivers[^1].part
  for part in 0..<t.parts:
    var sources, receivers = 0.0
    var ns, nr = 0
    for s in t.sources:
      if s.part == part:
        sources += s.ms
        inc ns
    for r in t.receivers:
      if r.part == part:
        receivers += r.ms
        inc nr
    doAssert abs(sources / float64(ns) - receivers / float64(nr)) < 1e-9, "equal means per part"
  for k in v.picks:
    let s = k.source
    let r = k.receiver
    doAssert abs(t.sources[s].ms + t.receivers[r].ms - v.sources[s] - v.receivers[r]) < 1e-6
    doAssert abs(t.residualMs(k)) < 1e-6, "exact residual uses the fitted velocity"
  for i, c in t.cells:
    doAssert c.why == cwSolved and abs(c.velocity - 1000 / v.slowness[i]) < 1e-6

  var shuffled = v
  var rng = initRand(72)
  rng.shuffle(shuffled.picks)
  let again = shuffled.solve(params)
  for i, s in again.sources:
    doAssert abs(s.ms - t.sources[i].ms) < 1e-6, "same source terms in shuffled order"
  for i, r in again.receivers:
    doAssert abs(r.ms - t.receivers[i].ms) < 1e-6, "same receiver terms in shuffled order"
  for i, c in again.cells:
    doAssert abs(c.velocity - t.cells[i].velocity) < 1e-6, "same velocities in shuffled order"
  doAssert v.solve(TimeTermParams(toleranceMs: 1e-9, maxSteps: 1, maxRounds: 1)).steps == 1,
    "one step was allowed"
  var bridges = v
  for ms in [-450.0'f32, 550.0'f32]:
    bridges.picks.add TimePick(source: 0, receiver: 4, offset: 900, ms: ms)
  let separated = bridges.solve(params)
  doAssert separated.parts == 2 and separated.leftOut == 2, "discarded bridges leave two parts"
  doAssert separated.sources[0].leftOut == 2 and separated.receivers[4].leftOut == 2
  for k in bridges.picks[^2..^1]:
    doAssert separated.residualMs(k).isNaN, "no residual between parts"
  # The unrelated constants of the two parts add up to a time that would screen as good.
  let across = TimePick(source: 0, receiver: 4, offset: 900, ms: float32(separated.sources[0].ms +
    separated.receivers[4].ms + 900_000 / separated.cells[0].velocity))
  doAssert separated.residualMs(across).isNaN, "a wild pick between parts is not screened as good"
  let limited = v.solve(TimeTermParams(toleranceMs: 1e-9, maxSteps: 1))
  doAssert not limited.converged and limited.steps == limited.rounds, "step limit missed tolerance"

proc noisy() =
  let v = wideSurvey()
  doAssert v.picks.len == 100_000
  let t = v.solve()
  doAssert t.converged and t.leftOut > 0, "wild picks are trimmed"
  doAssert v.stationError(t) < 1 and t.rmsMs < 2.1, "trimmed random survey under 1 ms"
  let plain = v.solve(TimeTermParams(outlierFloorMs: Inf))
  doAssert plain.converged and plain.leftOut == 0 and plain.limitMs == Inf
  let plainError = v.stationError(plain)
  doAssert plainError > 3, "untrimmed random survey over 3 ms, got " & $plainError

  let sparseLate = wideSurvey(wild = 0, late = 0.12).solve()
  let denseLate = wideSurvey(wild = 0, late = 0.20).solve()
  doAssert sparseLate.leftOut > 10_000 and sparseLate.rmsMs < 2.1, "sparse late branch trimmed"
  doAssert denseLate.rmsMs > 8 and denseLate.leftOut < 5_000, "dense late branch remains in RMS"

  var retaken = newSeq[TimePick](100)
  for i in 0..<8: retaken.add TimePick(ms: 15)
  retaken.add TimePick(ms: -5.8)
  let takeBack = solveTimeTerms(retaken, 1, 1, 1, TimeTermParams(outlierSigmas: 0))
  doAssert takeBack.kept == 101 and takeBack.leftOut == 8, "an earlier rejection can return"

  for cells in [1, 50]:
    let line = lineSurvey(cells)
    let fit = line.solve()
    doAssert fit.converged and line.stationError(fit) < 1, "3000/800 m line under 1 ms"
    let shortFit = line.solve(TimeTermParams(maxRounds: 4, maxSteps: 20))
    doAssert not shortFit.converged and line.stationError(shortFit) > 10, "four short rounds fail"

proc tiltedLine() =
  let line = longLine()
  let fit = line.solve()
  let error = line.stationError(fit)
  doAssert fit.converged and error < 0.1, "200 km line finished, stations off by " & $error & " ms"

proc weakTie() =
  let blocks = joinedBlocks()
  let joined = blocks.solve()
  doAssert joined.converged and joined.leftOut == 0 and joined.parts == 1,
    "exact joining picks stay in, got " & $joined.leftOut & " left out, " & $joined.parts & " parts"
  for i in blocks.picks.len - joiningPicks..<blocks.picks.len:
    doAssert abs(joined.residualMs(blocks.picks[i])) < 0.1, "joining picks are fitted"

proc singleTieResidual() =
  let grids = joinedGrids(28, 769_633, 4)
  let joined = grids.solve()
  let residual = joined.residualMs(grids.picks[^1])
  doAssert abs(residual) < 0.1, "single exact tie residual is " & $residual & " ms"

proc singleTieKept() =
  let grids = joinedGrids(36, 2_522_081, 10)
  let joined = grids.solve()
  doAssert joined.parts == 1 and joined.leftOut == 0,
    "single exact tie must stay in, got " & $joined.parts & " parts, " &
      $joined.leftOut & " left out"

proc defaultTolerance() =
  doAssert TimeTermParams().toleranceMs == 0.01, "default tolerance must be 0.01 ms"
  let fit = solveTimeTerms([TimePick(ms: 1 / 256)], 1, 1, 1,
    TimeTermParams(outlierFloorMs: Inf))
  doAssert fit.converged and fit.steps == 0, "a round within tolerance takes no steps"

proc settling() =
  # One station pair at offset 0, so the fit is the mean, with a fixed limit of 6 ms. Round 2 leaves
  # out all but the zeros, round 3 takes back five picks (one in 200), and only the mean they move
  # lets the last pick in.
  var picks = newSeq[TimePick](980)
  for i in 0..<20: picks.add TimePick(ms: 100)
  for i in 0..<5: picks.add TimePick(ms: -5.9)
  picks.add TimePick(ms: -6.01)
  let t = solveTimeTerms(picks, 1, 1, 1, TimeTermParams(outlierSigmas: 0))
  doAssert t.converged and t.rounds == 5 and t.kept == 986,
    "five changes in 985 do not settle a selection, got " & $t.rounds & " rounds"

proc evidence() =
  var picks: seq[TimePick]
  for s, count in [7, 8, 1]:
    for j in 0..<count:
      let x = float32(300 + 64 * j)
      picks.add TimePick(source: int32(s), offset: x, ms: 22 + float32(s * s) + x * 0.5)
  picks.add TimePick(source: 1, cell: 1, offset: 340, ms: 195)
  for value in [NaN, Inf, -Inf]:
    picks.add TimePick(source: 3, ms: float32(value))
    picks.add TimePick(source: 3, offset: float32(value), ms: 10)
  let t = solveTimeTerms(picks, 4, 2, 3, TimeTermParams(toleranceMs: 1e-9))
  doAssert t.unusable == 6 and t.kept == 17 and t.leftOut == 0, "nonfinite picks are unusable"
  doAssert t.sources[0].picks == 7 and t.sources[0].why == twTooFew and t.sources[0].ms.isNaN,
    "seven kept picks are too few"
  doAssert t.sources[1].picks == 9 and t.sources[1].why == twSolved, "well supported source"
  doAssert t.sources[2].picks == 1 and t.sources[2].why == twTooFew and t.sources[2].part == 0
  doAssert t.sources[3].picks == 0 and t.sources[3].part == -1 and t.sources[3].rmsMs.isNaN
  doAssert t.sources[3].leftOut == 0, "unusable picks are excluded from station rejection counts"
  doAssert t.receivers[1].picks == 0 and t.receivers[1].part == -1 and
    t.receivers[1].rmsMs.isNaN and t.receivers[1].why == twTooFew
  doAssert t.cells[0].picks == 16 and t.cells[0].why == cwSolved
  doAssert t.cells[1].picks == 1 and t.cells[1].why == cwTooFew and t.cells[1].velocity.isNaN,
    "few cell picks give no velocity"
  doAssert t.cells[2].picks == 0 and t.cells[2].rmsMs.isNaN
  doAssert t.residualMs(picks[0]).isNaN and t.residualMs(picks[^1]).isNaN
  doAssert t.residualMs(TimePick(source: 1, offset: Inf)).isNaN
  doAssert t.residualMs(TimePick(source: 1, ms: Inf)).isNaN
  doAssert t.residualMs(TimePick(source: -1)).isNaN, "invalid residual index returns NaN"
  doAssert t.residualMs(TimePick(source: 1, offset: -1)).isNaN,
    "invalid residual offset returns NaN"
  picks.delete(16)
  let eight = solveTimeTerms(picks, 4, 2, 1)
  doAssert eight.sources[1].picks == 8 and eight.sources[1].why == twSolved and
    not eight.sources[1].ms.isNaN, "eight kept picks resolve a term"
  doAssert abs(eight.sources[1].ms - eight.receivers[0].ms) < 1e-9,
    "unresolved stations stay out of the means"
  var mirrored = picks
  for k in mirrored.mitems: swap(k.source, k.receiver)
  let receiverCounts = solveTimeTerms(mirrored, 2, 4, 1)
  doAssert receiverCounts.receivers[0].why == twTooFew and receiverCounts.receivers[0].picks == 7
  doAssert receiverCounts.receivers[1].why == twSolved and receiverCounts.receivers[1].picks == 8
  doAssert abs(receiverCounts.receivers[1].ms - receiverCounts.sources[0].ms) < 1e-9,
    "unresolved receivers stay out of the means"

  for k in picks.mitems: k.ms = 22 + float32(k.source) - k.offset
  let nonpositive = solveTimeTerms(picks, 4, 2, 1, TimeTermParams(toleranceMs: 1e-9))
  doAssert nonpositive.cells[0].why == cwNotPositive and nonpositive.cells[0].velocity.isNaN,
    "negative slowness gives no velocity"
  var zeroOffsets = newSeq[TimePick](8)
  for k in zeroOffsets.mitems: k.ms = 1
  let zero = solveTimeTerms(zeroOffsets, 1, 1, 1)
  doAssert zero.cells[0].why == cwNotPositive and zero.sources[0].ms == 0.5,
    "zero-offset picks still resolve their station terms"

  var sourceOnly: array[8, TimePick]
  for i, k in sourceOnly.mpairs:
    k = TimePick(receiver: int32(i), ms: float32(i + 1))
  let oneSided = solveTimeTerms(sourceOnly, 1, 8, 1)
  doAssert oneSided.sources[0].why == twSolved and not oneSided.sources[0].ms.isNaN,
    "a part with no resolved receiver still gives a source term"

  let empty = solveTimeTerms([], 0, 1, 0)
  doAssert empty.rmsMs.isNaN and empty.limitMs.isNaN, "empty result uses declared NaN defaults"
  doAssert empty.parts == 0 and empty.steps == 0 and empty.receivers[0].part == -1
  doAssert not empty.converged and empty.sources.len == 0 and empty.cells.len == 0
  let unusable = solveTimeTerms([TimePick(ms: NaN)], 1, 1, 1)
  doAssert unusable.unusable == 1 and unusable.rmsMs.isNaN and unusable.rounds == 0
  let allOut = solveTimeTerms([TimePick(ms: 0), TimePick(ms: 1)], 1, 1, 1,
    TimeTermParams(outlierFloorMs: 0, outlierSigmas: 0))
  doAssert allOut.kept == 0 and allOut.leftOut == 2 and allOut.rmsMs.isNaN and allOut.rounds == 2,
    "empty trim selection"

proc invalid() =
  for (n, s, r, c) in [(-1, 1, 1, 1), (1, -1, 1, 1), (1, 1, -1, 1), (1, 1, 1, -1),
      (0, int.high, 0, 0), (0, 0, int.high, 0), (0, 0, 0, int.high)]:
    doAssertRaises ValueError:
      discard timeTermsMemory(n, s, r, c)
  doAssert timeTermsMemory(0, 0, 0, 0) == 0
  doAssert timeTermsMemory(64, 1, 1, 1) == timeTermsMemory(0, 1, 1, 1) + 8
  doAssert timeTermsMemory(65, 1, 1, 1) == timeTermsMemory(0, 1, 1, 1) + 16
  doAssertRaises ValueError:
    discard solveTimeTerms([], -1, 0, 0)
  when sizeof(int) > sizeof(int32):
    try:
      discard solveTimeTerms([TimePick(cell: -1)], int(int32.high), 1, 0)
      doAssert false, "station count beyond int32 was accepted"
    except ValueError as e:
      doAssert e.msg == "time-term pick and station counts must fit int32", "station count checked"
  var calls = 0
  let stopBeforeFit: StopCheck = proc (): bool =
    inc calls
    calls == 2
  for (s, r, c) in [(0, 1, 1), (1, 0, 1), (1, 1, 0)]:
    calls = 0
    doAssertRaises ValueError:
      discard solveTimeTerms([TimePick()], s, r, c, stop = stopBeforeFit)
  for k in [TimePick(source: -1), TimePick(receiver: -1), TimePick(cell: -1),
      TimePick(source: 1, ms: NaN), TimePick(receiver: 1), TimePick(cell: 1), TimePick(offset: -1)]:
    calls = 0
    doAssertRaises ValueError:
      discard solveTimeTerms([k], 1, 1, 1, stop = stopBeforeFit)
  for p in [TimeTermParams(minPicks: 1), TimeTermParams(outlierFloorMs: -1),
      TimeTermParams(outlierFloorMs: NaN), TimeTermParams(outlierSigmas: -1),
      TimeTermParams(outlierSigmas: Inf), TimeTermParams(outlierSigmas: NaN),
      TimeTermParams(toleranceMs: 0), TimeTermParams(toleranceMs: Inf),
      TimeTermParams(toleranceMs: NaN), TimeTermParams(maxRounds: 0), TimeTermParams(maxSteps: 0)]:
    doAssertRaises ValueError:
      discard solveTimeTerms([], 1, 1, 1, p)

proc cancellation() =
  let v = exactSurvey()
  let params = TimeTermParams(toleranceMs: 1e-9)
  var calls = 0
  var before: AllocStats
  let check: StopCheck = proc (): bool =
    inc calls
    if calls == 3: before = getAllocStats() # First normal-product pass.
    false
  let complete = v.solve(params, check)
  let allocated = getAllocStats() - before
  doAssert calls == 2 + 2 * complete.rounds + complete.steps, "one stop call per pass"
  doAssert allocCount(allocated) == 0, "allocate nothing from the first step through reporting"
  let passes = calls
  for stopAt in 1..passes:
    calls = 0
    let check: StopCheck = proc (): bool =
      inc calls
      calls == stopAt
    let stopped = v.solve(params, check)
    doAssert calls == stopAt and stopped.stopped, "stop honored before every pass"
    doAssert stopped.sources.len == 0 and stopped.receivers.len == 0 and stopped.cells.len == 0,
      "stopped solve publishes no terms"
    doAssert stopped.limitMs.isNaN and stopped.rmsMs.isNaN, "cancelled result uses NaN defaults"

proc main*() =
  exact()
  evidence()
  invalid()
  cancellation()
  settling()
  tiltedLine()
  weakTie()
  singleTieResidual()
  singleTieKept()
  defaultTolerance()
  noisy()

when isMainModule: main()
