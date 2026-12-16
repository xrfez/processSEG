## First-break rules over synthetic picks and receiver geometry.
##
## Seen fail: before qc/breakrule existed, the direct import failed to compile.
## Golden float64 outputs were recorded by running the copied viewSEG rule on these inputs
## in debug, release and baseline CPU builds. All three recordings agreed by bits.
## Seen fail: raising LimitSigmas from 3 to 4 changed the drift shoulder's limitMs.
## Seen fail: with `kept or` in place of `kept and` in `isSupported`, "kept alone is not
## support"; removing the confidence check, residual check or trim floor made the
## corresponding support-cut assertion fail. With `kept or`, the parity cases against the
## previous inline cut fail first: "kept true, confidence 1.0, pick 130.0, sigma nan: true".

import std/[assertions, math, strutils]
import processSEG/qc/breakrule
from processSEG/qc/breakfit import ConfidentPick, TrimFloorMs, TrimSigmas

func flagRows(flags: openArray[bool]): seq[int] =
  for i, flag in flags:
    if flag: result.add i

proc checkBits(rule: BreakRule; expected: array[10, uint64]; label: string) =
  var i = 0
  for field, value in rule.fieldPairs:
    when value is float64:
      let bits = cast[uint64](value)
      doAssert bits == expected[i], label & "." & field & ": got " & toHex(bits) &
        ", expected " & toHex(expected[i])
      inc i

proc main*() =
  block guide_and_comparability:
    doAssert guideWindowMs(0.0) == 100.0
    doAssert guideWindowMs(-1.0) == 100.0
    doAssert guideWindowMs(NaN) == 100.0
    doAssert guideWindowMs(1.0) == 20.0
    doAssert guideWindowMs(10.0) == 40.0
    doAssert guideWindowMs(50.0) == 100.0
    doAssert guideWindowMs(Inf) == 100.0
    doAssert isComparable(119.0, ConfidentPick, 100.0, 20.0)
    doAssert not isComparable(120.0, 1.0, 100.0, 20.0)
    doAssert not isComparable(80.0, 1.0, 100.0, 20.0)
    doAssert not isComparable(100.0, 0.49, 100.0, 20.0)
    doAssert not isComparable(NaN, 1.0, 100.0, 20.0)
    doAssert not isComparable(100.0, 1.0, NaN, 20.0)
    doAssert not isComparable(100.0, NaN, 100.0, 20.0)
    doAssert not isComparable(100.0, 1.0, 100.0, NaN)

  block support_matches_the_previous_cut:
    # the cut as the rule's previous implementation wrote it inline, for every mix of kept,
    # confident, inside or outside the cut (and on its edge), NaN pick and NaN sigma
    func previousCut(pickMs, confidence, modelMs: float64; kept: bool; sigmaMs: float64): bool =
      let cut = max(TrimFloorMs, TrimSigmas * (if sigmaMs.isNaN: 0.0 else: sigmaMs))
      kept and confidence >= ConfidentPick and abs(pickMs - modelMs) <= cut
    var supported = 0
    for kept in [true, false]:
      for confidence in [1.0, 0.1]:
        for pickMs in [105.0, 130.0, 200.0, NaN]:
          for sigmaMs in [NaN, 2.0, 10.0]:
            let got = isSupported(pickMs, confidence, 100.0, kept, sigmaMs)
            doAssert got == previousCut(pickMs, confidence, 100.0, kept, sigmaMs),
              "kept " & $kept & ", confidence " & $confidence & ", pick " & $pickMs &
              ", sigma " & $sigmaMs & ": " & $got
            if got: inc supported
    doAssert supported == 4, "supported " & $supported

  block support_cut:
    doAssert not isSupported(NaN, NaN, NaN, true, NaN), "kept alone is not support"
    doAssert isSupported(112.0, ConfidentPick, 100.0, true, NaN), "NaN sigma uses trim floor"
    doAssert isSupported(88.0, 1.0, 100.0, true, 1.0), "trim floor is inclusive on either side"
    doAssert isSupported(124.0, 1.0, 100.0, true, 8.0), "sigma cut is inclusive"
    doAssert not isSupported(124.25, 1.0, 100.0, true, 8.0), "outside the sigma cut"
    doAssert not isSupported(87.75, 1.0, 100.0, true, NaN), "outside the trim floor"
    doAssert not isSupported(100.0, 0.49, 100.0, true, 8.0), "low confidence cannot support"
    doAssert not isSupported(100.0, NaN, 100.0, true, 8.0)
    doAssert not isSupported(NaN, 1.0, 100.0, true, 8.0)
    doAssert not isSupported(100.0, 1.0, NaN, true, 8.0)
    doAssert not isSupported(100.0, 1.0, 100.0, false, 8.0), "a pick the fit dropped"

  block station_order:
    let lines = [2.0, 1.0, NaN, 1.0, 2.0, 1.0, NaN, 2.0, 3.0]
    let points = [30.0, 40.0, 20.0, 10.0, NaN, 10.0, 10.0, 15.0, 10.0]
    let eligible = [true, true, true, true, true, true, true, true, false]
    doAssert stationLines(lines, points, eligible) == @[@[6, 2], @[3, 5, 1], @[0, 4, 7]]
    doAssert stationLines([], [], []).len == 0

  block range_across_a_gap:
    var offset: array[81, float64]
    var eligible, seen, supported: array[81, bool]
    for i in 0..<80:
      offset[i] = float64(i + 1) * 10.0
      eligible[i] = true
      seen[i] = i < 12 or i in 48..<57
      supported[i] = true
    offset[80] = NaN
    eligible[80] = true
    seen[80] = true
    supported[80] = true
    let range = expectedRange(offset, eligible, seen, supported)
    let noSeen = default(array[81, bool])
    let capped = expectedRange(offset, eligible, noSeen, supported)
    doAssert cast[uint64](range) == 0x4082C00000000000'u64
    doAssert cast[uint64](capped) == 0x4087C00000000000'u64
    doAssert expectedRange(offset, eligible, seen, noSeen).isNaN
    doAssert expectedRange([], [], [], []).isNaN
    doAssert cast[uint64](expectedRange([0.0], [true], [true], [true])) == 0'u64

  block sparse_lines_and_pick_fallback:
    let picks = [100.0, 118.0, 120.0, 100.0, 100.0, NaN, NaN, NaN, 100.0, 110.0, NaN, NaN]
    let confidence = [1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.49, 0.0, 0.0]
    let model = [100.0, 100.0, 100.0, NaN, 100.0, 100.0, 100.0, 100.0, 100.0, 100.0,
      100.0, 100.0]
    let g = RuleGeometry(
      eligible: @[true, true, true, true, false, true, true, true, true, true, true, true],
      lines: @[@[0, 1, 2], @[3, 4, 5], @[6, 7, 8, 9, 10, 11]],
      offsetAbs: @[NaN, 100.0, 200.0, 300.0, 400.0, 450.0, 500.0, 550.0, 999.0, 600.0,
        650.0, 700.0],
      rangeMax: 700.0, guideWindowMs: 20.0,
      firstMs: @[NaN, 85.0, 116.0, 100.0, 100.0, 120.0, 500.0, 60.0, 100.0, 100.0,
        501.0, 120.0],
      firstConf: @[0.0, 1.0, 0.5, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.49, 1.0, 0.49])
    let r = applyRule(picks, confidence, model, g, interceptMs = 90.0)
    checkBits(r, [0x4028000000000000'u64, 0x4007B8BAC710CB29'u64, 0x4007B8BAC710CB29'u64,
      0x7FF8000000000000'u64, 0x7FF8000000000000'u64, 0x4030000000000000'u64,
      0x4030000000000000'u64, 0x7FF8000000000000'u64, 0x7FF8000000000000'u64,
      0x4034000000000000'u64], "sparse")
    doAssert flagRows(r.comparable) == @[0, 1, 2]
    doAssert flagRows(r.firstPick) == @[2]
    doAssert flagRows(r.farOff) == @[5, 6]
    doAssert flagRows(r.noBreak) == @[7, 9, 10, 11]
    doAssert flagRows(r.beyond) == @[8]
    doAssert flagRows(r.offModel) == @[1, 2]
    doAssert flagRows(r.flagged) == @[1, 2, 5, 6]
    doAssert r.nInRange == 9
    doAssert r.nComparable == 3 and r.nFirstPick == 1 and r.nBeyond == 1
    doAssert r.nFarOff == 2 and r.nNoBreak == 4
    doAssert r.nOffNeighbours == 0 and r.nOffModel == 2 and r.nFlagged == 4

  block drift_shoulder:
    let picks = [100.0, 100.0, 100.0, 100.0, 100.0, 100.0, 120.0, NaN, NaN]
    let confidence = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0]
    let model = [100.0, 100.0, 100.0, 100.0, 100.0, 100.0, 100.0, 100.0, 100.0]
    var g = RuleGeometry(guideWindowMs: 25.0, ownSigmaMs: 6.0,
      firstMs: @[NaN, NaN, NaN, NaN, NaN, NaN, NaN, 126.0, 126.0],
      firstConf: @[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0])
    let r = applyRule(picks, confidence, model, g)
    checkBits(r, [0x4032000000000000'u64, 0x4018000000000000'u64, 0x0000000000000000'u64,
      0x4028000000000000'u64, 0x0000000000000000'u64, 0x0000000000000000'u64,
      0x0000000000000000'u64, 0x7FF8000000000000'u64, 0x7FF8000000000000'u64,
      0x4039000000000000'u64], "shoulder")
    doAssert flagRows(r.offModel) == @[6]
    doAssert flagRows(r.offNeighbours).len == 0
    doAssert flagRows(r.flagged) == @[6, 7, 8]
    g.firstMs[8] = 74.0
    let oppositeSide = applyRule(picks, confidence, model, g)
    doAssert flagRows(oppositeSide.offNeighbours) == @[6]

  block given_model_and_missing_geometry:
    let picks = [110.0, 113.0, 114.0, 118.0, 119.0]
    let confidence = [1.0, 1.0, 1.0, 1.0, 1.0]
    let model = [100.0, 100.0, 100.0, 100.0, 100.0]
    let geometry = RuleGeometry(ownSigmaMs: 2.0, guideWindowMs: NaN)
    let own = applyRule(picks, confidence, model, geometry)
    let given = applyRule(picks, confidence, model, geometry, given = true)
    checkBits(own, [0x4028000000000000'u64, 0x4000000000000000'u64, 0x4017B8BAC710CB29'u64,
      0x4028000000000000'u64, 0x0000000000000000'u64, 0x402C000000000000'u64,
      0x402C000000000000'u64, 0x7FF8000000000000'u64, 0x7FF8000000000000'u64,
      0x4059000000000000'u64], "given model")
    doAssert own.statement == {lkConstant} and not own.mismatch
    doAssert given.statement == {} and given.mismatch
    doAssert flagRows(given.offModel) == @[1, 2, 3, 4]
    let symmetric = [94.0, 97.0, 100.0, 103.0, 106.0]
    doAssert applyRule(symmetric, confidence, model, geometry, given = true).mismatch
    var g = RuleGeometry(ownComparable: 3, firstMs: @[100.0])
    let unknown = applyRule([NaN, 100.0], [1.0, 1.0], [100.0, 100.0], g, given = true)
    doAssert unknown.mismatch and unknown.nComparable == 1 and unknown.nNoBreak == 1
    g.ownComparable = 2
    doAssert not applyRule([NaN, 100.0], [1.0, 1.0], [100.0, 100.0], g, given = true).mismatch
    let empty = applyRule([], [], [], RuleGeometry(), given = true)
    checkBits(empty, [0x7FF8000000000000'u64, 0x7FF8000000000000'u64, 0x7FF8000000000000'u64,
      0x7FF8000000000000'u64, 0x7FF8000000000000'u64, 0x7FF8000000000000'u64,
      0x7FF8000000000000'u64, 0x7FF8000000000000'u64, 0x7FF8000000000000'u64,
      0x4059000000000000'u64], "empty")
    doAssert empty.nInRange == 0 and not empty.mismatch and empty.statement == {}

  block azimuthal_lean:
    var picks, confidence, model: array[24, float64]
    var g = RuleGeometry(azimuth: newSeq[float64](picks.len))
    const azimuth = [0.0, PI / 2, PI, -PI / 2]
    const residual = [30.0, 54.0, 30.0, 6.0]
    for i in 0..<picks.len:
      g.azimuth[i] = azimuth[i mod 4]
      picks[i] = 100.0 + residual[i mod 4]
      confidence[i] = 1.0
      model[i] = 100.0
    let r = applyRule(picks, confidence, model, g)
    checkBits(r, [0x404AAFD21FF2E48E'u64, 0x4031CA8C154C985F'u64, 0x4031CA8C154C985F'u64,
      0x405AAFD21FF2E48E'u64, 0x403AAFD21FF2E48E'u64, 0x403E000000000000'u64,
      0x403E000000000000'u64, 0x4037FFFFFFFFFFFF'u64, 0xC056800000000001'u64,
      0x4059000000000000'u64], "azimuthal lean")
    doAssert r.statement == {lkConstant, lkSide}
    doAssert r.nComparable == picks.len
    for i in 0..<picks.len:
      g.azimuth[i] = azimuth[(i mod 2) * 2]
    g.azimuth[0] = NaN
    let collinear = applyRule(picks, confidence, model, g)
    doAssert collinear.leanMs.isNaN and collinear.earlyTowardDeg.isNaN
    doAssert lkSide notin collinear.statement

when isMainModule: main()
