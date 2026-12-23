## First-break rules over synthetic picks and receiver geometry.
##
## Seen fail: before qc/breakrule existed, the direct import failed to compile.
## The golden float64 outputs were recorded from the rule's previous implementation, compiled
## as a separate module and run on these inputs with these flags, in debug, release and
## baseline CPU builds: all three recordings agreed by bits, and this module's outputs equal
## them. The shifted ring has no golden: its outputs differ in the last bits between the
## release build (FMA) and the others, for the previous implementation as for this one.
## Seen fail: raising LimitSigmas from 3 to 4 changed the drift shoulder's limitMs.
## Seen fail: with `kept or` in place of `kept and` in `isSupported`, "kept alone is not
## support"; removing the confidence check, residual check or trim floor made the
## corresponding support-cut assertion fail. With `kept or`, the parity cases against the
## previous inline cut fail first: "kept true, confidence 1.0, pick 130.0, sigma nan: true".
## The rule's previous implementation's own maths cases follow: a healthy record (one and
## sixty seeds), a source shifted sideways or a constant on a ring of receivers, a partial
## ring, stations along their line and the range where the two passes stop agreeing. Seen
## fail, run without the blocks above: LimitSigmas 1, "limit 12.0"; StatementSigmas 20, the
## 200 ft shift says "{}".
## Without offset filtering, negative and infinite offsets indexed outside the bins or
## supplied false support in danger. Removing the NaN filter also let NaN reach a bin.
## Checking only the farthest offset for zero missed a width that rounded to zero.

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

type
  Lcg = object
    state: uint64

  Line = object
    pick, conf, model, offs: seq[float64]

  Ring = object
    pick, conf, model: seq[float64]
    g: RuleGeometry

proc next(r: var Lcg): float64 =
  ## Uniform in [0, 1).
  r.state = r.state * 6364136223846793005'u64 + 1442695040888963407'u64
  float64(r.state shr 11) / 9007199254740992.0

proc normal(r: var Lcg; sigma: float64): float64 =
  ## About normal: the sum of twelve uniforms.
  var s = -6.0
  for i in 0 ..< 12: s += r.next
  s * sigma

proc line(n: int; sigma: float64; seed: uint64): Line =
  ## A line of `n` stations: model 20 ms + 0.4 ms a metre, picks with `sigma` of scatter.
  var r = Lcg(state: seed)
  for i in 0 ..< n:
    let x = 100.0 + 10.0 * float64(i)
    result.offs.add x
    result.model.add 20 + 0.4 * x
    result.pick.add result.model[i] + r.normal(sigma)
    result.conf.add 1.0

proc oneLine(n: int): RuleGeometry =
  var ids = newSeq[int](n)
  for i in 0 ..< n: ids[i] = i
  RuleGeometry(eligible: newSeq[bool](0), lines: @[ids], azimuth: newSeq[float64](0))

proc flagCount(r: BreakRule; model, neighbours: bool): int =
  for i in 0 ..< r.flagged.len:
    if (model and r.offModel[i]) or (neighbours and r.offNeighbours[i]): inc result

proc ring(shiftX, constant: float64; spanDeg: float64): Ring =
  ## Receivers round a source recorded at the origin, 8000 ft/s, the real source `shiftX` feet
  ## to +x; each pick `constant` ms late. The azimuths cover `spanDeg`.
  var r = Lcg(state: 7)
  const n = 360
  result.g = RuleGeometry(eligible: @[], lines: @[], azimuth: newSeq[float64](n))
  for i in 0 ..< n:
    let az = (float64(i) / n) * spanDeg * PI / 180
    let radius = 1000.0 + 5.0 * float64(i)
    let (rx, ry) = (radius * cos(az), radius * sin(az))
    let truth = 20 + sqrt((rx - shiftX) ^ 2 + ry ^ 2) / 8000 * 1000
    result.model.add 20 + radius / 8000 * 1000
    result.pick.add truth + constant + r.normal(2)
    result.conf.add 1.0
    result.g.azimuth[i] = az

func everyPickIsMs(r: BreakRule): float64 =
  ## The whole milliseconds a constant is said with, negative when early; NaN when none is said.
  if lkConstant in r.statement: round(r.constantMs) else: NaN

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

  block range_offsets:
    let both = [true, true]
    for bad in [-1.0, NaN, Inf, -Inf]:
      let offsets = [bad, 1.0]
      doAssert expectedRange(offsets, both, both, both) == 1.0
      doAssert expectedRange(offsets, both, both, [true, false]).isNaN,
        "invalid offset supplied support"
    # Two of ten near picks meet RangeShare exactly. An extra unseen trace would
    # dilute that bin and leave the supported offset at 100 as the fallback.
    var offsets: array[21, float64]
    var eligible, seen: array[offsets.len, bool]
    for i in 0..<offsets.len:
      eligible[i] = true
      offsets[i] = if i <= 10: 1.0 else: 100.0
    offsets[0] = -0.1
    seen[1] = true
    seen[2] = true
    doAssert expectedRange(offsets, eligible, seen, eligible) == 5.0, "invalid offset counted"
    doAssert expectedRange([5e-324, 0.0], both, both, both) == 5e-324
    doAssert expectedRange([1e308, 1.0], both, both, both) == 1e308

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

  block guide_window_follows_the_scatter:
    doAssert guideWindowMs(-Inf) == GuideMaxMs
    doAssert guideWindowMs(3) == GuideMinMs
    doAssert guideWindowMs(GuideMinMs / GuideSigmas) == GuideMinMs
    doAssert guideWindowMs(12.5) == 50
    doAssert guideWindowMs(GuideMaxMs / GuideSigmas) == GuideMaxMs
    doAssert guideWindowMs(40) == GuideMaxMs

  block a_healthy_record_flags_almost_nothing:
    let d = line(400, 10, 1)
    let r = applyRule(d.pick, d.conf, d.model, oneLine(400))
    checkBits(r, [0x403C1B765C7000FD'u64, 0x4022BCF992F555FE'u64, 0x4022BCF992F555FE'u64,
      0x4042C5398A98C8BF'u64, 0x4022C5398A98C8BF'u64, 0x3FE437FC59EE6400'u64,
      0x3FE437FC59EE6400'u64, 0x7FF8000000000000'u64, 0x7FF8000000000000'u64,
      0x4059000000000000'u64], "healthy")
    doAssert r.nComparable == 400 and r.nNoBreak == 0
    doAssert abs(r.sigmaMs - 10) < 2, "sigma " & $r.sigmaMs
    doAssert r.limitMs > 26 and r.limitMs < 35, "limit " & $r.limitMs
    var fixed = 0
    for i in 0 ..< 400:
      if abs(d.pick[i] - d.model[i]) > 12: inc fixed
    doAssert fixed > 400 div 10, "the premise: a fixed 12 ms flags " & $fixed
    doAssert r.nFlagged <= 4, "healthy record: " & $r.nFlagged & " flagged"
    # and over many records: the neighbour rule adds next to nothing to the model's 3 sigmas
    var worst, neighbours = 0
    for seed in 1'u64 .. 60:
      let h = line(400, 10, seed * 7919)
      var g = oneLine(400)
      g.ownSigmaMs = 10
      let q = applyRule(h.pick, h.conf, h.model, g)
      worst = max(worst, q.nFlagged)
      neighbours += q.nOffNeighbours
    doAssert worst <= 4 and neighbours <= 6, "healthy records: worst " & $worst & " flagged, " &
      $neighbours & " off their neighbours in 60"
    doAssert r.statement == {}
    doAssert r.nFlagged == r.flagCount(true, true), "the count is the flags"

  block a_source_shifted_sideways_gives_the_lean_and_its_sign:
    let east = ring(200, 0, 360)
    let r = applyRule(east.pick, east.conf, east.model, east.g)
    doAssert lkSide in r.statement and lkConstant notin r.statement, $r.statement
    doAssert abs(r.leanMs - 25) < 6, "lean " & $r.leanMs
    # the real source is at +x: the picks are earliest where the receivers are
    doAssert abs(r.earlyTowardDeg) < 15, "earliest towards " & $r.earlyTowardDeg
    let west = ring(-200, 0, 360)
    let w = applyRule(west.pick, west.conf, west.model, west.g)
    doAssert abs(abs(w.earlyTowardDeg) - 180) < 15, "earliest towards " & $w.earlyTowardDeg
    let late = ring(0, 30, 360)
    let l = applyRule(late.pick, late.conf, late.model, late.g)
    doAssert lkConstant in l.statement and lkSide notin l.statement, $l.statement
    doAssert l.everyPickIsMs == 30, "every pick is late by " & $l.constantMs
    let early = ring(0, -30, 360)
    let e = applyRule(early.pick, early.conf, early.model, early.g)
    doAssert e.everyPickIsMs == -30, "every pick is early by " & $e.constantMs
    let healthy = ring(0, 0, 360)
    doAssert applyRule(healthy.pick, healthy.conf, healthy.model, healthy.g).statement == {}
    let part = ring(200, 0, 120)
    doAssert applyRule(part.pick, part.conf, part.model, part.g).statement == {},
      "azimuths over 120 degrees say nothing"

  block stations_are_taken_along_their_line:
    # points out of file order, two lines, one point unknown
    let lines = [2.0, 1, 2, 1, 2, 1]
    let points = [30.0, 20, 10, 10, 20, 30]
    let eligible = [true, true, true, true, true, false]
    let g = stationLines(lines, points, eligible)
    doAssert g == @[@[3, 1], @[2, 4, 0]], $g
    let unknown = stationLines([NaN, NaN, NaN], [NaN, 3, 1], [true, true, true])
    doAssert unknown == @[@[0, 1, 2]], "an unknown point keeps the file order: " & $unknown

  block the_range_ends_where_the_two_passes_stop_agreeing:
    # 400 traces to 4090 m: breaks both passes agree on for half the traces out to 2000 m, and
    # beyond it a guided pick near the model on 1 trace in 4 (noise the window held, which the
    # first pass did not see there): more than a fifth, so only the agreed picks end the range.
    # The 98th percentile of the kept picks' offsets would run to the far end. (Here the picks
    # seen near the model are those kept.)
    var offs: seq[float64]
    var eligible, kept, agreed: seq[bool]
    for i in 0 ..< 400:
      offs.add 100.0 + 10.0 * float64(i)
      eligible.add true
      let near = offs[i] <= 2000
      kept.add (if near: i mod 2 == 0 else: i mod 4 == 0)
      agreed.add near and i mod 2 == 0
    let r = expectedRange(offs, eligible, kept, agreed)
    doAssert r >= 1900 and r <= 2100, "the range ends at " & $r
    var held: seq[float64]
    for i in 0 ..< 400:
      if kept[i]: held.add offs[i]
    doAssert held[int(0.98 * float64(held.len)) - 1] > 3500, "the premise"
    doAssert expectedRange(offs, eligible, kept, kept) > 3500, "guided picks alone: the far end"
    # a range with no supported pick has no end; neither a stretch where few breaks are seen
    # (noise, dead traces) nor one the passes do not agree on (breaks the model misses) ends it
    # while supported picks go on beyond it
    doAssert expectedRange(offs, eligible, kept, newSeq[bool](400)).isNaN
    var gap = kept
    for i in 50 ..< 100: gap[i] = false
    doAssert expectedRange(offs, eligible, gap, agreed) >= 1900,
      "a stretch where few breaks are seen, with agreed picks beyond it, ends the range at " &
      $expectedRange(offs, eligible, gap, agreed)
    var missed = agreed
    for i in 50 ..< 100: missed[i] = false
    doAssert expectedRange(offs, eligible, kept, missed) >= 1900

when isMainModule: main()
