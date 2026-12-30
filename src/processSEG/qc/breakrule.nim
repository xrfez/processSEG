## First-break quality control for one seismic record: what a record's first-break picks are
## compared with, and when a trace is "off". Pure numbers: picks, confidences, model times and
## geometry come from the caller, and the result is flags, counts, enums and numbers.
##
## A pick is only worth comparing with the model where the data hold a break. A trace whose
## picker found noise (no break at that offset) has a pick that lies anywhere, so it is
## "no break found", never "off the model". The rule:
##
## - **Where a break is expected** (`expectedRange`): out to the farthest offsets where at least
##   `RangeShare` of the traces have a comparable guided pick, across any stretch between where
##   fewer do (noise, dead traces, a drift the window misses), and never past most of the picks
##   both passes agree on (`isSupported`). A trace beyond it is "beyond", counted apart and
##   never judged; one in a stretch the range spans is judged as any other.
## - **Comparable** (`isComparable`): a guided pick of confidence from `ConfidentPick` strictly
##   inside the guided window (`guideWindowMs` of the fit's scatter) of the model it is judged
##   against. On the boundary is not inside. (A pick the picker returned on the first or last
##   sample of its search window is no guided pick at all: the caller drops it.) A trace whose
##   guided pick is not comparable is judged by its first-pass pick: when that one is comparable
##   (confident and strictly inside the same band of the same model) it is the trace's pick
##   (`firstPick`), compared, off the model and off its neighbours as any other. It is not a
##   break seen for `expectedRange`, which counts guided picks alone.
## - **Off the model**: a comparable trace whose residual (pick less model) is larger than
##   the record's limit, `max(LimitFloorMs, LimitSigmas * sigma)`, `sigma` being 1.4826 times
##   the median absolute deviation (MAD) of the picks' own scatter about the record's fit.
## - **Far off the model**: a trace whose guided pick is not comparable, and whose first-pass
##   pick is confident and not inside that window, at most `FarOffMaxMs`, from the model,
##   and not before the model's intercept less the limit (no break comes before the first
##   possible arrival). Everything else with a model time is "no break found", never flagged.
## - **Off its neighbours**: a comparable trace whose residual differs from its neighbours'
##   estimate by more than `max(LimitFloorMs, StationSigmas * sigma')`. On each side, the rule
##   takes the median residual of up to `NeighbourCount` neighbours within `NeighbourReach`
##   comparable positions along the receiver line. It uses whichever of the left median, the
##   right median or their mean is nearest the trace's residual. `sigma'` is the robust scatter
##   of the differences from the mean of both sides over the record. This finds a wrong station
##   and tolerates a model that bends. A far-off trace is no neighbour (its first-pass pick
##   may be noise). The drift check looks up to `NeighbourReach` line positions away on each
##   side, skipping traces with no break found, stopping at the first comparable trace and
##   counting at most `NeighbourCount` traces a side.
##   A run of at least `DriftMinTraces` far-off traces excuses the trace when the first-pass
##   picks checked all depart from the model on the side the trace departs from its neighbours
##   (the shoulder of a drift wider than the window).
## - **A given model that does not match**: its median residual is past the limit, its
##   misfit's scatter is more than `MismatchSigmas` times the picks' own, or it finds fewer
##   than half the comparable traces the record's own fit finds.
## - **A source in the wrong place**: when the comparable traces' azimuths from the source
##   cover at least `LeanMinSpanDeg` degrees, the residuals are fitted (robustly) as `c0 +
##   a cos(az) + b sin(az)`. A constant `c0`, or a lean `sqrt(a² + b²)`, above
##   `max(StatementFloorMs, StatementSigmas * sigma)` is reported in `statement`; `sigma` is
##   the scatter left after that fit, so the lean does not widen what it is measured against.
##   Nothing is said of the source when a given model does not match: the model is the
##   likelier fault.
##
## One function (`applyRule`) decides all of it, so the flags, the counts and the statement
## cannot disagree.
##
## Known and accepted:
## - a guided pick one sample inside its window's edge is taken as a pick (at 4 ms, a trace 28 ms
##   late picked 16 ms late, one sample before the window's end, is off the model at +16 rather
##   than far off at +28);
## - a break before the window whose wavelet's body lies inside it is picked on that body (a
##   block 26 ms early is compared at about -6 ms and not flagged);
## - the shoulder's excuse cannot tell a drift from far-off noise that happens to lean the same
##   way: a wrong station beside two such noise picks is not off its neighbours.
##
## To build the model for comparison, use `fitBreakLine` (`qc/breakline`).
## For a custom fit, `trimmedModel` (`qc/breakfit`) starts from the closer
## half of the picks to a robust line, keeps picks within `TrimSigmas` sigmas
## (at least `TrimFloorMs`) of the fit, and refits up to `TrimRounds` times.

import std/[algorithm, fenv, math]
import ./breakfit

const
  GuideSigmas* = 4.0
    ## the guided search half-window is this many sigmas of the fit that guides the pass
  GuideMinMs* = 20.0
    ## the narrowest that half-window may be (ms)
  GuideMaxMs* = 100.0
    ## the widest that half-window may be (ms); also used when the scatter is not known
  LimitFloorMs* = 12.0     ## the smallest limit, on the model and on the neighbours (ms)
  LimitSigmas* = 3.0       ## the record's limit: this many sigmas of the comparable residuals
  StationSigmas* = 4.0
    ## the neighbours' limit: this many sigmas of the differences from both sides' mean
  NeighbourCount* = 3      ## neighbours on each side that set a station's expectation
  NeighbourReach* = 2 * NeighbourCount
    ## the farthest (in places along the line) a neighbour is looked for on each side
  MinNeighbours* = 3       ## the fewest usable neighbours (in all) a trace needs to be judged by them
  DriftMinTraces* = 2
    ## the fewest far-off traces next to a trace that make the drift it may be the shoulder of
  FarOffMaxMs* = 400.0
    ## the farthest a first-pass pick may be from the model to be "far off" it; farther is noise
  RangeBins* = 20          ## the offset bins `expectedRange` cuts the record into
  RangeBinTraces* = 10     ## the fewest traces a bin holds (a sparser one is merged outward)
  RangeShare* = 0.2
    ## the share of a bin's traces with a confident pick near the model below which no break is
    ## expected there
  RangeSupportedPercentile* = 0.95
    ## the expected range is never beyond this share of the supported picks' offsets
  MinLeanEigen* = 0.15
    ## the smaller eigenvalue of the azimuths' (cos, sin) scatter matrix, per trace, below which
    ## no lean is fitted (a full ring gives 0.5; a line through the source, 0)
  MismatchSigmas* = 2.0
    ## a given model whose misfit scatter is more than this many times the pick scatter does not
    ## match the record
  StatementFloorMs* = 10.0 ## the smallest lean or constant that is said (ms)
  StatementSigmas* = 2.0 ## ... or this many sigmas
  LeanMinSpanDeg* = 180.0 ## the azimuths must cover this much of the circle
  LeanMinTraces* = 20 ## the fewest comparable traces with an azimuth that the lean is fitted to

func guideWindowMs*(sigmaMs: float64): float64 =
  ## The guided search half-window (ms) for a fit whose robust scatter is `sigmaMs`:
  ## `GuideSigmas` times that scatter, never under `GuideMinMs` or over `GuideMaxMs`.
  ## A NaN or non-positive scatter is not a scatter, so the window is `GuideMaxMs`.
  if sigmaMs.isNaN or sigmaMs <= 0: GuideMaxMs
  else: clamp(GuideSigmas * sigmaMs, GuideMinMs, GuideMaxMs)

type
  RuleGeometry* = object
    ## Where each trace of a record is, and what the record's own fit says, as far as the rule
    ## needs. Empty arrays omit optional geometry or evidence.
    eligible*: seq[bool] ## the traces the model is about (the fitted sensor's)
    lines*: seq[seq[int]] ## Receiver lines in station order from `stationLines`.
                            ## An empty list uses record order.
    azimuth*: seq[float64] ## source to receiver, radians counter-clockwise from +x; NaN unknown
    offsetAbs*: seq[float64] ## |offset| per trace; NaN unknown (empty: every trace is in range)
    rangeMax*: float64 = NaN
      ## the largest offset at which a break is expected (`expectedRange`). This limit applies
      ## only when `offsetAbs` has one entry per trace. Traces beyond it are counted separately
      ## and never judged. NaN gives no limit
    firstMs*, firstConf*: seq[float64]
      ## the first (unguided) pass's pick and confidence per trace; empty: none. Two pickers can
      ## differ by a constant (one at the onset, one near the peak). Within one record, take the
      ## median of first minus guided over the traces where both have confidence 0.5 or more, and
      ## subtract it from every valid `firstMs` before the call. With few such pairs, leave the
      ## times as they are. Never take the median against a given model: that would hide the
      ## model's own error.
    ownSigmaMs*: float64 = NaN
      ## `misfitSigmaMs` from `applyRule` over the record's own fit with `guideWindowMs` set to
      ## the first pass's half-window. This scatter sets the limits for any model. NaN uses the
      ## scatter about the model being judged
    ownComparable*: int = -1
      ## `nComparable` from the same `applyRule` call over the record's own fit at the first
      ## pass's half-window, with this call's `rangeMax` and `offsetAbs` set. A given model that
      ## finds fewer than half as many comparable traces does not match. Use -1 when the count is
      ## unknown
    guideWindowMs*: float64 = GuideMaxMs
      ## the guided search half-window (ms) of the picks being judged: a confident pick this far
      ## from the model, or farther, is not comparable, and a first-pass pick as far or farther
      ## (at most `FarOffMaxMs`) is far off. `GuideMaxMs` when the scatter is not known

  LeanKind* = enum
    ## what the rule says of the source, as members of `BreakRule.statement`
    lkNone     ## nothing said (never put in `statement`: an empty set says nothing)
    lkConstant ## every pick is early or late by `constantMs`
    lkSide     ## the picks lean to one side by `leanMs`, earliest towards `earlyTowardDeg`

  BreakRule* = object
    ## What the rule found; per-trace seqs are indexed as the record's traces.
    comparable*, noBreak*, beyond*, farOff*, offModel*, offNeighbours*, flagged*: seq[bool]
      ## per trace, as the module doc names them; `flagged` is off the model, off its neighbours
      ## or far off
    firstPick*: seq[bool]
      ## comparable on the first pass's pick (`RuleGeometry.firstMs`): the guided one was not
    nComparable*, nNoBreak*, nBeyond*, nFarOff*, nOffModel*, nOffNeighbours*, nFlagged*: int
      ## the traces each of those masks holds
    nFirstPick*: int ## the comparable traces judged on the first pass's pick
    nInRange*: int ## traces with a model time within the expected offsets
    limitMs*: float64 ## the record limit (ms); NaN when there is no scatter to go by
    sigmaMs*: float64
      ## the pick scatter the limits come from (`ownSigmaMs`, else the comparable residuals')
    misfitSigmaMs*: float64 ## robust sigma of the comparable residuals about the model shown
    stationLimitMs*, stationSigmaMs*: float64
      ## the neighbours' limit (ms) and the scatter of the differences it comes from; NaN for none
    medianMs*: float64 ## median of the comparable residuals; NaN for none
    constantMs*: float64 ## Estimated constant timing shift in ms. NaN when unavailable.
    leanMs*: float64 ## Amplitude of the fitted directional timing variation, in ms.
                       ## NaN when unavailable.
    earlyTowardDeg*: float64 ## the angle (degrees from +x towards +y) the picks are earliest at
    statement*: set[LeanKind] ## Constant shift, directional lean, or both.
                                ## Empty on mismatch or when neither is found.
    mismatch*: bool ## a given model that does not match the record's breaks
    guideWindowMs*: float64 = GuideMaxMs
      ## the guided search half-window (ms) this rule applied

func isComparable*(pickMs, confidence, modelMs, bandMs: float64): bool {.inline.} =
  ## Whether a guided pick is compared with the model: of confidence from `ConfidentPick` and
  ## strictly inside `bandMs` (the guided half-window) of the model's time `modelMs`. On the
  ## band's edge is outside it, as the first or last sample of the search is.
  let d = pickMs - modelMs
  not d.isNaN and confidence >= ConfidentPick and abs(d) < bandMs

func isSupported*(pickMs, confidence, modelMs: float64; kept: bool;
    sigmaMs: float64): bool {.raises: [].} =
  ## Whether a first-pass pick supports the expected range (`expectedRange`'s `supported`):
  ## kept by the record's trimmed fit, of confidence from `ConfidentPick`, and within
  ## `max(TrimFloorMs, TrimSigmas * sigmaMs)` of its model time, the boundary included. A NaN
  ## scatter counts as 0, so the cut is `TrimFloorMs`; a NaN pick or model time is not within it.
  kept and confidence >= ConfidentPick and
    abs(pickMs - modelMs) <= max(TrimFloorMs, TrimSigmas * (if sigmaMs.isNaN: 0.0 else: sigmaMs))

func stationLines*(line, point: openArray[float64]; eligible: openArray[bool]):
    seq[seq[int]] =
  ## Groups eligible traces by receiver line in ascending order, with unknown lines
  ## grouped first. Orders each group by receiver point. If any point in a group is
  ## unknown, keeps that group in file order. Use NaN for unknown lines or points.
  ## The three arrays must have equal lengths.
  let n = line.len
  var groups: seq[(float64, seq[int])]
  for i in 0 ..< n:
    if eligible[i]:
      let key = if line[i].isNaN: -Inf else: line[i]
      var g = -1
      for j in 0 ..< groups.len:
        if groups[j][0] == key: g = j
      if g < 0:
        groups.add (key, @[i])
      else: groups[g][1].add i
  groups.sort(proc (a, b: (float64, seq[int])): int = cmp(a[0], b[0]))
  for (_, members) in groups:
    var ids = members
    var known = true
    for i in ids: known = known and not point[i].isNaN
    if known:
      var keyed: seq[(float64, int)]
      for i in ids: keyed.add (point[i], i)
      keyed.sort()
      ids = @[]
      for (_, i) in keyed: ids.add i
    result.add ids

func expectedRange*(offsetAbs: openArray[float64]; eligible, seen, supported: openArray[bool]):
    float64 =
  ## The largest offset at which a break is expected. Only eligible traces with finite,
  ## non-negative offsets contribute to the bins and supported picks. The largest such
  ## offset sets the width of `RangeBins` equal bins. A bin with fewer than `RangeBinTraces`
  ## traces merges with the next one out, a short last one with the one before.
  ## The range ends at the outer edge of
  ## the farthest bin where at least `RangeShare` of the traces have a `seen` pick (a comparable
  ## guided one), whatever lies between (a stretch of noise, dead traces or a drift the window
  ## misses does not end it when such bins lie beyond), and never beyond
  ## `RangeSupportedPercentile` of the offsets of the `supported` picks (those both passes agree
  ## on: a guided pick alone may be noise its window held). NaN when no trace has a supported
  ## pick at a usable offset. Uses the supported percentile if the bin width rounds to zero
  ## or no bin reaches `RangeShare`. The four arrays must have equal lengths.
  template usable(i: int): bool =
    eligible[i] and offsetAbs[i] >= 0.0 and offsetAbs[i] <= maximumPositiveValue(float64)

  var far = 0.0
  var held: seq[float64]
  for i in 0 ..< offsetAbs.len:
    if usable(i):
      far = max(far, offsetAbs[i])
      if supported[i]: held.add offsetAbs[i]
  if held.len == 0: return NaN
  held.sort()
  let top = held[min(held.high, max(0, int(ceil(RangeSupportedPercentile * float64(
    held.len))) - 1))]
  let width = far / float64(RangeBins)
  if width <= 0: return top
  var count, inBin = newSeq[int](RangeBins)
  for i in 0 ..< offsetAbs.len:
    if usable(i):
      let b = min(RangeBins - 1, int(offsetAbs[i] / width))
      inc count[b]
      if seen[i]: inc inBin[b]
  # the bins merged: (traces, seen, outer edge)
  var groups: seq[(int, int, float64)]
  var (c, h) = (0, 0)
  for b in 0 ..< RangeBins:
    c += count[b]
    h += inBin[b]
    if c >= RangeBinTraces:
      groups.add (c, h, width * float64(b + 1))
      (c, h) = (0, 0)
  if c > 0:
    if groups.len > 0:
      groups[^1][0] += c
      groups[^1][1] += h
      groups[^1][2] = far
    else: groups.add (c, h, far)
  var edge = NaN
  for (traces, got, outer) in groups:
    if float64(got) >= RangeShare * float64(traces): edge = outer
  if edge.isNaN: top else: min(edge, top)

func solve3(m: var array[3, array[4, float64]]): bool =
  ## Gauss elimination of the 3x4 system; false when singular.
  for c in 0 .. 2:
    var p = c
    for r in c + 1 .. 2:
      if abs(m[r][c]) > abs(m[p][c]): p = r
    if abs(m[p][c]) < 1e-12: return false
    swap(m[c], m[p])
    for r in 0 .. 2:
      if r != c:
        let f = m[r][c] / m[c][c]
        for k in c .. 3: m[r][k] -= f * m[c][k]
  true

func azimuthFit(res, az: openArray[float64]): tuple[c0, a, b: float64; ok: bool] =
  ## `res = c0 + a cos(az) + b sin(az)` by least absolute deviations (reweighted least
  ## squares, 40 rounds).
  result = (NaN, NaN, NaN, false)
  var w = newSeq[float64](res.len)
  for i in 0 ..< w.len: w[i] = 1.0
  var coef = [0.0, 0.0, 0.0]
  for round in 0 ..< 40:
    var m: array[3, array[4, float64]]
    for i in 0 ..< res.len:
      let row = [1.0, cos(az[i]), sin(az[i])]
      for r in 0 .. 2:
        for c in 0 .. 2: m[r][c] += w[i] * row[r] * row[c]
        m[r][3] += w[i] * row[r] * res[i]
    if not solve3(m): return
    for r in 0 .. 2: coef[r] = m[r][3] / m[r][r]
    for i in 0 ..< res.len:
      let fit = coef[0] + coef[1] * cos(az[i]) + coef[2] * sin(az[i])
      w[i] = 1.0 / max(abs(res[i] - fit), 0.25)
  result = (coef[0], coef[1], coef[2], true)

func coverageDeg(az: openArray[float64]): float64 =
  ## How much of the circle the azimuths (radians) cover: 360 less the widest gap.
  if az.len < 2: return 0
  var s = @az
  for a in s.mitems:
    a = a mod (2 * PI)
    if a < 0: a += 2 * PI
  s.sort()
  var gap = s[0] + 2 * PI - s[^1]
  for i in 1 ..< s.len: gap = max(gap, s[i] - s[i - 1])
  360.0 - gap * 180.0 / PI

func eigenMin(az: openArray[float64]): float64 =
  ## The smaller eigenvalue of the azimuths' scatter matrix [cos², cos sin; cos sin, sin²] per
  ## trace: 0.5 for a ring, 0 for traces all on one line through the source.
  var (cc, ss, cs) = (0.0, 0.0, 0.0)
  for a in az:
    cc += cos(a) * cos(a)
    ss += sin(a) * sin(a)
    cs += cos(a) * sin(a)
  let n = float64(az.len)
  (cc, ss, cs) = (cc / n, ss / n, cs / n)
  let tr = cc + ss
  let det = cc * ss - cs * cs
  (tr - sqrt(max(tr * tr - 4 * det, 0.0))) / 2

func sideMedian(ids: openArray[int]; k, dir: int; res: openArray[float64]):
    tuple[med: float64; count: int] =
  ## The median residual of up to `NeighbourCount` traces next to `ids[k]` in direction `dir`,
  ## looked for at most `NeighbourReach` places away (`ids` are the line's comparable traces).
  var near: seq[float64]
  var j = k + dir
  while j >= 0 and j < ids.len and near.len < NeighbourCount and abs(j - k) <= NeighbourReach:
    near.add res[ids[j]]
    j += dir
  (median(near), near.len)

func driftSide(line: openArray[int]; p, dir: int; side: float64; comparable, farOff: seq[bool];
    firstMs, modelMs: openArray[float64]): bool =
  ## Whether the traces next to `line[p]` in direction `dir` (at most `NeighbourReach` places
  ## away, a trace with no break found passed over) begin with a run of at least
  ## `DriftMinTraces` far-off traces, up to `NeighbourCount` looked at, whose first-pass picks
  ## all depart from the model on the side `side` (its sign) says.
  var run = 0
  var q = p + dir
  while q >= 0 and q < line.len and abs(q - p) <= NeighbourReach and run < NeighbourCount:
    let j = line[q]
    if j in 0 ..< comparable.len:
      if comparable[j]: break
      if farOff[j]:
        if (firstMs[j] - modelMs[j]) * side <= 0: return false
        inc run
    q += dir
  run >= DriftMinTraces

func applyRule*(pickMs, confidence, modelMs: openArray[float64]; g: RuleGeometry;
    given = false; interceptMs = NaN): BreakRule {.raises: [].} =
  ## The rule over one record: per trace, its pick, the pick's confidence and the model's time
  ## in ms (NaN where it has none). The three arrays must have equal lengths.
  ## Prefers a comparable guided pick, then a comparable first-pass pick. The traces `g.eligible` says are not part of it are not counted;
  ## those beyond `g.rangeMax` are counted apart and never judged. `given`: the model is one the
  ## user gave, which may not match the record (`mismatch`). `interceptMs` is the model time at
  ## offset 0. The inclusive lower bound for a far-off first-pass pick is `interceptMs - limitMs`,
  ## using `LimitFloorMs` when `limitMs` is unknown. A NaN intercept omits the bound.
  let n = pickMs.len
  let band = if g.guideWindowMs > 0 and g.guideWindowMs < Inf: g.guideWindowMs else: GuideMaxMs
  result = BreakRule(comparable: newSeq[bool](n), noBreak: newSeq[bool](n),
    beyond: newSeq[bool](n), farOff: newSeq[bool](n), offModel: newSeq[bool](n),
    offNeighbours: newSeq[bool](n), flagged: newSeq[bool](n), firstPick: newSeq[bool](n),
    limitMs: NaN, sigmaMs: NaN,
    misfitSigmaMs: NaN, stationLimitMs: NaN, stationSigmaMs: NaN, medianMs: NaN,
    constantMs: NaN, leanMs: NaN, earlyTowardDeg: NaN, guideWindowMs: band)
  var res = newSeq[float64](n)
  var all: seq[float64]
  let haveFirst = g.firstMs.len == n and g.firstConf.len == n
  for i in 0 ..< n:
    res[i] = NaN
    let live = (g.eligible.len != n or g.eligible[i]) and not modelMs[i].isNaN
    if live:
      let inRange = g.offsetAbs.len != n or g.rangeMax.isNaN or g.offsetAbs[i].isNaN or
        g.offsetAbs[i] <= g.rangeMax
      if not inRange:
        result.beyond[i] = true
        inc result.nBeyond
      else:
        inc result.nInRange
        # the guided pick; when it is not comparable, the first pass's (`firstPick`)
        var d = NaN
        if isComparable(pickMs[i], confidence[i], modelMs[i], band):
          d = pickMs[i] - modelMs[i]
        elif haveFirst and isComparable(g.firstMs[i], g.firstConf[i], modelMs[i], band):
          d = g.firstMs[i] - modelMs[i]
          result.firstPick[i] = true
          inc result.nFirstPick
        if d.isNaN: result.noBreak[i] = true # until the far-off test below
        else:
          res[i] = d
          result.comparable[i] = true
          all.add d
          inc result.nComparable
  result.misfitSigmaMs = robustSigma(all)
  result.sigmaMs = if g.ownSigmaMs.isNaN: result.misfitSigmaMs else: g.ownSigmaMs
  if all.len > 0: result.medianMs = median(all)
  if not result.sigmaMs.isNaN:
    result.limitMs = max(LimitFloorMs, LimitSigmas * result.sigmaMs)
    for i in 0 ..< n:
      if result.comparable[i] and abs(res[i]) > result.limitMs:
        result.offModel[i] = true
  # far off: the guided window holds no break, but the first pass found a confident one
  # outside it (on its edge is outside, as for the guided pick), near enough to be a station
  # placed wrongly, and not before any arrival can be
  let earliest = interceptMs - (if result.limitMs.isNaN: LimitFloorMs else: result.limitMs)
  for i in 0 ..< n:
    if result.noBreak[i]:
      if haveFirst and g.firstConf[i] >= ConfidentPick and not g.firstMs[i].isNaN:
        let d = abs(g.firstMs[i] - modelMs[i])
        if d >= band and d <= FarOffMaxMs and
            (earliest.isNaN or g.firstMs[i] >= earliest):
          (result.farOff[i], result.noBreak[i]) = (true, false)
          inc result.nFarOff
      if result.noBreak[i]: inc result.nNoBreak
  # the station rule, along each receiver line: against the median of up to NeighbourCount
  # comparable neighbours on each side (off the model or not: a stretch the model misses is
  # still the line's); a trace with fewer than MinNeighbours is not judged. A far-off trace is
  # no neighbour: its first-pass pick may be noise. A trace on the shoulder of a far-off run
  # that departs the same way (`driftSide`) is not flagged
  var local = newSeq[float64](n)
  var shoulder = newSeq[bool](n)
  for i in 0 ..< n: local[i] = NaN
  var lines = g.lines
  if lines.len == 0:
    lines = @[newSeq[int]()]
    for i in 0 ..< n: lines[0].add i
  # sigma' is that of the differences from both sides' mean (the ends' one-sided ones when no
  # trace has both): the nearer side's alone are narrower than the stations' real scatter, and
  # a limit from them flags healthy stations
  var diffs, ends: seq[float64]
  for line in lines:
    var ids, places: seq[int] # the line's comparable traces, and where they are in it
    for p, i in line:
      if i in 0 ..< n and result.comparable[i]:
        ids.add i
        places.add p
    for k in 0 ..< ids.len:
      let (ml, nl) = sideMedian(ids, k, -1, res)
      let (mr, nr) = sideMedian(ids, k, 1, res)
      if nl + nr >= MinNeighbours:
        let r = res[ids[k]]
        # with both sides: whichever of the left, the right and their mean is nearest (the mean
        # follows a steep stretch, one side a block's edge)
        var near = if nl == 0: mr
                   elif nr == 0: ml
                   elif abs(r - ml) <= abs(r - mr): ml
                   else: mr
        if nl > 0 and nr > 0 and abs(r - (ml + mr) / 2) < abs(r - near): near = (ml + mr) / 2
        local[ids[k]] = r - near
        if nl > 0 and nr > 0: diffs.add r - (ml + mr) / 2
        else: ends.add local[ids[k]]
        if haveFirst and local[ids[k]] != 0:
          shoulder[ids[k]] = driftSide(line, places[k], -1, local[ids[k]], result.comparable,
            result.farOff, g.firstMs, modelMs) or driftSide(line, places[k], 1, local[ids[k]],
            result.comparable, result.farOff, g.firstMs, modelMs)
  if diffs.len == 0: diffs = ends
  if diffs.len > 0:
    result.stationSigmaMs = robustSigma(diffs)
    result.stationLimitMs = max(LimitFloorMs, StationSigmas * result.stationSigmaMs)
    for i in 0 ..< n:
      if not local[i].isNaN and abs(local[i]) > result.stationLimitMs and not shoulder[i]:
        result.offNeighbours[i] = true
  for i in 0 ..< n:
    result.flagged[i] = result.offModel[i] or result.offNeighbours[i] or result.farOff[i]
    if result.offModel[i]: inc result.nOffModel
    if result.offNeighbours[i]: inc result.nOffNeighbours
    if result.flagged[i]: inc result.nFlagged
  # a given model that does not match the record: by its median, its misfit, or because it
  # finds far fewer breaks than the record's own fit (so the record's own fit never is one)
  if given and result.nInRange > 0:
    result.mismatch = (g.ownComparable > 0 and result.nComparable * 2 < g.ownComparable) or
      (not result.limitMs.isNaN and abs(result.medianMs) > result.limitMs) or
      (not g.ownSigmaMs.isNaN and not result.misfitSigmaMs.isNaN and
        result.misfitSigmaMs > MismatchSigmas * g.ownSigmaMs)
  # the source
  if all.len == 0: return
  var rs, az: seq[float64]
  if g.azimuth.len == n:
    for i in 0 ..< n:
      if result.comparable[i] and not g.azimuth[i].isNaN:
        rs.add res[i]
        az.add g.azimuth[i]
  # the bar is the scatter left after the fit: the one-parameter fit's (the misfit's) when
  # the azimuths cannot give a lean, else the lean's; never the picks' own scatter about the
  # record's fit, which a lean widens
  var bar = max(StatementFloorMs, StatementSigmas * result.misfitSigmaMs)
  var c0 = median(all) # the one-parameter fit, when the azimuths cannot give a lean
  if rs.len >= LeanMinTraces and coverageDeg(az) >= LeanMinSpanDeg and
      eigenMin(az) >= MinLeanEigen:
    let f = azimuthFit(rs, az)
    if f.ok:
      c0 = f.c0
      result.leanMs = sqrt(f.a * f.a + f.b * f.b)
      # the picks are earliest where the lean is most negative
      result.earlyTowardDeg = arctan2(-f.b, -f.a) * 180.0 / PI
      # the scatter left after the lean and the constant, not before: the lean itself would
      # otherwise widen the sigma it is measured against
      var left = newSeq[float64](rs.len)
      for i in 0 ..< rs.len:
        left[i] = rs[i] - (f.c0 + f.a * cos(az[i]) + f.b * sin(az[i]))
      bar = max(StatementFloorMs, StatementSigmas * robustSigma(left))
      if result.leanMs > bar: result.statement.incl lkSide
  result.constantMs = c0
  if abs(c0) > bar: result.statement.incl lkConstant
  # a given model that does not match is the likelier fault: nothing is said of the source
  if result.mismatch: result.statement = {}
