## Position QC over paired station coordinates.
## Seen fail with both queries returning empty results. The agreement, tolerance,
## usable-pair and argument checks were also removed one at a time.
## The seeded reference caught using the first x difference for an odd median.
## The count assertions fail with either factor's count or either compared field
## omitted, and with a nonzero count for a rejected factor.
## Raising the relative tolerance to 0.0101 accepted a pair just outside 1%.

import std/[algorithm, assertions, math, random]
import processSEG
import processSEG/qc/geometry as geometryModule

func stations(n: int): seq[StationPosition] =
  result = newSeq[StationPosition](n)
  for i in 0..<n:
    result[i] = StationPosition(x: 600_000 + 25 * float64(i), y: 5_000_000)

func scaled(p: StationPosition; factor: float64): StationPosition =
  StationPosition(x: p.x * factor, y: p.y * factor)

func shifted(p: StationPosition; dx, dy: float64): StationPosition =
  StationPosition(x: p.x + dx, y: p.y + dy)

func referencePairs(header, survey: seq[StationPosition]):
    seq[tuple[h, s: StationPosition]] =
  for i in 0..<survey.len:
    let (h, s) = (header[i], survey[i])
    if h != StationPosition() and s != StationPosition() and
        classify(h.x) notin {fcNan, fcInf, fcNegInf} and
        classify(h.y) notin {fcNan, fcInf, fcNegInf} and
        classify(s.x) notin {fcNan, fcInf, fcNegInf} and
        classify(s.y) notin {fcNan, fcInf, fcNegInf}:
      result.add (h, s)

func length(x, y: float64): float64 = sqrt(x * x + y * y)

func referenceUnits(header, survey: seq[StationPosition]): PositionUnitResult =
  let pairs = referencePairs(header, survey)
  result = PositionUnitResult(compared: pairs.len)
  if pairs.len > 0:
    for (factor, mismatch) in [(3.28084, pumHeaderFeet), (0.3048, pumHeaderMetres)]:
      var agree = 0
      for (h, s) in pairs:
        let (x, y) = (factor * s.x, factor * s.y)
        if length(h.x - x, h.y - y) <= length(x, y) / 100:
          inc agree
      if (pairs.len < 5 and agree == pairs.len) or agree * 5 > pairs.len * 4:
        return PositionUnitResult(kind: mismatch, count: agree, compared: pairs.len)

func sortedMiddle(values: seq[float64]): float64 =
  let ordered = values.sorted()
  (ordered[(ordered.len - 1) div 2] + ordered[ordered.len div 2]) / 2

func referenceShift(header, survey: seq[StationPosition]; tolerance: float64): PositionShift =
  let pairs = referencePairs(header, survey)
  result = PositionShift(compared: pairs.len)
  if pairs.len >= 5:
    var xs, ys: seq[float64]
    for (h, s) in pairs:
      xs.add(h.x - s.x)
      ys.add(h.y - s.y)
    let (dx, dy) = (sortedMiddle(xs), sortedMiddle(ys))
    if length(dx, dy) > tolerance:
      var agree = 0
      for i in 0..<xs.len:
        if length(xs[i] - dx, ys[i] - dy) <= tolerance:
          inc agree
      if agree * 5 > pairs.len * 4:
        result = PositionShift(count: agree, dx: dx, dy: dy, compared: pairs.len)

proc main*() =
  block empty_and_equal:
    let empty: seq[StationPosition] = @[]
    doAssert positionUnitMismatch(empty, empty) == PositionUnitResult(),
      "empty lists have no unit evidence"
    doAssert commonShift(empty, empty, 0) == PositionShift(), "empty lists have no shift"
    let survey = stations(5)
    doAssert positionUnitMismatch(survey, survey) == PositionUnitResult(compared: 5),
      "equal positions use the same units and all five pairs were compared"
    doAssert commonShift(survey, survey, 0) == PositionShift(compared: 5),
      "zero shift has no agreeing pairs and all five pairs were compared"

  block scale_distance:
    for (factor, mismatch) in [(3.28084, pumHeaderFeet), (0.3048, pumHeaderMetres)]:
      let near = StationPosition(x: 0.002, y: -0.004)
      let target = scaled(near, factor)
      doAssert geometryModule.positionUnitMismatch([target], [near]) ==
        PositionUnitResult(kind: mismatch, count: 1, compared: 1),
        "one agreeing station near the origin is enough and counts as one"
      doAssert positionUnitMismatch([shifted(target, 0, 0.001)], [near]) ==
        PositionUnitResult(compared: 1),
        "near the origin, a tiny absolute error can exceed one percent"
      let utm = stations(1)[0]
      doAssert positionUnitMismatch([shifted(scaled(utm, factor), 100, -100)], [utm]).kind ==
          mismatch,
        "UTM positions agree within a relative tolerance"
    let survey = StationPosition(x: 100 / 3.28084)
    doAssert scaled(survey, 3.28084).x == 100, "unit boundary fixture scales to exactly 100"
    doAssert positionUnitMismatch([StationPosition(x: 101)], [survey]).kind == pumHeaderFeet,
      "the one-percent boundary is inclusive"
    doAssert positionUnitMismatch([StationPosition(x: 101.001)], [survey]).kind == pumNone,
      "a station just outside one percent must be rejected"
    doAssert positionUnitMismatch([StationPosition(x: 100.8, y: 0.8)], [survey]).kind == pumNone,
      "the one-percent bound is a radial distance"

  block large_coordinates:
    let survey = StationPosition(x: 1e308, y: 1e308)
    doAssert positionUnitMismatch([survey], [survey]).kind == pumNone,
      "overflow when scaling must not imply a unit mismatch"
    let metres = scaled(survey, 0.3048)
    doAssert positionUnitMismatch([metres], [survey]).kind == pumHeaderMetres,
      "large finite coordinates can still indicate metres"

  block unit_agreement:
    for n in [4, 5, 100, 100_000]:
      let survey = stations(n)
      var header = newSeq[StationPosition](n)
      for i, p in survey: header[i] = scaled(p, 3.28084)
      doAssert positionUnitMismatch(header, survey) ==
        PositionUnitResult(kind: pumHeaderFeet, count: n, compared: n),
        "unanimous unit agreement passes"
      let agree = n * 4 div 5
      for i in agree..<n: header[i] = survey[i]
      doAssert positionUnitMismatch(header, survey) == PositionUnitResult(compared: n),
        "insufficient unit agreement gives count zero and keeps all compared pairs"
      if n >= 100:
        let above = n * 81 div 100
        for i in agree..<above: header[i] = scaled(survey[i], 3.28084)
        doAssert positionUnitMismatch(header, survey) ==
          PositionUnitResult(kind: pumHeaderFeet, count: above, compared: n),
          "81 percent is enough for a unit mismatch"

  block shift_agreement:
    for n in [1, 4, 5, 100, 100_000]:
      let survey = stations(n)
      var header = newSeq[StationPosition](n)
      for i, p in survey: header[i] = shifted(p, -3, 4)
      let expected =
        if n >= 5: PositionShift(count: n, dx: -3, dy: 4, compared: n)
        else: PositionShift(compared: n)
      doAssert commonShift(header, survey, 0) == expected,
        "at least five stations are required for a shift"
      if n >= 5:
        let agree = n * 4 div 5
        for i in agree..<n: header[i] = survey[i]
        doAssert commonShift(header, survey, 0) == PositionShift(compared: n),
          "80 percent is insufficient for a common shift"
        if n >= 100:
          let above = n * 81 div 100
          for i in agree..<above: header[i] = shifted(survey[i], -3, 4)
          doAssert commonShift(header, survey, 0) ==
            PositionShift(count: above, dx: -3, dy: 4, compared: n),
            "81 percent is enough for a common shift"

  block shift_distances:
    let survey = stations(5)
    var header = stations(5)
    for i, p in survey: header[i] = shifted(p, -3, 4)
    doAssert commonShift(header, survey, 5) == PositionShift(compared: 5),
      "shift magnitude must be strictly greater than tolerance"
    doAssert commonShift(header, survey, 4.5) == PositionShift(count: 5, dx: -3, dy: 4,
        compared: 5),
      "shift magnitude is Euclidean"
    for i, p in survey: header[i] = shifted(p, 0, 10)
    header[4] = shifted(survey[4], 3, 14)
    doAssert commonShift(header, survey, 5) == PositionShift(count: 5, dy: 10, compared: 5),
      "an outlier exactly one tolerance from the median counts"
    doAssert commonShift(header, survey, 4.5) == PositionShift(compared: 5),
      "agreement with the median uses Euclidean distance"

  block even_median:
    let survey = stations(6)
    var header = stations(6)
    for i, p in survey:
      header[i] = if i mod 2 == 0: shifted(p, 2, 8) else: shifted(p, 6, 4)
    doAssert commonShift(header, survey, 3) == PositionShift(count: 6, dx: 4, dy: 6, compared: 6),
      "even medians average both middle values separately for x and y"

  block missing_positions:
    for missing in [StationPosition(x: NaN, y: 1), StationPosition(x: 1, y: NaN),
        StationPosition(x: Inf, y: 1), StationPosition(x: 1, y: -Inf), StationPosition()]:
      let base = stations(7)
      for missingInHeader in [false, true]:
        var survey = base
        var header = newSeq[StationPosition](7)
        for i, p in survey: header[i] = shifted(p, 0, 25)
        for i in 5..6:
          if missingInHeader: header[i] = missing
          else: survey[i] = missing
        doAssert commonShift(header, survey, 1) == PositionShift(count: 5, dy: 25, compared: 5),
          "a missing position is excluded from the shift denominator"
        doAssert commonShift(header.toOpenArray(1, 5), survey.toOpenArray(1, 5), 1) ==
          PositionShift(compared: 4), "a missing position cannot meet the five-pair minimum"
        for i in 0..<5: header[i] = scaled(survey[i], 3.28084)
        doAssert positionUnitMismatch(header.toOpenArray(4, 5), survey.toOpenArray(4, 5)) ==
          PositionUnitResult(kind: pumHeaderFeet, count: 1, compared: 1),
          "a missing position is excluded from the unit denominator"
    let missing = [StationPosition(), StationPosition(x: Inf), StationPosition(y: NaN)]
    doAssert positionUnitMismatch(missing, missing) == PositionUnitResult(),
      "missing pairs give no unit evidence"
    doAssert commonShift(missing, missing, 0) == PositionShift(), "missing pairs give no shift"

  block invalid_arguments:
    let survey = stations(5)
    let empty: seq[StationPosition] = @[]
    doAssertRaises(ValueError): discard positionUnitMismatch(empty, survey)
    doAssertRaises(ValueError): discard commonShift(empty, survey, 1)
    doAssertRaises(ValueError): discard positionUnitMismatch(survey, empty)
    doAssertRaises(ValueError): discard commonShift(survey, empty, 1)
    for tolerance in [-1.0, NaN, Inf, -Inf]:
      doAssertRaises(ValueError): discard commonShift(empty, empty, tolerance)

  block randomized_reference:
    var rng = initRand(4853)
    for trial in 0..<300:
      let n = rng.rand(70)
      var header, survey: seq[StationPosition]
      let factor = [1.0, 3.28084, 0.3048][trial mod 3]
      let tolerance = float64(rng.rand(3..12))
      let agree = rng.rand(60..100)
      for i in 0..<n:
        let p = StationPosition(x: float64(rng.rand(500_000..600_000)),
          y: float64(rng.rand(-5_000_000 .. -4_000_000)))
        let close = shifted(scaled(p, factor), 7 + float64(rng.rand(-3..3)),
          -25 + float64(rng.rand(-3..3)))
        survey.add(if rng.rand(30) == 0: StationPosition() else: p)
        header.add(if rng.rand(30) == 0: StationPosition(x: NaN)
          elif rng.rand(1..100) <= agree: close
          else: shifted(p, 123, 456))
      doAssert positionUnitMismatch(header, survey) == referenceUnits(header, survey),
        "unit check differs from the reference in trial " & $trial
      doAssert commonShift(header, survey, tolerance) == referenceShift(header, survey, tolerance),
        "shift check differs from the reference in trial " & $trial

when isMainModule: main()
