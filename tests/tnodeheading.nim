## Synthetic first motions for the heading fit. Replacing fitHeading with a
## default result fails the shot count and heading. Replacing motionOf with a
## successful empty value fails the window and component checks. Removing
## the trim, coverage, handedness or polarity guards fails the named cases.
## Lowering the roundoff floor to 1e-9 trims a clean float32 gather.
## Without the MaxReach check the tilted and misplaced half circles and the 240 degree
## ring answer unmarked. With hfAlongLine only on narrow lines, four parallel lines and
## lines crossing at 30 degrees do. Without the standard error in that check the half
## circle with alternating errors answers. Dropping the length of any one trace from
## motionOf's window check fails that component's short trace.

import std/[algorithm, assertions, math, random, strformat]
import processSEG/nodes/[frame, heading]
import utils/[allocs, synth]

const
  Heading = 354.0
  Depth = 100.0
  Arrival = 40.0
  Dt = 2.0
  Samples = 41

type
  Shot[T] = array[4, array[Samples, T]]
  Survey = object
    motions: seq[ShotMotion]
    bearings, offsets: seq[float64]
  Layout = enum
    around, half, quarter, line, crossing, ring240, parallelLines, narrowCross
  Polarity = enum
    normal, xReversed, yReversed, xyReversed, pressureReversed, zReversed, pzReversed

func pulse(center: float64): array[Samples, float64] =
  for i, value in result.mpairs:
    value = ricker(float64(i) * Dt - center, 30)

const
  Direct = pulse(Arrival + 6)
  Refracted = pulse(Arrival - 10)

func angularError(a, b: float64): float64 =
  abs(floorMod(a - b + 180, 360) - 180)

proc traces[T: SampleType](bearing, offset, pitch, gainY: float64, polarity: Polarity,
    heading = Heading, depth = Depth): Shot[T] =
  let
    angle = degToRad(bearing)
    m = initRotation(heading, pitch).matrix
    horizontal = offset / hypot(offset, depth)
    vertical = depth / hypot(offset, depth)
    north = horizontal * cos(angle)
    east = horizontal * sin(angle)
  for c in 0..2:
    let
      horizontalInSensor = m[0][c] * north + m[1][c] * east
      verticalInSensor = m[2][c] * vertical
      direct = horizontalInSensor + verticalInSensor
      refracted = horizontalInSensor - verticalInSensor
    for i in 0..<Samples:
      result[c][i] = T(direct * Direct[i] + (if offset >= depth: 0.6 * refracted * Refracted[i]
        else: 0.0))
  for i in 0..<Samples:
    result[3][i] = T(-Direct[i] - (if offset >= depth: 0.6 * Refracted[i] else: 0.0))
  let
    signX = if polarity in {xReversed, xyReversed}: -1.0 else: 1.0
    signY = if polarity in {yReversed, xyReversed}: -gainY else: gainY
    signZ = if polarity in {zReversed, pzReversed}: -1.0 else: 1.0
    signP = if polarity in {pressureReversed, pzReversed}: -1.0 else: 1.0
  for c, sign in [signX, signY, signZ, signP]:
    for v in result[c].mitems:
      v *= T(sign)

proc motion[T: SampleType](shot: Shot[T], pressure: bool, arrival = Arrival): ShotMotion =
  if pressure:
    motionOf(shot[0], shot[1], shot[2], shot[3], Dt, 0, arrival)
  else:
    motionOf(shot[0], shot[1], shot[2], [], Dt, 0, arrival)

proc survey[T: SampleType](rng: var Rand, n = 200, steep = 20, layout = around,
    polarity = normal, pressure = true, noise = 0.1, pitch = 0.0, wrongPosition = 0.0,
    gainY = 1.0, foreign = false, nearLine = 0.0, scatter = 3.0, minFar = 100.0,
    heading = Heading, depth = Depth): Survey =
  for i in 0..<n:
    let
      along = if layout == parallelLines: rng.rand(-800.0..800.0) else: 0.0
      across = (float64(i mod 4) - 1.5) * 64
      bearing =
        case layout
        of around: rng.rand(360.0)
        of half: 40 + rng.rand(180.0)
        of quarter: 40 + rng.rand(90.0)
        of line: 40.0 + float64(i mod 2) * 180 + rng.rand(nearLine)
        of crossing: 40.0 + float64(i mod 4) * 90
        of ring240: 40 + rng.rand(240.0)
        of parallelLines: 40 + radToDeg(arctan2(across, along))
        of narrowCross: 40.0 + float64(i mod 2) * 180 + float64(i mod 4 div 2) * 30
      offset =
        if layout == parallelLines: hypot(along, across)
        elif i < steep: 55 + rng.rand(40.0)
        else: minFar + rng.rand(800 - minFar)
      direction = if foreign and i mod 5 == 0: bearing + 65 else: bearing
      angle = rng.gauss(direction, scatter)
      sourceAngle = degToRad(bearing)
      north = offset * cos(sourceAngle)
      east = offset * sin(sourceAngle) + wrongPosition
    var shot = traces[T](angle, offset, pitch, gainY, polarity, heading, depth)
    for c in 0..3:
      shot[c].addNoise(noise * offset / 500, seed = rng.rand(1..1_000_000_000).int64)
    result.motions.add motion(shot, pressure)
    result.bearings.add radToDeg(arctan2(east, north))
    result.offsets.add hypot(north, east)

proc fit(s: Survey, params = HeadingParams(), depth = Depth): HeadingFit =
  fitHeading(s.motions, s.bearings, s.offsets, depth, params)

proc assertGood(f: HeadingFit, tolerance: float64) =
  doAssert angularError(f.headingDeg, Heading) <= tolerance, $f

proc windows() =
  let shot = traces[float64](42, 70, 0, 1, normal)
  doAssert motion(shot, true).why == smOk, "valid arrival window"
  doAssert motion(shot, true, 11).why == smWindowOutside, "window starts before trace"
  doAssert motion(shot, true, 47).why == smWindowOutside, "window ends after trace"
  doAssert motion(shot, true, NaN).why == smWindowOutside, "missing arrival"
  doAssert motion(shot, true, 12).why == smOk and motion(shot, true, 46).why == smOk,
    "the window can touch either end"
  doAssert motionOf(shot[0], shot[1], shot[2], shot[3], Dt, 5, 45).why == smOk,
    "absolute arrival includes trace start"
  for short in 0..3:
    template trace(c: int): untyped =
      shot[c].toOpenArray(0, if c == short: 30 else: Samples - 1)
    doAssert motionOf(trace(0), trace(1), trace(2), trace(3), Dt, 0, Arrival).why ==
      smWindowOutside, "window ends after component " & $short
    if short < 3:
      doAssert motionOf(trace(0), trace(1), trace(2), [], Dt, 0, Arrival).why ==
        smWindowOutside, "without pressure, window ends after component " & $short
  doAssert motionOf(shot[0], shot[1], shot[2], shot[3], Dt, 0, Arrival, 0, 0).why ==
    smWindowOutside, "a single sample cannot give a covariance"
  doAssertRaises ValueError:
    discard motionOf(shot[0], shot[1], shot[2], shot[3], 0, 0, Arrival)
  doAssertRaises ValueError:
    discard motionOf(shot[0], shot[1], shot[2], shot[3], Dt, 0, Arrival, -1, 34)
  for c in 0..3:
    var broken = shot
    broken[c][20] = NaN
    doAssert motion(broken, true).why == smDeadComponent, "NaN in component " & $c
    broken[c] = default(typeof(broken[c]))
    doAssert motion(broken, true).why == smDeadComponent, "dead component " & $c
  var outside = shot
  outside[0][0] = NaN
  doAssert motion(outside, true).why == smOk, "samples outside the window are ignored"
  var used: ShotMotion
  let allocations = allocsIn:
    for i in 1..100:
      used = motion(shot, true)
  doAssert used.why == smOk and allocations == 0, "motionOf allocates per shot"

proc layouts(rng: var Rand) =
  var cleanRng = rng
  let clean = survey[float32](cleanRng, n = 24, steep = 24, noise = 0, scatter = 0).fit
  doAssert clean.why == {} and clean.used == 24, "float32 roundoff is within the trim floor"
  assertGood(clean, 1e-5)

  let all = survey[float32](rng)
  let regular = all.fit
  doAssert regular.used + regular.leftOut == all.motions.len and regular.used >= 190,
    "all-round shot counts"
  assertGood(regular, 0.9)
  doAssert regular.why == {} and regular.steepShots >= 8 and regular.otherDeg.isNaN, $regular
  doAssert regular.errorDeg in 0.12..0.6 and regular.spanDeg > 330, $regular

  let halfFit = survey[float64](rng, layout = half).fit
  assertGood(halfFit, 1.6)
  doAssert halfFit.errorDeg > regular.errorDeg * 1.7, "once-round term inflates error on one side"
  let quarterFit = survey[float32](rng, layout = quarter).fit
  doAssert hfOneSided in quarterFit.why and quarterFit.headingDeg.isNaN, "quarter circle"
  let oneEnd = survey[float32](rng, layout = line)
  doAssertRaises ValueError:
    discard fitHeading(oneEnd.motions, [], oneEnd.offsets, Depth)
  doAssertRaises ValueError:
    discard fitHeading(oneEnd.motions, oneEnd.bearings, oneEnd.offsets, NaN)
  var endOnly: Survey
  for i in countup(0, oneEnd.motions.high, 2):
    endOnly.motions.add oneEnd.motions[i]
    endOnly.bearings.add oneEnd.bearings[i]
    endOnly.offsets.add oneEnd.offsets[i]
  let narrow = endOnly.fit
  doAssert hfOneSided in narrow.why and narrow.headingDeg.isNaN, "one end of a line"
  let endFit = fitHeading(oneEnd.motions.toOpenArray(0, 0), [40.0], [100.0], Depth)
  doAssert hfTooFew in endFit.why and endFit.headingDeg.isNaN, "too few shots"
  let lineFit = oneEnd.fit
  assertGood(lineFit, 1.4)
  doAssert hfAlongLine in lineFit.why and lineFit.errorDeg.isNaN, "one line error is undefined"
  let unequal = survey[float32](rng, layout = line, gainY = 0.8).fit
  doAssert hfAlongLine in unequal.why and angularError(unequal.headingDeg, Heading) in 3.0..9.0,
    "one-line unequal sensitivities can give a biased heading"
  var lineRng = rng
  let corridor = survey[float32](lineRng, layout = line, nearLine = 10).fit
  doAssert hfAlongLine in corridor.why and corridor.errorDeg.isNaN, "narrow two-ended corridor"
  let opened = survey[float32](lineRng, layout = line, nearLine = 24).fit
  doAssert hfAlongLine in opened.why and opened.errorDeg > 0, "wider corridor resolves error"
  let crossed = survey[float32](rng, layout = crossing).fit
  assertGood(crossed, 1.4)
  doAssert crossed.why == {}, "directed crossing lines determine handedness"
  let axis = survey[float32](rng, pressure = false).fit
  doAssert min(angularError(axis.headingDeg, Heading), angularError(axis.otherDeg, Heading)) < 1
  doAssert hfAxisOnly in axis.why and angularError(axis.headingDeg, axis.otherDeg) > 179.9999,
    "no pressure gives two opposite headings: " & $axis
  let axes = survey[float32](rng, steep = 0, layout = crossing, pressure = false,
    minFar = 300).fit
  doAssert {hfAxisOnly, hfHandednessOpen} <= axes.why, "far crossing axes hide handedness"
  let nearAxes = survey[float64](rng, layout = crossing, pressure = false).fit
  doAssert nearAxes.why == {hfAxisOnly}, "steep verticals distinguish crossing-line handedness"
  var sparseRng = rng
  let sparseAxes = survey[float64](sparseRng, layout = crossing, steep = 4, pressure = false).fit
  doAssert hfHandednessOpen in sparseAxes.why, "four steep shots cannot settle handedness"

  # A wide span alone cannot save a layout with no independent cosine term.
  var imbalanced: Survey
  for i in 0..<80:
    let angle = if i == 0: 43.0 elif i == 1: 237.0 else: 140.0 + float64(i mod 2)
    imbalanced.motions.add motion(traces[float64](angle, 75, 0, 1, normal), true)
    imbalanced.bearings.add angle
    imbalanced.offsets.add 75
  let weak = imbalanced.fit
  doAssert weak.spanDeg > 180 and weak.why == {hfOneSided}, "ill-conditioned once-round fit"

  # Alternating errors on a half circle leave no once-round term, only its uncertainty.
  for error in [1.0, 9.0]:
    var alternating: Survey
    for i in 0..<24:
      let
        angle = 40 + float64(i) * 180 / 23
        direction = if i mod 2 == 0: angle + error else: angle - error
      alternating.motions.add motion(traces[float64](direction, 75, 0, 1, normal), true)
      alternating.bearings.add angle
      alternating.offsets.add 75
    let f = alternating.fit
    doAssert f.why == (if error == 1: {} else: {hfOneSided}), "own error on one side: " & $f

  var trimmed: Survey
  for i in 0..<19:
    let
      angle = (float64(i) + 0.3) * 360 / 19
      direction = if i == 0: angle + 45 else: angle
    trimmed.motions.add motion(traces[float64](direction, 75, 0, 1, normal), true)
    trimmed.bearings.add angle
    trimmed.offsets.add 75
  let under = trimmed.fit
  doAssert under.used == 18 and under.why == {hfTooFew}, "too few shots after trimming"

  var split, spread, invalidGeometry, windowOnly: Survey
  for i in 0..<60:
    let
      angle = float64(i) * 6 + 0.2
      splitAngle = if i mod 5 < 2: angle + 65 else: angle
      spreadAngle = angle + (if i mod 2 == 0: -18.0 else: 18.0)
      clean = motion(traces[float64](angle, 75, 0, 1, normal), true)
    split.motions.add motion(traces[float64](splitAngle, 75, 0, 1, normal), true)
    split.bearings.add angle
    split.offsets.add 75
    spread.motions.add motion(traces[float64](spreadAngle, 75, 0, 1, normal), true)
    spread.bearings.add angle
    spread.offsets.add 75
    invalidGeometry.motions.add clean
    invalidGeometry.bearings.add angle
    invalidGeometry.offsets.add 0
    windowOnly.motions.add ShotMotion()
    windowOnly.bearings.add angle
    windowOnly.offsets.add 75
  let noConsensus = split.fit
  doAssert noConsensus.why == {hfScattered} and noConsensus.used == 36 and
    noConsensus.spreadDeg < 1e-6, "narrow cluster with too little support"
  let wide = spread.fit
  doAssert wide.why == {hfScattered} and wide.spreadDeg > 16, "spread beyond the limit"
  doAssert invalidGeometry.fit.why == {hfTooFew}, "invalid bearings or offsets are left out"
  doAssert windowOnly.fit.why == {hfTooFew}, "shots without a window are left out"
  let scattered = survey[float64](rng, noise = 1.0).fit
  doAssert hfScattered in scattered.why and scattered.headingDeg.isNaN, "scattered first motion"
  let tilt = survey[float64](rng, pitch = 15).fit
  assertGood(tilt, 2.0)
  doAssert tilt.onceRoundDeg > regular.onceRoundDeg, "tilt produces a once-round term"
  let shifted = survey[float64](rng, wrongPosition = 20).fit
  assertGood(shifted, 2.0)
  doAssert shifted.onceRoundDeg > regular.onceRoundDeg, "position error produces a once-round term"
  let foreign = survey[float64](rng, foreign = true).fit
  assertGood(foreign, 1.3)
  doAssert foreign.leftOut in 39..50, "robust trim of foreign shots"

  var mixed = all
  for i in 0..<mixed.motions.len:
    let angle = mixed.bearings[i]
    mixed.motions[i] = motion(traces[float64](angle, mixed.offsets[i], 0, 1, normal), i mod 2 == 0)
  let mixedFit = mixed.fit
  assertGood(mixedFit, 1e-6)
  doAssert mixedFit.used == mixed.motions.len and mixedFit.why == {}, "mixed pressure availability"

  var omitted = all
  omitted.motions[0] = motion(traces[float64](42, 70, 0, 1, normal), true, 0)
  var bad = traces[float64](42, 70, 0, 1, normal)
  bad[1][20] = NaN
  omitted.motions[1] = motion(bad, true)
  omitted.bearings[2] = NaN
  omitted.offsets[3] = 0
  let partial = omitted.fit
  doAssert hfDeadComponent in partial.why and partial.leftOut >= 4, "invalid shots left out"
  assertGood(partial, 0.9)
  for m in omitted.motions.mitems:
    m = motion(bad, true)
  let dead = omitted.fit
  doAssert {hfDeadComponent, hfTooFew} <= dead.why and dead.leftOut == all.motions.len and
    dead.headingDeg.isNaN, "dead gather"

  var chunked: Survey
  for chunk in countdown(3, 0):
    for i in countdown(chunk * 50 + 49, chunk * 50):
      chunked.motions.add all.motions[i]
      chunked.bearings.add all.bearings[i]
      chunked.offsets.add all.offsets[i]
  let reverse = chunked.fit
  doAssert regular.why == reverse.why and regular.headingDeg == reverse.headingDeg and
    regular.errorDeg == reverse.errorDeg and regular.spreadDeg == reverse.spreadDeg and
    regular.otherSpreadDeg == reverse.otherSpreadDeg and
    regular.onceRoundDeg == reverse.onceRoundDeg and regular.spanDeg == reverse.spanDeg and
    regular.used == reverse.used and regular.leftOut == reverse.leftOut and
    regular.steepShots == reverse.steepShots, "fit changed when shot chunks were reordered"

  var shot = traces[float64](42, 500, 0, 1, normal)
  initRotation(regular.headingDeg).toRadial(42).rotate(shot[0], shot[1], shot[2])
  doAssert shot[0][23] > 0.65 and abs(shot[1][23]) < 0.02, "first motion should be radial"

proc polarities(rng: var Rand) =
  for polarity in [xReversed, yReversed]:
    let s = survey[float32](rng, polarity = polarity)
    let mirrored = s.fit
    doAssert hfMirrored in mirrored.why and mirrored.headingDeg.isNaN and
      mirrored.otherSpreadDeg < 6, "one reversed horizontal or a left-handed set"
    let left = s.fit(HeadingParams(handed: hdLeft))
    let expected = if polarity == xReversed: Heading + 180 else: Heading
    doAssert angularError(left.headingDeg, expected) < 1 and left.why == {}, $left
  for polarity in [pressureReversed, zReversed]:
    let mismatch = survey[float32](rng, polarity = polarity).fit
    doAssert mismatch.why == {hfPolarityMismatch} and mismatch.steepShots >= 8 and
      angularError(mismatch.headingDeg, mismatch.otherDeg) > 179.9999 and
      min(angularError(mismatch.headingDeg, Heading), angularError(mismatch.otherDeg, Heading)) < 1,
      "steep shots catch a reversed hydrophone or vertical: " & $mismatch
  let few = survey[float32](rng, steep = 3, polarity = pressureReversed).fit
  doAssert few.why == {hfFewSteep} and few.steepShots == 3 and few.otherDeg.isNaN and
    abs(angularError(few.headingDeg, Heading) - 180) < 1, "few steep shots leave pressure alone"
  for polarity in [xyReversed, pzReversed]:
    let blind = survey[float32](rng, polarity = polarity).fit
    # No data here can reveal either simultaneous reversal.
    doAssert blind.why == {} and blind.steepShots >= 8 and blind.errorDeg < 0.6 and
      abs(angularError(blind.headingDeg, Heading) - 180) < 1 and blind.otherDeg.isNaN,
      "blind simultaneous reversal"

proc studyRows(rng: var Rand) =
  # A small fixed-seed ensemble of independent synthetic nodes per study row.
  # Compare the degree errors of the answers and the frequency of refusals.
  const Trials = 96
  type Study = enum
    baseline, forty, twenty, moderateNoise, strongNoise, tilted, shifted, foreignShots,
    halfCircle, quarterCircle, oneLine, unequalLine, axisOnly
  for row in Study:
    var errors, reported, spreads: seq[float64] = @[]
    for trial in 0..<Trials:
      let
        n = if row == forty: 40 elif row == twenty: 20 else: 200
        noise = if row == moderateNoise: 0.5 elif row == strongNoise: 1.0 else: 0.1
        pitch = if row == tilted: 15.0 else: 0.0
        position = if row == shifted: 20.0 else: 0.0
        gainY = if row == unequalLine: 0.8 else: 1.0
        heading = rng.rand(360.0)
        layout = case row
          of halfCircle: half
          of quarterCircle: quarter
          of oneLine, unequalLine: line
          else: around
        f = survey[float32](rng, n, steep = min(20, n div 10), layout = layout,
          pressure = row != axisOnly, noise = noise, pitch = pitch, wrongPosition = position,
          gainY = gainY, foreign = row == foreignShots, heading = heading).fit
      spreads.add f.spreadDeg
      if not f.headingDeg.isNaN:
        let error = angularError(f.headingDeg, heading)
        errors.add (if row == axisOnly: min(error, angularError(f.otherDeg, heading)) else: error)
        if not f.errorDeg.isNaN:
          reported.add f.errorDeg
    errors.sort()
    reported.sort()
    spreads.sort()
    let
      median = if errors.len == 0: NaN else: errors[errors.len div 2]
      p95 = if errors.len == 0: NaN else: errors[int(ceil(0.95 * float64(errors.len))) - 1]
      own = if reported.len == 0: NaN else: reported[reported.len div 2]
    let bad = errors.len - errors.upperBound(5.0)
    echo &"{row}: {errors.len}/{Trials}, median {median:.2f}, p95 {p95:.2f}, own {own:.2f}" &
      &", over 5 {bad}, spread p10 {spreads[Trials div 10]:.2f} p50 {spreads[Trials div 2]:.2f}"
    case row
    of baseline:
      doAssert errors.len == Trials and p95 < 0.9 and own in 0.2..0.45, $row
    of forty:
      doAssert errors.len >= 93 and p95 < 1.8, $row
    of twenty:
      doAssert errors.len in 68..94 and p95 < 2.6, $row
    of moderateNoise:
      doAssert errors.len in 5..24 and p95 < 4.5 and errors[^1] < 5, $row
    of strongNoise, quarterCircle:
      doAssert errors.len == 0, $row
    of tilted, shifted, foreignShots:
      doAssert errors.len >= 93 and median < 0.9 and errors[^1] < 5, $row
    of halfCircle:
      doAssert errors.len >= 93 and p95 < 1.7 and own > 0.5, $row
    of oneLine:
      doAssert errors.len == Trials and p95 < 1.1 and own.isNaN, $row
    of unequalLine:
      doAssert errors.len == Trials and median in 3.0..7.0 and p95 > 5, $row
    of axisOnly:
      doAssert errors.len == Trials and p95 < 0.95, $row

proc layoutRows(rng: var Rand) =
  # Layouts where a tilt, a wrong node position or unequal sensitivities turn the mean by more
  # than 5 degrees, and level nodes on sound layouts, which must keep an unmarked answer.
  const Trials = 32
  type Row = enum
    deepTilt5, deepTilt15, half40m, half60m, half100m, ring100m,
    parallelWeakY, parallelStrongY, narrowWeakY, narrowStrongY,
    allRound, allRound40, halfCircle, ring, rightAngle
  for row in Row:
    let depth = if row == deepTilt5: 1000.0 elif row == deepTilt15: 300.0 else: Depth
    var silent, unmarked, refused, marked = 0
    for trial in 0..<Trials:
      let
        heading = rng.rand(360.0)
        layout = case row
          of deepTilt5, deepTilt15, half40m, half60m, half100m, halfCircle: half
          of ring100m, ring: ring240
          of parallelWeakY, parallelStrongY: parallelLines
          of narrowWeakY, narrowStrongY: narrowCross
          of rightAngle: crossing
          of allRound, allRound40: around
        f = survey[float32](rng, n = if row == allRound40: 40 else: 200, layout = layout,
          pitch = (if row == deepTilt5: 5.0 elif row == deepTilt15: 15.0 else: 0.0),
          depth = depth, noise = (if row == deepTilt5: 0.033 else: 0.1),
          wrongPosition = (case row
            of half40m: 40.0
            of half60m: 60.0
            of half100m, ring100m: 100.0
            else: 0.0),
          gainY = (case row
            of parallelWeakY, narrowWeakY: 0.8
            of parallelStrongY, narrowStrongY: 1.25
            else: 1.0),
          heading = heading).fit(depth = depth)
        plain = f.why <= {hfFewSteep}
      unmarked += int(plain)
      refused += int(f.why == {hfOneSided} and f.headingDeg.isNaN)
      marked += int(hfAlongLine in f.why and f.errorDeg > 0)
      silent += int(plain and angularError(f.headingDeg, heading) > 5)
    echo &"{row}: unmarked {unmarked}/{Trials}, refused {refused}, marked {marked}, silent {silent}"
    doAssert silent <= 1, $row
    case row
    of deepTilt5, deepTilt15, half40m, half60m, half100m, ring100m:
      doAssert unmarked <= 2 and refused >= Trials div 2, $row
    of parallelWeakY, parallelStrongY, narrowWeakY, narrowStrongY:
      doAssert marked == Trials, $row
    of allRound, allRound40, halfCircle, ring, rightAngle:
      doAssert unmarked >= Trials - 2, $row

proc main*() =
  windows()
  var rng = initRand(85431)
  layouts(rng)
  polarities(rng)
  rng = initRand(85431)
  studyRows(rng)
  layoutRows(rng)

when isMainModule: main()
