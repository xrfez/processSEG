## Synthetic first motions for the heading fit. Removing the retained-shot turn terms,
## substituting depth/offset for the vertical slope, or skipping a size check fails the
## named cases. Restoring a layout refusal or a layout-dependent error fails the answered
## quarter, line and half-circle cases. Removing the trim, handedness or polarity guards
## fails the named cases. Lowering the roundoff floor to 1e-9 trims a clean float32 gather.
## Omitting a component from the window length check fails its short trace.
##
## Of the hand's rule, each removed alone: without the sizes in `handSlopeError` the rows of
## one line and one end name a hand, without its scatter term the line with small sizes does.
## Taking the mirror's mean over its own kept shots, or naming a hand when both frames are
## supported or one is refused, fails its named case. So does dropping the vertical rule, its
## condition of no hydrophone, the check for equal bearings, the centre of a mirror frame
## without a mean, or the 16 degree limit.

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
  Hydrophone = enum
    full, none, everyOther
  Survey = object
    shots: seq[Shot[float32]] # empty for float64 surveys
    motions: seq[ShotMotion]
    bearings, offsets: seq[float64]
  Layout = enum
    around, half, quarter, line, crossing, ring240, parallelLines, lines3, oneSidedLine, besideLine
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
    heading = Heading, depth = Depth, gainX = 1.0, tiltAz = 0.0,
    headWave = false): Shot[T] =
  let
    # Express the shot in the tilt frame and pitch about that frame's east axis.
    angle = degToRad(bearing - heading - tiltAz)
    m = rotationFromAngles(0, pitch, -tiltAz, aoZYX).matrix
    horizontal = if headWave: 1500.0 / 1800 else: offset / hypot(offset, depth)
    vertical = if headWave: -sqrt(1 - horizontal * horizontal) else: depth / hypot(offset, depth)
    hasSecondPulse = not headWave and offset >= depth
    north = horizontal * cos(angle)
    east = horizontal * sin(angle)
  for c in 0..2:
    let
      horizontalInSensor = m[0][c] * north + m[1][c] * east
      verticalInSensor = m[2][c] * vertical
      direct = horizontalInSensor + verticalInSensor
      refracted = horizontalInSensor - verticalInSensor
    for i in 0..<Samples:
      result[c][i] = T(direct * Direct[i] + (if hasSecondPulse: 0.6 * refracted * Refracted[i]
        else: 0.0))
  for i in 0..<Samples:
    result[3][i] = T(-Direct[i] - (if hasSecondPulse: 0.6 * Refracted[i] else: 0.0))
  let
    signX = if polarity in {xReversed, xyReversed}: -gainX else: gainX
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
    heading = Heading, depth = Depth, gainX = 1.0, crossAngle = 90.0,
    tiltAz = 0.0, positionAz = 90.0, oppositeNear = false, areaOffsets = false,
    ownNoise = false): Survey =
  # `ownNoise` seeds the noise of each component by itself, which is slower. The turn bands of
  # `layoutRows` were set with those draws.
  for i in 0..<n:
    let
      along = if layout in {parallelLines, besideLine}: rng.rand(-800.0..800.0) else: 0.0
      across = if layout == besideLine: 60.0 else: (float64(i mod 4) - 1.5) * 64
      bearing =
        case layout
        of around: rng.rand(360.0)
        of half: 40 + rng.rand(180.0) + (if oppositeNear and i < steep: 180.0 else: 0.0)
        of quarter: 40 + rng.rand(90.0)
        of line: 40.0 + float64(i mod 2) * 180 + rng.rand(nearLine)
        of crossing: 40.0 + float64(i mod 2) * 180 + float64(i mod 4 div 2) * crossAngle
        of lines3: 40.0 + float64(i mod 6) * 60
        of oneSidedLine: 40.0 + rng.rand(4.0)
        of ring240: 40 + rng.rand(240.0)
        of parallelLines, besideLine: 40 + radToDeg(arctan2(across, along))
      offset =
        if layout in {parallelLines, besideLine}: hypot(along, across)
        elif i < steep: 55 + rng.rand(40.0)
        elif areaOffsets: sqrt(rng.rand(800.0 ^ 2 - minFar ^ 2) + minFar ^ 2)
        else: minFar + rng.rand(800 - minFar)
      direction = if foreign and i mod 5 == 0: bearing + 65 else: bearing
      angle = rng.gauss(direction, scatter)
      sourceAngle = degToRad(bearing)
      north = offset * cos(sourceAngle) + wrongPosition * cos(degToRad(positionAz))
      east = offset * sin(sourceAngle) + wrongPosition * sin(degToRad(positionAz))
    var shot = traces[T](angle, offset, pitch, gainY, polarity, heading, depth, gainX, tiltAz,
      headWave = minFar >= 550 and i >= steep)
    if ownNoise:
      for c in 0..3:
        shot[c].addNoise(noise * offset / 500, seed = rng.rand(1..1_000_000_000).int64)
    else:
      var noises: array[4 * Samples, T]
      noises.addNoise(noise * offset / 500, seed = rng.rand(1..1_000_000_000).int64)
      for i, value in noises:
        shot[i div Samples][i mod Samples] += value
    when T is float32:
      result.shots.add shot
    result.motions.add motion(shot, pressure)
    result.bearings.add radToDeg(arctan2(east, north))
    result.offsets.add hypot(north, east)

proc reread(s: Survey, polarity: Polarity): array[Hydrophone, Survey] =
  # The same shots with one horizontal negated, and pressure on all, no or half of them.
  for survey in result.mitems:
    survey = Survey(bearings: s.bearings, offsets: s.offsets)
  for i, recorded in s.shots:
    var shot = recorded
    if polarity != normal:
      for v in shot[if polarity == xReversed: 0 else: 1].mitems:
        v = -v
    let
      withPressure = motion(shot, true)
      without = motion(shot, false)
    result[full].motions.add withPressure
    result[none].motions.add without
    result[everyOther].motions.add(if i div 4 mod 2 == 0: withPressure else: without)

proc fit(s: Survey, depth = Depth, tilt = 0.0, position = 0.0, ratio = 1.0): HeadingFit =
  fitHeading(s.motions, s.bearings, s.offsets, depth, tilt, position, ratio)

proc right(s: Survey, depth = Depth, tilt = 0.0, position = 0.0, ratio = 1.0): FrameHeading =
  s.fit(depth, tilt, position, ratio).frames[hdRight]

proc assertScatterError(f: FrameHeading) =
  doAssert f.errorDeg == f.spreadDeg / sqrt(float64(f.used)), $f

proc assertGood(f: FrameHeading, tolerance: float64) =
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
  let clean = survey[float32](cleanRng, n = 24, steep = 24, noise = 0, scatter = 0).right
  doAssert clean.why == {} and clean.used == 24, "float32 roundoff is within the trim floor"
  assertGood(clean, 1e-5)

  let all = survey[float32](rng)
  let regular = all.right(tilt = 5, position = 20, ratio = 1.25)
  doAssert regular.used in 190..all.motions.len, "all-round shot counts"
  assertGood(regular, 0.9)
  doAssert regular.why == {} and regular.steepShots >= 8 and regular.otherDeg.isNaN, $regular
  doAssert regular.errorDeg in 0.12..0.6 and regular.spanDeg > 330, $regular

  let halfFit = survey[float64](rng, layout = half).right
  assertGood(halfFit, 1.6)
  assertScatterError(halfFit)
  doAssert halfFit.turnDeg == 0, "zero stated errors give zero turn on one side"
  let quarterFit = survey[float32](rng, layout = quarter).right
  assertGood(quarterFit, 1.6)
  doAssert quarterFit.turnDeg == 0, "quarter circle answers with zero stated turn"
  let oneEnd = survey[float32](rng, layout = line)
  doAssertRaises ValueError:
    discard fitHeading(oneEnd.motions, [], oneEnd.offsets, Depth, 0, 0, 1)
  doAssertRaises ValueError:
    discard oneEnd.right(depth = NaN)
  var endOnly: Survey
  for i in countup(0, oneEnd.motions.high, 2):
    endOnly.motions.add oneEnd.motions[i]
    endOnly.bearings.add oneEnd.bearings[i]
    endOnly.offsets.add oneEnd.offsets[i]
  let narrow = endOnly.right
  assertGood(narrow, 1.6)
  doAssert narrow.turnDeg == 0, "one end of a line answers with zero stated turn"
  let endFit = fitHeading(oneEnd.motions.toOpenArray(0, 0), [40.0], [100.0], Depth, 0, 0, 1)
  doAssert endFit.why == {hfTooFew} and endFit.hand == hwOpen, "too few shots"
  for frame in endFit.frames:
    doAssert frame.why == {hfTooFew} and frame.headingDeg.isNaN and frame.turnDeg.isNaN and
      frame.errorDeg.isNaN and frame.handSlope.isNaN and frame.handSlopeError.isNaN,
      "too few shots refuse both frames"
  let lineFit = oneEnd.right
  assertGood(lineFit, 1.4)
  assertScatterError(lineFit)
  doAssert lineFit.errorDeg > 0 and lineFit.turnDeg == 0, "one line has scatter error"
  let unequal = survey[float32](rng, layout = line, gainY = 0.8).right(ratio = 1.25)
  doAssert unequal.turnDeg in 6.3..6.5 and angularError(unequal.headingDeg, Heading) in 3.0..9.0,
    "one-line unequal sensitivities can give a biased heading"
  var lineRng = rng
  let corridor = survey[float32](lineRng, layout = line, nearLine = 10).right(ratio = 1.25)
  assertScatterError(corridor)
  let opened = survey[float32](lineRng, layout = line, nearLine = 24).right(ratio = 1.25)
  assertScatterError(opened)
  doAssert 0 < opened.turnDeg and opened.turnDeg < corridor.turnDeg,
    "a wider corridor cancels more of the sensitivity turn"
  let crossed = survey[float32](rng, layout = crossing).right
  assertGood(crossed, 1.4)
  doAssert crossed.why == {}, "directed crossing lines determine handedness"
  let axis = survey[float32](rng, pressure = false).right
  doAssert min(angularError(axis.headingDeg, Heading), angularError(axis.otherDeg, Heading)) < 1
  doAssert hfAxisOnly in axis.why and angularError(axis.headingDeg, axis.otherDeg) > 179.9999,
    "no pressure gives two opposite headings: " & $axis
  let axes = survey[float32](rng, steep = 0, layout = crossing, pressure = false,
    minFar = 300).fit
  doAssert axes.hand == hwOpen, "far crossing axes hide handedness"
  for frame in axes.frames:
    doAssert frame.why == {hfAxisOnly}, "far crossing axes answer in both frames"
  let nearAxes = survey[float64](rng, layout = crossing, pressure = false).fit
  doAssert nearAxes.hand == hwRight and nearAxes.frames[hdRight].why == {hfAxisOnly},
    "steep verticals distinguish crossing-line handedness"
  var sparseRng = rng
  let sparseAxes = survey[float64](sparseRng, layout = crossing, steep = 4, pressure = false).fit
  doAssert sparseAxes.hand == hwOpen, "four steep shots cannot settle handedness"

  # A wide span can conceal a cluster that leaves most of a sensitivity turn.
  var imbalanced: Survey
  for i in 0..<80:
    let angle = if i == 0: 43.0 elif i == 1: 237.0 else: 140.0 + float64(i mod 2)
    imbalanced.motions.add motion(traces[float64](angle, 75, 0, 1, normal), true)
    imbalanced.bearings.add angle
    imbalanced.offsets.add 75
  let weak = imbalanced.right(ratio = 1.25)
  assertGood(weak, 1e-6)
  doAssert weak.spanDeg > 180 and weak.turnDeg > 5, "wide span with clustered bearings"

  # Alternating errors on a half circle contribute scatter.
  for error in [1.0, 9.0]:
    var alternating: Survey
    for i in 0..<24:
      let
        angle = 40 + float64(i) * 180 / 23
        direction = if i mod 2 == 0: angle + error else: angle - error
      alternating.motions.add motion(
        traces[float64](direction, 75, 0, 1, normal, heading = 90), true)
      alternating.bearings.add angle
      alternating.offsets.add 75
    let f = alternating.right(tilt = 5)
    doAssert f.why == {} and abs(f.errorDeg - error / sqrt(24.0)) < 1e-8,
      "scatter error on one side: " & $f
    doAssert f.turnDeg > 3, "pressure keeps opposite principal-axis signs aligned"

  var trimmed: Survey
  for i in 0..<19:
    let
      angle = (float64(i) + 0.3) * 360 / 19
      direction = if i == 0: angle + 45 else: angle
    trimmed.motions.add motion(traces[float64](direction, 75, 0, 1, normal), true)
    trimmed.bearings.add angle
    trimmed.offsets.add 75
  let under = trimmed.right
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
  let noConsensus = split.right
  doAssert noConsensus.why == {hfScattered} and noConsensus.used == 36 and
    noConsensus.spreadDeg < 1e-6, "narrow cluster with too little support"
  let wide = spread.right
  doAssert wide.why == {hfScattered} and wide.spreadDeg > 16, "spread beyond the limit"
  doAssert invalidGeometry.right.why == {hfTooFew}, "invalid bearings or offsets are left out"
  doAssert windowOnly.right.why == {hfTooFew}, "shots without a window are left out"
  let scattered = survey[float64](rng, noise = 1.0).right
  doAssert hfScattered in scattered.why and scattered.headingDeg.isNaN, "scattered first motion"
  let tilt = survey[float64](rng, pitch = 15).right(tilt = 15)
  assertGood(tilt, 2.0)
  doAssert tilt.turnDeg > 0, "stated tilt contributes a turn"
  let shifted = survey[float64](rng, wrongPosition = 20).right(position = 20)
  assertGood(shifted, 2.0)
  doAssert shifted.turnDeg > 0, "stated position error contributes a turn"
  let foreign = survey[float64](rng, foreign = true).right
  assertGood(foreign, 1.3)
  doAssert foreign.used in 150..161, "robust trim of foreign shots"

  var mixed = all
  for i in 0..<mixed.motions.len:
    let angle = mixed.bearings[i]
    mixed.motions[i] = motion(traces[float64](angle, mixed.offsets[i], 0, 1, normal), i mod 2 == 0)
  let mixedFit = mixed.right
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
  doAssert partial.why == {hfDeadComponent} and partial.leftOut == 4, "invalid shots left out"
  assertGood(partial.frames[hdRight], 0.9)
  for m in omitted.motions.mitems:
    m = motion(bad, true)
  let dead = omitted.fit
  doAssert dead.why == {hfDeadComponent, hfTooFew} and dead.leftOut == all.motions.len and
    dead.frames[hdRight].headingDeg.isNaN, "dead gather"

  var chunked: Survey
  for chunk in countdown(3, 0):
    for i in countdown(chunk * 50 + 49, chunk * 50):
      chunked.motions.add all.motions[i]
      chunked.bearings.add all.bearings[i]
      chunked.offsets.add all.offsets[i]
  # Text compares every field, NaN included, and prints each float exactly.
  doAssert $all.fit(tilt = 5, position = 20, ratio = 1.25) ==
    $chunked.fit(tilt = 5, position = 20, ratio = 1.25),
    "fit changed when shot chunks were reordered"

  var shot = traces[float64](42, 500, 0, 1, normal)
  initRotation(regular.headingDeg).toRadial(42).rotate(shot[0], shot[1], shot[2])
  doAssert shot[0][23] > 0.65 and abs(shot[1][23]) < 0.02, "first motion should be radial"

proc polarities(rng: var Rand) =
  for polarity in [xReversed, yReversed]:
    let s = survey[float32](rng, polarity = polarity)
    let f = s.fit
    doAssert f.hand == hwLeft and f.frames[hdRight].why == {hfScattered} and
      f.frames[hdRight].headingDeg.isNaN, "one reversed horizontal or a left-handed set"
    let left = f.frames[hdLeft]
    let expected = if polarity == xReversed: Heading + 180 else: Heading
    doAssert angularError(left.headingDeg, expected) < 1 and left.why == {}, $left
  for polarity in [pressureReversed, zReversed]:
    let mismatch = survey[float32](rng, polarity = polarity).right
    doAssert mismatch.why == {hfPolarityMismatch} and mismatch.steepShots >= 8 and
      angularError(mismatch.headingDeg, mismatch.otherDeg) > 179.9999 and
      min(angularError(mismatch.headingDeg, Heading), angularError(mismatch.otherDeg, Heading)) < 1,
      "steep shots catch a reversed hydrophone or vertical: " & $mismatch
  let few = survey[float32](rng, steep = 3, polarity = pressureReversed).right
  doAssert few.why == {hfFewSteep} and few.steepShots == 3 and few.otherDeg.isNaN and
    abs(angularError(few.headingDeg, Heading) - 180) < 1, "few steep shots leave pressure alone"
  for polarity in [xyReversed, pzReversed]:
    let blind = survey[float32](rng, polarity = polarity).right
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
          gainY = gainY, foreign = row == foreignShots, heading = heading).right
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
    of strongNoise:
      doAssert errors.len == 0, $row
    of quarterCircle:
      doAssert errors.len >= 93 and p95 < 1.7, $row
    of tilted, shifted, foreignShots:
      doAssert errors.len >= 93 and median < 0.9 and errors[^1] < 5, $row
    of halfCircle:
      doAssert errors.len >= 93 and p95 < 1.7 and own in 0.2..0.45, $row
    of oneLine:
      doAssert errors.len == Trials and p95 < 1.1 and own in 0.2..0.45, $row
    of unequalLine:
      doAssert errors.len == Trials and median in 3.0..7.0 and p95 > 5, $row
    of axisOnly:
      doAssert errors.len == Trials and p95 < 0.95, $row

proc statedSizes() =
  for invalid in [-1.0, NaN, Inf, -Inf]:
    doAssertRaises ValueError:
      discard Survey().right(tilt = invalid)
    doAssertRaises ValueError:
      discard Survey().right(position = invalid)
  for invalid in [0.999, NaN, Inf, -Inf]:
    doAssertRaises ValueError:
      discard Survey().right(ratio = invalid)

  var directed, mixed, axial: Survey
  for i in 0..<40:
    let bearing = 65.0 + float64(i)
    let shot = traces[float64](bearing, 75, 0, 1, normal)
    directed.motions.add motion(shot, true)
    mixed.motions.add motion(shot, i mod 2 == 0)
    axial.motions.add motion(shot, false)
    directed.bearings.add bearing
    directed.offsets.add 75
  mixed.bearings = directed.bearings
  mixed.offsets = directed.offsets
  axial.bearings = directed.bearings
  axial.offsets = directed.offsets
  let
    tilt = directed.right(tilt = 5).turnDeg
    position = directed.right(position = 10).turnDeg
    sensitivity = directed.right(ratio = 1.25).turnDeg
    doubledTilt = radToDeg(arcsin(2 * sin(degToRad(5.0))))
    doubledSensitivity = sin(2 * arcsin((1.25 - 1) / (1.25 + 1)))
    doubledRatio = (1 + doubledSensitivity) / (1 - doubledSensitivity)
    combined = directed.right(tilt = 5, position = 10, ratio = 1.25)
  doAssert directed.right.turnDeg == 0, "zero stated sizes"
  doAssert abs(directed.right(tilt = doubledTilt).turnDeg - 2 * tilt) < 1e-12, "tilt scaling"
  doAssert abs(directed.right(position = 20).turnDeg - 2 * position) < 1e-12, "position scaling"
  doAssert abs(directed.right(ratio = doubledRatio).turnDeg - 2 * sensitivity) < 1e-12,
    "sensitivity scaling"
  doAssert abs(combined.turnDeg - (tilt + position + sensitivity)) < 1e-12, "turn terms add"
  doAssert abs(mixed.right(tilt = 5, position = 10, ratio = 1.25).turnDeg -
    combined.turnDeg) < 1e-12, "mixed pressure leaves the turn unchanged"
  doAssert abs(axial.right(tilt = 5, position = 10, ratio = 1.25).turnDeg -
    combined.turnDeg) < 1e-12, "the other direction of the axis has the same turn"

  var withOutliers = directed
  for i in 0..<3:
    withOutliers.motions.add motion(traces[float64](15.0 + float64(i), 75, 0, 1, normal), true)
    withOutliers.bearings.add 95.0
    withOutliers.offsets.add 1.0
  let trimmed = withOutliers.right(tilt = 5, position = 10, ratio = 1.25)
  doAssert trimmed.used == directed.motions.len and trimmed.turnDeg == combined.turnDeg,
    "trimmed shots cannot contribute to the turn"
  doAssert trimmed.handSlope == combined.handSlope and
    trimmed.handSlopeError == combined.handSlopeError,
    "trimmed shots cannot contribute to the slope of the hand"

proc handSlopes(rng: var Rand) =
  proc cleanShot(s: var Survey, bearing: float64, direction = NaN, pressure = true) =
    let angle = if direction.isNaN: bearing else: direction
    s.motions.add motion(traces[float64](angle, 75, 0, 1, normal), pressure)
    s.bearings.add bearing
    s.offsets.add 75

  # Clean shots over 20 degrees fit both frames within the scatter limit.
  var corridor: Survey
  for i in 0..<40:
    corridor.cleanShot(65 + float64(i) / 2)
  let clean = corridor.fit
  doAssert clean.hand == hwRight, "clean bearings with sizes of zero name the hand"
  doAssert abs(clean.frames[hdRight].handSlope - 1) < 1e-9 and
    abs(clean.frames[hdLeft].handSlope + 1) < 1e-9, "slope in the true frame and its mirror"
  doAssert corridor.fit(tilt = 60).hand == hwOpen, "a large stated tilt leaves the hand open"

  # Bearings spread evenly have no mean direction in the mirror frame.
  for directions in [4, 24]:
    var even: Survey
    for i in 0..<24:
      even.cleanShot(40 + float64(i mod directions) * 360 / float64(directions))
    let f = even.fit(tilt = 1, position = 2, ratio = 1.05)
    doAssert f.hand == hwRight and abs(f.frames[hdRight].handSlope - 1) < 1e-6,
      "evenly spread bearings name the hand: " & $f

  # Rounding leaves equal bearings differences near 1e-14 degrees, of either sign.
  for step in 0..<36:
    var exactLine: Survey
    for i in 0..<40:
      exactLine.cleanShot(float64(step) * 10.1 + float64(i mod 2) * 180)
    let line = exactLine.fit
    doAssert line.hand == hwOpen, "one exact line names no hand: " & $line
    for frame in line.frames:
      doAssert not frame.headingDeg.isNaN and frame.handSlope.isNaN and
        frame.handSlopeError.isNaN, "equal bearings have no slope: " & $frame

  # A third of the shots fits both frames, a third each frame alone.
  var both: Survey
  for i in 0..<60:
    let
      bearing = Heading + 20 + float64(i)
      axis = bearing - Heading
    case i mod 3
    # Just off the X axis, where Y would be dead.
    of 0: both.cleanShot(Heading + 1e-6 + float64(i mod 2) * 180)
    of 1: both.cleanShot(bearing)
    else: both.cleanShot(bearing, Heading - axis)
  let divided = both.fit
  for frame in divided.frames:
    doAssert frame.used == 40 and frame.handSlope > frame.handSlopeError, "each frame is supported"
  doAssert divided.hand == hwOpen, "two supported frames name no hand"

  # The verticals may only decide between two answers.
  let refused = survey[float32](rng, layout = half, pressure = false).fit(tilt = 80,
    position = 3000)
  doAssert not refused.frames[hdRight].headingDeg.isNaN and
    refused.frames[hdRight].handSlope < refused.frames[hdRight].handSlopeError and
    refused.frames[hdLeft].headingDeg.isNaN and refused.hand == hwOpen,
    "a refused mirror leaves the hand to the slope: " & $refused

  # One shot with a hydrophone turns the vertical rule off on lines at right angles.
  for hydrophones in 0..1:
    var cross: Survey
    for i in 0..<40:
      cross.cleanShot(40 + float64(i mod 4) * 90, pressure = i < hydrophones)
    let f = cross.fit
    for frame in f.frames:
      doAssert not frame.headingDeg.isNaN, "both frames answer"
    doAssert f.hand == (if hydrophones == 0: hwRight else: hwOpen),
      "the verticals decide only without any hydrophone"

  # At fixed shots the error is a scatter term plus a term linear in each size.
  let
    s = survey[float32](rng, layout = half)
    scatter = s.right.handSlopeError
    tilt = s.right(tilt = 5).handSlopeError - scatter
    position = s.right(position = 10).handSlopeError - scatter
    sensitivity = s.right(ratio = 1.25).handSlopeError - scatter
    doubledTilt = radToDeg(arcsin(2 * sin(degToRad(5.0))))
    doubledSensitivity = sin(2 * arcsin((1.25 - 1) / (1.25 + 1)))
    doubledRatio = (1 + doubledSensitivity) / (1 - doubledSensitivity)
  doAssert scatter > 0 and tilt > 0 and position > 0 and sensitivity > 0
  doAssert abs(s.right(tilt = doubledTilt).handSlopeError - scatter - 2 * tilt) < 1e-12,
    "tilt scaling of the slope's error"
  doAssert abs(s.right(position = 20).handSlopeError - scatter - 2 * position) < 1e-12,
    "position scaling of the slope's error"
  doAssert abs(s.right(ratio = doubledRatio).handSlopeError - scatter - 2 * sensitivity) < 1e-12,
    "sensitivity scaling of the slope's error"

type LayoutRow = object
  name: string
  layout = around
  shots = 200
  depth = Depth
  minFar = 100.0
  steep = 20
  noise = 0.1
  tilt, position: float64
  gainX = 1.0
  gainY = 1.0
  crossAngle = 90.0
  oppositeNear, turned: bool
  turnBand: Slice[float64]

proc layoutRows() =
  const Trials = 32
  const LayoutTable = [
    LayoutRow(name: "deep tilt 5", layout: half, depth: 1000, steep: 0, noise: 0.033,
      tilt: 5, turned: true, turnBand: 4.5..7.5),
    # The direct and refracted pulses in this generator give a larger turn at 300 m.
    LayoutRow(name: "deep tilt 15", layout: half, depth: 300, tilt: 15,
      turned: true, turnBand: 5.6..9.4),
    LayoutRow(name: "half position 40", layout: half, position: 40, turned: true,
      turnBand: 3.6..6.0),
    LayoutRow(name: "half position 60", layout: half, position: 60, turned: true,
      turnBand: 4.9..8.2),
    LayoutRow(name: "half position 100", layout: half, position: 100, turned: true,
      turnBand: 7.7..12.9),
    LayoutRow(name: "ring position 100", layout: ring240, position: 100, turned: true,
      turnBand: 5.5..9.3),
    LayoutRow(name: "parallel Y 0.8", layout: parallelLines, gainY: 0.8,
      turned: true, turnBand: 3.6..6.1),
    LayoutRow(name: "parallel Y 1.25", layout: parallelLines, gainY: 1.25,
      turned: true, turnBand: 3.6..6.1),
    LayoutRow(name: "cross 30 Y 0.8", layout: crossing, crossAngle: 30, gainY: 0.8,
      turned: true, turnBand: 4.1..6.9),
    LayoutRow(name: "cross 30 Y 1.25", layout: crossing, crossAngle: 30, gainY: 1.25,
      turned: true, turnBand: 4.1..6.9),
    LayoutRow(name: "cross 60", layout: crossing, crossAngle: 60, gainX: 0.8, gainY: 1.25,
      turned: true, turnBand: 4.7..7.9),
    LayoutRow(name: "cross 65", layout: crossing, crossAngle: 65, gainX: 0.8, gainY: 1.25,
      turned: true, turnBand: 4.0..6.7),
    LayoutRow(name: "cross 65 tilt 5", layout: crossing, crossAngle: 65, tilt: 5,
      gainX: 0.8, gainY: 1.25, turned: true, turnBand: 4.0..Inf),
    LayoutRow(name: "one line Y 0.8", layout: line, gainY: 0.8, turned: true, turnBand: 6.3..6.5),
    LayoutRow(name: "far half tilt 15", layout: half, minFar: 550, steep: 0, tilt: 15,
      turned: true, turnBand: 4.1..6.9),
    LayoutRow(name: "split half tilt 15", layout: half, minFar: 550, oppositeNear: true, tilt: 15,
      turned: true, turnBand: 5.0..8.4),
    LayoutRow(name: "all round", tilt: 1, position: 2, gainY: 1.05, turnBand: 0.0..1.0),
    LayoutRow(name: "all round 40", shots: 40, steep: 4, tilt: 1, position: 2, gainY: 1.05,
      turnBand: 0.0..1.0),
    LayoutRow(name: "half", layout: half, tilt: 1, position: 2, gainY: 1.05, turnBand: 0.0..1.0),
    LayoutRow(name: "ring", layout: ring240, tilt: 1, position: 2, gainY: 1.05, turnBand: 0.0..1.0),
    LayoutRow(name: "cross 90", layout: crossing, tilt: 1, position: 2, gainY: 1.05,
      turnBand: 0.0..1.0),
    LayoutRow(name: "three lines", layout: lines3, tilt: 1, position: 2, gainY: 1.05,
      turnBand: 0.0..1.0),
    LayoutRow(name: "quarter", layout: quarter, turnBand: 0.0..0.0),
    LayoutRow(name: "one end", layout: oneSidedLine, turnBand: 0.0..0.0),
    LayoutRow(name: "half Y 0.8", layout: half, gainY: 0.8, turnBand: 0.0..1.0),
  ]
  var rng = initRand(85431)
  for row in LayoutTable:
    var errors, turns: seq[float64] = @[]
    var over = 0
    for trial in 0..<Trials:
      let
        heading = rng.rand(360.0)
        tiltAz = rng.rand(360.0)
        positionAz = rng.rand(360.0)
        f = survey[float32](rng, n = row.shots, steep = row.steep, layout = row.layout,
          pitch = row.tilt, wrongPosition = row.position, gainX = row.gainX, gainY = row.gainY,
          minFar = row.minFar, heading = heading, depth = row.depth, noise = row.noise,
          crossAngle = row.crossAngle, tiltAz = tiltAz, positionAz = positionAz,
          oppositeNear = row.oppositeNear, areaOffsets = true, ownNoise = true).right(
            depth = row.depth, tilt = row.tilt, position = row.position,
            ratio = max(row.gainX, row.gainY) / min(row.gainX, row.gainY))
      if not f.headingDeg.isNaN:
        let error = angularError(f.headingDeg, heading)
        assertScatterError(f)
        doAssert f.turnDeg >= 0 and f.turnDeg < Inf, row.name & ": turn must be finite"
        errors.add error
        turns.add f.turnDeg
        over += int(error > 1.3 * f.turnDeg + 4 * f.errorDeg)
    errors.sort()
    turns.sort()
    doAssert errors.len >= 30, &"{row.name}: only {errors.len} answers"
    let
      error = errors[errors.len div 2]
      turn = turns[turns.len div 2]
    echo &"{row.name}: {errors.len}/{Trials}, turn {turn:.3f}, " &
      &"median error {error:.3f}, over {over}"
    doAssert turn in row.turnBand, &"{row.name}: median turn {turn:.3f} outside {row.turnBand}"
    doAssert over <= 1, &"{row.name}: {over} headings beyond 1.3 x turn + 4 x scatter error"
    if row.turned:
      doAssert error >= 0.4 * turn, &"{row.name}: median error {error:.3f} below 0.4 x turn"
    if row.name == "half Y 0.8":
      doAssert error < 1, &"{row.name}: median error {error:.3f} reaches one degree"

type
  HandVerdict = enum
    staysOpen  ## `hwOpen`, on answered and refused nodes alike.
    named      ## The true hand, among the answered nodes.
    neverWrong ## The true hand or `hwOpen`.

  HandRow = object
    name: string
    layout: Layout
    reads = {full, none, everyOther}
    crossAngle = 90.0
    minFar = 100.0
    steep = 20
    noise = 0.1
    tilt = 5.0
    position = 20.0
    gainX = 0.9
    gainY = 1.1
    verdict: HandVerdict
    exceptions: int ## Nodes of 32 that may miss the verdict.
    promise: bool   ## Also checks the true frame against `turnDeg` and `errorDeg`.

proc sameFrame(a, b: FrameHeading, turn: float64): bool =
  # `b` is `a` with its bearings `turn` degrees on. An axis has no direction to turn.
  # Relative above 1: on nearly equal bearings the slope and its error run to thousands.
  proc close(a, b: float64): bool =
    a.isNaN and b.isNaN or abs(a - b) < 1e-9 * max(1.0, abs(a))
  proc closeBearing(a, b: float64): bool = a.isNaN and b.isNaN or angularError(a, b) < 1e-9
  let on = if hfAxisOnly in a.why: 0.0 else: turn
  result = a.why == b.why and closeBearing(a.headingDeg + on, b.headingDeg) and
    closeBearing(a.otherDeg + on, b.otherDeg) and close(a.errorDeg, b.errorDeg) and
    close(a.spreadDeg, b.spreadDeg) and close(a.turnDeg, b.turnDeg) and
    close(a.spanDeg, b.spanDeg) and close(a.handSlope, b.handSlope) and
    close(a.handSlopeError, b.handSlopeError) and a.used == b.used and
    a.steepShots == b.steepShots

proc handRows() =
  const Trials = 32
  const HandTable = [
    HandRow(name: "one line", layout: line, promise: true),
    HandRow(name: "one line, small sizes", layout: line, tilt: 1, position: 2, gainX: 1,
      gainY: 1.05, promise: true),
    HandRow(name: "one end", layout: oneSidedLine, exceptions: 1),
    HandRow(name: "far line", layout: line, minFar: 550, steep: 0, tilt: 10, position: 40),
    HandRow(name: "noisy line", layout: line, noise: 0.3),
    HandRow(name: "all round", layout: around, verdict: named, exceptions: 1),
    HandRow(name: "half circle", layout: half, verdict: named, exceptions: 1),
    HandRow(name: "line beside", layout: besideLine, verdict: named, exceptions: 1),
    HandRow(name: "cross 30", layout: crossing, crossAngle: 30, verdict: named, exceptions: 1),
    HandRow(name: "cross 45", layout: crossing, crossAngle: 45, verdict: named, exceptions: 1),
    HandRow(name: "cross 15", layout: crossing, crossAngle: 15, verdict: neverWrong),
    HandRow(name: "cross 90", layout: crossing, reads: {full, everyOther}, verdict: named,
      exceptions: 1),
    # Axes at right angles fit both frames: only the 20 steep verticals tell them apart.
    HandRow(name: "cross 90, steep", layout: crossing, reads: {none}, verdict: named,
      exceptions: 8),
    HandRow(name: "cross 90, far", layout: crossing, minFar: 300, steep: 0, reads: {none}),
  ]
  var rng = initRand(90721)
  for row in HandTable:
    var answered, open, right, over: array[Hydrophone, int]
    var wrong = 0
    for trial in 0..<Trials:
      let
        heading = rng.rand(360.0)
        ratio = max(row.gainX, row.gainY) / min(row.gainX, row.gainY)
        # With an even count the two middle headings tie as the centre, and rounding picks one.
        s = survey[float32](rng, n = 201, steep = row.steep, layout = row.layout, pitch = row.tilt,
          wrongPosition = row.position, gainX = row.gainX, gainY = row.gainY,
          minFar = row.minFar, heading = heading, noise = row.noise, nearLine = 2,
          crossAngle = row.crossAngle, tiltAz = rng.rand(360.0), positionAz = rng.rand(360.0),
          areaOffsets = true)
        recorded = s.reread(normal)
        negated = [s.reread(yReversed), s.reread(xReversed)]
      for hydrophone in row.reads:
        let
          f = recorded[hydrophone].fit(tilt = row.tilt, position = row.position,
            ratio = ratio)
          own = f.frames[hdRight]
        wrong += int(f.hand == hwLeft)
        # Negating a horizontal is the mirrored set: it must give the mirrored answer.
        for i, polarity in [yReversed, xReversed]:
          let
            m = negated[i][hydrophone].fit(tilt = row.tilt, position = row.position,
              ratio = ratio)
            turn = if polarity == xReversed: 180.0 else: 0.0
          doAssert sameFrame(own, m.frames[hdLeft], turn) and
            sameFrame(f.frames[hdLeft], m.frames[hdRight], turn),
            &"{row.name}, {hydrophone}, {polarity}: frames not exchanged\n{f}\n{m}"
          doAssert m.hand == [hwOpen: hwOpen, hwRight: hwLeft, hwLeft: hwRight][f.hand],
            &"{row.name}, {hydrophone}, {polarity}: hand not exchanged"
        open[hydrophone] += int(f.hand == hwOpen)
        if not own.headingDeg.isNaN:
          inc answered[hydrophone]
          right[hydrophone] += int(f.hand == hwRight)
          var error = angularError(own.headingDeg, heading)
          if not own.otherDeg.isNaN:
            error = min(error, angularError(own.otherDeg, heading))
          over[hydrophone] += int(error > 1.3 * own.turnDeg + 4 * own.errorDeg)
    for hydrophone in row.reads:
      let label = &"hand, {row.name}, {hydrophone}"
      echo &"{label}: {answered[hydrophone]}/{Trials}, right {right[hydrophone]}, " &
        &"open {open[hydrophone]}, over {over[hydrophone]}"
      case row.verdict
      of staysOpen:
        doAssert open[hydrophone] >= Trials - row.exceptions, label
      of named:
        doAssert answered[hydrophone] >= 30 and
          right[hydrophone] >= answered[hydrophone] - row.exceptions, label
      of neverWrong:
        discard
      if row.promise:
        doAssert answered[hydrophone] == Trials and over[hydrophone] <= 1, label
    doAssert wrong == 0, &"{row.name}: the mirror named on {wrong} nodes"

proc main*() =
  windows()
  var rng = initRand(85431)
  layouts(rng)
  polarities(rng)
  rng = initRand(85431)
  studyRows(rng)
  statedSizes()
  handSlopes(rng)
  layoutRows()
  handRows()

when isMainModule: main()
