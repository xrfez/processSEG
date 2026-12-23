## Receiver positions and their uncertainty from synthetic first breaks.
## Seen fail before the umbrella export. Removing the fit's input, geometry, and acceptance
## guards breaks the corresponding verdicts or counts. Freezing velocity breaks the time-scale
## check. Shrinking ellipse confidence breaks the uncertainty checks. One start instead of four
## breaks crossingLines, accepting any bend or judging it on the kept picks alone breaks
## bentArrivals, and scaling by the farthest shot breaks absurdCoordinate. Each block from
## bendLimit to zeroMove fails without the check that its messages describe.
## The grid admission guard's removal fails noBetter with "a refusal for negative slowness
## should leave bent false". Removing the finite-reach check fails unrepresentable with
## "overflowed reach is unknown".
## At 3000 trials, dropping the margin fails beyondTheCrossover (nine far misses) and
## threeBranches (2942 positions). Skipping the second fit fails secondPass (nine far misses).
## Removing the shot delay slope fails slopingDelays. Omitting the bent assignment fails bendLimit.

import std/[assertions, math, random]
import processSEG
from processSEG/qc/stationfit import nil

type Gather = object
  x, y, times: seq[float64]
  use: seq[bool]

proc gather(seed: int; n = 200; x = 30.0; y = -20.0; arcDeg = 360.0;
    velocity = 2000.0; noiseMs = 4.0): Gather =
  var rng = initRand(seed)
  result = Gather(x: newSeq[float64](n), y: newSeq[float64](n),
    times: newSeq[float64](n), use: newSeq[bool](n))
  for i in 0..<n:
    let az = degToRad(arcDeg * (rng.rand(1.0) - 0.5))
    let distance = 200.0 + rng.rand(1800.0)
    result.x[i] = x + distance * cos(az)
    result.y[i] = y + distance * sin(az)
    result.times[i] = 35.0 + 1000.0 * distance / velocity + rng.gauss(0.0, noiseMs)
    result.use[i] = true

func addShot(g: var Gather; shotX, shotY, x, y, errorMs: float64) =
  g.x.add shotX
  g.y.add shotY
  g.times.add 35.0 + hypot(shotX - x, shotY - y) / 2.0 + errorMs
  g.use.add true

proc spread(seed, n: int; half, x, y, noiseMs: float64): Gather =
  ## Shots anywhere in a square of `2 * half` metres centred on the recorded position.
  var rng = initRand(seed)
  for i in 0..<n:
    let (shotX, shotY) = (rng.rand(2 * half) - half, rng.rand(2 * half) - half)
    result.addShot(shotX, shotY, x, y, rng.gauss(0.0, noiseMs))

proc crossing(seed: int; half, cx, cy, x, y, noiseMs: float64): Gather =
  ## 200 shots on two lines that cross at right angles at cx, cy, turned by the seed.
  var rng = initRand(seed)
  let turn = rng.rand(PI)
  for i in 0..<200:
    let az = turn + float64(i mod 2) * PI / 2
    let d = rng.rand(2 * half) - half
    result.addShot(cx + d * cos(az), cy + d * sin(az), x, y, rng.gauss(0.0, noiseMs))

proc straight(seed: int): Gather =
  ## 25 shots along a nearly straight line past a receiver at the recorded position.
  var rng = initRand(seed)
  for i in 0..<25:
    let shotX = rng.rand(160.0) - 80.0
    let shotY = if i mod 5 == 0: 20.0 + rng.rand(14.0) - 7.0 else: 20.0
    result.addShot(shotX, shotY, 0.0, 0.0, rng.gauss(0, 1))

proc grid(seed, n: int): Gather =
  ## Shots on the nodes of a 5 by 5 grid, several on one node, without noise.
  var rng = initRand(seed)
  for i in 0..<n:
    let (column, row) = (rng.rand(4) - 2, rng.rand(4) - 2)
    result.addShot(100.0 * float64(column), 100.0 * float64(row), 60.0, 0.0, 0.0)

proc mirrored(seed: int): Gather =
  ## 40 shots along a nearly straight line past the recorded position, four of them bad.
  var rng = initRand(seed)
  for i in 0..<40:
    let shotY = if i mod 5 == 0: 29.0 + rng.rand(5.0) else: 31.5
    let bad = if i < 4: rng.rand(60.0) - 30.0 else: 0.0
    result.addShot(rng.rand(160.0) - 80.0, shotY, 0.0, 0.0, rng.gauss(0.0, 1.0) + bad)

func fit(g: Gather; x = 0.0; y = 0.0; params = StationFitParams()): StationFit =
  fitStation(g.x, g.y, g.times, g.use, x, y, params)

func ellipseRadii(f: StationFit; x, y: float64): float64 =
  ## The distance of x, y from the fitted position in radii of the ellipse that way.
  let a = degToRad(f.ellipseBearing)
  let along = (x - f.x) * sin(a) + (y - f.y) * cos(a)
  let across = (x - f.x) * cos(a) - (y - f.y) * sin(a)
  hypot(along / f.semiMajorM, across / f.semiMinorM)

func inEllipse(f: StationFit; x, y: float64): bool = f.ellipseRadii(x, y) <= 1.0

func scatter(times: openArray[float64]): float64 =
  let mean = times.sum / float64(times.len)
  for t in times: result += (t - mean)^2
  result = sqrt(result / float64(times.len))

func hasPosition(f: StationFit): bool =
  f.why in {sfSuggested, sfInPlace}

proc twoBranch(trial: int): tuple[g: Gather; x, y: float64] =
  let az = float64(trial)
  let (x, y) = (60.0 * cos(az), 60.0 * sin(az))
  var g = crossing(870923 + trial, 800.0, 335.0 * sin(2 * az), 335.0 * cos(2 * az),
    x, y, 4.0)
  for i, t in g.times.mpairs:
    let d = hypot(g.x[i] - x, g.y[i] - y)
    t += min(d / 0.8, 300.0 + d / 2.5) - d / 2.0
  result = (g, x, y)

proc threeBranch(trial: int): tuple[g: Gather; x, y: float64] =
  const secondMs = 100.0 * (1 / 0.6 - 1 / 1.8)
  const thirdMs = secondMs + 270.0 * (1 / 1.8 - 1 / 3.0)
  var rng = initRand(870923 + trial)
  let az = PI / 2 + 0.2 * sin(float64(trial))
  let (x, y) = (60.0 * cos(az), 60.0 * sin(az))
  let (shiftX, shiftY) = (75.0 + rng.rand(50.0), 55.0 + rng.rand(30.0))
  var g = Gather()
  for line in -3..3:
    for shot in -15..15:
      let (shotX, shotY) = (float64(shot) * 50.0 + shiftX, float64(line) * 200.0 + shiftY)
      let d = hypot(shotX - x, shotY - y)
      let time = min(d / 0.6, min(secondMs + d / 1.8, thirdMs + d / 3.0))
      g.addShot(shotX, shotY, x, y, time - d / 2.0 + rng.gauss(0.0, 4.0))
  result = (g, x, y)

proc maskBeyond(g: var Gather; x, y, cutoff: float64) =
  for i in 0..<g.use.len:
    g.use[i] = hypot(g.x[i] - x, g.y[i] - y) > cutoff

func residualRule(g: Gather; x, y, velocity, constantMs: float64): BreakRule =
  var geometry = RuleGeometry(azimuth: newSeq[float64](g.x.len))
  var model = newSeq[float64](g.x.len)
  var confidence = newSeq[float64](g.x.len)
  for i in 0..<g.x.len:
    let (dx, dy) = (x - g.x[i], y - g.y[i])
    geometry.azimuth[i] = arctan2(dy, dx)
    model[i] = constantMs + 1000.0 * hypot(dx, dy) / velocity
    confidence[i] = 1.0
  result = applyRule(g.times, confidence, model, geometry)

proc main*() =
  let moved = gather(234)
  let reference = moved.fit()
  block suggested:
    doAssert reference.why == sfSuggested, "the all-round gather should suggest a move"
    doAssert reference.inEllipse(30, -20), "the true position should be in its ellipse"
    doAssert abs(reference.moveBy - hypot(30.0, -20.0)) < 3
    doAssert reference.bearing in 120.0..130.0 and reference.ellipseBearing in 0.0..180.0
    doAssert reference.sigmaAfterMs < 5 and reference.sigmaBeforeMs > 10
    doAssert abs(reference.constantMs - 35) < 3
    doAssert abs(reference.velocity - 2000) < 15 and reference.spanDeg > 330

  block freeVelocityAndIntercept:
    var g = moved
    for t in g.times.mitems:
      t = 12.0 + t / 1.15
    let f = g.fit()
    doAssert f.why == sfSuggested and hypot(f.x - reference.x, f.y - reference.y) < 1e-6,
      "free velocity and intercept should preserve the position under a time scale and shift"
    doAssert abs(f.velocity - reference.velocity * 1.15) < 1e-6
    doAssert abs(f.constantMs - (12.0 + reference.constantMs / 1.15)) < 1e-6
    let sameNoise = gather(234, velocity = 2300).fit()
    doAssert sameNoise.inEllipse(30, -20)

  block oneSided:
    let f = gather(234, arcDeg = 60).fit()
    doAssert f.why == sfOneSided and f.spanDeg < 90, "a 60-degree arc should be one-sided"
    doAssert f.x.isNaN and f.sigmaAfterMs.isNaN and f.velocity.isNaN

  block inPlace:
    let f = gather(234, x = 0.0, y = 0.0).fit()
    doAssert f.why == sfInPlace, "a receiver at its recorded coordinates should be in place"
    let near = gather(234, x = 4.0, y = 0.0, noiseMs = 0.5).fit()
    doAssert near.why == sfInPlace and near.moveBy in 3.0..5.0 and not near.inEllipse(0, 0),
      "a detectable move under five metres should be in place"
    let uncertain = gather(234, x = 6.0, y = 0.0, noiseMs = 22.0).fit(
      params = StationFitParams(minMoveM: 0.0))
    doAssert uncertain.why == sfInPlace and uncertain.moveBy > 1.0 and uncertain.inEllipse(0, 0),
      "the recorded position inside the ellipse should be in place"

  block grossOutliers:
    var g = moved
    for i in [0, 30, 60, 90, 120]:
      g.times[i] += (if i mod 60 == 0: 400.0 else: -400.0)
    let f = g.fit()
    doAssert f.why == sfSuggested and reference.inEllipse(f.x, f.y),
      "five bad picks should move the fit by less than its ellipse"
    doAssert f.leftOut >= 5 and f.leftOut <= reference.leftOut + 5 and f.used + f.leftOut == 200,
      "gross outliers should count as left out"

  block tooFew:
    let f = gather(234, n = 12).fit()
    doAssert f.why == sfTooFew and f.used == 12, "twelve picks should be too few"
    doAssert f.moveBy.isNaN and f.spanDeg.isNaN, "too few input picks have no fit or span"
    var g = gather(234, n = 20, noiseMs = 0.5)
    g.times[0] += 400
    let trimmed = g.fit()
    doAssert trimmed.why == sfTooFew and trimmed.used == 19,
      "too few picks after trimming should refuse the fit"

  block alongLine:
    var g = gather(234)
    for i in 0..<g.x.len:
      let d = hypot(g.x[i] - 30.0, g.y[i] + 20.0)
      g.x[i] = 30.0 + (if i mod 2 == 0: d else: -d)
      g.y[i] = -20.0
    let f = g.fit()
    doAssert f.why == sfAlongLine and f.semiMajorM.isNaN, "one line should leave position unknown"
    for i in [3, 5, 6, 8]:
      g.y[i] = if i mod 2 == 0: 80.0 else: -120.0
      g.times[i] = 35.0 + hypot(g.x[i] - 30.0, g.y[i] + 20.0) / 2.0
    let narrow = g.fit()
    doAssert narrow.why == sfAlongLine and narrow.spanDeg >= LeanMinSpanDeg,
      "a spread spanning 180 degrees with a weak azimuth eigenvalue should be along a line"

  block nonfiniteAndUnused:
    var g = moved
    g.times[0] = NaN
    g.x[1] = NaN
    g.y[2] = Inf
    g.use[3] = false
    let f = g.fit()
    doAssert f.why == sfSuggested and f.leftOut >= 4 and f.used + f.leftOut == 200,
      "nonfinite and masked picks should count as left out"
    var masked = gather(234, n = 20)
    masked.use[0] = false
    doAssert masked.fit().why == sfTooFew, "masked picks should be skipped"
    masked.use[0] = true
    masked.times[0] = NaN
    let noTime = masked.fit()
    doAssert noTime.why == sfTooFew and noTime.spanDeg.isNaN, "nonfinite times should be skipped"
    masked.times[0] = 240
    masked.x[0] = NaN
    let noEasting = masked.fit()
    doAssert noEasting.why == sfTooFew and noEasting.spanDeg.isNaN,
      "nonfinite eastings should be skipped"
    masked.x[0] = 500
    masked.y[0] = Inf
    doAssert masked.fit().why == sfTooFew, "nonfinite northings should be skipped"
    let zero = newSeq[float64](20)
    let coincident = stationfit.fitStation(zero, zero, masked.times, masked.use, 0.0, 0.0)
    doAssert coincident.why == sfTooFew, "coincident shots at the receiver have no directions"
    doAssert moved.fit(x = NaN).why == sfNoBetter, "a nonfinite receiver has no fit"

  block beyondReach:
    let f = moved.fit(params = StationFitParams(guideHalfWindowMs: 10.0))
    doAssert f.why == sfBeyondReach, "a move outside the guided reach should be refused"
    doAssert f.reachM in 19.0..21.0 and f.moveBy.isNaN and f.x.isNaN

  block noBetter:
    var g = gather(7)
    for t in g.times.mitems: t = 1000 - t
    let decreasing = g.fit()
    doAssert decreasing.why == sfNoBetter,
      "arrivals that decrease with range need negative slowness"
    doAssert not decreasing.bent, "a refusal for negative slowness should leave bent false"
    for t in g.times.mitems: t = 0
    doAssert g.fit().why == sfNoBetter, "constant arrivals cannot give a positive slowness"

    var ring = gather(234, n = 100)
    for i in 0..<ring.x.len:
      let r = 512.0 + float64(i) * 1e-7
      ring.x[i] = [r, 0.0, -r, 0.0][i mod 4]
      ring.y[i] = [0.0, r, 0.0, -r][i mod 4]
      ring.times[i] = 32.0 + r / 2.0
    doAssert ring.fit().why == sfNoBetter, "nearly equal offsets cannot resolve the velocity"

  block crossingLines:
    # Each line alone fits a receiver mirrored in the other: one start in one minimum refused
    # 9 percent of these and gave a position 40 to 130 m off with a 3 m ellipse in others.
    var outside, fits = 0
    for off in [30.0, 60.0, 120.0]:
      for seed in 1..100:
        let az = float64(seed)
        let (x, y) = (off * cos(az), off * sin(az))
        let f = crossing(seed, 2000.0, 0.0, 0.0, x, y, 1.0).fit()
        doAssert f.hasPosition, "crossing lines surround the receiver"
        doAssert f.leftOut < 10, "both lines should be kept"
        doAssert f.ellipseRadii(x, y) < 2.0, "crossing lines should give no far miss"
        inc fits
        outside += int(not f.inEllipse(x, y))
    doAssert outside * 100 <= 8 * fits, "the ellipse should hold on crossing lines"

  block bentArrivals:
    # A direct wave at 800 m/s, overtaken at 353 m by one at 2500 m/s.
    var refused = 0
    for seed in 1..150:
      let az = float64(seed)
      let (x, y) = (60.0 * cos(az), 60.0 * sin(az))
      var g = crossing(seed, 800.0, 335.0 * sin(2 * az), 335.0 * cos(2 * az), x, y, 4.0)
      for i, t in g.times.mpairs:
        let d = hypot(g.x[i] - x, g.y[i] - y)
        t += min(d / 0.8, 300.0 + d / 2.5) - d / 2.0
        if i < 10: t += (if i mod 2 == 0: 5000.0 else: -5000.0)
      g.x[10] = 1e300
      let f = g.fit()
      doAssert f.used + f.leftOut == 200 and f.used > 100, "a refusal should keep its counts"
      doAssert not f.hasPosition or f.ellipseRadii(x, y) < 2.0,
        "arrivals on two lines should give no far miss"
      refused += int(f.why == sfNoBetter and f.x.isNaN and f.sigmaAfterMs.isNaN)
    doAssert refused >= 147, "one line does not fit arrivals of two velocities"

  block bendLimit:
    var g = moved
    for i, t in g.times.mpairs:
      t += 30.0 * sin(hypot(g.x[i] - 30.0, g.y[i] + 20.0) / 2000.0 * PI)
    let limited = g.fit()
    doAssert limited.why == sfNoBetter, "a bend of 30 ms should be refused"
    doAssert limited.bent, "a bend refusal should set bent"
    let unlimited = g.fit(params = StationFitParams(maxBendSigmas: Inf))
    doAssert unlimited.why == sfSuggested and not unlimited.bent,
      "an infinite limit should accept any bend"
    g = gather(234, noiseMs = 0.0)
    for i, t in g.times.mpairs:
      t += 0.01 * sin(hypot(g.x[i] - 30.0, g.y[i] + 20.0) / 2000.0 * PI)
    let f = g.fit()
    doAssert f.why == sfSuggested and hypot(f.x - 30.0, f.y + 20.0) < 0.1,
      "a bend of a hundredth of a millisecond is no bend"

  block fivePicks:
    var open = StationFitParams(minPicks: 5, minSpanDeg: 0.0, minAzimuthEigen: 0.0)
    for seed in 1..40:
      let g = gather(seed, n = 5)
      open.maxBendSigmas = 4.5
      let f = g.fit(params = open)
      open.maxBendSigmas = Inf
      doAssert f.why == g.fit(params = open).why, "five picks cannot show a bend"

  block absurdCoordinate:
    for far in [8000.0, 1e6, 2147483647.0, 1e300]:
      for seed in 1..20:
        var g = gather(seed, noiseMs = 1.0)
        g.x[0] = far
        let f = g.fit()
        doAssert f.why == sfSuggested and f.leftOut == 1 and f.ellipseRadii(30, -20) < 2.0,
          "one absurd coordinate should cost one pick"

  block mirroredMinimum:
    # A nearly straight spread gives a second minimum on the other side of the shot line.
    let open = StationFitParams(minMoveM: 0.0, guideHalfWindowMs: 35.0, minPicks: 5,
      minSpanDeg: 0.0, minAzimuthEigen: 0.0)
    for seed in [1, 3, 17, 23]:
      let f = straight(seed).fit(params = open)
      doAssert f.why == sfInPlace and f.used == 25 and f.inEllipse(0, 0),
        "of two minima that keep every pick the one with less scatter should win"

    let worse = mirrored(1255).fit(params = open)
    doAssert worse.why == sfNoBetter and worse.x.isNaN and worse.used < 40,
      "a fit should be refused when the recorded position explains its picks better"

  block shotsAtTheRecordedPosition:
    var g = gather(234, x = 0.0, y = 0.0, noiseMs = 1.0)
    (g.x[0], g.y[0], g.times[0]) = (0.0, 0.0, 35.0)
    let one = g.fit()
    doAssert one.why == sfInPlace and one.used == 200,
      "a shot exactly at the recorded position should be used"
    for seed in 1..40:
      g = spread(seed, 40, 250.0, 0.0, 0.0, 20.0)
      (g.x[0], g.y[0], g.times[0]) = (0.0, 0.0, 35.0)
      doAssert g.fit().hasPosition, "a shot at the recorded position should not end the search"
    g = gather(234, noiseMs = 1.0)
    for i in 0..<120:
      (g.x[i], g.y[i], g.times[i]) = (0.0, 0.0, 35.0 + hypot(30.0, 20.0) / 2.0)
    let most = g.fit()
    doAssert most.why == sfSuggested and most.inEllipse(30, -20),
      "the other shots should set the scale when most are at the recorded position"

  block equalOffsets:
    # Whole-number points on one circle: no range differs at the recorded position.
    var g = Gather()
    for i in 0..<24:
      let (a, b) = [(320.0, 0.0), (192.0, 256.0), (256.0, 192.0)][i mod 3]
      let (x, y) = [(a, b), (-b, a), (-a, -b), (b, -a)][i mod 4]
      g.addShot(x, y, 40.0, 0.0, 0.0)
    let f = g.fit()
    doAssert f.why == sfSuggested and abs(f.x - 40.0) < 0.1 and abs(f.y) < 0.1,
      "equal offsets at the recorded position still locate the receiver"
    doAssert abs(f.sigmaBeforeMs - g.times.scatter) < 1e-6,
      "equal offsets leave the times' own scatter at the recorded position"

  block fallingWithOffset:
    let g = spread(88, 25, 250.0, 150.0, 0.0, 4.0)
    let f = g.fit()
    doAssert f.why == sfSuggested and f.used == 25
    doAssert abs(f.sigmaBeforeMs - g.times.scatter) < 1e-6,
      "times that fall with offset leave no velocity at the recorded position"
    let farOff = spread(2085, 25, 250.0, 200.0, 0.0, 4.0).fit()
    doAssert farOff.why == sfSuggested and farOff.inEllipse(200, 0),
      "the search should not need a velocity at the recorded position"

  block repeatedShots:
    for seed in 1..60:
      let f = grid(seed, 30).fit()
      doAssert f.why == sfSuggested and hypot(f.x - 60.0, f.y) < 1e-3,
        "pairs of shots at one range have no slope to give"

  block smallSpreads:
    for seed in 1..60:
      let g = spread(seed, 100, 250.0, 60.0, 0.0, 4.0)
      let f = g.fit()
      doAssert f.why == sfSuggested and f.ellipseRadii(60, 0) < 2.0,
        "steps that overshoot should be shortened until they improve"

  block timesWithoutTrend:
    let open = StationFitParams(minPicks: 5, minSpanDeg: 0.0, minAzimuthEigen: 0.0)
    for seed in 1..100:
      var rng = initRand(seed)
      var g = spread(seed, 40, 250.0, 0.0, 0.0, 0.0)
      for t in g.times.mitems: t = rng.gauss(100.0, 20.0)
      let f = g.fit(params = open)
      doAssert f.reachM.isNaN or f.reachM > 0, "a velocity below zero is no fit"

  block unrepresentable:
    let reach = moved.fit(params = StationFitParams(guideHalfWindowMs: 1e308))
    doAssert reach.why == sfNoBetter and reach.reachM.isNaN, "overflowed reach is unknown"
    var g = moved
    for t in g.times.mitems: t *= 1e154
    let f = g.fit()
    doAssert f.why == sfNoBetter and f.spanDeg > 330 and f.semiMajorM.isNaN,
      "overflowed scatter cannot give an ellipse"

  block zeroMove:
    var g = gather(234, n = 100)
    for i in 0..<g.x.len:
      let r = 64.0 * float64(1 + (i div 4) mod 16)
      g.x[i] = [r, 0.0, -r, 0.0][i mod 4]
      g.y[i] = [0.0, r, 0.0, -r][i mod 4]
      g.times[i] = 32.0 + r / 2.0
    let f = g.fit()
    doAssert f.why == sfInPlace and f.moveBy == 0 and f.bearing.isNaN,
      "an exact zero move has no bearing"
    let minimum = StationFitParams(minPicks: 100)
    doAssert g.fit(params = minimum).why == sfInPlace
    (g.x[0], g.y[0], g.times[0]) = (0.0, 0.0, 32.0)
    let onShot = g.fit(params = minimum)
    doAssert onShot.why == sfTooFew and onShot.used == 100,
      "a shot at the fitted position has no direction"

  block badArguments:
    doAssertRaises ValueError:
      discard fitStation([0.0], [0.0], [1.0], [], 0, 0)
    doAssertRaises ValueError:
      discard moved.fit(params = StationFitParams(minPicks: 4))
    doAssertRaises ValueError:
      discard moved.fit(params = StationFitParams(minSpanDeg: Inf))
    doAssertRaises ValueError:
      discard moved.fit(params = StationFitParams(minAzimuthEigen: 0.51))
    doAssertRaises ValueError:
      discard moved.fit(params = StationFitParams(minMoveM: NaN))
    doAssertRaises ValueError:
      discard moved.fit(params = StationFitParams(guideHalfWindowMs: 0.0))
    doAssertRaises ValueError:
      discard moved.fit(params = StationFitParams(outlierFloorMs: -1.0))
    doAssertRaises ValueError:
      discard moved.fit(params = StationFitParams(outlierSigmas: 0.0))
    doAssertRaises ValueError:
      discard moved.fit(params = StationFitParams(maxBendSigmas: 0.0))
    doAssertRaises ValueError:
      discard moved.fit(params = StationFitParams(maxBendSigmas: NaN))

  block ellipseCoverage:
    var covered = 0
    for seed in 1..200:
      let f = gather(seed).fit()
      doAssert f.hasPosition, "all-round coverage trial should have a position"
      covered += int(f.inEllipse(30, -20))
    echo "Station ellipse coverage: ", covered, "/200"
    doAssert covered in 180..198, "the 95% ellipse should cover 90 to 99 percent of trials"

  block beyondTheCrossover:
    const trials = 300
    var fits, oneSided, outside, far = 0
    for trial in 1..trials:
      var (g, x, y) = twoBranch(trial)
      # The crossover is about 353 m. Allow for an upper estimate of 388 m and 60 m error.
      g.maskBeyond(0, 0, 448)
      let f = g.fit()
      if f.hasPosition:
        inc fits
        let radii = f.ellipseRadii(x, y)
        outside += int(radii > 1.0)
        far += int(radii > 2.0)
      oneSided += int(f.why == sfOneSided)
    echo "Beyond the crossover: ", fits, "/", trials, " positions, ", oneSided, " one-sided, ",
      outside, " outside, ", far, " beyond two radii"
    doAssert far == 0, "the crossover margin should prevent far misses on crossing lines"
    doAssert fits > 0 and fits + oneSided == trials,
      "the far branch should fit whenever shots surround it"
    doAssert outside * 100 <= fits * 8, "at most 8% should miss the ellipse on the far branch"

  block threeBranches:
    const trials = 300
    var fits, outside, far = 0
    for trial in 1..trials:
      # Keep the receiver within 0.2 rad of north so an unbuffered mask admits enough
      # nearer-branch arrivals to fail the 99% fit requirement.
      var (g, x, y) = threeBranch(trial)
      # The last crossover is at 270 m. Add the 60 m bound to isolate the last branch.
      g.maskBeyond(0, 0, 330)
      let f = g.fit()
      if f.hasPosition:
        inc fits
        let radii = f.ellipseRadii(x, y)
        outside += int(radii > 1.0)
        far += int(radii > 2.0)
    echo "Three branches: ", fits, "/", trials, " positions, ", outside, " outside, ",
      far, " beyond two radii"
    doAssert fits * 100 >= trials * 99, "the last of three branches should fit in at least 99%"
    doAssert outside * 100 <= fits * 8, "at most 8% should miss the ellipse on the last branch"
    doAssert far == 0, "the last branch should give no far miss"

  block secondPass:
    const trials = 300
    var firstFits, fits, outside, far = 0
    for trial in 1..trials:
      var (g, x, y) = twoBranch(trial)
      # Start with no allowance for position error. Rebuild the mask at the fitted position.
      g.maskBeyond(0, 0, 353)
      let first = g.fit()
      if first.hasPosition:
        inc firstFits
        g.maskBeyond(first.x, first.y, 353)
        let second = g.fit(first.x, first.y)
        if second.hasPosition:
          inc fits
          let radii = second.ellipseRadii(x, y)
          outside += int(radii > 1.0)
          far += int(radii > 2.0)
    echo "Second pass: ", firstFits, " first positions, ", fits, " second positions of ", trials,
      ", ", outside, " outside, ", far, " beyond two radii"
    doAssert far == 0, "remasking from the first fit should prevent far misses"
    doAssert firstFits >= trials div 2 and fits * 100 >= firstFits * 99,
      "the second pass should retain positions for nearly all first fits"

  block slopingDelays:
    var smallest = Inf
    var largest, largestLean = 0.0
    # The 24 to 44 m range is for the 200 to 2000 m ring at 1800 m/s and the square
    # with an 850 m half-width at 2000 m/s. Both layout and velocity affect the move.
    for patch in [false, true]:
      let velocity = if patch: 2000.0 else: 1800.0
      for seed in 1..50:
        var g = if patch: spread(seed, 200, 850.0, 0.0, 0.0, 4.0)
          else: gather(seed, x = 0.0, y = 0.0, velocity = velocity)
        for i, t in g.times.mpairs:
          t += 0.02 * g.x[i] # 20 ms per km across easting
        let f = g.fit()
        doAssert f.why == sfSuggested and round(f.moveBy) in 24.0..44.0,
          "a 20 ms/km delay slope should mimic a move of about 24 to 44 m"
        doAssert f.ellipseRadii(0, 0) > 2.0, "the pick-scatter ellipse misses the true position"
        let before = g.residualRule(0, 0, velocity, 35)
        let after = g.residualRule(f.x, f.y, f.velocity, f.constantMs)
        doAssert lkSide in before.statement and lkSide notin after.statement and
          after.leanMs < StatementFloorMs, "the false move should remove the reported lean"
        smallest = min(smallest, f.moveBy)
        largest = max(largest, f.moveBy)
        largestLean = max(largestLean, after.leanMs)
    echo "Sloping delays: 100 false moves, ", smallest, " to ", largest,
      " m, maximum remaining lean ", largestLean, " ms"

when isMainModule: main()
