## Receiver positions and their uncertainty from synthetic first breaks.
## Seen fail before the umbrella export. Removing the fit's input, geometry, and acceptance
## guards breaks the corresponding verdicts or counts. Freezing velocity breaks the time-scale
## check. Shrinking ellipse confidence breaks the uncertainty checks.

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

func fit(g: Gather; x = 0.0; y = 0.0; params = StationFitParams()): StationFit =
  fitStation(g.x, g.y, g.times, g.use, x, y, params)

func inEllipse(f: StationFit; x, y: float64): bool =
  let a = degToRad(f.ellipseBearing)
  let along = (x - f.x) * sin(a) + (y - f.y) * cos(a)
  let across = (x - f.x) * cos(a) - (y - f.y) * sin(a)
  (along / f.semiMajorM)^2 + (across / f.semiMinorM)^2 <= 1.0

func hasPosition(f: StationFit): bool =
  f.why in {sfSuggested, sfInPlace}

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
    doAssert noEasting.why == sfTooFew and noEasting.spanDeg.isNaN, "nonfinite eastings should be skipped"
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
    doAssert g.fit().why == sfNoBetter, "arrivals that decrease with range need negative slowness"
    for t in g.times.mitems: t = 0
    doAssert g.fit().why == sfNoBetter, "constant arrivals cannot give a positive slowness"

    var ring = gather(234, n = 100)
    for i in 0..<ring.x.len:
      let r = 512.0 + float64(i) * 1e-7
      ring.x[i] = [r, 0.0, -r, 0.0][i mod 4]
      ring.y[i] = [0.0, r, 0.0, -r][i mod 4]
      ring.times[i] = 32.0 + r / 2.0
    doAssert ring.fit().why == sfNoBetter, "nearly equal offsets cannot resolve the velocity"

  block worseLocalMinimum:
    var rng = initRand(1)
    var g = Gather()
    # A mostly straight spread gives a second minimum on the other side of the shot line.
    for i in 0..<25:
      let x = rng.rand(160.0) - 80.0
      let y = if i mod 5 == 0: 20.0 + rng.rand(14.0) - 7.0 else: 20.0
      g.x.add x
      g.y.add y
      g.times.add 10 + hypot(x, y) / 2 + rng.gauss(0, 1)
      g.use.add true
    let f = g.fit(params = StationFitParams(minMoveM: 0.0, guideHalfWindowMs: 35.0,
      minPicks: 5, minSpanDeg: 0.0, minAzimuthEigen: 0.0, outlierFloorMs: 10.0))
    doAssert f.why == sfNoBetter and f.spanDeg in 170.0..180.0,
      "the reflected local minimum should be refused when the recorded position fits better"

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

  block ellipseCoverage:
    var covered = 0
    for seed in 1..200:
      let f = gather(seed).fit()
      doAssert f.hasPosition, "all-round coverage trial should have a position"
      covered += int(f.inEllipse(30, -20))
    echo "Station ellipse coverage: ", covered, "/200"
    doAssert covered in 180..198, "the 95% ellipse should cover 90 to 99 percent of trials"

when isMainModule: main()
