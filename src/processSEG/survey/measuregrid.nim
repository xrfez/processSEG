## Projects geographic survey positions onto a local transverse Mercator in metres.
## The sixth-order Krüger series uses the supplied ellipsoid. Grid distances
## include projection distortion, which grows away from the central meridian.
## Positions within 300 km of the origin on each axis agree with an independent
## reference to 0.1 mm; that is apart from the distortion.
##
## The scale is 1 on the central meridian. False easting and northing are zero.

import std/[algorithm, math]

type
  LonLat* = object
    ## A geographic position in degrees.
    lon*: float64 ## Degrees, positive east.
    lat*: float64 ## Degrees, positive north.

  GridDef* {.requiresInit.} = object
    ## The geographic origin and ellipsoid that define a measuring grid.
    origin: LonLat
    semiMajorAxis, inverseFlattening: float64

  Series = array[6, float64]

  MeasureGrid* {.requiresInit.} = object
    ## A measuring grid with its projection coefficients prepared for reuse.
    origin: LonLat
    radius, eccentricity, eccentricitySquared, originNorthing: float64
    alpha, beta, alphaDerivative: Series

const MaxEta = 2.623395162778
  # The normalized easting limit of PROJ's extended transverse Mercator.

func wrapLongitude(lon: float64): float64 {.inline.} =
  if abs(lon) >= 180.0:
    let rest = lon mod 360.0
    result = rest - 360.0 * floor((rest + 180.0) / 360.0)
  else:
    result = lon

func origin*(d: GridDef): LonLat {.inline, raises: [].} =
  ## The central meridian and origin latitude in degrees.
  d.origin

func semiMajorAxis*(d: GridDef): float64 {.inline, raises: [].} =
  ## The ellipsoid's semi-major axis in metres.
  d.semiMajorAxis

func inverseFlattening*(d: GridDef): float64 {.inline, raises: [].} =
  ## The ellipsoid's inverse flattening, or zero for a sphere.
  d.inverseFlattening

func initGridDef*(meridian, originLatitude, semiMajorAxis, inverseFlattening: float64): GridDef =
  ## Defines a grid from angles in degrees and a semi-major axis in metres.
  ## Raises ValueError unless the meridian is finite, the latitude lies strictly
  ## between the poles, the axis is finite and positive and inverse flattening
  ## is finite and greater than one or zero (a sphere).
  if not (semiMajorAxis > 0.0 and semiMajorAxis < Inf and
      (inverseFlattening == 0.0 or (inverseFlattening > 1.0 and inverseFlattening < Inf))):
    raise newException(ValueError, "The measuring grid needs a valid ellipsoid.")
  if not (abs(originLatitude) < 90.0):
    raise newException(ValueError, "The grid origin latitude must be between the poles.")
  if not (abs(meridian) < Inf):
    raise newException(ValueError, "The grid meridian must be a finite longitude.")
  result = GridDef(origin: LonLat(lon: wrapLongitude(meridian), lat: originLatitude),
    semiMajorAxis: semiMajorAxis, inverseFlattening: inverseFlattening)

func seriesCorrection(coefficients: Series; cosRe, sinRe, coshIm, sinhIm: float64;
    derivative: static bool = false): tuple[re, im: float64] {.inline.} =
  # Clenshaw summation of sin(2j z), or cos(2j z) for the derivative.
  let cosZRe = cosRe * coshIm
  let cosZIm = -sinRe * sinhIm
  let twiceCosRe = 2.0 * cosZRe
  let twiceCosIm = 2.0 * cosZIm
  var nextRe = 0.0
  var nextIm = 0.0
  var re = coefficients[^1]
  var im = 0.0
  for j in countdown(coefficients.high - 1, 0):
    let currentRe = coefficients[j] + twiceCosRe * re - twiceCosIm * im - nextRe
    let currentIm = twiceCosRe * im + twiceCosIm * re - nextIm
    nextRe = re
    nextIm = im
    re = currentRe
    im = currentIm
  when derivative:
    result = (cosZRe * re - cosZIm * im - nextRe, cosZRe * im + cosZIm * re - nextIm)
  else:
    let sinZRe = sinRe * coshIm
    let sinZIm = cosRe * sinhIm
    result = (sinZRe * re - sinZIm * im, sinZRe * im + sinZIm * re)

func conformalSigma(g: MeasureGrid; sinPhi: float64): float64 {.inline.} =
  if g.eccentricitySquared <= 0.01:
    # At Earth-like flattenings, use the odd Taylor series for atanh and sinh.
    # With q <= 0.01 the omitted terms in sigma are below 7e-18.
    let sin2 = sinPhi * sinPhi
    let q = g.eccentricitySquared * sin2
    let eAtanh = g.eccentricitySquared * sinPhi * (1.0 + q * (1.0 / 3.0 +
      q * (1.0 / 5.0 + q * (1.0 / 7.0 + q * (1.0 / 9.0 + q * (1.0 / 11.0 + q / 13.0))))))
    let t = eAtanh * eAtanh
    result = eAtanh * (1.0 + t * (1.0 / 6.0 + t * (1.0 / 120.0 + t / 5040.0)))
  else:
    result = sinh(g.eccentricity * arctanh(g.eccentricity * sinPhi))

func longitudeTrig(lambda: float64): tuple[sine, cosine: float64] {.inline.} =
  if abs(lambda) <= 0.125:
    # The Taylor remainders are below 3e-18 in the local survey range.
    let q = lambda * lambda
    result = (lambda * (1.0 + q * (-1.0 / 6.0 + q * (1.0 / 120.0 +
      q * (-1.0 / 5040.0 + q / 362880.0)))),
      1.0 + q * (-1.0 / 2.0 + q * (1.0 / 24.0 + q * (-1.0 / 720.0 +
      q * (1.0 / 40320.0 - q / 3628800.0)))))
  else:
    result = (sin(lambda), cos(lambda))

func conformalPoint(g: MeasureGrid; delta, latitude: float64):
    tuple[x, y, z, xi: float64] {.inline.} =
  # x and y give the spherical northing angle. All three components have
  # the common factor cos(phi), so no tangent or division by it is needed.
  let lambda = degToRad(delta)
  let phi = degToRad(latitude)
  let sinPhi = sin(phi)
  let cosPhi = cos(phi)
  let sigma = conformalSigma(g, sinPhi)
  let (sinLambda, cosLambda) = longitudeTrig(lambda)
  let x = cosLambda * cosPhi
  let y = sinPhi * sqrt(1.0 + sigma * sigma) - sigma
  let z = sinLambda * cosPhi
  let tangent = (cosPhi * y - sinPhi * x) / (cosPhi * x + sinPhi * y)
  var xi: float64
  if abs(tangent) <= 0.015625:
    # Rotate by phi so the remaining angle is small on local surveys.
    # The omitted arctan terms are below 7e-18 radians.
    let q = tangent * tangent
    xi = phi + tangent * (1.0 + q * (-1.0 / 3.0 + q * (1.0 / 5.0 - q / 7.0)))
  else:
    # cos(phi) and cos(lambda) are positive inside the forward domain.
    xi = arctan(y / x)
  result = (x, y, z, xi)

func sphericalEasting(sinhEta: float64): float64 {.inline.} =
  if abs(sinhEta) <= 0.0625:
    # asinh near zero, with an omitted term below 4e-18 radians.
    let q = sinhEta * sinhEta
    result = sinhEta * (1.0 + q * (-1.0 / 6.0 + q * (3.0 / 40.0 +
      q * (-5.0 / 112.0 + q * (35.0 / 1152.0 - q * (63.0 / 2816.0))))))
  else:
    result = arcsinh(sinhEta)

func project(g: MeasureGrid; p: LonLat; derivative: static bool = false): auto {.inline.} =
  when derivative:
    result = NaN
  else:
    result = (xi: NaN, eta: NaN)
  let delta = wrapLongitude(p.lon - g.origin.lon)
  if abs(p.lat) < 90.0 and abs(delta) < 90.0:
    let (x, y, z, xi) = conformalPoint(g, delta, p.lat)
    let x2 = x * x
    let y2 = y * y
    let invNorm = 1.0 / (x2 + y2)
    let sinhEta = z * sqrt(invNorm)
    let cosRe = (x2 - y2) * invNorm
    let sinRe = 2.0 * x * y * invNorm
    let coshIm = 1.0 + 2.0 * sinhEta * sinhEta
    let sinhIm = 2.0 * sinhEta * sqrt(1.0 + sinhEta * sinhEta)
    let correction = seriesCorrection(g.alpha, cosRe, sinRe, coshIm, sinhIm)
    let eta = sphericalEasting(sinhEta) + correction.im
    if abs(eta) <= MaxEta:
      when derivative:
        let d = seriesCorrection(g.alphaDerivative, cosRe, sinRe, coshIm, sinhIm, true)
        result = arctan2(z * y, x * sqrt(x2 + y2 + z * z)) - arctan2(d.im, 1.0 + d.re)
      else:
        result = (xi: xi + correction.re, eta: eta)

func initMeasureGrid*(d: GridDef): MeasureGrid {.raises: [].} =
  ## Prepares the metre scale, origin offset and sixth-order Krüger coefficients.
  let f = if d.inverseFlattening == 0.0: 0.0 else: 1.0 / d.inverseFlattening
  let e2 = f * (2.0 - f)
  let n = f / (2.0 - f)
  let n2 = n * n
  let n3 = n2 * n
  let n4 = n2 * n2
  let n5 = n4 * n
  let n6 = n3 * n3
  # The rectifying radius and the forward and inverse series in third flattening.
  let radius = d.semiMajorAxis / (1.0 + n) * (1.0 + n2 / 4.0 + n4 / 64.0 + n6 / 256.0)
  let alpha = [
    n / 2.0 - (2.0 / 3.0) * n2 + (5.0 / 16.0) * n3 + (41.0 / 180.0) * n4 -
      (127.0 / 288.0) * n5 + (7891.0 / 37800.0) * n6,
    (13.0 / 48.0) * n2 - (3.0 / 5.0) * n3 + (557.0 / 1440.0) * n4 + (281.0 / 630.0) * n5 -
      (1983433.0 / 1935360.0) * n6,
    (61.0 / 240.0) * n3 - (103.0 / 140.0) * n4 + (15061.0 / 26880.0) * n5 +
      (167603.0 / 181440.0) * n6,
    (49561.0 / 161280.0) * n4 - (179.0 / 168.0) * n5 + (6601661.0 / 7257600.0) * n6,
    (34729.0 / 80640.0) * n5 - (3418889.0 / 1995840.0) * n6,
    (212378941.0 / 319334400.0) * n6]
  let beta = [
    -(n / 2.0 - (2.0 / 3.0) * n2 + (37.0 / 96.0) * n3 - n4 / 360.0 - (81.0 / 512.0) * n5 +
      (96199.0 / 604800.0) * n6),
    -(n2 / 48.0 + n3 / 15.0 - (437.0 / 1440.0) * n4 + (46.0 / 105.0) * n5 -
      (1118711.0 / 3870720.0) * n6),
    -((17.0 / 480.0) * n3 - (37.0 / 840.0) * n4 - (209.0 / 4480.0) * n5 + (5569.0 / 90720.0) * n6),
    -((4397.0 / 161280.0) * n4 - (11.0 / 504.0) * n5 - (830251.0 / 7257600.0) * n6),
    -((4583.0 / 161280.0) * n5 - (108847.0 / 3991680.0) * n6),
    -(20648693.0 / 638668800.0) * n6]
  var alphaDerivative: Series
  for i, coefficient in alpha:
    alphaDerivative[i] = 2.0 * float64(i + 1) * coefficient
  result = MeasureGrid(origin: d.origin, radius: radius, eccentricity: sqrt(e2),
    eccentricitySquared: e2, originNorthing: 0.0, alpha: alpha, beta: beta,
    alphaDerivative: alphaDerivative)
  result.originNorthing = project(result, d.origin).xi

func toGrid*(g: MeasureGrid; p: LonLat): tuple[x, y: float64] {.raises: [].} =
  ## Projects longitude east and latitude north in degrees to easting and
  ## northing in metres. Returns two NaNs for non-finite coordinates, a
  ## latitude at or beyond either pole, a wrapped longitude difference of
  ## 90 degrees or more, or excessive easting. Near the equator, accuracy
  ## degrades beyond about 75 degrees from the meridian. The grid has scale one on the
  ## central meridian and zero false easting and northing. Within 300 km of the origin on
  ## each axis, the projection agrees with an independent reference to 0.1 mm.
  let projected = project(g, p)
  result = (x: g.radius * projected.eta,
    y: g.radius * (projected.xi - g.originNorthing))

func toLonLat*(g: MeasureGrid; x, y: float64): LonLat {.raises: [].} =
  ## Recovers a geographic position from easting x and northing y in metres.
  ## Longitude is in [-180, 180) degrees.
  ## Returns two NaNs for non-finite input or a point outside the grid domain.
  let xi = y / g.radius + g.originNorthing
  let eta = x / g.radius
  if abs(xi) < PI / 2.0 and abs(eta) <= MaxEta:
    let correction = seriesCorrection(g.beta, cos(2.0 * xi), sin(2.0 * xi),
      cosh(2.0 * eta), sinh(2.0 * eta))
    let xiPrime = xi + correction.re
    let etaPrime = eta + correction.im
    let tauPrime = sin(xiPrime) / hypot(cos(xiPrime), sinh(etaPrime))
    let oneMinusE2 = 1.0 - g.eccentricitySquared
    var tau = tauPrime / oneMinusE2
    # Newton inversion of the conformal latitude, with a fixed iteration count.
    for i in 0..<4:
      let h = hypot(1.0, tau)
      let sigma = conformalSigma(g, tau / h)
      let estimate = tau * hypot(1.0, sigma) - sigma * h
      tau += (tauPrime - estimate) * (1.0 + oneMinusE2 * tau * tau) /
        (oneMinusE2 * h * hypot(1.0, estimate))
    result = LonLat(lon: wrapLongitude(g.origin.lon +
      radToDeg(arctan2(sinh(etaPrime), cos(xiPrime)))), lat: radToDeg(arctan(tau)))
  else:
    result = LonLat(lon: NaN, lat: NaN)

func convergence*(g: MeasureGrid; p: LonLat): float64 {.raises: [].} =
  ## The clockwise angle from true north to grid north, in degrees.
  ## Subtract it from a true bearing to obtain a grid bearing.
  ## The same positions that give NaNs in toGrid give NaN here.
  radToDeg(project(g, p, true))

proc toGridInto*(g: MeasureGrid; lons, lats: openArray[float64]; x, y: var openArray[float64]) =
  ## Projects longitudes and latitudes in degrees into separate easting and
  ## northing buffers in metres. Each pair has the same result as toGrid.
  ## `x` and `y` may be the same buffers as `lons` and `lats`, whole. Any other
  ## overlap, or `x` and `y` sharing storage, is not supported.
  ## Raises ValueError before writing if the four lengths differ.
  if lons.len != lats.len or x.len != lons.len or y.len != lons.len:
    raise newException(ValueError, "Longitude, latitude, x and y arrays must have the same length.")
  {.push boundChecks: off, overflowChecks: off.}
  for i in 0..<lons.len:
    let p = toGrid(g, LonLat(lon: lons[i], lat: lats[i]))
    x[i] = p.x
    y[i] = p.y
  {.pop.}

func centredOn*(points: openArray[LonLat]; semiMajorAxis, inverseFlattening: float64): GridDef =
  ## Defines a grid at the midpoint of the latitude extent and the shortest
  ## longitude arc containing the survey, rounded to 0.01 degree.
  ## Uses temporary storage for sorting when the span relative to the first
  ## point exceeds 180 degrees. Ellipsoid parameters follow initGridDef.
  ## Raises ValueError for empty or invalid positions, an invalid ellipsoid, or
  ## a middle latitude that rounds to a pole.
  if points.len == 0:
    raise newException(ValueError, "The measuring grid needs at least one survey position.")
  let anchor = wrapLongitude(points[0].lon)
  var west = 0.0
  var east = 0.0
  var south = 90.0
  var north = -90.0
  for p in points:
    if not (abs(p.lon) < Inf and abs(p.lat) < 90.0):
      raise newException(ValueError, "The survey needs finite positions between the poles.")
    let delta = wrapLongitude(p.lon - anchor)
    west = min(west, delta)
    east = max(east, delta)
    south = min(south, p.lat)
    north = max(north, p.lat)
  var meridian = anchor + (west + east) / 2.0
  if east - west > 180.0:
    # A wide extent can straddle the unwrap cut opposite the anchor. Exclude
    # the largest empty arc to find the shortest arc containing all positions.
    var lons = newSeq[float64](points.len)
    for i, p in points:
      lons[i] = wrapLongitude(p.lon)
    lons.sort()
    var largestGap = lons[0] + 360.0 - lons[^1]
    meridian = (lons[0] + lons[^1]) / 2.0
    for i in 1..<lons.len:
      let gap = lons[i] - lons[i - 1]
      if gap > largestGap:
        largestGap = gap
        meridian = (lons[i] + lons[i - 1] + 360.0) / 2.0
  result = initGridDef(round(meridian * 100.0) / 100.0, round((south + north) * 50.0) / 100.0,
    semiMajorAxis, inverseFlattening)
