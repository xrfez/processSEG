## Local transverse Mercator on three ellipsoids, four origins and a 25 km lattice.
## Seen fail with changed forward or inverse coefficients, reversed convergence,
## a dropped ordinate or a temporary batch allocation, missing domain or length
## checks, no longitude wrap or gap selection, and short series beyond their limits.

import std/[assertions, complex, math]
import processSEG/survey/measuregrid
import utils/allocs

const
  Meridian = -96.2
  Wgs84 = (a: 6378137.0, invF: 298.257223563)
  Grs80 = (a: 6378137.0, invF: 298.257222101)
  Clarke1866 = (a: 6378206.4, invF: 294.9786982138982)

func meridian(phi: Complex64; a, e2: float64): Complex64 =
  # Integrate a(1-e²)/(1-e² sin²(phi))^(3/2) by the binomial expansion.
  # Each step integrates the next even power of sin by reduction.
  let s = sin(phi)
  var boundary = s * cos(phi)
  var integral = phi
  var coefficient = 1.0
  result = phi
  for j in 1..10:
    let k = float64(2 * j)
    integral = (integral * (k - 1.0) - boundary) / k
    boundary *= s * s
    coefficient *= (k + 1.0) * e2 / k
    result += integral * coefficient
  result = result * (a * (1.0 - e2))

proc lattice() =
  # Independent forward reference. Continue the meridian arc analytically
  # from isometric latitude psi to psi + i * longitude difference. The
  # argument of its derivative gives the rotation of true north.
  for (a, invF) in [Wgs84, Grs80, Clarke1866]:
    let e2 = (2.0 - 1.0 / invF) / invF
    let e = sqrt(e2)
    for latitude in [0.0, 32.0, 62.0, -45.0]:
      let g = initMeasureGrid(initGridDef(Meridian, latitude, a, invF))
      let origin = meridian(complex64(degToRad(latitude)), a, e2)
      for i in -12..12:
        for j in -12..12:
          let x = float64(i) * 25_000.0
          let y = float64(j) * 25_000.0
          let ll = toLonLat(g, x, y)
          let phi = degToRad(ll.lat)
          let psi = arcsinh(tan(phi)) - e * arctanh(e * sin(phi))
          let z = complex64(psi, degToRad(ll.lon - Meridian))
          var angle = complex64(phi)
          for step in 0..<8:
            angle = arctan(sinh(z + arctanh(sin(angle) * e) * e))
          let reference = meridian(angle, a, e2) - origin
          doAssert hypot(reference.im - x, reference.re - y) < 0.0001, "inverse lattice"
          let xy = toGrid(g, ll)
          doAssert hypot(xy.x - x, xy.y - y) < 0.0001, "forward lattice"
          let back = toLonLat(g, xy.x, xy.y)
          doAssert abs(back.lon - ll.lon) < 1e-10 and abs(back.lat - ll.lat) < 1e-10,
            "round trip"
          let s = sin(angle)
          let north = cos(angle) / sqrt(1.0 - s * s * e2)
          doAssert abs(convergence(g, ll) + radToDeg(phase(north))) < 1e-7, "convergence"

proc geodesicLengths() =
  # WGS84 geodesic lengths (Vincenty inverse, metres) across the centre
  # and along 3 km segments at the south, middle and north of the east edge.
  let g = initMeasureGrid(initGridDef(Meridian, 32.0, Wgs84.a, Wgs84.invF))
  proc check(lon1, lat1, lon2, lat2, length, tolerance: float64) =
    let p = toGrid(g, LonLat(lon: lon1, lat: lat1))
    let q = toGrid(g, LonLat(lon: lon2, lat: lat2))
    doAssert abs(hypot(q.x - p.x, q.y - p.y) - length) <= tolerance, "geodesic length"

  # 5 000 m wide.
  check(-96.2264569453149, 31.9999972416023, -96.1735430546851, 31.9999972416023,
    4999.999871627, 0.03 * 5_000.0 / 1e6)
  check(-96.1735495249705, 31.9774516909283, -96.1735417597589, 32.0045063421116,
    2999.999768863, 0.0006)
  check(-96.1735469377253, 31.9864699208224, -96.1735391690368, 32.0135245335030,
    2999.999768863, 0.0006)
  check(-96.1735443493216, 31.9954881378841, -96.1735365771547, 32.0225427120562,
    2999.999768863, 0.0006)

  # 50 000 m wide.
  check(-96.4645682577283, 31.9997241623767, -95.9354317422717, 31.9997241623767,
    49999.871592350, 2.6 * 50_000.0 / 1e6)
  check(-95.9360755105915, 31.7742674232297, -95.9359986385210, 31.8013226550736,
    2999.976885585, 0.026)
  check(-95.9354705719514, 31.9861969842640, -95.9353928865106, 32.0132513115692,
    2999.976886611, 0.026)
  check(-95.9348592355642, 32.1981194486393, -95.9347807290190, 32.2251728681646,
    2999.976887647, 0.026)

  # 500 000 m wide.
  check(-98.8444881634234, 31.9724377125151, -93.5555118365766, 31.9724377125151,
    499871.640746375, 257.0 * 500_000.0 / 1e6)
  check(-93.6166332419947, 29.7198353103687, -93.6159399319696, 29.7468717895328,
    2997.689056835, 2.34)
  check(-93.5558994127406, 31.9589247856993, -93.5551240003227, 31.9859506063187,
    2997.690124117, 2.34)
  check(-93.4880217321514, 34.1971087238617, -93.4871555917835, 34.2241233377156,
    2997.691232279, 2.34)

proc beyondSurveyExtent() =
  block widerLongitude:
    let g = initMeasureGrid(initGridDef(Meridian, 32.0, Wgs84.a, Wgs84.invF))
    let ll = LonLat(lon: Meridian + 45.0, lat: 32.0)
    let actual = toGrid(g, ll)
    # Numerical integration of the complex meridian arc.
    doAssert hypot(actual.x - 4422676.554879, actual.y - 1056563.755442) < 0.0001,
      "wide longitude"

  block largerFlattening:
    let g = initMeasureGrid(initGridDef(Meridian, 0.0, Wgs84.a, 5.0))
    let actual = toGrid(g, LonLat(lon: Meridian, lat: 70.0)).y
    # Integrated meridian distance for the artificial ellipsoid.
    doAssert abs(actual - 6350431.82219) < 3.0, "larger flattening"

proc arrays() =
  let g = initMeasureGrid(initGridDef(Meridian, 32.0, Wgs84.a, Wgs84.invF))
  let lons = [Meridian, -95.7, -97.1, NaN, -97.0]
  let lats = [32.0, 31.8, 33.6, 34.0, NaN]
  var x, y: array[lons.len, float64]
  doAssert allocsIn(toGridInto(g, lons, lats, x, y)) == 0, "batch allocated"
  for i in 0..<lons.len:
    let single = toGrid(g, LonLat(lon: lons[i], lat: lats[i]))
    doAssert cast[uint64](x[i]) == cast[uint64](single.x) and
      cast[uint64](y[i]) == cast[uint64](single.y), "array differs from single point"
  var emptyX, emptyY: array[0, float64]
  toGridInto(g, [], [], emptyX, emptyY)
  var a, b = [1.0, 2.0]
  doAssertRaises(ValueError):
    toGridInto(g, [Meridian, Meridian], [32.0, 33.0, 34.0], a, b)
  doAssertRaises(ValueError):
    toGridInto(g, [Meridian], [32.0], a, b.toOpenArray(0, 0))
  doAssertRaises(ValueError):
    toGridInto(g, [Meridian], [32.0], a.toOpenArray(0, 0), b)
  doAssert a == [1.0, 2.0] and b == a, "invalid lengths wrote outputs"

proc surveyExtent() =
  let points = [LonLat(lon: 179.81, lat: 31.92), LonLat(lon: -179.75, lat: 32.152),
    LonLat(lon: 179.9, lat: 31.94)]
  let d = centredOn(points, Grs80.a, Grs80.invF)
  doAssert d.origin == LonLat(lon: -179.97, lat: 32.04), "extent crosses the antimeridian"
  doAssert d.semiMajorAxis == Grs80.a and d.inverseFlattening == Grs80.invF
  let g = initMeasureGrid(d)
  let west = toGrid(g, points[0])
  let east = toGrid(g, points[1])
  doAssert west.x < 0.0 and east.x > 0.0 and east.x - west.x < 50_000.0,
    "grid positions stay close across the antimeridian"
  doAssert abs(toLonLat(g, west.x, west.y).lon - points[0].lon) < 1e-10,
    "inverse longitude wraps at the antimeridian"
  let wide = [LonLat(lon: 0.0), LonLat(lon: 160.0), LonLat(lon: -170.0)]
  doAssert centredOn(wide, Wgs84.a, Wgs84.invF).origin.lon == 95.0, "shortest longitude arc"
  let sphere = initMeasureGrid(initGridDef(0.0, 0.0, Wgs84.a, 0.0))
  doAssert abs(toGrid(sphere, LonLat(lat: 31.0)).y - Wgs84.a * degToRad(31.0)) < 1e-8,
    "a sphere is a valid ellipsoid"

proc invalidInputs() =
  block definitions:
    for (axis, invF) in [(0.0, Wgs84.invF), (Inf, Wgs84.invF), (NaN, Wgs84.invF),
        (Wgs84.a, 1.0), (Wgs84.a, Inf), (Wgs84.a, NaN)]:
      doAssertRaises(ValueError):
        discard initGridDef(0.0, 0.0, axis, invF)
    doAssertRaises(ValueError):
      discard initGridDef(0.0, NaN, Wgs84.a, Wgs84.invF)
    doAssertRaises(ValueError):
      discard initGridDef(0.0, 90.0, Wgs84.a, Wgs84.invF)
    doAssertRaises(ValueError):
      discard initGridDef(Inf, 0.0, Wgs84.a, Wgs84.invF)
    doAssertRaises(ValueError):
      discard centredOn([], Wgs84.a, Wgs84.invF)
    for lat in [-89.996, 89.996]:
      doAssertRaises(ValueError):
        discard centredOn([LonLat(lat: lat)], Wgs84.a, Wgs84.invF)
    for invalid in [LonLat(lon: NaN, lat: 1.0), LonLat(lon: 1.0, lat: 91.0)]:
      doAssertRaises(ValueError):
        discard centredOn([LonLat(lon: 0.0, lat: 0.0), invalid], Wgs84.a, Wgs84.invF)

  block forwardDomain:
    let g = initMeasureGrid(initGridDef(0.0, 0.0, Wgs84.a, Wgs84.invF))
    for p in [LonLat(lat: 90.0), LonLat(lat: -90.0), LonLat(lon: 90.0, lat: 32.0),
        LonLat(lon: -90.0), LonLat(lon: 89.0), LonLat(lon: Inf), LonLat(lon: NaN),
        LonLat(lat: NaN)]:
      let xy = toGrid(g, p)
      doAssert xy.x.isNaN and xy.y.isNaN, "invalid forward position " & $p
      doAssert convergence(g, p).isNaN, "invalid convergence position " & $p

  block inverseDomain:
    let g = initMeasureGrid(initGridDef(0.0, 0.0, Wgs84.a, Wgs84.invF))
    for (x, y) in [(0.0, 20_000_000.0), (20_000_000.0, 0.0),
        (NaN, 0.0), (0.0, NaN), (Inf, 0.0)]:
      let ll = toLonLat(g, x, y)
      doAssert ll.lon.isNaN and ll.lat.isNaN, "invalid inverse position"

proc main*() =
  lattice()
  geodesicLengths()
  beyondSurveyExtent()
  arrays()
  surveyExtent()
  invalidInputs()

when isMainModule:
  main()
