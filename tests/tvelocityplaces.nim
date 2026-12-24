## Scattered picks and Delaunay geometry in map coordinates.
## Removing the umbrella export left VelocityPlace undeclared. Removing each
## input check failed its rejection test. Approximate-only predicates failed
## the underflow cases. Changing visible edges, flips, containment or hull
## projection failed the named geometry checks.

import std/[assertions, math, random, strutils]
import processSEG

func place(x, y: float64, speed = 2000.0): VelocityPlace =
  VelocityPlace(x: x, y: y, velocity: constantVelocity(speed))

proc checkPosition(picks: openArray[VelocityPlace], weights: PlaceWeights, x, y: float64,
    message: string) =
  var total, gotX, gotY: float64
  doAssert weights.count in 1..3, message
  for i in 0..<weights.count:
    let w = weights.weights[i]
    let p = picks[weights.indices[i]]
    doAssert w > 0 and w <= 1, message
    total += w
    gotX += w * p.x
    gotY += w * p.y
  doAssert abs(total - 1) <= 1e-14, message
  doAssert abs(x - gotX) <= 1e-12 * max(1.0, abs(x)), message & " x"
  doAssert abs(y - gotY) <= 1e-12 * max(1.0, abs(y)), message & " y"

proc countTriangles(places: VelocityPlaces): int =
  for triangle in places.triangles:
    inc result

template refuses(fragment, body: untyped) =
  try:
    body
    doAssert false, "expected ValueError containing " & fragment
  except ValueError as error:
    doAssert fragment in error.msg, error.msg

proc main*() =
  block invalid_places:
    refuses("at least one place"):
      discard initVelocityPlaces([])
    refuses("coordinates"):
      discard initVelocityPlaces([place(Inf, 0)])
    refuses("places 0 and 2"):
      discard initVelocityPlaces([place(0, 0), place(1, 2), place(-0.0, 0)])
    refuses("not initialized"):
      discard initVelocityPlaces([VelocityPlace()])
    refuses("initVelocityPlaces"):
      discard VelocityPlaces().weightsAt(0, 0)
    let places = initVelocityPlaces([place(0, 0)])
    refuses("coordinates"):
      discard places.weightsAt(0, NaN)

  block singleton_and_line:
    let picks = [place(8, 9), place(0, 1), place(4, 5)]
    let one = initVelocityPlaces(picks.toOpenArray(0, 0))
    doAssert one.weightsAt(1e300, -1e300) ==
      PlaceWeights(count: 1, indices: [0, 0, 0], weights: [1.0, 0, 0]), "singleton"
    let two = initVelocityPlaces(picks.toOpenArray(0, 1))
    checkPosition(picks, two.weightsAt(6, 3), 4, 5, "two-place projection")
    let line = initVelocityPlaces(picks)
    doAssert line.countTriangles == 0, "collinear sites have no triangle"
    let local = line.weightsAt(3, 8)
    doAssert local.count == 2 and local.indices[0..1] == [2, 0], "line uses adjacent picks"
    checkPosition(picks, local, 5, 6, "line projection")
    doAssert line.weightsAt(4, 5).indices[0] == 2 and line.weightsAt(4, 5).count == 1
    doAssert line.weightsAt(1e300, 1e300).indices[0] == 0, "line endpoint"
    doAssert line.weightsAt(-1e300, -1e300).indices[0] == 1, "first line endpoint"
    let vertical = [place(3, 0), place(3, 10), place(3, 4)]
    checkPosition(vertical, initVelocityPlaces(vertical).weightsAt(-1e300, 6),
      3, 6, "vertical line projection")

  block triangle_and_hull:
    func v2(x, y: float64): float64 = 2_000_000 + 20_000 * x + 40_000 * y
    let picks = [place(0, 14, sqrt(v2(0, 14))), place(14, 0, sqrt(v2(14, 0))),
      place(0, 0, sqrt(v2(0, 0)))]
    let places = initVelocityPlaces(picks)
    checkPosition(picks, places.weightsAt(9, 9), 7, 7, "outside triangle within its bounds")
    let edge = places.weightsAt(1e300, 1e300)
    doAssert edge.count == 2, "far outside selects the nearest edge"
    checkPosition(picks, edge, 7, 7, "far outside projects onto hypotenuse")
    checkPosition(picks, places.weightsAt(3, -2), 3, 0, "outside projects onto bottom edge")
    let corner = places.weightsAt(-1e300, -1e300)
    doAssert corner.count == 1 and corner.indices[0] == 2, "outside corner"
    let withEdgeSite = [place(0, 0), place(1, 0), place(2, 0), place(0, 1)]
    let local = initVelocityPlaces(withEdgeSite).weightsAt(0.75, -1)
    doAssert local.count == 2 and local.indices[0..1] == [0, 1], "hull edge keeps its picks"

  block delaunay_and_cocircular_diagonal:
    let picks = [place(0, 0), place(0, 2), place(2, 0), place(2, 1)]
    let flipped = initVelocityPlaces(picks).weightsAt(0.5, 0.25)
    doAssert flipped.count == 2 and flipped.indices[0..1] == [0, 3], "Delaunay flip"
    let tiny = [place(0, 0), place(0, 2e-100), place(2e-100, 0), place(2e-100, 1e-100)]
    let tinyFlip = initVelocityPlaces(tiny).weightsAt(5e-101, 2.5e-101)
    doAssert tinyFlip.count == 2 and tinyFlip.indices[0..1] == [0, 3], "underflow-safe flip"
    let huge = [place(0, 0), place(0, 2e100), place(2e100, 0), place(2e100, 1e100)]
    let hugeFlip = initVelocityPlaces(huge).weightsAt(5e99, 2.5e99)
    doAssert hugeFlip.count == 2 and hugeFlip.indices[0..1] == [0, 3], "overflow-safe flip"
    let square = [picks[0], picks[1], picks[2], place(2, 2)]
    let tied = initVelocityPlaces(square).weightsAt(1, 1)
    doAssert tied.count == 2 and tied.indices[0..1] == [1, 2], "cocircular diagonal"
    var circle: seq[VelocityPlace]
    for (x, y) in [(0.0, 5.0), (3.0, 4.0), (4.0, 3.0), (5.0, 0.0),
        (4.0, -3.0), (3.0, -4.0), (0.0, -5.0), (-3.0, -4.0), (-4.0, -3.0),
        (-5.0, 0.0), (-4.0, 3.0), (-3.0, 4.0)]:
      circle.add place(x, y)
    doAssert initVelocityPlaces(circle).countTriangles == 10, "twelve cocircular places"

  block narrow_swath:
    let tiny = [place(0, 0), place(0, 1e-200), place(1e-200, 0)]
    doAssert initVelocityPlaces(tiny).countTriangles == 1, "underflow-safe orientation"
    const x = 4_503_599_627_370_496.0
    let picks = [place(0, 0), place(x, x - 1), place(x + 1, x)]
    let places = initVelocityPlaces(picks)
    doAssert places.countTriangles == 1, "near-collinear determinant is exactly one"
    let w = places.weightsAt(x, x - 1)
    doAssert w.count == 1 and w.indices[0] == 1, "thin triangle keeps every vertex"
    let swath = [place(0, 0), place(1e9, 0), place(1e9, 1e-9), place(0, 1e-9)]
    let thin = initVelocityPlaces(swath)
    doAssert thin.countTriangles == 2, "narrow swath has two triangles"
    let wThin = thin.weightsAt(3e8, 4e-10)
    checkPosition(swath, wThin, 3e8, 4e-10, "thin swath position")
    var y: float64
    for i in 0..<wThin.count: y += swath[wThin.indices[i]].y * wThin.weights[i]
    doAssert abs(y / 4e-10 - 1) < 1e-12, "thin swath crossline reconstruction"

  block scattered_and_shuffled:
    var rng = initRand(6294)
    var picks = newSeq[VelocityPlace](500)
    for p in picks.mitems:
      p = place(rng.rand(1.0), rng.rand(1.0))
    let mesh = initVelocityPlaces(picks)
    for i in 0..<500:
      let a = picks[rng.rand(picks.high)]
      let b = picks[rng.rand(picks.high)]
      let c = picks[rng.rand(picks.high)]
      let x = (a.x + b.x + c.x) / 3
      let y = (a.y + b.y + c.y) / 3
      checkPosition(picks, mesh.weightsAt(x, y), x, y, "random hull reconstruction")
    let original = picks[0..<200]
    var shuffled = original
    rng.shuffle(shuffled)
    let a = initVelocityPlaces(original)
    let b = initVelocityPlaces(shuffled)
    doAssert a.countTriangles == b.countTriangles
    for i in 0..<200:
      let x = rng.rand(1.0)
      let y = rng.rand(1.0)
      let wa = a.weightsAt(x, y)
      let wb = b.weightsAt(x, y)
      doAssert (wa.count, wa.weights) == (wb.count, wb.weights), "order-independent geometry"
      for j in 0..<wa.count:
        doAssert original[wa.indices[j]] == shuffled[wb.indices[j]], "original place index"

  block regular_grid:
    var picks: seq[VelocityPlace]
    for y in 0..<25:
      for x in 0..<40:
        picks.add place(float64(x), float64(y))
    let places = initVelocityPlaces(picks)
    doAssert places.countTriangles == 2 * 39 * 24, "1,000 grid sites triangulated"
    for i, p in picks:
      let w = places.weightsAt(p.x, p.y)
      doAssert w.count == 1 and w.indices[0] == i, "every grid site retained"
    for y in 0..<24:
      for x in 0..<39:
        let px = float64(x) + 0.4
        let py = float64(y) + 0.3
        checkPosition(picks, places.weightsAt(px, py), px, py, "every cell covered")

when isMainModule: main()
