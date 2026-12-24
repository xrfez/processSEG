## Scattered picks, Delaunay geometry, map-grid sampling and use in moveout.
## Removing the umbrella export left VelocityPlace undeclared. Removing each
## input check failed its rejection test. Approximate-only predicates failed
## the underflow cases. Changing visible edges, flips, containment or hull
## projection failed the named geometry checks. Blending V directly failed
## the V² plane, and removing either blend bound changed equal velocities.

import std/[assertions, math, os, random, strutils, tempfiles]
import processSEG
import utils/synth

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
  let identity = VelocityGrid(dxInline: 1, dyCrossline: 1)

  block invalid_places_and_map:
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
    refuses("initVelocityPlaces"):
      discard initVelocityField(VelocityPlaces(), [1.0], identity, 2, 10)
    let places = initVelocityPlaces([place(0, 0)])
    refuses("coordinates"):
      discard places.weightsAt(0, NaN)
    refuses("coordinates"):
      discard initVelocityField(places, [1.0], [1.0], VelocityGrid(x0: Inf), 2, 10)
    refuses("inline"):
      discard initVelocityField(places, [1.0, 1.0], [1.0], identity, 2, 10)
    refuses("dtMs"):
      discard initVelocityField(places, [1.0], identity, 0, 10)

  block singleton_and_line:
    let picks = [place(8, 9), place(0, 1), place(4, 5)]
    let one = initVelocityPlaces(picks.toOpenArray(0, 0))
    doAssert one.weightsAt(1e300, -1e300) ==
      PlaceWeights(count: 1, indices: [0, 0, 0], weights: [1.0, 0, 0]), "singleton"
    let field = initVelocityField(one, [0.0, 1], [0.0, 1], identity, 2, 20)
    doAssert field.vrmsAt(0.5, 0.5, 5) == 2000, "singleton field"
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

  block plane_at_grid_nodes:
    func v2(x, y: float64): float64 = 2_000_000 + 20_000 * x + 40_000 * y
    let picks = [place(0, 14, sqrt(v2(0, 14))), place(14, 0, sqrt(v2(14, 0))),
      place(0, 0, sqrt(v2(0, 0)))]
    let places = initVelocityPlaces(picks)
    let grid = VelocityGrid(x0: 2, y0: 1, dxInline: 2, dyInline: 1,
      dxCrossline: -1, dyCrossline: 2)
    let field = initVelocityField(places, [0.0, 1, 2, 3], [0.0, 1, 2], grid, 2, 20)
    for i in 0..3:
      for j in 0..2:
        let expected = v2(float64(2 + 2 * i - j), float64(1 + i + 2 * j))
        for t in [0.0, 2, 8, 20]:
          let actual = field.vrmsAt(float64(i), float64(j), t)
          doAssert abs(actual * actual / expected - 1) <= 1e-9, "V² plane at grid nodes"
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

  block time_sampling:
    let knots = rmsVelocity([VelocityKnot(tMs: 0, vrms: 1800),
      VelocityKnot(tMs: 8, vrms: 2000), VelocityKnot(tMs: 29, vrms: 2900)])
    let gradient = gradientVelocity(2200, 470)
    let picks = [VelocityPlace(x: 1, velocity: knots), VelocityPlace(x: 3, velocity: gradient),
      VelocityPlace(x: 1, y: 4, velocity: gradientVelocity(2100, -100_000))]
    let field = initVelocityField(initVelocityPlaces(picks), [1.0, 2, 3], [0.0, 4],
      identity, 2, 40)
    let reference = initVelocityField([1.0], [knots], 2, 40)
    for t in [0.0, 1, 2, 4, 8, 17, 29, 40]:
      doAssert field.vrmsAt(1, 0, t) == reference.vrmsAt(1, t), "same function at pick"
    for j in 0..20:
      let t = float64(j * 2)
      let a = knots.vrmsAt(t)
      let b = gradient.vrmsAt(t)
      let value = field.vrmsAt(2, 0, t)
      doAssert abs(value - sqrt((a * a + b * b) / 2)) < 1e-10, "square then blend"
      doAssert min(a, b) - 1e-10 <= value and value <= max(a, b) + 1e-10
    doAssert field.vrmsAt(1, 4, 40).isNaN, "used undefined place remains undefined"
    doAssert field.vrmsAt(2, 4, 40).isNaN, "undefined place propagates through a blend"

  block equal_velocities:
    for speed in [1000.01, 1900.7]:
      let picks = [place(0, 0, speed), place(0, 1, speed), place(1, 0, speed)]
      let field = initVelocityField(initVelocityPlaces(picks), [0.01], [0.01], identity, 2, 4)
      doAssert field.vrmsAt(0.01, 0.01, 0) == speed, "equal place velocities stay equal"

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

  block line_nmo_and_stack:
    const
      dtMs = 2.0
      n = 501
      event = 500.0
    let middle = sqrt((1800.0 ^ 2 + 2200.0 ^ 2) / 2)
    let grid = VelocityGrid(x0: 90, y0: 45, dxInline: 10, dyInline: 5)
    let picks = [place(100, 50, 1800), place(120, 60, 2200)]
    let places = initVelocityPlaces(picks)
    let field = initVelocityField(places, [1.0, 2, 3], grid, dtMs, 1000)
    doAssert field.kind == fk2D and field.vrmsAt(2, event) == middle
    var g = cmpGather[float32](110, [0.0, 300, 600], n, dtMs, cdp = 2)
    g.addHyperbola(event, middle, freqHz = 25)
    var expected = g.data.clone
    var corrected3D = g.data.clone
    for key in g.keys.mitems:
      key.inline = 2
      key.crossline = 7
    let meta = initChunkMeta(g.rows, dtMs)
    var ws = initWorkspace()
    ws.reserve(nmoWorkspace(float32, n))
    let options = initNmoParams(maxStretch = 1)
    let path = createTempDir("velocityplaces_", "")
    defer: removeDir(path)
    let file = path / "gather.sgy"
    var writer = openSeismicWriter(file, SegyOutputOptions())
    var row: array[n, float32]
    for i, key in g.keys:
      for j in 0..<n: row[j] = g.data[i, j]
      writer.writeTrace(key, row)
    doAssert not writer.close().isFatal
    var seismic = openSeismic(file, keys = true)
    defer: seismic.close()
    let bins = cdpBinning(2, 1)
    var acc: StackAccumulator[float32]
    let short = initVelocityField(places, [1.0, 2, 3], grid, dtMs, 998)
    refuses("tMaxMs"):
      acc.bruteStackInto(seismic, [0, 1, 2], bins, short, initBruteStackOptions(nmo = options))
    acc.bruteStackInto(seismic, [0, 1, 2], bins, field, initBruteStackOptions(nmo = options))
    let stack = acc.finishBruteStack(bins)
    doAssert stack.stacked == 3 and stack.fold[0, 250] == 3, "field feeds bruteStackInto"
    doAssert stack.data[0, 250] > 0.98, "scattered field flattens and stacks at picked time"
    applyNmo(expected, meta, constantVelocity(middle), options, ws)
    applyNmo(g.data, meta, field, options, ws)
    doAssert g.data == expected, "scattered field feeds applyNmo"
    let field3D = initVelocityField(places, [1.0, 2, 3], [7.0], grid, dtMs, 1000)
    applyNmo(corrected3D, meta, field3D, options, ws)
    doAssert corrected3D == expected, "scattered 3D field feeds applyNmo"
    let bins3D = inlineCrosslineBinning(2, 1, 7, 1)
    acc.bruteStackInto(seismic, [0, 1, 2], bins3D, field3D, initBruteStackOptions(nmo = options))
    let stack3D = acc.finishBruteStack(bins3D)
    doAssert stack3D.data == stack.data and stack3D.fold == stack.fold, "3D field feeds stack"

when isMainModule: main()
