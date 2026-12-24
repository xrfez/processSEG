## Interpolates RMS velocity functions from scattered places in map coordinates.
## Values at grid nodes are convex blends of V² at each sampled time.

import std/[algorithm, importutils, math, tables]
import ./model

type
  VelocityPlace* = object
    ## One velocity function at a map position.
    x*, y*: float64             ## Coordinates in the survey's common distance units.
    velocity*: VelocityFunction ## The picked RMS velocity function.

  VelocityGrid* = object
    ## Affine map from field coordinates to map coordinates.
    ## x = x0 + inline·dxInline + crossline·dxCrossline, likewise for y.
    ## A 2D field uses its line coordinate as inline and zero as crossline.
    x0*, y0*: float64 ## Map coordinates at grid coordinate (0, 0).
    dxInline*, dyInline*: float64 ## Map displacement per inline unit.
    dxCrossline*, dyCrossline*: float64 ## Map displacement per crossline unit.

  PlaceWeights* = object
    ## The first `count` entries give input place indices and their positive weights.
    count*: int                 ## One to three contributing places.
    indices*: array[3, int]     ## Indices in the input to `initVelocityPlaces`.
    weights*: array[3, float64] ## Weights summing to one, up to roundoff.

  Point = tuple[x, y: float64]
  Vertex = object
    point: Point
    index: int
  Edge = tuple[a, b: int]
  Triangle = object
    vertices: array[3, int]
    low, high: Point

  VelocityPlaces* = object
    ## Scattered functions and their spatial interpolation geometry.
    vertices: seq[Vertex]            # sorted by coordinates
    functions: seq[VelocityFunction] # input order
    mesh: seq[Triangle]
    hull: seq[int]

  Dyadic = object
    ## An exact scaled integer, with little-endian base-2^32 limbs.
    sign, exponent: int # exponent in units of 32 bits
    limbs: seq[uint32]
  ExactPoint = tuple[x, y: Dyadic]
  Projection = object
    a, b: int
    along, length: Dyadic # segment fraction = along / length
    delta, direction: ExactPoint

const LimbMask = 0xffff_ffff'u64

func finite(p: Point): bool {.inline.} =
  p.x.classify notin {fcNan, fcInf, fcNegInf} and
    p.y.classify notin {fcNan, fcInf, fcNegInf}

proc badArg(message: string) {.noinline, noreturn.} =
  raise newException(ValueError, message)

func exact(x: float64): Dyadic =
  let bits = cast[uint64](x)
  let biased = int(bits shr 52 and 0x7ff)
  var mantissa = bits and 0x000f_ffff_ffff_ffff'u64
  if biased != 0:
    mantissa = mantissa or (1'u64 shl 52)
  if mantissa != 0:
    let power = max(1, biased) - 1075
    let shift = power and 31
    result = Dyadic(sign: (if x < 0: -1 else: 1), exponent: (power - shift) div 32,
      limbs: @[uint32((mantissa shl shift) and LimbMask),
        uint32(((mantissa shl shift) shr 32) and LimbMask),
        uint32(((mantissa shr 32) shl shift) shr 32)])
    while result.limbs[^1] == 0:
      result.limbs.setLen(result.limbs.len - 1)

func exact(p: Point): ExactPoint =
  (exact(p.x), exact(p.y))

func digit(a: Dyadic, power: int): int64 {.inline.} =
  let i = power - a.exponent
  if i >= 0 and i < a.limbs.len: int64(a.limbs[i]) else: 0'i64

func cmpMagnitude(a, b: Dyadic): int =
  let ah = a.exponent + a.limbs.len
  let bh = b.exponent + b.limbs.len
  if ah == bh:
    for power in countdown(ah - 1, min(a.exponent, b.exponent)):
      result = cmp(a.digit(power), b.digit(power))
      if result != 0: break
  else:
    result = cmp(ah, bh)

func normalize(a: var Dyadic) =
  while a.limbs.len > 0 and a.limbs[^1] == 0:
    a.limbs.setLen(a.limbs.len - 1)
  if a.limbs.len == 0: a.sign = 0

func add(a, b: Dyadic, signB: int): Dyadic =
  if a.sign == 0:
    result = b
    result.sign = signB
  elif signB == 0:
    result = a
  else:
    let low = min(a.exponent, b.exponent)
    let high = max(a.exponent + a.limbs.len, b.exponent + b.limbs.len)
    let sign = if a.sign == signB or a.cmpMagnitude(b) >= 0: a.sign else: signB
    result = Dyadic(sign: sign, exponent: low, limbs: newSeq[uint32](high - low + 1))
    var carry = 0'i64
    for power in low..<high:
      let v = carry + sign * a.sign * a.digit(power) + sign * signB * b.digit(power)
      result.limbs[power - low] = uint32(v and int64(LimbMask))
      carry = if v < 0: -1'i64 else: v shr 32
    result.limbs[^1] = uint32(carry)
    result.normalize()

func `+`(a, b: Dyadic): Dyadic = add(a, b, b.sign)
func `-`(a, b: Dyadic): Dyadic = add(a, b, -b.sign)

func `*`(a, b: Dyadic): Dyadic =
  if a.sign != 0 and b.sign != 0:
    result = Dyadic(sign: a.sign * b.sign, exponent: a.exponent + b.exponent,
      limbs: newSeq[uint32](a.limbs.len + b.limbs.len))
    for i, av in a.limbs:
      var carry = 0'u64
      for j, bv in b.limbs:
        let v = uint64(av) * uint64(bv) + uint64(result.limbs[i + j]) + carry
        result.limbs[i + j] = uint32(v and LimbMask)
        carry = v shr 32
      result.limbs[i + b.limbs.len] = uint32(carry)
    result.normalize()

func leading(a: Dyadic): float64 =
  result = float64(a.limbs[^1])
  if a.limbs.len > 1:
    result += float64(a.limbs[^2]) / 4_294_967_296.0
  if a.limbs.len > 2:
    result += float64(a.limbs[^3]) / 18_446_744_073_709_551_616.0

func ratio(a, b: Dyadic): float64 =
  if a.sign != 0:
    let halfScale = pow(2.0, float64(16 *
      (a.exponent + a.limbs.len - b.exponent - b.limbs.len)))
    result = (a.leading / b.leading * halfScale) * halfScale

func `-`(a, b: ExactPoint): ExactPoint = (a.x - b.x, a.y - b.y)
func cross(a, b: ExactPoint): Dyadic = a.x * b.y - a.y * b.x
func dot(a, b: ExactPoint): Dyadic = a.x * b.x + a.y * b.y

func orient(a, b, c: Point): int =
  let left = (a.x - c.x) * (b.y - c.y)
  let right = (a.y - c.y) * (b.x - c.x)
  let det = left - right
  # Conservative roundoff bound, with a floor for underflow. Overflow
  # makes the comparison false and falls through to the exact sign.
  if abs(det) > 1e-14 * (abs(left) + abs(right)) + 1e-300:
    result = cmp(det, 0.0)
  else:
    let base = c.exact
    result = cross(a.exact - base, b.exact - base).sign

func inCircle(a, b, c, p: Point): int =
  let
    ax = a.x - p.x
    ay = a.y - p.y
    bx = b.x - p.x
    by = b.y - p.y
    cx = c.x - p.x
    cy = c.y - p.y
    aa = ax * ax + ay * ay
    bb = bx * bx + by * by
    cc = cx * cx + cy * cy
    ab1 = ax * by
    ab2 = ay * bx
    bc1 = bx * cy
    bc2 = by * cx
    ca1 = cx * ay
    ca2 = cy * ax
    det = aa * (bc1 - bc2) + bb * (ca1 - ca2) + cc * (ab1 - ab2)
    permanent = aa * (abs(bc1) + abs(bc2)) + bb * (abs(ca1) + abs(ca2)) +
      cc * (abs(ab1) + abs(ab2))
  if abs(det) > 1e-14 * permanent + 1e-300 * max(1.0, max(aa, max(bb, cc))):
    result = cmp(det, 0.0)
  else:
    let
      base = p.exact
      u = a.exact - base
      v = b.exact - base
      w = c.exact - base
    result = (dot(u, u) * cross(v, w) + dot(v, v) * cross(w, u) +
      dot(w, w) * cross(u, v)).sign

proc addTriangle(edges: var Table[Edge, int], a, b, c: int) =
  edges[(a, b)] = c
  edges[(b, c)] = a
  edges[(c, a)] = b

proc triangulate(places: var VelocityPlaces) =
  template vertices: untyped = places.vertices
  template point(i: int): Point = vertices[i].point

  var first = 2
  var turn = 0
  while first < vertices.len:
    turn = orient(point(0), point(1), point(first))
    if turn != 0: break
    inc first
  if first < vertices.len:
    var edges: Table[Edge, int]
    # Start with a fan from the first site off the initial collinear chain.
    for i in 0..<first:
      if turn > 0: places.hull.add i
      else: places.hull.add first - 1 - i
    for i in 0 ..< first - 1:
      edges.addTriangle(places.hull[i], places.hull[i + 1], first)
    places.hull.add first

    var visible: seq[bool]
    var nextHull: seq[int]
    var pending: seq[Edge]
    for p in first + 1..<vertices.len:
      # A site added in lexicographic order is outside the previous hull.
      # Join it to the strictly visible edges and keep collinear hull sites.
      let n = places.hull.len
      visible.setLen(n)
      for i, a in places.hull:
        let b = places.hull[(i + 1) mod n]
        visible[i] = orient(point(a), point(b), point(p)) < 0
        if visible[i]:
          edges.addTriangle(b, a, p)
          pending.add (b, a)
      nextHull.setLen(0)
      for i, a in places.hull:
        let previous = visible[(i + n - 1) mod n]
        if not (previous and visible[i]):
          nextHull.add a
        if visible[i] and not previous:
          nextHull.add p
      swap(places.hull, nextHull)

      # A flip removes the tested edge and makes two edges opposite p
      # eligible for testing. An exact cocircular tie keeps its diagonal.
      while pending.len > 0:
        let (a, b) = pending.pop()
        let c = edges.getOrDefault((b, a), -1)
        if c >= 0:
          if inCircle(point(a), point(b), point(p), point(c)) > 0:
            edges.del((a, b))
            edges.del((b, a))
            edges.addTriangle(a, c, p)
            edges.addTriangle(c, b, p)
            pending.add (a, c)
            pending.add (c, b)

    for edge, c in edges:
      let (a, b) = edge
      if a < b and a < c:
        places.mesh.add Triangle(vertices: [a, b, c],
          low: (min(point(a).x, min(point(b).x, point(c).x)),
            min(point(a).y, min(point(b).y, point(c).y))),
          high: (max(point(a).x, max(point(b).x, point(c).x)),
            max(point(a).y, max(point(b).y, point(c).y))))
    places.mesh.sort(proc(a, b: Triangle): int =
      let x = a.vertices
      let y = b.vertices
      cmp((x[0], x[1], x[2]), (y[0], y[1], y[2])))

proc initVelocityPlaces*(places: openArray[VelocityPlace]): VelocityPlaces =
  ## Prepares a Delaunay triangulation of the places in coordinate order.
  ## Raises `ValueError` for empty input, nonfinite coordinates, a default
  ## velocity function or coincident places. Coincidence names both indices.
  if places.len == 0:
    badArg("a velocity field needs at least one place")
  result.vertices = newSeq[Vertex](places.len)
  result.functions = newSeq[VelocityFunction](places.len)
  for i, p in places:
    let point: Point = (p.x, p.y)
    if not point.finite:
      badArg("coordinates for place " & $i & " must be finite")
    if p.velocity == default(VelocityFunction):
      badArg("velocity function for place " & $i & " is not initialized")
    result.vertices[i] = Vertex(point: point, index: i)
    result.functions[i] = p.velocity
  result.vertices.sort(proc(a, b: Vertex): int = cmp(a.point, b.point))
  for i in 1..<result.vertices.len:
    if result.vertices[i - 1].point == result.vertices[i].point:
      badArg("places " & $result.vertices[i - 1].index & " and " &
        $result.vertices[i].index & " have coincident coordinates")
  result.triangulate()

iterator triangles*(places: VelocityPlaces): array[3, int] {.raises: [].} =
  ## Yields counterclockwise triangles as triples of original place indices.
  ## Collinear places have no triangles. Cocircular ties follow coordinate order.
  for triangle in places.mesh:
    let v = triangle.vertices
    yield [places.vertices[v[0]].index, places.vertices[v[1]].index, places.vertices[v[2]].index]

proc addWeight(w: var PlaceWeights, places: VelocityPlaces, id: int, weight: float64) =
  if weight > 0:
    w.indices[w.count] = places.vertices[id].index
    w.weights[w.count] = weight
    inc w.count

func project(places: VelocityPlaces, q: ExactPoint, a, b: int): Projection =
  let first = min(a, b)
  let last = max(a, b)
  let origin = places.vertices[first].point.exact
  let direction = places.vertices[last].point.exact - origin
  let delta = q - origin
  let length = dot(direction, direction)
  let along = dot(delta, direction)
  result = Projection(a: first, b: last, along: along, length: length,
    delta: delta, direction: direction)

func distance2(p: Projection): tuple[numerator, denominator: Dyadic] =
  if p.along.sign <= 0:
    result = (dot(p.delta, p.delta), exact(1.0))
  elif (p.length - p.along).sign <= 0:
    let delta = p.delta - p.direction
    result = (dot(delta, delta), exact(1.0))
  else:
    result = (dot(p.delta, p.delta) * p.length - p.along * p.along, p.length)

func segmentWeights(places: VelocityPlaces, p: Projection): PlaceWeights =
  let rest = p.length - p.along
  if p.along.sign <= 0:
    result.addWeight(places, p.a, 1)
  elif rest.sign <= 0:
    result.addWeight(places, p.b, 1)
  else:
    result.addWeight(places, p.a, ratio(rest, p.length))
    result.addWeight(places, p.b, ratio(p.along, p.length))

func lineWeights(places: VelocityPlaces, q: ExactPoint): PlaceWeights =
  template vertices: untyped = places.vertices
  let axis = vertices[^1].point.exact - vertices[0].point.exact
  var lo = 0
  var hi = vertices.high
  while hi - lo > 1:
    let mid = lo + (hi - lo) div 2
    if dot(q - vertices[mid].point.exact, axis).sign > 0: lo = mid
    else: hi = mid
  result = places.segmentWeights(places.project(q, lo, hi))

func hullWeights(places: VelocityPlaces, q: ExactPoint): PlaceWeights =
  template hull: untyped = places.hull
  var best = places.project(q, hull[^1], hull[0])
  var (num, den) = best.distance2
  for i in 1..<hull.len:
    let candidate = places.project(q, hull[i - 1], hull[i])
    let (n, d) = candidate.distance2
    if (n * den - num * d).sign < 0:
      best = candidate
      (num, den) = (n, d)
  result = places.segmentWeights(best)

func triangleWeights(places: VelocityPlaces, q: ExactPoint, v: array[3, int]): PlaceWeights =
  var ids = v
  ids.sort()
  let a = places.vertices[ids[0]].point.exact - q
  let b = places.vertices[ids[1]].point.exact - q
  let c = places.vertices[ids[2]].point.exact - q
  let areas = [cross(b, c), cross(c, a), cross(a, b)]
  let total = areas[0] + areas[1] + areas[2]
  for i, area in areas:
    result.addWeight(places, ids[i], ratio(area, total))

func weightsAt*(places: VelocityPlaces, x, y: float64): PlaceWeights =
  ## Barycentric weights inside the hull, nearest-edge or corner weights
  ## outside. Collinear places use the adjacent pair along their join, and
  ## one place has weight one everywhere. Raises `ValueError` for nonfinite
  ## query coordinates or a default `VelocityPlaces`.
  let p: Point = (x, y)
  if not p.finite:
    badArg("query coordinates must be finite")
  if places.vertices.len == 0:
    badArg("build the places with initVelocityPlaces")
  elif places.vertices.len == 1:
    result.addWeight(places, 0, 1)
  elif places.mesh.len == 0:
    result = places.lineWeights(p.exact)
  else:
    for t in places.mesh:
      if x >= t.low.x and x <= t.high.x and y >= t.low.y and y <= t.high.y:
        let a = places.vertices[t.vertices[0]].point
        let b = places.vertices[t.vertices[1]].point
        let c = places.vertices[t.vertices[2]].point
        if orient(a, b, p) >= 0 and orient(b, c, p) >= 0 and orient(c, a, p) >= 0:
          return places.triangleWeights(p.exact, t.vertices)
    result = places.hullWeights(p.exact)

func bounded(value, low, high: float64): float64 {.inline.} =
  # Limit rounding excursions and leave an undefined blend undefined.
  if value < low: low
  elif value > high: high
  else: value

proc blend(v2: openArray[float64], n: int, w: PlaceWeights,
    output: var openArray[float64]) {.raises: [].} =
  let a = w.indices[0] * n
  let b = w.indices[1] * n
  let c = w.indices[2] * n
  let (wa, wb, wc) = (w.weights[0], w.weights[1], w.weights[2])
  {.push boundChecks: off, overflowChecks: off.}
  case w.count
  of 1:
    for i in 0..<n: output[i] = v2[a + i]
  of 2:
    for i in 0..<n:
      let x = v2[a + i]
      let y = v2[b + i]
      output[i] = bounded(wa * x + wb * y, min(x, y), max(x, y))
  else:
    for i in 0..<n:
      let x = v2[a + i]
      let y = v2[b + i]
      let z = v2[c + i]
      output[i] = bounded(wa * x + wb * y + wc * z, min(x, min(y, z)), max(x, max(y, z)))
  {.pop.}

proc buildField(places: VelocityPlaces, inlines, crosslines: openArray[float64],
    grid: VelocityGrid, dtMs, tMaxMs: float64, kind: FieldKind): VelocityField =
  # Use the model's constructors for axes, allocation and time sampling.
  # The blend goes directly into the field's sample buffer, including NaNs
  # from the contributing functions, with one buffer for the sampled places.
  privateAccess(VelocityField)
  let ny = if kind == fk2D: 1 else: crosslines.len
  let constant = constantVelocity(1)
  var nodes = newSeq[VelocityFunction](inlines.len * ny)
  for f in nodes.mitems: f = constant
  case kind
  of fk2D: result = model.initVelocityField(inlines, nodes, dtMs, tMaxMs)
  of fk3D: result = model.initVelocityField(inlines, crosslines, nodes, dtMs, tMaxMs)

  if places.functions.len == 0:
    badArg("build the places with initVelocityPlaces")
  var ids = newSeq[float64](places.functions.len)
  for i in 0..<ids.len: ids[i] = float64(i)
  let source = model.initVelocityField(ids, places.functions, dtMs, tMaxMs)
  let n = source.samples
  for i, il in inlines:
    for j in 0..<ny:
      let xl = if kind == fk2D: 0.0 else: crosslines[j]
      let x = grid.x0 + il * grid.dxInline + xl * grid.dxCrossline
      let y = grid.y0 + il * grid.dyInline + xl * grid.dyCrossline
      let w = places.weightsAt(x, y)
      let start = (i * ny + j) * n
      blend(source.v2, n, w, result.v2.toOpenArray(start, start + n - 1))

proc initVelocityField*(places: VelocityPlaces, inlines, crosslines: openArray[float64],
    grid: VelocityGrid, dtMs, tMaxMs: float64): VelocityField =
  ## Builds a 3D field at the mapped nodes of a full inline × crossline grid.
  ## Blends V² at each node and each model time sample. Between nodes and
  ## times, queries follow the standard `VelocityField` interpolation.
  ## Raises `ValueError` for a default set of places, nonfinite mapped
  ## coordinates or invalid axes or time grid, as in `velocity/model`.
  result = buildField(places, inlines, crosslines, grid, dtMs, tMaxMs, fk3D)

proc initVelocityField*(places: VelocityPlaces, locations: openArray[float64],
    grid: VelocityGrid, dtMs, tMaxMs: float64): VelocityField =
  ## Builds a 2D field along a line. Each strictly increasing CDP or distance
  ## is mapped to a position with crossline zero. Uses the 3D builder's
  ## time sampling, blending and error rules.
  result = buildField(places, locations, [], grid, dtMs, tMaxMs, fk2D)
