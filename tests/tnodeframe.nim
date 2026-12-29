## `nodes/frame`: the frame of a `Rotation` and `rotate` for one node.
##
## Seen to fail with each of these changed in `nodes/frame.nim`, one at a time:
## the finite-angle check, the orthogonality check, the equal-length check, the
## negated Y column of `hdLeft`, the sign in `toRadial`, and the order of the
## products in `rotationFromAngles`.

import std/[assertions, math, random]
import processSEG/nodes/frame

proc near(a, b: float64, tol = 1e-6): bool = abs(a - b) <= tol

proc near(a, b: Rotation): bool =
  result = true
  for i in 0 .. 2:
    for j in 0 .. 2:
      result = result and near(a.matrix[i][j], b.matrix[i][j], 1e-12)

proc out3[T](r: Rotation, x, y, z: float64): array[3, float64] =
  # `[north, east, down]` of one sample.
  var a = @[T(x)]
  var b = @[T(y)]
  var c = @[T(z)]
  r.rotate(a, b, c)
  [float64(a[0]), float64(b[0]), float64(c[0])]

proc check[T](r: Rotation, x, y, z: float64, want: array[3, float64]) =
  let got = out3[T](r, x, y, z)
  for i in 0 .. 2:
    doAssert near(got[i], want[i]), "axis " & $i & " of " & $(x, y, z) & ": " & $got &
      ", want " & $want

proc frameOf[T]() =
  block heading_90_level: # X east, Y south, Z down
    let r = initRotation(90)
    check[T](r, 1, 0, 0, [0.0, 1.0, 0.0])
    check[T](r, 0, 1, 0, [-1.0, 0.0, 0.0])
    check[T](r, 0, 0, 1, [0.0, 0.0, 1.0])
  block tilt:
    let c = cos(degToRad(10.0))
    let s = sin(degToRad(10.0))
    check[T](initRotation(0, pitchDeg = 10), 1, 0, 0, [c, 0.0, -s]) # X lifts
    check[T](initRotation(0, rollDeg = 10), 0, 1, 0, [0.0, c, s]) # Y drops
  block left_handed:
    let r = initRotation(90, handed = hdLeft)
    check[T](r, 1, 0, 0, [0.0, 1.0, 0.0])
    check[T](r, 0, 1, 0, [1.0, 0.0, 0.0]) # Y north, not south
    check[T](r, 0, 0, 1, [0.0, 0.0, 1.0])
    check[T](initRotation(0, rollDeg = 10, handed = hdLeft), 0, 1, 0,
      [0.0, -cos(degToRad(10.0)), -sin(degToRad(10.0))])

proc main*() =
  frameOf[float32]()
  frameOf[float64]()

  block mixed_case_by_hand:
    # Heading 30, pitch 45, roll 60, multiplied out on paper.
    let h = sqrt(3.0) / 2
    let q = sqrt(2.0) / 2
    let want = [
      [h * q, h * q * h - 0.5 * 0.5, h * q * 0.5 + 0.5 * h],
      [0.5 * q, 0.5 * q * h + h * 0.5, 0.5 * q * 0.5 - h * h],
      [-q, q * h, q * 0.5]]
    doAssert near(initRotation(30, 45, 60), rotationFromMatrix(want))
    doAssert near(rotationFromAngles(60, 45, 30, aoXYZ), rotationFromMatrix(want))

  block angle_orders:
    # One turn at a time, so each order has one product to equal.
    let x = rotationFromAngles(20, 0, 0, aoXYZ).matrix
    let y = rotationFromAngles(0, 30, 0, aoXYZ).matrix
    let z = rotationFromAngles(0, 0, 40, aoXYZ).matrix
    proc mul(a, b: array[3, array[3, float64]]): array[3, array[3, float64]] =
      for i in 0 .. 2:
        for j in 0 .. 2:
          for k in 0 .. 2: result[i][j] += a[i][k] * b[k][j]
    let want: array[AngleOrder, array[3, array[3, float64]]] =
      [z.mul(y).mul(x), y.mul(z).mul(x), z.mul(x).mul(y), x.mul(z).mul(y),
        y.mul(x).mul(z), x.mul(y).mul(z)]
    for order in AngleOrder:
      doAssert near(rotationFromAngles(20, 30, 40, order), rotationFromMatrix(want[order])),
        $order
    doAssert near(rotationFromAngles(0, 0, 40, aoZYX, hdLeft), initRotation(40, handed = hdLeft))

  block turned_and_radial:
    doAssert near(initRotation(30, 5, -7).turned(25), initRotation(55, 5, -7))
    doAssert near(initRotation(30, handed = hdLeft).turned(-40),
      initRotation(-10, handed = hdLeft))
    doAssert near(initRotation(100, 5).toRadial(90), initRotation(10, 5))
    doAssert near(Rotation(), initRotation(0))
    doAssert near(newSeq[Rotation](1)[0], Rotation())

  block source_due_west:
    # The bearing from source to node is 90: the ground moves east, away.
    let heading = 37.0
    var x, y, z = newSeq[float32](50)
    for i in 0 ..< x.len:
      let east = sin(0.3 * float64(i))
      x[i] = float32(east * sin(degToRad(heading)))
      y[i] = float32(east * cos(degToRad(heading)))
    initRotation(heading).toRadial(90).rotate(x, y, z)
    for i in 0 ..< x.len:
      doAssert near(x[i], sin(0.3 * float64(i))), "radial " & $i & ": " & $x[i]
      doAssert near(y[i], 0) and near(z[i], 0), "transverse " & $i & ": " & $y[i]

  block energy_kept:
    var rng = initRand(3)
    var x, y, z = newSeq[float64](999)
    var before = 0.0
    for i in 0 ..< x.len:
      x[i] = rng.rand(-1.0 .. 1.0)
      y[i] = rng.rand(-1.0 .. 1.0)
      z[i] = rng.rand(-1.0 .. 1.0)
      before += x[i] * x[i] + y[i] * y[i] + z[i] * z[i]
    initRotation(211, -13, 8, hdLeft).rotate(x, y, z)
    var after = 0.0
    for i in 0 ..< x.len:
      after += x[i] * x[i] + y[i] * y[i] + z[i] * z[i]
    doAssert near(after / before, 1, 1e-12)

  block refused:
    var m = Rotation().matrix
    m[0][1] = 0.002
    doAssertRaises ValueError: discard rotationFromMatrix(m)
    m[0][1] = NaN
    doAssertRaises ValueError: discard rotationFromMatrix(m)
    m[0][1] = 0.0005
    discard rotationFromMatrix(m)
    for bad in [NaN, Inf, -Inf]:
      doAssertRaises ValueError: discard initRotation(bad)
      doAssertRaises ValueError: discard initRotation(0, bad)
      doAssertRaises ValueError: discard initRotation(0, 0, bad)
      doAssertRaises ValueError: discard rotationFromAngles(0, bad, 0, aoXYZ)
      doAssertRaises ValueError: discard Rotation().turned(bad)
      doAssertRaises ValueError: discard Rotation().toRadial(bad)
    var x = @[1.0'f32, 2]
    var y = @[1.0'f32, 2]
    var short = @[1.0'f32]
    doAssertRaises ValueError: Rotation().rotate(x, y, short)
    doAssertRaises ValueError: Rotation().rotate(x, short, y)

when isMainModule: main()
