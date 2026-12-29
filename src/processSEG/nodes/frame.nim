## Turns the three components of a bottom node from the sensor's own arrows
## into north, east and down (`Rotation`, `rotate`).
##
## North, east and down are at the node. North is grid north (+y of the survey
## coordinates, east +x), the frame is right-handed, angles are in degrees and
## bearings run clockwise seen from above. A sample is positive when the ground
## moves along its arrow. The matrix `M` of a `Rotation` gives
## `[north, east, down] = M * [x, y, z]`.
##
## `M = Rz(heading) * Ry(pitch) * Rx(roll)`: the heading is the bearing of the
## X arrow, a positive pitch lifts the X arrow, a positive roll lowers the Y
## arrow of a right-handed set. In a left-handed set Y points the other way.
## Level, with heading 90, X points east, Y south and Z down.
##
## Bearings here are not the azimuths of `qc/stationfit` and `qc/breakrule`,
## which are radians counter-clockwise from +x.

import std/math
import parseSEG

type
  Handedness* = enum
    ## `hdRight`: Y is 90° clockwise from X seen from above, with Z down.
    ## `hdLeft`: Y points the other way.
    hdRight, hdLeft

  AngleOrder* = enum
    ## The order the turns of `rotationFromAngles` are applied to a sample,
    ## the first letter first: `aoXYZ` is `Rz * Ry * Rx`.
    aoXYZ, aoXZY, aoYXZ, aoYZX, aoZXY, aoZYX

  Matrix = array[3, array[3, float64]]

  Rotation* = object
    ## How the sensor's three arrows lie in north, east, down. `Rotation()`
    ## turns nothing; the elements of an `array[N, Rotation]` that was never
    ## filled are all zeros.
    m: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]

const AxesOf: array[AngleOrder, array[3, range[0 .. 2]]] =
  [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]]

proc bad(msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, msg)

func checkAngle(deg: float64) =
  if deg.classify in {fcNan, fcInf, fcNegInf}:
    bad("an angle must be finite, got " & $deg)

func `*`(a, b: Matrix): Matrix =
  for i in 0 .. 2:
    for j in 0 .. 2:
      result[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j]

func axisTurn(axis: range[0 .. 2], deg: float64): Matrix =
  # The right-hand turn by `deg` about axis 0 (north), 1 (east) or 2 (down).
  checkAngle(deg)
  let
    c = cos(degToRad(deg))
    s = sin(degToRad(deg))
    i = (axis + 1) mod 3
    j = (axis + 2) mod 3
  result[axis][axis] = 1
  result[i][i] = c
  result[i][j] = -s
  result[j][i] = s
  result[j][j] = c

func handedAs(m: Matrix, handed: Handedness): Rotation =
  result = Rotation(m: m)
  if handed == hdLeft:
    for row in result.m.mitems:
      row[1] = -row[1]

func initRotation*(headingDeg: float64, pitchDeg = 0.0, rollDeg = 0.0,
    handed = hdRight): Rotation =
  ## The rotation of a sensor whose X arrow has the bearing `headingDeg` from
  ## grid north, lifted by `pitchDeg` and then rolled by `rollDeg`. Raises
  ## `ValueError` for an angle that is not finite.
  handedAs(axisTurn(2, headingDeg) * axisTurn(1, pitchDeg) * axisTurn(0, rollDeg), handed)

func rotationFromAngles*(aboutXDeg, aboutYDeg, aboutZDeg: float64, order: AngleOrder,
    handed = hdRight): Rotation =
  ## The rotation of three right-hand turns about X (in-line), Y (cross-line)
  ## and Z (down), as SEG-D Rev 3 states a receiver's orientation, so a
  ## positive `aboutZDeg` is clockwise from above. The standard does not give
  ## their `order`, nor whether they say how the sensor lies (as taken here)
  ## or how it is turned back (negate all three and reverse the order).
  ## Raises `ValueError` for an angle that is not finite.
  let turns = [aboutXDeg, aboutYDeg, aboutZDeg]
  var m = Rotation().m
  for axis in AxesOf[order]:
    m = axisTurn(axis, turns[axis]) * m
  handedAs(m, handed)

func rotationFromMatrix*(m: array[3, array[3, float64]]): Rotation =
  ## The rotation with the matrix `m` (rows north, east, down; columns X, Y,
  ## Z). A determinant of −1 is a left-handed set. Raises `ValueError` unless
  ## every element of `mᵀm` is within 1e-3 of the identity.
  for i in 0 .. 2:
    for j in 0 .. 2:
      let dot = m[0][i] * m[0][j] + m[1][i] * m[1][j] + m[2][i] * m[2][j]
      # Written so that NaN is refused too.
      if not (abs(dot - float64(ord(i == j))) <= 1e-3):
        bad("the matrix is not orthogonal: columns " & $i & " and " & $j &
          " have the product " & $dot)
  Rotation(m: m)

func matrix*(r: Rotation): array[3, array[3, float64]] {.inline, raises: [].} =
  ## The matrix: rows north, east, down; columns the X, Y and Z arrows.
  r.m

func turned*(r: Rotation, deg: float64): Rotation =
  ## `r` with every bearing `deg` larger. To go from true to grid north, turn
  ## by minus the grid convergence. Raises `ValueError` for an angle that is
  ## not finite.
  Rotation(m: axisTurn(2, deg) * r.m)

func toRadial*(r: Rotation, azimuthDeg: float64): Rotation =
  ## `r` with radial, transverse and down as its rows, for a shot whose
  ## bearing from source to node is `azimuthDeg`: radial points away from the
  ## source, transverse 90° clockwise from it. Turn the recorded X, Y, Z by
  ## this, not rows already turned to north and east. Raises `ValueError` for
  ## an angle that is not finite.
  r.turned(-azimuthDeg)

proc rotateKernel[T: SampleType](x, y, z: var openArray[T], m: array[9, T]) {.raises: [].} =
  {.push boundChecks: off.}
  for i in 0 ..< x.len:
    let
      a = x[i]
      b = y[i]
      c = z[i]
    x[i] = m[0] * a + m[1] * b + m[2] * c
    y[i] = m[3] * a + m[4] * b + m[5] * c
    z[i] = m[6] * a + m[7] * b + m[8] * c
  {.pop.}

proc rotate*[T: SampleType](r: Rotation, x, y, z: var openArray[T]) =
  ## Turns one node's components in place: `x`, `y`, `z` become north, east,
  ## down (radial, transverse, down after `toRadial`). A NaN in any of the
  ## three makes that sample NaN in all of them. The three must not overlap.
  ## Raises `ValueError` when their lengths differ. Allocates nothing.
  if y.len != x.len or z.len != x.len:
    bad("x, y and z must be equally long, got " & $x.len & ", " & $y.len & " and " & $z.len)
  var m: array[9, T]
  for i in 0 .. 8:
    m[i] = T(r.m[i div 3][i mod 3])
  rotateKernel(x, y, z, m)
