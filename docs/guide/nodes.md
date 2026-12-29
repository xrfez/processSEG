# Bottom nodes: rotating the three components

A bottom node records three components along the sensor's own arrows X, Y and Z, however
it came to rest. A `Rotation` turns them into north, east and down, or into radial,
transverse and down for one shot. You state the orientation. processSEG can
[estimate the heading](#estimating-the-heading-from-first-arrivals) from many shots, but
never the tilt, and nothing is rotated unless you ask.

North is **grid** north (+y of the survey coordinates, east +x), angles are in degrees,
bearings run clockwise from above. The **heading** is the bearing of the X arrow. A
positive **pitch** lifts X; a positive **roll** lowers Y. In a **right-handed** set Y is
90 degrees clockwise from X with Z down; in a left-handed set it points the other way.

## A whole example

The data are made up: one node with a hydrophone, a pulse that moves the ground away
from the source and down, and a sensor resting with its X arrow 30 degrees from north.

```nim
import std/math
import parseSEG, processSEG

const
  dtMs = 2.0
  ns = 500
  heading = 30.0 # stated: the bearing of the X arrow from grid north

# Four rows of one node: hydrophone, X, Y, Z.
var keys = newSeq[TraceKeys](4)
var numSamples = newSeq[int](4)
for i in 0 ..< keys.len:
  keys[i] = initTraceKeys()
  keys[i].rcvLine = 10
  keys[i].rcvPoint = 101
  keys[i].rcvIndex = 1
  keys[i].record = 1
  keys[i].time = 0
  keys[i].t0Ms = 0
  keys[i].intervalUs = dtMs * 1000
  keys[i].status = tsLive
  keys[i].srcX = 0
  keys[i].srcY = 0
  keys[i].rcvX = 866
  keys[i].rcvY = -500
  numSamples[i] = ns
let meta = initChunkMeta(rowsOf(keys, numSamples), dtMs)

# The bearing from the source to the node: 120 degrees here.
let azimuth = radToDeg(arctan2(keys[0].rcvX - keys[0].srcX, keys[0].rcvY - keys[0].srcY))

# What the ground did, and what the three arrows of the sensor record of it.
var pulse = newSeq[float32](ns)
for j in 100 ..< 150:
  pulse[j] = float32(sin(PI * float64(j - 100) / 25))
let m = initRotation(heading).matrix
var samples = zeros[float32](4, ns)
for j in 0 ..< ns:
  let
    north = float64(pulse[j]) * cos(degToRad(azimuth))
    east = float64(pulse[j]) * sin(degToRad(azimuth))
    down = 0.5 * float64(pulse[j])
  samples[0, j] = -pulse[j] # the hydrophone
  for c in 0 .. 2:
    samples[1 + c, j] = float32(m[0][c] * north + m[1][c] * east + m[2][c] * down)

# Say which row is what. The hydrophone has no role and is left alone.
let groups = groupComponents(meta, [crNone, crX, crY, crZ])
doAssert groups.len == 1 and groups[0].fault == cfNone

# North, east, down, with one Rotation per group.
var ned = samples.clone
let turn = initRotation(heading)
doAssert rowBlock(ned).rotateInto(groups, [turn]) == 1

# Radial, transverse, down: from the recorded rows again, not from `ned`.
var rtz = samples.clone
doAssert rowBlock(rtz).rotateInto(groups, [turn.toRadial(azimuth)]) == 1

for j in 0 ..< ns:
  doAssert abs(ned[1, j] - pulse[j] * float32(cos(degToRad(azimuth)))) < 1e-5 # north
  doAssert abs(rtz[1, j] - pulse[j]) < 1e-5       # radial: all of the pulse
  doAssert abs(rtz[2, j]) < 1e-5                  # transverse: none
  doAssert abs(rtz[3, j] - 0.5 * pulse[j]) < 1e-5 # down
  doAssert rtz[0, j] == samples[0, j]             # the hydrophone as it was
```

## What comes out

- In each group the X row holds north (or radial), the Y row east (or transverse, 90
  degrees clockwise from radial), and the Z row down. Keys are not changed.
- Radial points away from the source. Use one `toRadial` per shot, since each has its
  own bearing to the node, and apply it to the recorded rows.
- Rows without a role keep their samples.
- `rotate(r, x, y, z)` does the same for three rows you hold yourself.

## Stating the orientation

| What you have | Use |
|---|---|
| Heading, and perhaps pitch and roll | `initRotation(heading, pitchDeg, rollDeg)` |
| A 3 x 3 matrix, rows north, east, down | `rotationFromMatrix` |
| Three angles about X, Y and Z, as SEG-D Rev 3 has them | `rotationFromAngles`, with the order your recorder uses |
| A heading from true north | `turned(-convergence)`, from the survey's `MeasureGrid` |

SEG-D Rev 3 does not give the order of its three angles, nor whether they say how the
sensor lies or how it is turned back. `rotationFromAngles` has no default order, and
takes the angles as how the sensor lies. A header may also say that the rotation is
applied already: then do not apply it again.

## What can go wrong

- **Calibrate first.** A turn mixes the three components, so convert them to the same
  physical units before it ([calibration.md](calibration.md)).
- **Gain each row only afterwards.** AGC, normalization and deconvolution scale or shape
  the three rows differently, and a turn then mixes the wrong amounts.
- **Wrong handedness** (`handed = hdLeft` for a right-handed set, or one horizontal
  wired backwards): one horizontal comes out with its sign reversed before the turn, and
  energy that should be radial appears on transverse, by an amount that changes with the
  shot's bearing.
- **Tilt left out.** A heading alone takes the sensor as level. A 5 degree tilt leaks
  the vertical into the horizontals at −21 dB.
- **A group with a fault** has its three rows NaN and is not counted. `fault` says why:
  a component missing (also a dead, auxiliary or failed row), doubled, or rows of
  another start time or sample interval. Rows of unequal length are turned to the
  shortest and are 0 after it.
- **Unknown station or record.** Rows are matched by receiver line, point, index and
  record. A row without them matches no other, so its group lacks two components.
- **A NaN sample** in one component (an uncalibrated row, say) makes that sample NaN in
  all three.

So far this has been checked on synthetic data only.

## Estimating the heading from first arrivals

Calibrate the X, Y and Z components and the hydrophone before estimating. For each shot, give
`motionOf` the three motion traces, the pressure trace (or `[]`), their common start and
sample interval, and the picked arrival time in ms. Its default window starts 12 ms before
the arrival and ends 34 ms after it. A window outside any supplied trace, or a constant
or nonfinite component in the window, makes the shot unusable. Keep the small `ShotMotion`
values across chunks and pass them to `fitHeading` with matching source-to-node bearings
clockwise from grid north, horizontal offsets and water depth in metres. The fit uses
the horizontal principal direction and takes outward motion to oppose the recorded
pressure swing. It drops shot headings beyond three robust sigmas. Synthetic tests
use offsets of one to eight water depths, plus closer shots for the polarity check.

Compare the estimated heading with the stated heading in the same grid frame. If the
fit returns two bearings, use independent evidence such as the stated orientation or a
tap test to choose between them. Apply the chosen bearing only when you want to rotate.
This example uses synthetic first motions and a stated grid heading of 34°.

```nim
import std/math
import processSEG

let statedDeg = 34.0
var shots: seq[ShotMotion] = @[]
var bearings, offsets: seq[float64] = @[]
for i in 0..<32:
  let bearing = 360.0 * float64(i) / 32
  let angle = degToRad(bearing - statedDeg)
  var x, y, z, p: array[41, float32]
  for j in 0..<x.len:
    let pulse = float32(ricker(2.0 * float64(j) - 46, 30))
    x[j] = pulse * float32(cos(angle))
    y[j] = pulse * float32(sin(angle))
    z[j] = pulse
    p[j] = -pulse
  shots.add motionOf(x, y, z, p, dtMs = 2, t0Ms = 0, arrivalMs = 40)
  bearings.add bearing
  offsets.add 75.0

let fit = fitHeading(shots, bearings, offsets, depthM = 100)
doAssert fit.why == {}
let differenceDeg = abs(floorMod(fit.headingDeg - statedDeg + 180, 360) - 180)
doAssert differenceDeg < 0.01
let chosenDeg = fit.headingDeg
let turn = initRotation(chosenDeg)
doAssert abs(turn.matrix[0][0] - cos(degToRad(statedDeg))) < 0.001
```

- A refused fit has a NaN heading. `hfTooFew`, `hfOneSided` and `hfScattered` report too
  few usable shots, shots too much to one side and poor agreement. `hfDeadComponent`
  says one or more shots had a constant or nonfinite component. Check `used` and `leftOut`.
- `onceRoundDeg` is the size of the part of the shot headings that swings once as the
  bearing goes round. Several degrees mean a tilt or a wrong node position. On synthetic
  nodes in 100 m of water it stayed near 2° or less with 200 shots all round, and a
  position 20 m wrong gave about 4°. With 40 shots, scatter alone can give 5°.
- Shots all round average that swing out. Shots on one side do not, so `hfOneSided` also
  refuses a layout where the fitted swing or its uncertainty can turn the heading by
  several degrees. This refuses some sound headings too: a half circle with few shots or
  unequal horizontal sensitivities, for example. Add shots from the other side.
- `hfMirrored` means the opposite handedness fits. One reversed horizontal and a
  left-handed set have the same signature. If that frame is appropriate, fit again with
  the other `HeadingParams.handed` and use the same handedness in `initRotation`.
  `hfHandednessOpen` says the fitted shots leave both frames possible. The heading then
  holds only if the requested handedness is right. The other one has a heading of its
  own, which can lie far from the first: fit again with it to see that heading. Two lines
  crossing at right angles also give this reservation when only some of the shots have a
  hydrophone, because a shot without one gives an axis, and there axes fit both frames.
- On shots nearer than the water depth, pressure and vertical motion should oppose.
  `hfPolarityMismatch` gives both headings when they fail that check. With fewer than
  eight usable steep shots for the check, `hfFewSteep` says that the sign rests on the
  hydrophone alone. `hfAxisOnly` gives both bearings when there is no usable hydrophone sense.
- Reversing both horizontals, or reversing both pressure and vertical, gives a heading
  180° wrong with apparently good evidence. A stated heading or a tap test can expose
  either reversal.
- `errorDeg` is the standard error from scatter with a cosine and sine of bearing left
  free. It excludes systematic bias from tilt, receiver position and sensitivity.
- `hfAlongLine` marks a heading from bearings that gather along one axis: a two-ended
  line, a few parallel lines, or lines crossing at a small angle. Unequal horizontal
  sensitivities can turn it unseen, by up to 6.4° when one is 0.8 of the other, and
  `errorDeg` does not include that. Where all bearings lie within 15° of each other along
  the axis, `errorDeg` and `onceRoundDeg` are NaN.
