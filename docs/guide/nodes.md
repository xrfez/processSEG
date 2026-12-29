# Bottom nodes: rotating the three components

A bottom node records three components along the sensor's own arrows X, Y and Z, however
it came to rest. A `Rotation` turns them into north, east and down, or into radial,
transverse and down for one shot. processSEG does not estimate the orientation: you state
it, and nothing is rotated unless you ask.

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
