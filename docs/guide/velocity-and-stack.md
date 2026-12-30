# Velocities, moveout, statics and stacking

From velocity picks to a stacked section: velocity functions and fields, the formats they
are read from, moveout overlays, datum statics, NMO, the semblance of a gather over trial
velocities, CMP binning and stacking, by hand with a `StackAccumulator` or for a whole file
with `bruteStack`. Velocities are RMS
velocities against two-way time, in distance units per second (the file's coordinate
units); times are absolute ms on each trace's own axis (`t0Ms`).

## Velocity functions and fields

A `VelocityFunction` is a constant, a linear interval-velocity gradient, RMS knots, or
layers. Knots are interpolated linearly in V²·t (so the interval velocity is constant
between knots), and a `VelocityField` holds functions at nodes resampled onto one time
grid, 2D (CDP numbers or distances) or 3D (an inline × crossline grid).

```nim
import parseSEG, processSEG

let c = constantVelocity(2000)
let g = gradientVelocity(v0 = 1800, k = 600)   # Vint = 1800 + 600·t(s)
let k = rmsVelocity([VelocityKnot(tMs: 0, vrms: 1500),
                     VelocityKnot(tMs: 1000, vrms: 2000),
                     VelocityKnot(tMs: 2000, vrms: 2500)])
let layers = intervalVelocity(tMs = [1000.0, 2000], vint = [1500.0, 2500])
doAssert c.vrmsAt(1234) == 2000 and g.vintAt(1000) == 2400
doAssert abs(layers.vintAt(1500) - 2500) < 1e-6
doAssert abs(k.vrmsAt(1000) - 2000) < 1e-9

var vint = newSeq[float64](3)               # Dix, and back
dixIntervalInto([500.0, 1000, 2000], [1500.0, 2000, 2500], vint)
var vrms = newSeq[float64](3)
rmsFromIntervalInto([500.0, 1000, 2000], vint, vrms)
doAssert abs(vrms[2] - 2500) < 1e-6

# A 2D field: functions at CDPs 100 and 200, on a 4 ms grid to 3 s.
let field = initVelocityField(locations = [100.0, 200], functions = [c, k],
  dtMs = 4, tMaxMs = 3000)
doAssert field.kind == fk2D and field.len == 2
doAssert abs(field.vrmsAt(location = 150, tMs = 1000) - 2000) < 1e-6
var column = newSeq[float64](751)
field.vrmsInto(location = 120, startMs = 0, dtMs = 4, vrms = column)
```

Velocity files load into `VelocityPick`s: `readVelocities(path)` (or `parseVelocities`
on text) detects HANDVEL blocks, VELF cards or CSV; `initVelocityField(picks, dtMs,
tMaxMs)` builds a 2D field by CDP, or a 3D one when every pick has an inline and
crossline (they must cover a full grid).

```nim
import parseSEG, processSEG

let handvel = """
HANDVEL     1001
        0     1500      500     1800
     1000     2100
HANDVEL     1101
        0     1550     1000     2200
"""
let picks = parseVelocities(handvel)
doAssert picks.len == 2 and picks[0].cdp == 1001 and picks[0].inline.isNaN
let field = initVelocityField(picks, dtMs = 4, tMaxMs = 4000)
doAssert abs(field.vrmsAt(1001, 500) - 1800) < 1e-6

let csv = "inline,crossline,tMs,vrms\n10,1,0,1500\n10,1,2000,2500\n" &
  "10,2,0,1500\n10,2,2000,2600\n"
let field3 = initVelocityField(parseVelocityCsv(csv), dtMs = 4, tMaxMs = 2000)
doAssert field3.kind == fk3D and field3.vrmsAt(10, 2, 2000) == 2600
doAssertRaises ValueError:              # errors name the line
  discard parseVelocities("HANDVEL 1\n0 1500 500\n")
```

Use the `x,y,tMs,vrms` CSV header for map positions in the file's coordinate
units (`x (m),y (m),tMs,vrms` reads as well). A header that names `x` or `y` in
another way is refused, but four columns under other names, such as
`Easting,Northing`, are read as inline and crossline. Each file uses one kind of place. The field constructor above takes CDP
or inline/crossline picks.

```nim
import processSEG

let picks = parseVelocityCsv("x,y,tMs,vrms\n450000.25,5500000,0,1500\n" &
  "450000.25,5500000,1000,2100\n")
let csv = writeVelocities(picks, vfCsv)
doAssert parseVelocities(csv)[0].x == 450000.25
```

`writeVelocities(path, picks, vfCsv)` writes a new file next to `path` and gives it
that name once it is complete, so an old file survives a full disk. For CDP picks,
choose CSV, HANDVEL or VELF. For inline/crossline picks, choose CSV or HANDVEL.
Times are in ms and velocities are in distance units per second.

The CSV keeps every digit. HANDVEL and VELF hold whole numbers in 8-character columns,
as other programs read them: a time is rounded to the nearest ms and a velocity to the
nearest unit, so each is at most 0.5 off. They refuse a CDP, inline or crossline that
is not whole, two times of one function that round to the same ms, and a number too
wide for its column:

```nim
import processSEG

let picks = parseVelocityCsv("cdp,tMs,vrms\n1001,0,1500\n1001,500.4,1800.5\n")
doAssert writeVelocities(picks, vfHandvel) ==
  "HANDVEL     1001\n       0    1500     500    1801\n"
doAssert writeVelocities(picks, vfCsv) == "cdp,tMs,vrms\n1001,0,1500\n1001,500.4,1800.5\n"
```

The writer uses the same minimum velocity of 100 as the reader. Build a knot
function with `rmsVelocity` or use `constantVelocity` for a single knot at 0 ms.

## Fields from scattered places

Use `initVelocityPlaces` to prepare the picked RMS functions in map coordinates.
It builds Delaunay triangles that you can inspect with `triangles`. At a query
point, `weightsAt` gives the input indices and weights used by the field builder.
Inside a triangle the weights are barycentric. Outside the hull the field uses
the nearest point on an edge or corner. Collinear places use the two neighbours
of the projected point on the line, and a single place applies everywhere.
Coincident coordinates raise an error identifying both input indices.

Give the field builder the axis coordinates it will use for NMO and stacking.
`VelocityGrid` maps those coordinates to the same map units as the places.
Its two displacement vectors can describe a rotated grid. For a 2D field,
pass only the line axis and use the inline displacement per CDP or distance unit.
The builder samples each place on the field's time grid, then blends V² at each
node and time. At a fixed positive time this is the same blend in V²·t. Queries
between the generated nodes and sample times use the usual field interpolation.

```nim
import processSEG

let places = initVelocityPlaces([
  VelocityPlace(x: 500, y: 1000, velocity: constantVelocity(1800)),
  VelocityPlace(x: 600, y: 1000, velocity: constantVelocity(2200)),
  VelocityPlace(x: 500, y: 1100, velocity: constantVelocity(2400))])
let grid = VelocityGrid(x0: 500, y0: 1000, dxInline: 25, dyCrossline: 25)
let field = initVelocityField(places, [0.0, 2, 4], [0.0, 2, 4], grid,
  dtMs = 4, tMaxMs = 3000)
let w = places.weightsAt(550, 1000)
doAssert w.count == 2 and w.weights[0] == 0.5 and w.weights[1] == 0.5
doAssert field.vrmsAt(0, 0, 1000) == 1800
```

## Moveout overlays

The viewer draws ticks over a gather to check geometry and velocities. A `Moveout` is a
linear (`t0 + |x|/v`) or hyperbolic (`sqrt(t0² + x²/v²)`) curve; `moveoutTimesInto`
fills one time per row from its offset, and `moveoutColumnsInto` the same as fractional
columns of the block (each row's `t0Ms` and the window's `firstSample` applied), ready to
draw. A NaN offset gives a NaN tick. Tag the ticks with the file's `keysRevision`.

```nim
import parseSEG, processSEG

var keys = newSeq[TraceKeys](24)
var numSamples = newSeq[int](24)
for i in 0 ..< keys.len:
  keys[i] = initTraceKeys()
  keys[i].offset = 50.0 * float64(i + 1)
  keys[i].t0Ms = -40                    # recording started 40 ms before time zero
  keys[i].intervalUs = 2000
  keys[i].status = tsLive
  numSamples[i] = 1501
keys[3].offset = NaN                    # no geometry yet
let meta = initChunkMeta(rowsOf(keys, numSamples), dtMs = 2, firstSample = 100)

var ticks = newSeq[float64](meta.len)   # once per chunk, reused
moveoutTimesInto(meta, linearMoveout(velocity = 2500, t0Ms = 10), ticks)
doAssert ticks[0] == 10 + 1000 * 50 / 2500 and ticks[3].isNaN
moveoutColumnsInto(meta, hyperbolicMoveout(2200, t0Ms = 800), ticks)
doAssert abs(meta.sampleTimeMs(0, int(ticks[0])) - nmoTime(50, 2200, 800)) < 2

let field = initVelocityField([1.0, 2.0], [constantVelocity(2000),
  constantVelocity(3000)], dtMs = 4, tMaxMs = 3000)
for k in keys.mitems: k.ensemble = 2    # the field is read at each row's CDP
moveoutTimesInto(meta, field, t0Ms = 1000, ticks)
doAssert abs(ticks[0] - nmoTime(50, 3000, 1000)) < 1e-9

# A stack by midpoints reads the field at each bin's CDP number, not at the
# header's: give the binning to draw the hyperbolas that stack will correct.
let line = lineBinning(x0 = 0, y0 = 0, azimuthDeg = 90, binSize = 25, count = 40,
  firstCdp = 1)
for k in keys.mitems:
  k.ensemble = 777                      # a header CDP the stack does not use
  k.cmpX = 30                           # bin 1 of the line: CDP 2
  k.cmpY = 0
moveoutTimesInto(meta, field, line, t0Ms = 1000, ticks)
doAssert line.locationOf(keys[0]).cdp == 2
doAssert abs(ticks[0] - nmoTime(50, 3000, 1000)) < 1e-9
```

When the line's origin and bearing come from the live traces, pass their midpoint
coordinates to `fitLineBinning`. The returned line minimizes squared perpendicular
distances. On `lfFitted`, use `binning` for the stack and read `used`,
`medianOffLine` and `maxOffLine` for the count and departures. The distances and
bin size use the coordinates' unit. Bin 0 is centred at the projected end nearest
the first midpoint, and the bins cover all supplied midpoints.

```nim
import processSEG

let fit = fitLineBinning([0.0, 25, 50], [0.0, 0, 0], binSize = 25)
case fit.kind
of lfTooFew: echo "Fewer than two distinct midpoints"
of lfNoDirection: echo "Midpoints have no preferred direction"
of lfFitted:
  doAssert fit.binning.azimuthDeg == 90
  doAssert fit.used == 3
  echo fit.medianOffLine, " ", fit.maxOffLine
```

Pass equally long coordinate arrays of finite values. The two refusal values
describe too few distinct midpoints or equal spread along both principal axes.

To flatten first breaks on the display, `applyLmo(samples, meta, velocity, biasMs)`
shifts every live row up by `1000·|x|/v − biasMs` ms in place, and `removeLmo` shifts it
back (apart from what moved out of the row). It is a display transform, not a pipeline
op.

## Datum statics

A static is the time **added** to every event of a trace: the sample at `t` moves to
`t + static`. A station above the datum delays the events, so its datum static is
negative. `staticsInto` computes one per row from the keys' `srcZ` and `rcvZ` (NaN when
either is unknown, and a NaN static leaves its row alone); parseSEG's `traceStatics(f,
traces)` reads the header datums, depths and recorded statics for the other forms.

```nim
import parseSEG, processSEG

var keys = newSeq[TraceKeys](3)
var numSamples = @[500, 500, 500]
for i in 0 ..< keys.len:
  keys[i] = initTraceKeys()
  keys[i].t0Ms = 0
  keys[i].intervalUs = 2000
  keys[i].status = tsLive
  keys[i].srcZ = 120
  keys[i].rcvZ = 110 + 10 * float64(i)
let meta = initChunkMeta(rowsOf(keys, numSamples), dtMs = 2)
let d = datumStatics(datumZ = 100, vReplacement = 2000)
var st = newSeq[float64](meta.len)
staticsInto(meta, d, st)
doAssert st[0] == -(20 + 10) * 1000 / 2000 # -15 ms

var samples = zeros[float32](3, 500)
for r in 0 ..< 3: samples[r, 200] = 1   # an event at 400 ms
samples.applyStatics(meta, st, siCubic)
doAssert samples[0, 200 - 7] > 0.4      # moved up by 15 ms (7.5 samples)
samples.applyStatics(meta, d)           # the datum form: no statics buffer
```

## Weathering statics

A station's first-break delay, its time term, is the extra time a head wave spends in the
slow surface layer under it. `stationStaticMs` (`processSEG/statics/weathering`) turns one
delay into the station's static: it replaces the weathering left under the station by the
same thickness at the replacement velocity, then moves the station from its own level
(`elevation - depth`) to the datum at that velocity. Datum and replacement velocity are a
`DatumStatics`; `v1` is the weathering velocity and `v2` the refractor's. A trace's static
is its source's plus its receiver's, in ms, added to every event as a datum static is.
`weatheringStaticMs` is the first part alone: it takes the same `DatumStatics` and does not
use its datum elevation. A source below the weathering has a measured delay of 0, so its
static is only the move from its own level to the datum.

There are two ways into the stack. Do not mix them: the datum would be counted twice, and
nothing reports it.

- `stationStaticMs` for both ends, their sum in the trace's `TraceCorrection.staticMs`, and
  `opts.statics` left at `none`: the sum holds the datum already. This is the way for
  sources in holes.
- `weatheringStaticMs` for both ends, their sum in `TraceCorrection.staticMs`, and
  `opts.statics` set to the same `DatumStatics`. This is right only for sources on the
  surface, since the datum static of the stack does not know the depth of a hole: for a
  source in one it is `depth * 1000 / vReplacement` ms too early.

On samples the sum of `stationStaticMs` goes into `applyStatics` alone, without
`staticsInto` or the datum form beside it, which would count the datum twice.

Delays solved from first breaks are known only up to a constant in each connected part of a
survey: it can be added to every source delay and taken from every receiver delay. A trace's
static, the sum, is the same whatever the constant when both ends use the same `v1`, `v2` and
replacement velocity; one station's static alone holds only up to it. A solved delay can also
be slightly negative, and is taken as it is.

Here the delays are those of 20 m of weathering: a receiver on the surface, and a source in
a 10 m hole with 10 m of weathering left below it.

```nim
import parseSEG, processSEG

const
  v1 = 800.0  # m/s
  v2 = 2400.0
let d = datumStatics(datumZ = 100, vReplacement = 2000)
let source = stationStaticMs(d, 11.785113, v1, v2, elevation = 150, depth = 10)
let receiver = stationStaticMs(d, 23.570226, v1, v2, elevation = 120)
doAssert abs(source - -27.5) < 1e-5   # -7.5 ms of weathering, -20 ms to the datum
doAssert abs(receiver - -25.0) < 1e-5 # -15 ms of weathering, -10 ms to the datum

# One trace from that source to that receiver.
var keys = initTraceKeys()
keys.t0Ms = 0
keys.intervalUs = 500
keys.status = tsLive
let meta = initChunkMeta(rowsOf(@[keys], @[400]), dtMs = 0.5)
var samples = zeros[float32](1, 400)
samples[0, 200] = 1 # an event at 100 ms
samples.applyStatics(meta, [source + receiver], siCubic)
doAssert samples[0, 200 - 105] > 0.9 # 52.5 ms earlier

# The logged uphole time of the 10 m hole checks the two delays against each other.
doAssert abs(upholeCheckMs(11.785113, 23.570226, upholeMs = 12.5, v1, v2)) < 1e-5
```

`upholeCheckMs` is the receiver's delay at the hole, less the source's, less what the uphole
time predicts: 0 when measured delays and the uphole time agree. It corrects nothing. On
solved delays the constant shifts it by the same amount for every hole of a connected part,
so compare the holes with each other (one that stands out), not with 0.

A NaN argument gives a NaN static, and so does a case that cannot be judged: `v1` not below
`v2`, a velocity that is not positive and finite, a negative or infinite depth or uphole
time, an infinite delay or elevation, or a `DatumStatics` that was not built with
`datumStatics`. A result that is not finite is NaN too. The formulas are exact for flat
layers and were tried on synthetic numbers only. Where the base of the weathering changes
level, that change times `1/vReplacement - 1/v2` is left in the event times at each end,
added where the base is lower: 10 m leave 0.83 ms at the 2000 and 2400 m/s above. With the
replacement velocity equal to `v2` nothing is left.

## NMO and stacking by hand

`applyNmo` corrects each live row in place from its own `t0Ms`, with a `VelocityFunction`
or a `VelocityField` read at each row's location (the keys' `ensemble` in 2D, `inline`
and `crossline` in 3D), and mutes where the stretch exceeds `maxStretch`. (The kernel
under it is `nmoInto`, one row with a velocity per output sample; to correct many rows
with one velocity column yourself, convert the column once with `vrmsToSloth` and call
`nmoSlothInto`, which gives the same samples without a division per sample.) To
preview what `bruteStack` will stack with a `lineBinning` or `gridBinning`, whose bins'
numbers are not the traces' header numbers, pass the binning:
`samples.applyNmo(meta, field, binning, p, ws)` reads the field at each row's bin. A
`StackAccumulator` then sums traces into bins in any order with a **per-sample** fold:
`addLive` counts only the span between a trace's first and last non-zero samples, so
muted zeros do not count.

```nim
import std/math
import parseSEG, processSEG

const dtMs = 4.0
const ns = 751
proc ricker(tauMs, freqHz: float64): float64 =
  let a = (PI * freqHz * tauMs / 1000) ^ 2
  (1 - 2 * a) * exp(-a)

# Three CMP gathers (CDPs 10, 11, 12) of 8 offsets, one reflection at 1200 ms.
var keys: seq[TraceKeys]
var numSamples: seq[int]
for cdp in 10 .. 12:
  for i in 0 ..< 8:
    var k = initTraceKeys()
    k.ensemble = float64(cdp)
    k.offset = 100 + 200 * float64(i)
    k.t0Ms = 0
    k.intervalUs = dtMs * 1000
    k.status = tsLive
    keys.add k
    numSamples.add ns
let meta = initChunkMeta(rowsOf(keys, numSamples), dtMs)
let v = constantVelocity(2200)
var samples = zeros[float32](keys.len, ns)
for r in 0 ..< keys.len:
  let t = nmoTime(keys[r].offset, 2200, 1200)
  for j in 0 ..< ns: samples[r, j] = float32(ricker(float64(j) * dtMs - t, 25))

var ws = initWorkspace()
ws.reserve(nmoWorkspace(float32, ns))
samples.applyNmo(meta, v, initNmoParams(siCubic, maxStretch = 0.3, taperMs = 20), ws)
for r in 0 ..< keys.len:                # flat at 1200 ms on every offset
  doAssert abs(samples[r, 300] - 1) < 0.02

let binning = cdpBinning(firstCdp = 10, count = 3)
var bins = newSeq[int](meta.len)
binsInto(meta, binning, bins)           # -1 for a trace in no bin
var acc = initStackAccumulator[float32](binning.len, ns, dtMs)
let b = rowBlock(samples)
for r in countdown(meta.len - 1, 0):    # any order
  if meta.isLive(r):
    discard acc.addLive(bins[r], b.row(r))
var stack = zeros[float32](acc.bins, acc.samples)
var fold = zeros[int32](acc.bins, acc.samples)
acc.stackInto(stack, fnFold)            # mean per sample
acc.foldInto(fold)
doAssert abs(stack[1, 300] - 1) < 0.02 and fold[1, 300] == 8
doAssert fold[1, 50] < 8                # the stretch mute removed far offsets early
doAssert binning.location(2).cdp == 12
```

`stackInto` and `foldInto` copy the stack into your tensors and leave the accumulator
open for more traces. For a large stack, `acc.finishInto(data, fold, norm)` normalizes in
place and hands the accumulator's storage over instead, so the stack is held once.

With threads, either correct the traces on the workers and add them on one thread in a
fixed order (what `bruteStack` does: the sums then do not depend on the threads), or give
each thread its own accumulator and `merge` them at the end (the last bits of the sums
then depend on which thread got which trace).

## Choose a gather around a place

Build a `ReceiverIndex` once for the gather radius, then reuse it for every source
and place. A midpoint within the gather radius corresponds to a receiver within
twice that radius of the point obtained by reflecting the source across the place.
Use one planar unit for the coordinates and radius, such as metres or feet.
On a straight 2D line, use distance along the line as `x` and set `y` to zero.
Use half the bin spacing to gather around a bin centre. At the radius boundary,
including at radius zero, floating-point rounding determines which traces are
included. The query skips unknown positions and yields indices into the original
receiver list.

After finding the recorded traces at a place, pass their offsets to
`spreadByOffset` to limit the gather while sampling across its offset range.
The returned indices refer to that offset list.

```nim
import processSEG

let receivers = [SurveyPoint(x: 180), SurveyPoint(x: 200),
  SurveyPoint(x: 220), SurveyPoint(x: 230)]
let index = initReceiverIndex(receivers, radius = 10)
let source = SurveyPoint(x: 0)
let place = SurveyPoint(x: 100)
var offsets: seq[float64]
for i in index.receiversNear(source, place):
  offsets.add abs(receivers[i].x - source.x)
doAssert offsets.len == 3
let chosen = spreadByOffset(offsets, count = 2)
doAssert offsets[chosen[0]] == 180 and offsets[chosen[1]] == 220
```

## Which velocity flattens a gather

`semblanceInto` corrects a recorded gather with each of a set of trial velocities and
measures, at each time of an output axis, how alike the traces then are: the semblance, 1 for
the same samples on every trace and about `1/N` for noise alone on `N` traces. The panel has
one row per velocity and is NaN unless every time of the window, from time 0 on, has at least
`minTraces` traces (8 unless you say otherwise). `semblancePeaks` lists its maxima, from the
largest value down: `peaks`, and apart from them those without a value on both sides in velocity.

```nim
import parseSEG, processSEG

const dtMs = 2.0
const ns = 800

# 48 traces to 2400 m: reflections at 600 ms (1900 m/s) and 1000 ms (2310 m/s), and noise.
var keys = newSeq[TraceKeys](48)
var offsets = newSeq[float64](48)
for i in 0 ..< 48:
  offsets[i] = 50 * float64(i + 1)
  keys[i] = initTraceKeys()
  keys[i].offset = offsets[i]
  keys[i].t0Ms = 0
var numSamples = newSeq[int](48)
for n in numSamples.mitems: n = ns
var samples = zeros[float32](48, ns)
for r in 0 ..< 48:
  addNoise(toOpenArray(cast[ptr UncheckedArray[float32]](addr samples[r, 0]), 0, ns - 1),
    0.05, seed = r + 1)
samples.addHyperbola(offsets, dtMs, t0Ms = 600, velocity = 1900, freqHz = 30)
samples.addHyperbola(offsets, dtMs, t0Ms = 1000, velocity = 2310, freqHz = 30)

let meta = initChunkMeta(rowsOf(keys, numSamples), dtMs)
var velocities: seq[float64]
for i in 0 .. 50: velocities.add 1500 + 50 * float64(i)
let axis = SemblanceAxis(startMs: 0, intervalMs: dtMs, count: 700)
var ws = initWorkspace()
ws.reserve(semblanceWorkspace(float32, meta.len, dtMs, axis, windowMs = 24))
var panel = newSeq[float32](velocities.len * axis.count)  # [velocities, times]
let used = semblanceInto(samples, meta, velocities, axis, windowMs = 24,
  initNmoParams(maxStretch = 0.1), panel, ws)
doAssert used == 48

let found = semblancePeaks(panel, velocities, axis, minValue = 0.5, minDistanceMs = 100,
  maxPeaks = 2)
doAssert found.peaks.len == 2
for p in found.peaks:
  let (t, v) = (if p.timeMs < 800: (600.0, 1900.0) else: (1000.0, 2310.0))
  doAssert abs(p.timeMs - t) <= 10 and abs(p.velocity / v - 1) < 0.01
```

- **The gather** goes in as recorded, not NMO corrected, and is not changed. Amplitudes should
  vary little with offset: run a gain or a filter on it first when they do not.
- **The mute** is the `maxStretch` of the `NmoParams`. What it removes is no trace at that
  time, so early times have few traces, and a few traces of noise can agree by chance.
  `minTraces` leaves those times NaN: more of it means fewer noise maxima and more NaN early,
  and a gather with fewer traces than that is NaN everywhere.
- **The window and the mute set how near the largest value is.** Between two trial velocities
  it can sit on a side lobe of the wavelet: at 30 Hz with 5 % noise, about 15 ms and 1 to 2 %
  from the event. Two settings did better on 12 synthetic reflections between trials 50 m/s
  apart (48 traces to 2400 m). The least value is for `minValue`. With the default
  `minTraces`, white noise alone, 900 gathers of 12, 24 and 48 traces, reached 0.45 with the
  second setting, and passed 0.65 in 3 gathers (0.70 at most) with the first. A shorter window
  lets noise read higher.

  | For | `windowMs` | `maxStretch` | On 12 events, 48 traces | Least value |
  |---|---|---|---|---|
  | the time | 10 or less | 0.05 | 4 ms and 0.8 % | above 0.65 (at 10 ms) |
  | the velocity | 20 to 24 | 0.1 | 10 ms and 0.6 %; 24 traces: 23 ms, 1.8 % | above 0.5 (at 24 ms) |

- **A gather of 10 to 20 traces** is NaN at early times with either setting. With the default
  `minTraces` the offset `x` of the eighth nearest trace sets the first time judged: about
  `3.1 x / V` at a `maxStretch` of 0.05 and `2.2 x / V` at 0.1. The way out is a window of
  40 ms with 0.5 (`0.9 x / V`): the peaks of a 30 Hz event then lay within 40 ms and 3 % on 12
  traces, sometimes two for one event, and noise alone stayed below 0.4.
- **A peak is a maximum, not a reflection.** It is in `peaks` because the panel holds a value,
  not larger, at the next slower and the next faster trial velocity. It can still be noise, or
  a side lobe beside a stronger maximum in `unbracketed`: look there before you take it. A peak
  on the trial next to an end may belong to an event beyond it: try velocities there too.
- **`unbracketed`** lists the other maxima, with the time, velocity and value of the cell. Their
  best velocity may be another, and `slower` and `faster` say why:
  - `ssRangeEnd`: the trial velocities end there. Try velocities beyond that end.
  - `ssNotJudged`: the panel is NaN there, mostly because the mute left too few traces. Loosen
    the mute, lower `minTraces`, or take no pick. With `minTraces` 4, noise reached up to
    about 0.7 at 24 ms and 0.9 at 10 ms in these measurements: a `minValue` of 0.7 still lets
    noise in, so set it above the measured noise.

  An empty list says only that no maximum kept was unbracketed. The panel may be NaN, or the
  maximum below `minValue`, near a larger one, or past `maxPeaks`.
- **To abandon a panel** pass `stop`, asked once per velocity (`Stopped` is then returned).

## A brute stack of a file

`bruteStack` reads samples through parseSEG's prefetcher and applies optional statics,
the pre-stack flow (`opts.flow`, a `Pipeline`) and NMO on groups of rows with the stack's
sample interval. The decode workers do this processing as they read each chunk. The calling
thread stacks each trace into its bin in selection order. Velocities come from a function or
from a field read at each bin's location. `writeStack` saves the result as SEG-Y, one
trace per bin, whatever the input standard. To write it your own way (other options,
extra header overrides, some bins only), give parseSEG's `writeTrace(w, keys, samples,
overrides)` each bin's `stackKeys(res, bin)` and `stackOverrides(res, bin)`: processSEG
describes its results and parseSEG writes them.

For a very large file, opening without stored keys reduces the index size.
See [Larger-than-memory stack](../proof.md#larger-than-memory-stack) for measurements and a
worked memory estimate. The decode workers read header keys into reusable buffers and
process each run of rows with a common sample interval and channel set. The stack starts at
once, so it refuses a second sample interval only when its chunk is reached, and a selection
with no trace in the binning only after the last trace. Before a long job, read one shot's
keys with `traceKeysInto` and ask `binOf` for each: if none falls in a bin, the headers may
hold no geometry. Then open with `keys = true` and join the survey with `applySurvey`.

The longest selected trace, dead or auxiliary ones included, sets the width of the flow's
rows, and the stack's length unless you set `opts.samples`. Leave long unused traces out of
the selection to get the same bits as with stored keys.

```nim
import std/math
import parseSEG, processSEG

proc ricker(tauMs, freqHz: float64): float64 =
  let a = (PI * freqHz * tauMs / 1000) ^ 2
  (1 - 2 * a) * exp(-a)

const ns = 1001
block write:                            # 20 CMPs of 12 offsets, events at 600 and 1400 ms
  var w = openSeismicWriter("cmps.sgy", SegyOutputOptions())
  var x = newSeq[float32](ns)
  for cdp in 1 .. 20:
    for i in 0 ..< 12:
      var k = initTraceKeys()
      k.ensemble = float64(cdp)
      k.offset = 50 + 150 * float64(i)
      k.t0Ms = 0
      k.intervalUs = 2000
      k.status = tsLive
      for j in 0 ..< ns:
        x[j] = float32(ricker(float64(j) * 2 - nmoTime(k.offset, 2000, 600), 20) +
          ricker(float64(j) * 2 - nmoTime(k.offset, 2400, 1400), 20))
      w.writeTrace(k, x)
  discard w.close()

var f = openSeismic("cmps.sgy")
let velocity = rmsVelocity([VelocityKnot(tMs: 600, vrms: 2000),
                            VelocityKnot(tMs: 1400, vrms: 2400)])
var opts = initBruteStackOptions(
  flow = initPipeline([bandPassOp(Corners(f1: 4, f2: 8, f3: 50, f4: 70))]),
  nmo = initNmoParams(siCubic, maxStretch = 0.5, taperMs = 20))
opts.workers = 2
var calls = 0
let res = bruteStack(f, float32, cdpBinning(firstCdp = 1, count = 20), velocity, opts,
  progress = proc (done, total: int64): bool =
    inc calls                           # on the calling thread, after each chunk
    true)                               # false cancels: SegCancelledError
doAssert res.stacked == 240 and res.skipped == 0 and res.failed == 0
doAssert res.data.shape == [20, ns] and res.fold[5, 700] == 12
doAssert res.binTraces[5] == 12         # traces per bin: a fold map
doAssert res.data[5, 300] > 0.8 and res.data[5, 700] > 0.8 and calls > 0

var near: seq[int]                      # a list of traces: the near offsets only
var keys: array[256, TraceKeys]
for first in countup(0, f.len - 1, keys.len):
  let count = min(keys.len, f.len - first)
  f.traceKeysInto(first ..< first + count, keys.toOpenArray(0, count - 1))
  for row in 0 ..< count:
    if keys[row].offset < 500: near.add first + row
let nearStack = bruteStack(f, float32, near, cdpBinning(firstCdp = 1, count = 20),
  velocity, opts)
doAssert nearStack.stacked == near.len and nearStack.fold[5, 700] == 3

discard writeStack("stack.sgy", res, SegyOutputOptions(revision: SegyRevision(major: 1)))
var s = openSeismic("stack.sgy", keys = true)
doAssert s.len == 20 and s.traceKeys(4).ensemble == 5
s.close()
f.close()
```

- Run `bruteStack` on a background thread of your own; it blocks until done, and calls
  `progress` on that thread. The job only reads the file. While it runs, other threads
  may read the same `SeismicFile` (`readTracesInto`, `traceKeys`, views, the prefetchers
  they have) and, with parseSEG 0.10.0 or later, create and close prefetchers on it
  (before 0.10.0 the map's pin count is not thread-safe: create them before the job
  starts and close them after it has returned). No thread may `applySurvey`, edit
  headers or `close` the file until `bruteStack` has returned or raised: cancel through
  `progress` and wait for it first.
- The traces are summed in selection order for bit-identical stacks at any worker count.
  A `perPanel` normalization depends on the chunk size and can use different panels
  when intervals or channel sets vary and the file is opened without stored keys.
- `res.skipped` counts live traces outside every bin or with a NaN offset or `t0Ms`, a
  non-finite static sum, no interval, non-finite samples, or a full stretch mute.
- `res.binTraces[bin]` is the number of traces stacked into each bin (a fold map), and
  `res.cmpX[bin]`, `res.cmpY[bin]` their mean midpoint. `stackKeys` and `writeStack` use
  that mean as the CDP X/Y for header bins and use the bin centre for line and grid bins
  by default. For line bins, set `BruteStackOptions.meanMidpoints` in `bruteStack` or
  pass `meanMidpoints = true` to `finishBruteStack` to use the mean. An empty bin's
  mean midpoint is unknown (NaN), and `writeStack` writes it as CDP X/Y 0, 0.
- Memory: one stack of bins × samples × (sizeof(T) + 4) bytes, whatever the number of
  workers (the sums are normalized in place and become the result), plus the prefetch
  ring and each worker's scratch and velocity columns (`opts.velocityCacheBytes`, 8 MiB:
  a field is read once per bin while a shot's bins fit it; raise it for 3D shots spread
  over thousands of bins); `bruteStackMemory` estimates it. For a list of traces pass it
  `listedTraces`, and `withCorrections` when corrections go with the list. A float32 3D
  stack of 100 000 bins × 2001 samples is 1.6 GB.
- Part of a file: pass a range, `bruteStack(f, float32, 0 ..< 5000, binning, ...)`, or a
  list of trace indices (a map selection, one channel set of a mixed SEG-D record),
  `bruteStack(f, float32, picked, binning, ...)`; a list is stacked in its own order.
- 3D: `gridBinning` (a rotated grid of midpoints) or `inlineCrosslineBinning` (header
  numbers), and a 3D `VelocityField`.

### Stack export and header fields

`writeStack(path, res)` defaults to SEG-Y Rev 2.1. It writes a 3,600-byte file header, one
3,200-byte extended text record and 480 header bytes per trace, followed by big-endian IEEE
float32 samples. Programs that read only Rev 0 or 1 may refuse it or show wrong traces. The
Rev 1 example above writes a 3,600-byte file header and 240 header bytes per trace with the
same sample format. Rev 1 takes an interval within a relative 1e-9 of a whole microsecond as
whole, and refuses intervals that are fractional or above 65,535 µs (for example, 31.25 µs
or 70 ms), and traces above 65,535 samples. The writer silently rounds coordinates to fit
the scaled 32-bit CDP X/Y fields at bytes 181–188, with one scalar for both. For example, an
easting of 512,383.1789 m beside a northing of 5,712,345.6789 m becomes 512,383.18 m. Where
both are below about 2,147,483 m they keep millimetres. Decimal degrees can round to 0.001°
steps (19.124057° becomes 19.124°). Rev 2.1 also stores float64 coordinates in its trace
extension. Rev 1 silently clamps CDP numbers to the signed 32-bit range (3,000,000,000
becomes 2,147,483,647). For software that reads positions from source and receiver fields,
see the [field-stack example](field-stack.md#a-line-you-can-make-yourself).

### Correct single traces before the stack

`bruteStackInto` takes one `TraceCorrection` per selected trace: a polarity, a shift by
whole samples, and a static in ms, for statics you worked out yourself (from elevations
and first breaks, say). `staticMs` is **added** to the times, as a datum static is, so a
positive one moves the events later; `shiftSamples` is the other way round. The polarity
and the whole-sample shift come first, then the static, before the flow and NMO. With
`opts.statics` both statics are added into one shift, so a trace is interpolated once, by
`opts.staticsInterp`. Leave `opts.statics` at `none` when `staticMs` holds the datum already,
as a sum of `stationStaticMs` does ([Weathering statics](#weathering-statics)).

```nim
import parseSEG, processSEG

block write:                            # 3 zero-offset traces, an event at 100 ms
  var w = openSeismicWriter("statics.sgy", SegyOutputOptions())
  var x = newSeq[float32](100)
  x[50] = 1
  for i in 0 ..< 3:
    var k = initTraceKeys()
    k.ensemble = float64(i + 1)
    k.offset = 0
    k.t0Ms = 0
    k.intervalUs = 2000
    k.status = tsLive
    w.writeTrace(k, x)
  discard w.close()

var f = openSeismic("statics.sgy", keys = true)
let bins = cdpBinning(firstCdp = 1, count = 3)
let corrections = [
  TraceCorrection(staticMs: 3.5),       # 3.5 ms later
  TraceCorrection(polarity: -1, shiftSamples: 2), # reversed, 2 samples earlier
  TraceCorrection(staticMs: NaN)]       # no static known: not stacked
var acc: StackAccumulator[float32]
acc.bruteStackInto(f, 0 ..< f.len, bins, constantVelocity(2000),
  corrections = corrections)
let res = acc.finishBruteStack(bins)
doAssert res.data[0, 51] == 0.25 and res.data[0, 52] == 0.75 # centred at 103.5 ms
doAssert res.data[1, 48] == -1
doAssert res.stacked == 2 and res.skipped == 1
f.close()
```

A trace whose own and datum statics sum to a non-finite value is skipped and counted in
`res.skipped`. A correction that is infinite in ms or samples raises `ValueError` before any
trace is read, with its position in `corrections`. A static of 0 changes nothing.

## Processed pre-stack traces, written like the input

processSEG returns samples and keys; parseSEG writes them. A processed shot goes back out
in its own standard and layout with `openSeismicWriter(path, like = f)` and
`writeTrace(w, f, i, samples, keys)`: trace `i`'s headers, then the geometry of `keys`
where it differs from what they hold, then the new samples. Pass the keys whenever they
hold more than the file: geometry joined from survey files (`applySurvey`,
`applyGeometry`) or taken from your own database lives only in memory until it is
written. Values with no field in the trace (a station line in a standard SEG-Y layout)
are reported by `close`, not dropped silently.

```nim
import std/math
import parseSEG, processSEG

const ns = 500
block write:                            # a shot of 24 channels without coordinates
  var w = openSeismicWriter("shot24.sgy", SegyOutputOptions())
  var x = newSeq[float32](ns)
  for ch in 1 .. 24:
    var k = initTraceKeys()
    (k.record, k.channel, k.t0Ms, k.intervalUs) = (7.0, float64(ch), 0.0, 2000.0)
    k.status = tsLive
    for j in 0 ..< ns: x[j] = float32(sin(0.05 * float64(j * ch)))
    w.writeTrace(k, x)
  discard w.close()

var f = openSeismic("shot24.sgy", keys = true)
var raw = zeros[float32](f.len, ns)
discard f.readTracesInto(0 ..< f.len, raw)
let meta = chunkMeta(f, 0 ..< f.len)
let plan = initPipeline([bandPassOp(Corners(f1: 4, f2: 8, f3: 60, f4: 80))]).compile(
  float32, meta.dtMs, ns)
var ws = initWorkspace()
ws.reserve(plan)
plan.apply(raw, meta, ws)               # processed in place

var w = openSeismicWriter("shot24_bp.sgy", like = f)
for i in 0 ..< f.len:
  var k = f.traceKeys(i)                # what the headers give ...
  (k.srcX, k.srcY) = (500000.0, 6_000_000.0) # ... and coordinates from your database
  (k.rcvX, k.rcvY) = (500000.0 + 25 * k.channel, 6_000_000.0)
  w.writeTrace(f, i, raw, i, k)         # trace i's headers, the keys' geometry, row i
doAssert not w.close().hasErrors

var g = openSeismic("shot24_bp.sgy", keys = true)
doAssert g.traceKeys(3).rcvX == 500100 and g.traceKeys(3).offset == 100
doAssert g.traceKeys(3).cmpX == 500050 # the midpoint follows the coordinates
doAssert abs(g.readTraces(3..3)[0, 200] - raw[3, 200]) < 1e-6
g.close()
f.close()
```
