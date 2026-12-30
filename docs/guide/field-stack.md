# From field shots to a stacked section

Use [linestack](../../examples/README.md#stack-a-2d-land-line) for one
correlated land SEG-Y in shot order and its three SPS files. The S file gives
the source stations, the R file gives receivers, and the X file links a field
record and channel to the two stations. Start with
[field QC](survey-qc.md) if you are unsure whether the files describe the
same survey.

## A line you can make yourself

A common midpoint (CMP) is halfway between a shot and receiver. We round it
to the nearest bin along the line. Here the stations are 100 m apart and the
bins are 50 m apart. The model has a flat reflector at 500 ms and a dipping
one whose time grows along the line. A low-frequency arrival represents
ground roll. Two stations are on a hill and one trace carries a constant
value in place of its signal.

The complete Nim program below uses synthetic S, R and X records in memory.
Read the comments in order, or copy the block and run it from a checkout with
`nim c -r --path:src field_demo.nim`. It writes `field-demo.sgy`.
The stack uses SEG-Y Rev 1 for programs that read older revisions. See the
[stack export limits](velocity-and-stack.md#stack-export-and-header-fields) for the
layout, sample axis limits and coordinate precision.

Some programs read positions only from source and receiver bytes 73–88. The second export
shows a convention for length coordinates only. It copies each bin's CDP X/Y from
`stackKeys` to both fields, with metres declared in the binary header. Those fields then
represent the same stacked position.

```nim
import std/[math, sequtils]
import parseSEG, processSEG

const dt = 2.0
const ns = 701
const channels = 13
const shots = 13
func z(station: int): float64 =
  if station in 5..6: 130.0 else: 100.0
func dip(x: float64): float64 = 900 + (x - 1000) / 10

# 1. The S and R positions and the X assignments, in metres.
var sps, rps, xps: SpsFile
for r in -6..<shots + 6:
  var rcv = initSpsPoint(pkReceiver)
  (rcv.line, rcv.point) = (1.0, (r + 10).float64)
  (rcv.easting, rcv.northing, rcv.elevation) = (1000.0 + 100 * r.float64, 500.0, z(r))
  rps.points.add rcv
for s in 0..<shots:
  var src = initSpsPoint(pkSource)
  (src.line, src.point) = (1.0, (s + 1).float64)
  (src.easting, src.northing, src.elevation) = (1000.0 + 100 * s.float64, 500.0, z(s))
  sps.points.add src
  var x = initSpsRelation()
  (x.fieldRecord, x.srcLine, x.srcPoint) = (int64(101 + s), src.line, src.point)
  (x.fromChannel, x.toChannel, x.channelIncrement) = (1'i64, channels.int64, 1)
  (x.rcvLine, x.fromReceiver, x.toReceiver) = (1.0, (s + 4).float64, (s + 16).float64)
  xps.relations.add x
var survey: SurveyGeometry
for file in [sps, rps, xps]: survey.addSps(file)
doAssert not survey.log.hasErrors
let bins = lineBinning(700, 500, 90, binSize = 50, count = 37)

# 2. Join these otherwise positionless trace headers by FFID and channel.
var keys = newSeq[TraceKeys](shots * channels)
let counts = newSeqWith(keys.len, ns)
var data = zeros[float32](keys.len, ns)
for i, k in keys.mpairs:
  let (s, ch) = (i div channels, i mod channels)
  k = initTraceKeys()
  (k.record, k.channel) = ((101 + s).float64, (ch + 1).float64)
  (k.t0Ms, k.intervalUs, k.status) = (0.0, 2000.0, tsLive)
  doAssert k.joinStations(survey) == jmRecord
  discard k.applySurvey(survey)
  let late = (k.srcZ + k.rcvZ - 200) / 2 # ms at 2000 m/s
  let early = 70 + k.offset / 3.2 + late
  var noise = newSeq[float32](ns)
  noise.addNoise(0.003, seed = i + 1)
  for j in 0..<ns:
    let t = j.float64 * dt
    if i == 6 * channels + 6: data[i, j] = 500
    else:
      let roll = if t >= early: 2 * sin(2 * PI * (t - early) / 100) *
        exp(-(t - early) / 45) else: 0.0
      data[i, j] = noise[j] + float32(roll + ricker(t - nmoTime(k.offset, 2000, 500) - late, 28) +
        0.7 * ricker(t - nmoTime(k.offset, 2600, dip(k.cmpX)) - late, 28))

# 3. Edit the constant trace, find just enough of the first breaks to mute.
let b = rowBlock(data)
let meta = initChunkMeta(rowsOf(keys, counts), dt)
let first = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: pmStaLta), dt, ns)
let gain = initAgcPlan(windowMs = 500, dt, ns)
var ws = initWorkspace()
ws.reserve(max(first.workspaceSize, gain.workspaceSize))
for i in 0..<keys.len:
  if afConstant in traceAmplitude(b.row(i), dt).flags: keys[i].status = tsDead
for s in 0..<shots:
  let shot = s * channels ..< (s + 1) * channels
  var picks: array[channels, FirstBreakPick]
  first.pickInto(b.sub(shot), meta.sub(shot), picks, ws)
  var fit: ShotFit
  fitShot(meta.sub(shot), picks, ShotFitParams(), fit)
  for ch, i in toSeq(shot):
    if meta.isLive(i):
      let t = fit.modelMs[ch]
      if abs(t) < Inf:
        let guided = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: pmEnergyRatio,
          searchStartMs: t - 60, searchEndMs: t + 60), dt, ns)
        picks[ch] = guided.pick(b.row(i), ws)
      if picks[ch].confidence > 0:
        muteTop(b.row(i), (picks[ch].timeMs + 80) / dt, 32 / dt)

# 4. Move both ends of each trace to the 100 m datum. A high station shifts
# events earlier. A positive sign here would make the hill's delay larger.
let datum = datumStatics(datumZ = 100, vReplacement = 2000)
data.applyStatics(meta, datum, siCubic)
doAssert not meta.isLive(6 * channels + 6)

# 5. Read a semblance panel at a single midpoint in this small line.
# Use the strongest bracketed peak in each deliberately chosen time gate.
let centre = bins.binAt(1500, 500)
let selected = toSeq(0..<keys.len).filterIt(meta.isLive(it) and bins.binOf(keys[it]) == centre)
var cmpKeys = selected.mapIt(keys[it])
let cmpCounts = newSeqWith(cmpKeys.len, ns)
var cmp = zeros[float32](cmpKeys.len, ns)
for r, i in selected:
  for j in 0..<ns: cmp[r, j] = data[i, j]
let cmpMeta = initChunkMeta(rowsOf(cmpKeys, cmpCounts), dt)
let trials = toSeq(countup(1600, 3100, 100)).mapIt(it.float64)
let nmo = initNmoParams(siCubic, maxStretch = 0.3, taperMs = 20)
var knots: seq[VelocityKnot]
for gate in [450.0, 900.0]:
  let axis = SemblanceAxis(startMs: gate, intervalMs: 4, count: 26)
  ws.reserve(semblanceWorkspace(float32, cmpKeys.len, dt, axis, 24))
  var panel = newSeq[float32](trials.len * axis.count)
  discard semblanceInto(cmp, cmpMeta, trials, axis, 24, nmo, panel, ws, minTraces = 4)
  let peaks = semblancePeaks(panel, trials, axis, 0.35, 0, panel.len).peaks
  doAssert peaks.len > 0, "no bracketed semblance peak near " & $gate & " ms"
  let best = peaks[0]
  echo "CMP ", centre + 1, " at ", best.timeMs, " ms: ", best.velocity, " m/s"
  knots.add VelocityKnot(tMs: best.timeMs, vrms: best.velocity)
doAssert abs(knots[0].vrms - 2000) < 100 and abs(knots[1].vrms - 2600) < 160

# 6. Give weaker arrivals more weight with RMS AGC, then apply NMO and stack.
# One velocity function suffices here; linestack interpolates along the line.
let field = initVelocityField([float64(centre + 1)], [rmsVelocity(knots)], dt, (ns - 1).float64 * dt)
var vrms = newSeq[float64](ns)
field.vrmsInto(float64(centre + 1), 0, dt, vrms)
var acc = initStackAccumulator[float32](bins.len, ns, dt)
var corrected = newSeq[float32](ns)
ws.reserve(gain.workspaceSize)
for i, k in keys:
  if meta.isLive(i):
    gain.agc(b.row(i), ws)
    discard nmoInto(b.row(i), 0, corrected, 0, dt, k.offset, vrms, nmo)
    discard acc.addLive(bins.binOf(k), corrected)
let section = finishBruteStack(acc, bins)
doAssert section.data[centre, 250] > 1 and section.data[centre, 475] > 1
let segy = SegyOutputOptions(revision: SegyRevision(major: 1), measurementSystem: 1)
discard writeStack("field-demo.sgy", section, segy)

# Optional export for software that reads position from the source or receiver fields.
var w = openSeismicWriter("field-demo-source-receiver.sgy", SegyOutputOptions(
  revision: SegyRevision(major: 1), measurementSystem: 1, traceSorting: 4))
let traces = rowBlock(section.data)
for bin in 0..<section.data.shape[0]:
  var k = stackKeys(section, bin)
  (k.srcX, k.srcY) = (k.cmpX, k.cmpY)
  (k.rcvX, k.rcvY) = (k.cmpX, k.cmpY)
  w.writeTrace(k, traces.row(bin), section.stackOverrides(bin))
doAssert not w.close().hasErrors
var exportFile = openSeismic("field-demo-source-receiver.sgy", keys = true)
let location = exportFile.traceKeys(centre)
doAssert (location.cmpX, location.cmpY) == (1500.0, 500.0)
doAssert (location.srcX, location.srcY) == (location.cmpX, location.cmpY)
doAssert (location.rcvX, location.rcvY) == (location.cmpX, location.cmpY)
exportFile.close()
```

To draw this section too, add `--path:examples` to the compiler command,
add `import picture` to the program, and end it with
`discard writePicture("field-demo.png", section)`.

- Check the **join** first. Channel is the recorded channel number. FFID is the field
  record number. A missing match leaves no measured midpoint or elevation.
- The **mute** tapers the beginning of the trace around the first arrival. Bad picks
  can cut into a shallow reflection or leave ground roll. Check a near and a far offset.
- **Statics** use the surveyed elevation and an assumed replacement velocity. Make
  sure the survey elevations share a vertical reference. Check the sign on the hill.
- **Semblance** measures whether the trial velocity flattens a gather. A score near 1
  indicates agreement. An early high score can come from ground roll. Inspect the
  times and whether the peak has tested velocities on both sides before using it.
- **Gain** changes relative amplitudes. Compare the image with gain disabled before
  interpreting a strong or weak band. **NMO** shifts the reflection up to its
  zero-offset time and stretches early far-offset energy. The stretch mute removes
  those samples. The **stack** averages the contributing samples in each bin. The
  output header fold is the largest sample fold in that trace.

## Run the public line

Download and check the archive using the [Line 001 instructions](../proof.md#reproduce-the-run).
Build from the checkout root, then run with the S, R and X files in that order, an
output prefix and one velocity with its unit. The velocities are yours: the program
picks none.

```sh
nim c -d:release --path:src --out:bin/linestack examples/linestack.nim
line=exampleFiles/line001
./bin/linestack "$line/Line_001.sgy" "$line/Line_001.SPS" "$line/Line_001.RPS" \
  "$line/Line_001.XPS" "$line/first" 2200m/s
```

The run writes `first.sgy`, a first section in `first.png`, and `first-velocity.png`:
the semblance of every live trace at three places on the line, trial velocity in m/s
across and two-way time in ms down. Darker is a larger semblance.
The program prints `Output SEG-Y Rev 1.` when the sample interval and sample count fit.
Above 32,767 samples per trace it adds that the reader must take the count as unsigned.
Otherwise it prints `Output SEG-Y Rev 2.1.`, gives the sample axis and Rev 1 limits, and
warns that programs reading only Rev 0 or 1 may refuse the file or show wrong traces.
Positions are the mean midpoints, in CDP X/Y (trace bytes 181–188) with the scalar in
bytes 71–72. A CDP without traces is written at 0, 0, so leave it out of a map.
The source and receiver fields are empty.

![Semblance panels at CDP 281, 778 and 977 of Line 001, velocity in m/s across and two-way time in milliseconds down](../images/line001-velocity.png)

In each panel a dark trend rises from about 2,000 m/s near 300 ms to about 3,400 m/s
near 1,900 ms. Left of it, at low velocities and early times, is the energy of the
surface waves. The report prints the largest value of each 200 ms under "Largest
semblance per 200 ms: where to look, not picks." Read velocities off the picture and
save them as `exampleFiles/line001/velocities.csv`. These four were read that way:

```csv
cdp,tMs,vrms
1,300,2000
1,1100,2550
1,1500,3000
1,2100,3500
```

Then give the file in place of the number:

```sh
./bin/linestack "$line/Line_001.sgy" "$line/Line_001.SPS" "$line/Line_001.RPS" \
  "$line/Line_001.XPS" "$line/stack" "$line/velocities.csv"
```

The numbers across `stack.png` are CDP bins and down the side are two-way times in
milliseconds. The picture averages the samples that fall in each pixel.

![Line 001 stacked with the four velocities, CDP across and two-way time in milliseconds down](../images/line001-stack.png)

See [the measured stack](../proof.md#stacking-line-001) for what the picture shows,
the distances of the midpoints from the line, constant velocities for comparison, and
the header checks.
