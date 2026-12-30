# Cutting ground roll with a dip filter

On a shot gather, ground roll shows up as strong, low-frequency bands slanting
away from the shot. Steeper slopes in time per metre mean slower apparent
velocities. A velocity fan attenuates these slow arrivals in both directions.
The filter balances each live trace by its RMS for the transform and restores
its scale on output.

## Try it on a 5 m line

This gather has 550 m/s roll and three reflections. The example measures the roll
in the first 360 ms, before the reflections arrive, in dB relative to unit RMS.

```nim
import std/math
import parseSEG, processSEG

const
  traces = 48
  samples = 801
  spacing = 5.0
  dtMs = 2.0
  rollSamples = 180
var data = newSeq[float32](traces * samples)
var keys: array[traces, TraceKeys]
var lengths: array[traces, int]
var places: array[traces, float64]
for r in 0..<traces:
  keys[r] = initTraceKeys()
  keys[r].record = 1
  keys[r].rcvPoint = float64(r + 1)
  places[r] = keys[r].rcvPoint
  lengths[r] = samples
  let offset = (float64(r) - float64(traces - 1) / 2) * spacing
  let rollMs = 70 + 1000 * abs(offset) / 550
  let first = hyperbolicMs(500, 2000, offset)
  let second = hyperbolicMs(850, 2400, offset)
  let third = hyperbolicMs(1200, 2800, offset)
  for j in 0..<samples:
    let t = float64(j) * dtMs
    data[r * samples + j] = float32(6 * ricker(t - rollMs, 12) +
      ricker(t - first, 35) + 0.8 * ricker(t - second, 35) + 0.6 * ricker(t - third, 35))

proc rollDb(x: openArray[float32]): float64 =
  var power = 0.0
  for r in 0..<traces:
    for j in 0..<rollSamples:
      power += float64(x[r * samples + j]) ^ 2
  10 * log10(power / float64(traces * rollSamples))

let plan = initDipPlan(float32, fanCut(900, 1400, maxHz = 22), dtMs, spacing, samples, traces)
let meta = initChunkMeta(rowsOf(keys, lengths), dtMs)
var ws = initWorkspace()
ws.reserve(plan)
let before = rollDb(data)
let ev = plan.filterDips(rowBlock(data, traces, samples), meta, places, traces, ws)
let after = rollDb(data)
echo "Roll before ", round(before, 2), " dB. Roll after ", round(after, 2), " dB."
doAssert ev.filtered == traces and after < before - 10
```

## Choose the fan and the receiver spacing

- Measure the roll slope using receiver distance and arrival time. Put `cutMps`
  just above the fastest roll you want to remove. Put `passMps` at or below the
  slowest apparent velocity you want to preserve. Between them the filter
  tapers, gradually changing the gain with slowness (time per metre). Compare a
  shot before and after, especially where roll crosses reflections.
- Set `maxHz` near the top of the roll band to preserve higher-frequency signal.
  The cut tapers out from `maxHz` to 1.25 times that frequency.
- Pass whole station numbers from `rcvPoint`, or use `channel` if the file has no
  stations. Spacing is metres per original numbering interval. Dead and unusable
  rows keep their samples. Set the place count to the highest usable number
  minus the lowest, plus one. If the plan covers that span and the numbers share
  a step greater than one, the refusal gives the renumbering and the new plan
  size. Subtract the lowest number, divide by the step, and multiply the spacing
  by the step. On a 5 m line, a step of 2 gives 10 m and a step of 5 gives 25 m.
- The filter uses a trace's numbered place. At ±20% and ±40% of the spacing,
  measured receiver scatter cost about 0.3 and 0.6 dB on average out of 17 dB
  of roll attenuation in a synthetic test. A whole-place mistake beside a hole cost
  2.8 dB locally across the 12 neighbouring traces.

Fans are most useful at 1–10 m spacing. `aliasHz(velocityMps, spacing)` is where
spatial aliasing starts for an arrival at that velocity. On a 25 m line,
300–800 m/s roll folds above 6–16 Hz, appearing at the wrong dip.
**Use a low cut on a line like public Line 001.** Its 800–1600 m/s roll occupied
8–20 Hz. The best tested fan (1500/2300 m/s) reduced the low-frequency roll
wedge by 5.2, 1.8 and 1.5 dB on shots 10, 125 and 240. Odd/even shot-stack correlation
in the 0.6–1.2 s window at 8–90 Hz was 0.162 unfiltered, 0.197 with a low cut
and 0.212 with the fan. The reflectors looked the same. Set the low-frequency ramp
with `bandPassOp` in the [processing flow](pipelines.md#build-compile-apply).

## Run it on whole shots

Apply the fan before gain and NMO. `bruteStack` runs on chunks that can split
a gather. For a shot line and one component, filter whole gathers before
[stacking by hand](velocity-and-stack.md#nmo-and-stacking-by-hand). Use a plan
that covers the station span and matches the sample count, sample interval and
station spacing of each gather. This procedure assumes station numbers on a
regular grid. Size the `places` and `bins` buffers for the largest gather and
supply the compiled gain flow, NMO settings and stack accumulator.

```nim
import parseSEG, processSEG

proc stackShots(f: SeismicFile; plan: DipPlan[float32]; dtMs: float64;
    flow: PipelinePlan[float32]; velocity: VelocityField; binning: Binning;
    nmo: NmoParams; acc: var StackAccumulator[float32]; ws: var Workspace;
    places: var openArray[float64]; bins: var openArray[int]) =
  for shot in gathers(f):
    let samples = f.readTraces(shot.traces)
    let meta = initChunkMeta(rowsOf(f, shot.traces), dtMs)
    let b = rowBlock(samples)
    for r in 0..<meta.len: places[r] = meta.keys(r).rcvPoint
    ws.reserve(plan)
    discard plan.filterDips(b, meta, places.toOpenArray(0, meta.len - 1), shot.traces.len, ws)
    ws.reserve(flow)
    flow.apply(b, meta, ws)
    ws.reserve(nmoWorkspace(float32, b.cols))
    applyNmo(b, meta, velocity, binning, nmo, ws)
    meta.binsInto(binning, bins.toOpenArray(0, meta.len - 1))
    for r in 0..<meta.len:
      if meta.isLive(r) and bins[r] >= 0:
        discard acc.addLive(bins[r], b.row(r))
```

One 282 × 1,501 shot of float32 samples takes about 9 ms on one core on a
loaded machine ([benchmark](../../bench/README.md#bfft-serial-dip-fan)).
To filter the shot on screen, run `plan.filterDips` on a job and take the
display window from the filtered gather. In a batch, give each worker its own
shot and workspace, and share one plan across shots with matching dimensions
and spacing.
