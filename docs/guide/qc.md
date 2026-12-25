# Geometry QC and first breaks

Three levels of trace geometry checking, from the cheapest: flags from the keys alone, first
breaks picked on the samples, and a robust refraction fit per shot that flags traces
whose header position does not match their arrival times. All three work on a
`ChunkMeta` (and samples), so they run on a viewer's chunks or in a batch loop over a
file's shots; the QC modules are experimental for land data. Offsets and distances are in
the file's coordinate units, velocities in those units per second.

## Flags from the keys

`checkGeometryInto` compares each live row's header offset with the source–receiver
distance from the coordinates, and the header midpoint with the halfway point, within the
`GeometryQc` tolerance (by default the larger of 1 unit and 1 % of the distance).
`flaggedRows` lists the rows with any of the `badGeometry` flags: no offset, a zero
offset, an offset that disagrees with the coordinates.

```nim
import parseSEG, processSEG

var keys = newSeq[TraceKeys](12)
var numSamples = newSeq[int](12)
for i in 0 ..< keys.len:
  keys[i] = initTraceKeys()
  keys[i].srcX = 1000
  keys[i].srcY = 0
  keys[i].rcvX = 1000 + 50 * float64(i - 6) # a split spread
  keys[i].rcvY = 0
  keys[i].offset = keys[i].rcvX - keys[i].srcX # signed, as SEG-Y may hold it
  keys[i].cmpX = (keys[i].srcX + keys[i].rcvX) / 2
  keys[i].cmpY = 0
  keys[i].intervalUs = 2000
  keys[i].status = tsLive
  numSamples[i] = 1000
keys[6].rcvX = 1025                     # back the zero offset off the source
keys[6].offset = 25
keys[6].cmpX = 1012.5
keys[2].offset = -150                   # the header disagrees with the coordinates
keys[9].offset = NaN                    # no offset at all
let meta = initChunkMeta(rowsOf(keys, numSamples), dtMs = 2)

var checks = newSeq[GeometryCheck](meta.len)
checkGeometryInto(meta, checks)
doAssert gfOffsetMismatch in checks[2].flags and checks[2].offsetError == -50
doAssert gfNegativeOffset in checks[0].flags # normal on one side of a split spread
doAssert flaggedRows(checks) == @[2, 9]
doAssert flaggedRows(checks, {gfNegativeOffset}) == @[0, 1, 2, 3, 4, 5]
```

Add `gfMidpointMismatch` to the flags when the file holds true midpoints (processed and
3D SEG-Y often hold the bin centre as the CDP X/Y).

## Comparing station positions

Pass equally long lists of `StationPosition` values with each header position paired
with the corresponding survey position. Both checks skip a pair if either position is
`(0, 0)` or has a NaN or infinite coordinate. Both results report the number of usable
pairs in `compared`, even when the check finds neither a mismatch nor a common shift.

`positionUnitMismatch` first tries multiplying the survey coordinates by `3.28084`
(`pumHeaderFeet`), then by `0.3048` (`pumHeaderMetres`). A pair agrees when the distance
from the header position to the scaled survey position is at most 1% of the scaled
position's distance from the origin. More than 80% of usable pairs must agree. With
one to four usable pairs, all must agree. The `PositionUnitResult` gives the mismatch
in `kind` and the number of pairs agreeing with that factor in `count`. When neither
factor met the rule, `kind` is `pumNone` and `count` is zero.

`commonShift` works on positions in the same planar coordinate units. It takes the
median of the header-minus-survey differences on each axis, averaging the middle two
values for an even number of pairs. The `PositionShift` gives that shift (`dx`, `dy`)
and the number of pairs within `tolerance` of it (`count`) when at least five pairs
are usable, the shift is longer than `tolerance`, and more than 80% of usable pairs
agree. Otherwise `dx`, `dy` and `count` are zero. Use metres for the positions and
tolerance to get a shift in metres. Both queries raise `ValueError` for unequal list
lengths. `commonShift` also requires a finite, nonnegative tolerance and accepts zero
for exact agreement.

## First breaks

A `FirstBreakPlan` picks every live row: an optional minimum-phase band-pass
(`lowCutHz`, `highCutHz`), one of three pickers on the trace energy (`pmStaLta`,
`pmEnergyRatio`, `pmCoppens`), in a fixed search window (`searchStartMs`, `searchEndMs`)
or one guided by a linear moveout (`guideVelocity`, `guideT0Ms`, `beforeMs`,
`afterMs`). Each pick has a time (on the meta's time axis), the block's column it is on
and a confidence from 0 to 1, mapped from the SNR around the pick (`lowDb` .. `highDb`), and
0 when an earlier onset stands before it (below). A guided window has to open one and a half
`windowMs` before the arrival for every picker to find that onset, so `beforeMs` needs that
much plus the guide's error.
The input samples are not changed: the workspace holds the filtered copy.

```nim
import std/[math, random]
import parseSEG, processSEG

const dtMs = 2.0
const ns = 750
var keys = newSeq[TraceKeys](48)
var numSamples = newSeq[int](48)
var truth = newSeq[float64](48)
var samples = zeros[float32](48, ns)
var rng = initRand(7)
for i in 0 ..< keys.len:
  keys[i] = initTraceKeys()
  keys[i].offset = 25 * float64(i + 1)
  keys[i].t0Ms = 0
  keys[i].intervalUs = dtMs * 1000
  keys[i].status = tsLive
  numSamples[i] = ns
  truth[i] = min(1000 * keys[i].offset / 1000, 1000 * keys[i].offset / 3000 + 80)
  for j in 0 ..< ns:                    # a causal 30 Hz onset in weak noise
    let tau = (float64(j) * dtMs - truth[i]) / 1000
    let onset = if tau >= 0: sin(2 * PI * 30 * tau) * exp(-tau * 1000 / 30) else: 0.0
    samples[i, j] = float32(onset + rng.gauss(0, 0.02))
for j in 0 ..< ns:                      # on trace 30, a burst 20 times stronger, 60 ms later
  let tau = (float64(j) * dtMs - truth[30] - 60) / 1000
  if tau >= 0:
    samples[30, j] += float32(20 * sin(2 * PI * 30 * tau) * exp(-tau * 1000 / 30))
keys[20].status = tsDead
let meta = initChunkMeta(rowsOf(keys, numSamples), dtMs)

let params = FirstBreakParams(pickMethod: pmCoppens,
  guideVelocity: 3000, guideT0Ms: 80, beforeMs: 80, afterMs: 80) # the refractor
let plan = initFirstBreakPlan(float32, params, dtMs, ns)
var ws = initWorkspace()
ws.reserve(plan.workspaceSize)
var picks = newSeq[FirstBreakPick](meta.len) # once per chunk, reused
var earlier = newSeq[FirstBreakPick](meta.len)
plan.pickInto(samples, meta, picks, earlier, ws)
for r in 0 ..< meta.len:
  if r == 20:
    doAssert picks[r].timeMs.isNaN and picks[r].confidence == 0 # not live: noPick()
  elif r == 30:                         # the pick is on the burst: doubtful
    doAssert picks[r].timeMs > truth[r] + 50 and picks[r].confidence == 0
    doAssert abs(earlier[r].timeMs - truth[r]) < 5 and earlier[r].confidence > 0.9
  else:
    doAssert abs(picks[r].timeMs - truth[r]) < 3 and picks[r].confidence > 0.9
    doAssert earlier[r].col == -1       # nothing before the pick: noPick()

var mask = newSeq[bool](meta.len)       # the live rows whose picks may count
for r in 0 ..< meta.len: mask[r] = meta.isLive(r)
let burstMs = picks[30].timeMs
doAssert chooseByLine(meta, picks, earlier, mask, plan.params).chosen == 1
doAssert abs(picks[30].timeMs - truth[30]) < 5 and picks[30].confidence > 0.9
doAssert earlier[30].timeMs == burstMs  # the time not chosen
let line = fitBreakLine(meta, picks, mask)
doAssert line.trimmed.trusted and line.trimmed.kept[30]
doAssert abs(line.fit.v1 - 3000) < 30   # four traces are too few to keep the direct wave
```

The overlay is `picks[row].timeMs` (or `.col` over the block). For one trace,
`plan.pick(x, ws, offset, t0Ms)` gives the same pick; the plan is shareable across
threads, one `Workspace` each. The module documentation compares the pickers and their
biases (energy arrival vs onset).

Zeros before a row's first and after its last non-zero sample (a recording delay,
padding, a mute) are not data: the row is picked over its `liveSpan`, so the step from
zeros to data is never the break. A pick with no energy at all in its noise window (the
end of a dropout) has a NaN `snrDb` and confidence 0. A noise-free synthetic, whose break
is that very step, is therefore not picked on it: add noise to synthetics, as the
examples here do.

**A pick behind an earlier onset.** A picker prefers a strong arrival to a weak one before
it. So the plan runs its picker once more, on the samples of the search window that end
`windowMs` before the pick. When it finds an onset there whose SNR is `earlierDb` (10 dB) or
more, the pick keeps its time, column and `snrDb`, and its confidence is 0. That says "cannot
judge", not "wrong": the earlier onset may be the first break, or a burst of noise before a
right pick. `earlier[row]` is that onset, a pick with its own `snrDb` and confidence, and
`noPick()` where there is none, so `picks[row].confidence == 0 and earlier[row].col >= 0` is a
doubtful pick. `pickInto` without `earlier` gives the same picks with the same confidences.
`params.confidence(snrDb)` is the mapping from SNR to confidence, for the value a doubtful pick
would have. `earlierDb = Inf` turns the search off.

It was tried on synthetic traces only (a 30 Hz arrival, a burst 20 times stronger after it,
default windows), and it misses:

- a burst too close to the arrival: 30 ms after it none was found, at 40 ms most without a
  band-pass and as few as 3 in 100 with one, at 50 ms all (the limit is `windowMs` plus half
  of `snrWindowMs`). The pick on such a burst is still confident;
- an arrival near the trace's first non-zero sample: within 30 ms without a band-pass, within
  50 ms with one, and up to about 100 ms with a low cut as low as 8 Hz. A band-pass needs a
  whole `snrWindowMs` of noise before the onset (band-passed, some are found from 36 ms on);
- an arrival too near the search window's start for the picker to pick it there: it has to lie
  about 30 ms (STA/LTA), 20 ms (Coppens) or 10 ms (energy ratio) after that start, so with the
  default windows a guide may be about 20 ms late. The noise before the onset may lie before
  the window, and no onset does;
- an arrival near the noise: with a noise of a tenth of its amplitude all were found, with a
  fifth few without a band-pass, with a third next to none;
- an arrival with a strong event in the noise just before it: the event counts as noise and
  hides the arrival. An event inside the search window may itself be returned as the earlier
  onset, and the pick is then doubtful. With an event 5 times the arrival, 20 to 40 ms before
  it, in a guided window, STA/LTA returned it on none of 200 traces and the energy ratio on
  all (29 to 109 with an 8–60 Hz band-pass). Coppens returned it on all, but on none without
  a band-pass when it stood 10 ms after the window's start. The arrival was returned on none.
  Where nothing is returned, and with an event before the window, the pick on the later burst
  stays certain;
- with a band-pass and no search window, an arrival before a burst about 100 times stronger or
  more;
- a third arrival: `earlier` holds one onset, so of three arrivals of rising strength it need
  not be the first.

A right pick can lose its confidence to noise that looks like an onset: none of 200 lone
arrivals in a noise of 0.03 without a band-pass (at 2 ms; one or two at 4 ms), a few in 200
band-passed, with or without a search window.

**Choosing by the record's line.** One trace cannot tell a first break before a burst from
noise before a right pick, and the traces of a record together often can.
`chooseByLine(meta, picks, earlier, mask, params)` fits two lines with `fitBreakLine`
([below](#a-trimmed-model-of-the-picks)): one with every doubtful trace on its later time, one
with every doubtful trace on its earlier time. It takes the earlier line when it is trusted and
its robust sigma is at most 1.5 times the later line's (or 3 ms, if that is more), else the
later line if it is trusted. Each doubtful trace then gets the time nearer that line, if it is
within the trim's `max(12 ms, 3 σ)`, with the confidence of its own SNR, and `earlier[row]`
holds the other time. The result is the number of traces chosen. No pick moves to a time the
picker did not find, and no trace that is not doubtful changes. Call it on one record, after
each `pickInto` and before `fitBreakLine`.

What stays doubtful, with confidence 0 and both times: a trace with neither time near the line,
one without an offset, one the mask leaves out, and every one when no line is trusted (fewer
than ten confident picks, or picks that are not on a line). When only the earlier line is
trusted, it is taken with a sigma of at most 3 ms.

On 20 synthetic records of 120 traces per case (noise 0.05, no band-pass), the confident picks
on a wrong arrival and on the right one, in %, and the median error of the line at the far trace:

| record | SNR alone | after `chooseByLine` |
|---|---|---|
| a burst 60 ms after the break on 60 % of the traces | 61.6 / 38.4, 61 ms | 0 / 100, 1.9 ms |
| on the far half | 50 / 50, 61 ms | 0 / 100, 1.9 ms |
| on all | 100 / 0, 61 ms | 0 / 100, 1.9 ms |
| a weak refraction before a strong direct wave | 71.7 / 28.3, 551 ms | 3.2 / 96.7, 2.0 ms |
| a noise burst 60 to 160 ms before the break on 30 % | 2.4 / 96.8, 1.9 ms | 2.4 / 96.8, 1.9 ms |
| on 60 % | 5.3 / 93.0, 1.9 ms | 5.3 / 93.0, 1.9 ms |
| on all | 8.7 / 88.8, 1.8 ms | 8.7 / 88.8, 1.8 ms |

It is wrong, with confidence, when noise before the breaks lines up across the traces as tightly
as the breaks do. Not every trace has to take part, since only the sigmas are compared: in
records where every pick was right and every trace had an onset of noise before it, the noise
won in 2 of 20 records when 20 % of those onsets were on one line, in 12 when 30 % were and in
all when half were. Check the choice where many traces moved to their earlier onset.

**The band-pass delays picks, by more at a lower SNR.** The filter is causal, so the
break grows out of the noise over the filter's rise time, and a picker finds it where
it clears the noise. Median pick minus onset, in samples, for a 30 Hz onset at 2 ms in a
guided window (400 traces, default windows):

| noise, of the onset's peak | 2.6 % | 6.6 % | 13 % | 26 % |
|---|---|---|---|---|
| `pmStaLta` | 1.9 | 1.9 | 1.9 | 1.8 |
| `pmStaLta`, 8–60 Hz band-pass | 7.7 | 8.7 | 9.5 | 10.3 |
| `pmEnergyRatio` | 0.7 | 0.9 | 1.2 | 1.6 |
| `pmEnergyRatio`, 8–60 Hz | 2.9 | 3.6 | 4.1 | 4.8 |
| `pmCoppens` | 0.6 | 1.0 | 1.4 | 1.7 |
| `pmCoppens`, 8–60 Hz | 2.8 | 3.6 | 9.7 | 10.7 |

(Coppens with the band-pass jumps a cycle at 13 %.) Along a spread whose SNR falls with
offset the band-passed picks therefore lag a few samples more at the far traces: harmless
for geometry QC, a bias for a velocity read from their slope. Filter only when the noise
needs it, and compare picks of like SNR.

**Windows, zooms and threads.** With a search window (fixed or guided), `pmStaLta` and
`pmEnergyRatio` read and band-pass only the stretch of each trace their picks depend on:
the window, what the attribute and the confidence need around it, and the band-pass's
settling margin before it. A guided pick on a 3000-sample trace costs what it costs on a
300-sample one, and a later, stronger event does not move it. `plan.requiredMargin` is
that stretch's reach in samples: a zoom window that holds as many on each side of every
row's search window (`decodeWindow(searchColumns, plan.requiredMargin, traceLen)`) gives
the same picks as the whole traces, bit for bit, so picks do not move as the view pans.
A plan without a window, and `pmCoppens` (whose ratio is cumulative from the trace's
start), read whole traces: their `requiredMargin` is `plan.samples`, and their picks do
change with the block's first sample. `pool.pickInto(plan, samples, meta, picks)`, or with
`earlier` after `picks`, picks the rows on a `ProcessPool`'s workers, with the same results.

## A refraction fit per shot

`fitShot` fits the confident picks of one shot (a `meta.sub` of its rows) against the
header `|offset|`: a two-segment L1 fit with a crossover (`rmTwoSegment`) or a median per
offset bin (`rmOffsetBinned`). Residuals are then taken against the neighbours along the
spread, which removes a refractor that varies smoothly; a trace whose header puts it at
another station jumps, and is `suspect`. With samples, each trace is also
cross-correlated with its neighbours, which catches traces without a confident pick.
`asymmetryMs` compares the two sides of a split spread (a misplaced source).

```nim
import std/[math, random]
import parseSEG, processSEG

const dtMs = 2.0
const ns = 750
proc breakMs(offset: float64): float64 =
  let d = abs(offset)
  min(1000 * d / 1000, 1000 * d / 3000 + 80) # direct wave, then a refractor

var keys = newSeq[TraceKeys](96)
var numSamples = newSeq[int](96)
var samples = zeros[float32](96, ns)
var rng = initRand(3)
for i in 0 ..< keys.len:
  keys[i] = initTraceKeys()
  keys[i].srcX = 5000
  keys[i].srcY = 0
  keys[i].rcvX = 5000 + 25 * float64(i - 48) + (if i >= 48: 25 else: 0)
  keys[i].rcvY = 0
  keys[i].offset = keys[i].rcvX - keys[i].srcX
  keys[i].channel = float64(i + 1)
  keys[i].t0Ms = 0
  keys[i].intervalUs = dtMs * 1000
  keys[i].status = tsLive
  numSamples[i] = ns
  for j in 0 ..< ns:
    let tau = (float64(j) * dtMs - breakMs(keys[i].offset)) / 1000
    let onset = if tau >= 0: sin(2 * PI * 30 * tau) * exp(-tau * 1000 / 30) else: 0.0
    samples[i, j] = float32(onset + rng.gauss(0, 0.02))
# Two receivers' headers trade places, five stations apart: the recorded
# traces stay where they were.
swap(keys[70].rcvX, keys[75].rcvX)
swap(keys[70].offset, keys[75].offset)
let meta = initChunkMeta(rowsOf(keys, numSamples), dtMs)

let plan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: pmCoppens), dtMs, ns)
var ws = initWorkspace()
ws.reserve(plan.workspaceSize)
var picks = newSeq[FirstBreakPick](meta.len)
plan.pickInto(samples, meta, picks, ws)

var fit: ShotFit                        # its seqs are resized and reused per shot
fitShot(samples, meta, picks, ShotFitParams(), fit)
var suspect: seq[int]
for row, bad in fit.suspect:
  if bad: suspect.add row
doAssert suspect == @[70, 75]
doAssert abs(fit.v1 - 1000) < 50 and abs(fit.v2 - 3000) < 150
doAssert abs(fit.asymmetryMs) < 2
```

What a swap must exceed to be found: about `Δx / v` against the model (`maxResidualMs`,
12 ms by default) or against the neighbours' lags (`lagToleranceMs`, 8 ms). An
adjacent-channel swap on a fast refractor is below both; lower the thresholds for clean
data and short groups. Pass each receiver line of a 3D shot separately. `fitShot` keeps
its scratch in the `ShotFit`: reuse one for shot after shot and a call allocates only a
few times, for its sorts, whatever the number of traces.

## A trimmed model of the picks

Use `fitBreakLine(meta, picks, mask)` to fit one record's first breaks in ms
against absolute header offsets. The mask selects the traces whose picks can
influence the fit. Exclude dead and failed rows. A doubtful pick has confidence 0
and does not count: call `chooseByLine` first ([First breaks](#first-breaks)).
The result gives the trimmed picks and the fitted line. Use `trimmed.trusted` to check for a usable model.
A single segment has `v2 = NaN` and `crossover = Inf`.

`trimmedModel` starts from the closer half of the confident picks to a robust
straight line and keeps picks within `max(12 ms, 3 σ)` of the fit, for up to
five rounds. A start that drops the first segment can be retried. The fitted
bend needs at least fifteen retained picks past the crossover. To keep the
bend, either the robust residual sigma drops below 0.9 of the straight line's
by at least 0.5 ms, or at least fifteen more confident picks fall within the
bend's trim cutoff and the bend's sigma is at most `BendSigmaShare` (1.1)
times the straight line's. The support count includes confident picks the
trim dropped. Use `trimmedModel` directly to supply a different fit.

`fillGaps(times, maxGap = 5)` fills missing times by linear interpolation
between the nearest finite time on each side. Both neighbours must be within
`maxGap` positions. It returns the `times` and the number of positions `filled`.
Positions without two neighbours in range stay NaN. A limit of zero disables
filling. A negative limit raises `ValueError`.

## Signal-to-noise ratios

`qc/snr` measures the SNR two ways, in dB. Per trace, `windowSnrInto` compares the mean
power in a signal window with that in a noise window, at fixed times or relative to a
pick or an LMO guide: `seRatio` is the classic energy ratio (noise alone gives 0 dB, the
first-break confidence uses it), `seExcess` subtracts the noise power and estimates the
true signal over noise. Per gather, `coherenceSnrInto` estimates the SNR versus time from
how alike the flattened (NMO- or LMO-corrected) traces are: the mean trace is the signal,
the residuals the noise. An estimate of no signal returns the floor (`floorDb`, −40 dB by
default); NaN means it could not be measured (a dead row, an empty window).

```nim
import std/[math, random]
import parseSEG, processSEG

const dtMs = 2.0
const ns = 500
proc breakMs(offset: float64): float64 = 40 + 1000 * abs(offset) / 2500

var keys = newSeq[TraceKeys](60)
var numSamples = newSeq[int](60)
var samples = zeros[float32](60, ns)
var rng = initRand(11)
for i in 0 ..< keys.len:
  keys[i] = initTraceKeys()
  keys[i].offset = 20 * float64(i + 1)
  keys[i].t0Ms = 0
  keys[i].intervalUs = dtMs * 1000
  keys[i].status = tsLive
  numSamples[i] = ns
  for j in 0 ..< ns:                    # a 25 Hz Ricker on the LMO line, in noise
    let tau = (float64(j) * dtMs - breakMs(keys[i].offset)) / 1000
    let a = (PI * 25 * tau) ^ 2
    samples[i, j] = float32((1 - 2 * a) * exp(-a) + rng.gauss(0, 0.1))
keys[7].status = tsDead
let meta = initChunkMeta(rowsOf(keys, numSamples), dtMs)

# Per trace: ±20 ms around the guide over 100 .. 60 ms before it.
let guide = linearMoveout(velocity = 2500, t0Ms = 40)
let p = WindowSnrParams(signalStartMs: -20, signalEndMs: 20,
  noiseStartMs: -100, noiseEndMs: -60, estimator: seExcess)
var perTrace = newSeq[float64](meta.len)
windowSnrInto(samples, meta, p, guide, perTrace)
doAssert perTrace[7].isNaN              # not live
doAssert perTrace[30] > 5

# Per gather: flatten the event at 40 + 60 ms, then the SNR versus time.
var flat = samples.clone
flat.applyLmo(meta, velocity = 2500, biasMs = 60)
var ws = initWorkspace()
ws.reserve(coherenceSnrWorkspace(ns))
var perSample = newSeq[float64](ns)
coherenceSnrInto(flat, meta, windowMs = 20, perSample, ws)
doAssert perSample[50] > 5              # 100 ms: the flattened event
doAssert perSample[300] <= -10          # 600 ms: noise only
```

The windowed estimate needs long windows at low SNR (about 10⁵ samples per window for
±1 dB at −10 dB, 10³ at 0 dB); the coherence estimate pools traces, so a window of a few
hundred samples on 100 traces does the same. Coherence counts each row over its
`liveSpan`, so mutes and padding are not taken for signal or noise; residual moveout and
amplitude changes along the gather count as noise.

## Estimating a receiver position

Pass `fitStation` equal-length arrays in gather order. Use eastings and northings in metres,
pick times in milliseconds, and a `use` mask selecting picks from one arrival branch.
The fit uses fixed shot positions and one apparent velocity. On crossing lines it tests
several starts because mirrored receiver positions can fit the same arrivals.

To select the last branch, keep picks beyond the upper estimate of the last crossover
plus a bound on the receiver's position error. The shots still need enough azimuth
coverage to constrain both coordinates. If the suggested move exceeds that bound,
recompute offsets and the mask at the suggestion and fit again. Interpret the second
verdict and displacement relative to that suggestion. Measure the total move from the
original position to the final fit. Discard the suggestion if the second fit refuses.

The joint 95% ellipse reflects pick scatter for independent, approximately normal errors.
Systematic shot delays can resemble a position error. In the synthetic tests, a delay
gradient of 20 ms/km produced apparent moves of about 24–44 m with a receiver in place.
See the [receiver-fit tests](../../tests/tstationfit.nim) for the ring and square layouts.

The bend check can catch picks from two branches, even after the fit trims some of them.
With 200 picks on crossing lines and 4 ms noise, the mixed-branch test requires at least
147 of 150 fits to refuse for the setup it describes. A sparse gather or a few picks
before the crossover can hide the bend. See the
[API reference](../api.md#processsegqcstationfit) for the verdicts and reported evidence.
