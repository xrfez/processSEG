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
0 when an earlier onset stands before it (below). The default, `pmAuto`, selects `pmStaLta`
with no velocity guide, including when you give only a fixed search window. With a velocity
guide it selects `pmEnergyRatio`. Set `pickMethod` to choose a picker yourself, and read
`plan.params.pickMethod` to see what a compiled plan uses. The workspace holds the filtered copy.

### Pick a record without a velocity

Pick the whole record with STA/LTA. Fit the two-segment arrival line with `fitShot`, which
uses live picks with confidence at least 0.5 by default. Pick again within 60 ms of the
line on each trace. The second window is fixed about zero, so subtract the line's predicted
time from each row's `t0Ms` when picking and add it back to the result.

```nim
import std/math
import parseSEG, processSEG

proc pickTwoRounds(samples: Tensor[float32]; meta: ChunkMeta; picks: var seq[FirstBreakPick];
    fit: var ShotFit; ws: var Workspace) =
  let rows = rowBlock(samples)
  let first = initFirstBreakPlan(float32, FirstBreakParams(), meta.dtMs, rows.cols)
  ws.reserve(first.workspaceSize)
  picks.setLen(meta.len)
  first.pickInto(rows, meta, picks, ws)
  fitShot(meta, picks, ShotFitParams(), fit)
  if fit.v1 > 0 and fit.v1 < Inf:
    let window = FirstBreakParams(searchStartMs: -60, searchEndMs: 60)
    let second = initFirstBreakPlan(float32, window, meta.dtMs, rows.cols)
    ws.reserve(second.workspaceSize)
    for r, modelMs in fit.modelMs:
      let t0Ms = meta.sampleTimeMs(r, 0) - modelMs
      if abs(t0Ms) < Inf:
        picks[r] = second.pick(rows.row(r, meta.liveSamples(r, rows.cols)), ws, t0Ms = t0Ms)
        picks[r].timeMs += modelMs
```

The first picks stand when the fit has no finite positive velocity or a row has no usable
model time. `fit.used` is the number of picks the line rests on. The code follows a line
through very few picks, even three or four, and such a line can miss the arrival: in noisy
records it can then make the second picks worse than the first. When `fit.used` is small for
the record, compare both rounds on the overlay and keep the first picks where the line is
off. If the line misses a branch of the arrival or follows a later one, use the
first picks there and inspect the record. Check the overlay and `fit.residualMs` across
the offset range before trusting the line. Confidence measures the local SNR and is set
to zero when an earlier onset was found. Side lobes of a zero-phase wavelet ahead of the
pick can count as noise, so an unsure pick can be right. A coherent later arrival can still
pick with high confidence. On [Line 001](../proof.md#first-breaks-by-eye), STA/LTA alone
was right on 89.8 % of the hand-checked traces. Two rounds reached 92.5 %, with 3.8 % wrong and sure.

### Pick beside a velocity you know

Set `guideVelocity` in offset units per second and `guideT0Ms` in ms at zero offset. The
default window opens 50 ms before the guide and closes 100 ms after it. Leave room for
the guide's error plus one and a half `windowMs` before the arrival so the picker can
find an earlier onset. A straight line cannot follow a bent arrival.
On Line 001, a 2,400 m/s guide starting at 100 ms improved energy ratio picks from 51.5 %
to 74.1 % right. Starting at 0 ms gave 32.2 %, and 2,000 m/s from 60 ms gave 45.4 %.
Even the best straight lines missed the arrival by 83–102 ms somewhere on each checked
record. A fixed 50–1,500 ms window gave energy ratio 62.2 % right. Without a reliable
velocity, start with the two rounds above.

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
  onset, and the pick is then doubtful. Where nothing is returned, and with an event before the
  window, the pick on the later burst stays certain;
- with a band-pass and no search window, an arrival before a burst about 100 times stronger or
  more;
- a third arrival: `earlier` holds one onset, so of three arrivals of rising strength it need
  not be the first.

A right pick can lose its confidence to noise that looks like an onset: none of 200 lone
arrivals in a noise of 0.03 without a band-pass (at 2 ms; one or two at 4 ms), a few in 200
band-passed, with or without a search window.

**Choosing by the record's line.** `chooseByLine(meta, picks, earlier, mask, params)` fits a
line with the doubtful traces on their later times and one with them on their earlier times,
and gives each its time on the line it takes, if that lies within 12 ms of it
([the rule](../api.md#choosebyline)). A trace where the line has no time stays doubtful. Call it on
one record, after each `pickInto` with `earlier` and before `fitBreakLine`. Its `verdict` is
one of four:

- `lvNoDoubt`: no doubtful trace;
- `lvNoLine`: no line to go by. Judge the doubtful traces by eye;
- `lvLater` or `lvEarlier`: that line was taken. Check a record where many picks moved;
- `lvCompeting`: two good lines disagree and nothing changed. Look at the record; the user may
  call again with `prefer = plLater` or `plEarlier`. A trace that was given a time keeps it,
  whatever a later call prefers; a trace left doubtful may be judged by a later call.
  `lvNoDoubt` comes only when no doubtful trace is left. Keep a copy of `picks` and `earlier`
  from before the call, or pick again, to change or undo it. The library takes neither line by
  itself.

20 synthetic records of 120 traces per case (2 ms, no band-pass), confident picks wrong / right
in %, and the line's median error at the far trace:

| a burst 60 ms after the break | SNR alone | `chooseByLine` | with `plEarlier` |
|---|---|---|---|
| on 20 and 40 % of the traces | 20 / 80, 40 / 60 | 0 / 100 | 0 / 100 |
| on 60 % | 61 / 39, 61 ms | competing, 0 / 39 | 0 / 100, 2 ms |
| on the far half | 50 / 50, 61 ms | competing, 0 / 50 | 0 / 100, 2 ms |
| on all | 100 / 0, 61 ms | competing, 0 / 0 | 0 / 100, 2 ms |
| the direct wave behind a weak refraction | 72 / 28, 551 ms | competing, 3 / 28 | 3 / 97, 2 ms |
| noise before the breaks instead | 2 to 9 wrong | 2 to 9 wrong | up to 42 wrong |

It can be wrong, with confidence, when the noise lines up and only its line is good. In these
records, whose breaks lie on a perfect line, at 1, 2 and 4 ms, band-passed and not, it added
wrong picks only band-passed at 1 ms, up to 20 points. With breaks that scatter by 6 ms (sigma)
and noise lined up on half the traces, it also did band-passed at 2 and 4 ms, by 11 and 5
points. It can also be wrong when the user prefers the noise's line, and with a first arrival
near the noise (a tenth of it: up to 35 % wrong with a burst on all). A second call may judge
traces the first left; where lines compete the result can depend on the order of the rows.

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

**A weak first swing in a narrow guided window: keep `pmEnergyRatio`.** Where a weak first swing
is followed half a period later by a strong one, `pmCoppens` can take the strong swing, and
`pmStaLta` with a `windowMs` of 40 nearly always does, late by about half a period. Those
picks can look steadier from trace to trace than the energy ratio's; steadiness does not
show that a pick is on the first movement. Share of synthetic traces picked on the strong
swing (12 to 32 ms after the onset), for a first swing of 0.35 to 0.4 of the strong one and
20 ms before it, in a guided window of 40 ms either side with `windowMs` 40:

| noise (RMS), of the strong swing's amplitude before its decay | 5 % | 10 % |
|---|---|---|
| `pmEnergyRatio` | 0 to 1 % | 12 to 21 % |
| `pmCoppens` | 1 to 5 % | 58 to 70 % |
| `pmStaLta` | 99 % | 97 to 98 % |

With the default `windowMs` of 20 `pmStaLta` takes it less often: 4 to 17 % and 45 to 67 %.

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

### Cycle agreement along a receiver line

Call `checkCycles(samples, meta, picks, modelMs, order, mask, CycleParams(), dst)`
after picking and any `chooseByLine` call. Pass the samples used for picking, including
any smoothing. Use one receiver line from `stationLines` or list its rows in receiver
order. Use the same row mask as for `fitBreakLine`. A pick with confidence 0 can
contribute when it has a usable waveform. The check leaves every pick and confidence intact.

The check compares each pick's wave with a stack of its neighbours, each cut at its
own pick. The default reach is 15 places on either side. The default window spans 20 ms
before the pick and 60 ms from the pick forward, and the default search is within 45 ms
in either direction. Alignment searches at most half the period of the stack cut at
the picks, within that search limit. If the stack at the picks has no period, alignment
uses the full search limit, as the verdict search always does. Each check needs at least
eight usable neighbours to judge a pick. A dead or failed row, a missing pick, or a row
outside the order or mask gives `cvNone`. A window outside the live samples, a constant
window or one with non-finite samples gives `cvUnsure`.

Read `dst.verdict[row]` as agreement (`cvSame`), on another cycle than its neighbours
(`cvOther`), upside down (`cvOpposite`), or late but alike (`cvLate`). Above a reach of
five, “on another cycle” appears only when the wide check and a fresh check with five
places on either side both say so. An unconfirmed candidate reads “cannot judge”
(`cvUnsure`). A reach of five or less uses just one check. The wide check
supplies the period and the other verdicts. Two neighbours can step by up to 0.6 of a
period and both read `cvSame`. Upside down can mean a half-cycle difference
or reversed polarity. To see `cvLate`, pass a trusted
`fitBreakLine` model or your own model in ms. This verdict means the wave agrees within
0.3 of the stack's period of the pick, and the pick's model residual, less the lag at which
the wave agrees best, differs from the local median by more than that share. A real delay and a whole lost cycle look the same. Pass an empty model to omit
this comparison.

Each run lists the first and last places in `order` with the same `cvOther`, `cvOpposite`
or `cvLate` verdict. A masked row or missing pick between them does not end the run.
Reuse `dst` for the next line. It holds the verdicts for the latest call and the period
estimated from that line's stack. Repeated calls at the same block size reuse their buffers.
After a `ValueError` it holds no valid result; the next call resets it.

```nim
import std/math
import parseSEG, processSEG

const dtMs = 2.0
const ns = 200
var keys = newSeq[TraceKeys](48)        # two receiver lines, their stations interleaved
var numSamples = newSeq[int](48)
var line, point, breakMs = newSeq[float64](48)
var picks = newSeq[FirstBreakPick](48)  # from `pickInto`; made by hand here
var mask = newSeq[bool](48)
var samples = zeros[float32](48, ns)
for r in 0 ..< keys.len:
  keys[r] = initTraceKeys()
  keys[r].t0Ms = 0
  keys[r].intervalUs = dtMs * 1000
  keys[r].status = tsLive
  numSamples[r] = ns
  mask[r] = true
  line[r] = float64(1 + r mod 2)
  point[r] = float64(100 - r div 2)     # the last row is the first station
  breakMs[r] = 100 + 2 * float64(r div 2)
  for j in 0 ..< ns:
    let tau = (float64(j) * dtMs - breakMs[r]) / 1000
    if tau >= 0: samples[r, j] = float32(sin(2 * PI * 30 * tau) * exp(-tau * 1000 / 65))
  # four stations of line 2 are picked half a cycle late
  let ms = breakMs[r] + (if r in [21, 23, 25, 27]: 16.0 else: 0.0)
  picks[r] = FirstBreakPick(timeMs: ms, col: int(ms / dtMs), snrDb: 20, confidence: 1)
let meta = initChunkMeta(rowsOf(keys, numSamples), dtMs)

var dst: CycleCheck                     # reused line after line
var named: seq[int]
for order in stationLines(line, point, mask):
  checkCycles(samples, meta, picks, breakMs, order, mask, CycleParams(), dst)
  for run in dst.runs:
    for place in run.first .. run.last: # places in `order`, not rows
      let row = order[place]
      if dst.verdict[row] == run.verdict: named.add row # skips a masked row in the run
doAssert named == @[27, 25, 23, 21]     # in station order
```

On one public vibrator line, the check named 27 to 54% of the sure picks more than 12 ms
from the hand-set times and 15 to 24% of the other sure picks. The ranges span three kinds of
picks: energy ratio without a guide (54 and 24%), STA/LTA picked again near the fitted line
(27 and 15%), and STA/LTA with `chooseByLine` (39 and 15%).
About eight or more picks that jump together can read “cannot judge”, as can jumps
at the end of a line or beside dead traces. Most picks may be late together, and half a
line on another cycle can escape the check. “On another cycle” describes a pick's
agreement with its neighbours: a named pick can be the one that agrees with the arrival.
Where a stronger arrival closes in on the first,
hand-aligned picks can still be named, with `pmCoppens` more often than with
`pmEnergyRatio`. Where about half the picks are on each cycle, the half named can be the
earlier one. Where the breaks step by nearly the half width of a guided search window
(`beforeMs`, `afterMs`), the window's edge cuts the picks at the step, and right picks are
then named.

### Where two neighbours' picks jump and the wave does not

Use `waveSteps` for two marked traces or for a receiver line, shot gather or CMP
gather. Give the rows in the order you want them compared. Put `-1` at a gap or
line boundary so pairs stay within each segment. Dead, failed and masked rows
are skipped. Each row has `places` result slots for later neighbours, with
`soNone` for unused slots or unavailable model windows.

The windows are cut about each row's model time. `soStep` gives the difference
in wave arrival times after subtracting each trace's own model time. `soOpposite`
means the waves fit upside down. `soUnsure` covers weak or ambiguous fits and
peaks at the search edge, so a step must be at least one sample smaller than
`maxStepMs`. It also covers a later trace whose samples do not reach `maxStepMs`
past both ends of its window. Pass whole traces, not the samples of a zoomed view.
Similar noise can also give a step.
Steps are for neighbours. On the measured line, adding them up along a run ended
after a median of four places and the sums departed from the hand-set times.

Pass the results to `stepJumps`, with the same `modelMs`, for a list sorted by
decreasing jump magnitude. After a new model fit, measure the steps again first. Both
picks must meet the confidence threshold, and the jump must be over `minJumpMs`
(12 ms by default). A jump flags the pair and leaves
the choice of which pick to move to the user. For a positive jump, a viewer can
offer to move the second pick earlier or the first pick later by the indicated
amount. A negative jump reverses the offers. With adjacent pairs, a run of picks
late together shows only at its ends.

```nim
import parseSEG, processSEG
import processSEG/qc/breakstep

const dt = 2.0
const cols = 180
let modelMs = [140.0, 150.0]
var keys = [initTraceKeys(), initTraceKeys()]
var samples = zeros[float32](2, cols)
let b = rowBlock(samples)
for r in 0..1:
  keys[r].t0Ms = 0
  keys[r].intervalUs = dt * 1000
  keys[r].status = tsLive
  b.row(r).addRicker(dt, modelMs[r] + 6.0 * float64(r), 18)
let counts = [cols, cols]
let meta = initChunkMeta(rowsOf(keys, counts), dt)
let picks = [FirstBreakPick(timeMs: 140, confidence: 0.9),
             FirstBreakPick(timeMs: 176, confidence: 0.9)]
var steps: seq[WaveStep]
waveSteps(b, meta, modelMs, [0, 1], [true, true], WaveStepParams(places: 1), steps)
doAssert steps[0].outcome == soStep and steps[0].stepMs == 6
var jumps: seq[StepJump]
stepJumps(picks, modelMs, steps, dst = jumps)
doAssert jumps.len == 1 and jumps[0].jumpMs == 20
```

Pairs that cannot be judged are not listed, so a short list does not show that the
picks agree with the waves. On one public vibrator line (12 records with hand-set times),
23 to 32% of the jumps between sure picks were listed, and 51 to 78% of the listed pairs
were jumps, over three ways of picking. Of the neighbours with sure picks, 19 to 26% could
not be judged.

### Carry one pick along the line

`carryPicks` finds the wave you picked on the other traces of a line. Each trace is compared
with the picked trace itself. Put NaN in `givenMs` where there is no pick and `-1` in `order`
at gaps. `modelMs` takes one expected time per trace, such as `modelMs` of a `fitShot` result.
With no model, fewer traces get a time and `firstStepMs` must exceed the first step.

**The window must end on the peak of the wave's first big swing or up to 10 ms after it.** A
small swing ahead of the big one does not count. Pick on the first movement: use the defaults.
On the peak: `afterMs: 10`. A longer wave needs more: 25 for one of 40 ms picked on its
first movement. Wider spacing needs a larger reach, `maxStepMs`.

```nim
import parseSEG, processSEG

func carryEnd(carried: openArray[CarriedPick]; order: openArray[int]; pick, dir: int;
    p: CarryParams): tuple[at, last: int; stopped: bool] =
  ## For a single-pick call with `coGiven` at place `pick`, report the last place visited,
  ## the last with a time and whether skips stopped the carry towards `dir` (-1 or 1).
  result = (at: pick, last: pick, stopped: false)
  var i = pick + dir
  while i in 0..order.high and order[i] != -1 and carried[order[i]].outcome != coNone:
    result.at = i
    if carried[order[i]].outcome == coCarried: result.last = i
    i += dir
  result.stopped = abs(result.at - result.last) > p.maxSkipped

var keys: array[6, TraceKeys]
var samples = zeros[float32](6, 180)
for row, key in keys.mpairs:
  key = initTraceKeys()
  (key.t0Ms, key.intervalUs, key.status) = (0.0, 2000.0, tsLive)
  # The wave turns upside down from the fourth trace on.
  rowBlock(samples).row(row).addRicker(2, 140 + 4 * row.float64, 30,
    amp = if row < 3: 1.0 else: -1.0)
let meta = initChunkMeta(rowsOf(keys, [180, 180, 180, 180, 180, 180]), 2)
let order = [0, 1, 2, 3, 4, 5]
var carried: seq[CarriedPick]
var runs: seq[CarryRun]
let p = CarryParams(afterMs: 10, maxSkipped: 1) # the pick is on the peak
carryPicks(rowBlock(samples), meta, [140.0, NaN, NaN, NaN, NaN, NaN],
  [140.0, 144, 148, 152, 156, 160], order, [true, true, true, true, true, true], p,
  carried, runs)
let ended = carryEnd(carried, order, 0, 1, p)
doAssert ended.stopped and ended.last == 2 # ask for the next pick at order[3]
```

A carry can also end at the order boundary, a gap or `places`. With several picks, scan
`order` for stretches of more than `maxSkipped` places without a time and ask for a pick
there. Where carries meet, the trace keeps the nearer time and shows the other in `otherMs`.
The run gives `disagreeMs`.
`coOpposite` is alike upside down, `coDead` unusable, `coNone` unreached and `coUnlike`
unjudged. Below `minLikeness` the fit is weak. At or above it the fit was at the search's
edge, where a larger `maxStepMs` may help.

Measured on 12 hand-timed records of a
[public vibrator line](https://zenodo.org/records/25550039) (25 m, 2 ms, 20 to 24 ms period):
the share of traces with a time 10 and 20 places from the pick. The first row's picks sit on
the zero crossing ahead of the peak. Ranges are two sets of starting places, and 75 m is the
same line thinned. Every run had the shot's model. The defaults were chosen on this one
line and may not fit a line with much wider spacing or a longer wave.

| Pick and window (ms before + after) | 25 m, reach 20 | 75 m, reach 10 | 75 m, reach 20 |
|---|---|---|---|
| First movement, 20 + 20 (defaults) | 75%, 74–79% | 42–52%, 25–33% | 62–78%, 48–67% |
| Peak, 30 + 10 | 75–78%, 75–81% | 43–54%, 23–35% | 62–78%, 47–70% |
| Peak, 30 + 20 | 64–65%, 49–55% | | |

Likeness ranks the matches. For the defaults and the first ten places:

| Likeness | Within 6 ms of the zero crossing | More than 12 ms from it |
|---|---:|---:|
| 0.90 and above | 88.8–91.6% | 1.3–2.8% |
| 0.80 to below 0.90 | 72.1–78.3% | 8.8–8.9% |
| 0.75 to below 0.80 | 58.9–72.2% | 3.1–24.7% |

A zero crossing is itself uncertain by some ms. Against the steps between hand-timed peaks,
96–97%, 84–87% and 66–88% of the same times lie within 6 ms.

Known weakness: a pick on the next peak can slide back to the first peak on some traces.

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
The fit uses picks with confidence at least 0.5. `trimmed.minConfidence` is the cutoff of the
returned line. NaN means no trusted line.

The line follows the picks' place on the wavelet, not the onset. The velocity holds, but the
intercept and every model time carry the picker's lag. On synthetic correlated sweeps the lines
lay a median of 14 to 16 ms after the nominal start with STA/LTA, and 6 to 7 ms with the energy
ratio.

On clean correlated sweep records right picks are often unsure, because side lobes ahead of
them count as noise, and the record gets no line. If you know that the records are clean, ask for
a second fit with `fitBreakLine(meta, picks, mask, retryFrom = 0.25)`. Where 0.5 gives no trusted
line, it fits the picks from 0.25 (9.5 dB with the default `FirstBreakParams`) and takes that
line if it is trusted and keeps more than half the traces the mask selects. On 480 clean
synthetic records, picked with two STA/LTA settings, 558 of 960 fits then gave a right line
instead of 312.

Do not ask for it where a later arrival may be stronger than the first. The second line can lie
on that arrival, and nothing in the result says so:

- On synthetic spreads of 12 to 48 traces with a reflection 2 to 4 times the first arrival, 529 of
  the 1,565 STA/LTA fits without a line at 0.5 got one on the reflection.
- A second look within 60 ms of the lines raised the wrong and sure picks from 7,290 to 13,724 of
  48,384.
- The share of traces kept does not tell: its median is 0.83 for right and for wrong lines. The
  majority only keeps out lines through noise.

A line at 0.5 can lie on such an arrival too: 163 of 1,728 fits with STA/LTA, 278 of 864 with
the energy ratio. Check the line on the overlay.
Display each pick with its original confidence and SNR. The second fit is only in `fitBreakLine`.
`chooseByLine` uses 0.5 and the two-round workflow above uses `fitShot`.

`trimmed.trusted` concerns the picks the fit kept. Require a finite model time at each row
before using it. The time is NaN at offsets before the first pick the line kept, and in
500 m bands where it dropped most confident picks. A slow layer near the shot whose picks
the line does not hold gets no time. Search a row without a time without the window beside
the line. Between and beyond the picks kept, the times are the line's.
A single segment has `v2 = NaN` and `crossover = Inf`.

`trimmedModel` starts from the closer half of the confident picks to a robust
straight line and keeps picks within `max(12 ms, 3 σ)` of the fit, for up to
five rounds. When that drops most confident picks within 500 m, it starts once
more from all confident picks, and takes that trim if it holds more of the
spread. Else a start that dropped the first segment can be retried. The fitted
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
