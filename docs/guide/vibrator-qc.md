# Vibrator QC: the signatures of a wireline test

At start-up and during a survey, each vibrator's signals are recorded on a wireline record:
per unit a **reference** (the pilot it is driven with), its **ground force** (GF), and the
accelerations of its **reaction mass** (M) and **baseplate** (B). The plots of a vibrator
QC compare them with the reference: their spectra, their correlation with it, their phase
and force against sweep time, their harmonic distortion, one unit against another, and,
as an option, limits. processSEG computes what those plots show, values and their axes,
into the caller's buffers; drawing is the viewer's.

| Plot | Call | Axis |
|---|---|---|
| Signal | the rows; `UnitSignature.weightedSum` (GF from M and B) | `sampleTimeMs` |
| Spectrum: amplitude, phase | `SpectrumPlan.amplitudeInto`; against the reference: the correlation's `lagSpectrumInto` | `binHz` |
| Correlation: raw, envelope | `cp.crossCorrelateInto(x, reference, lags, envelope, ws)` | `cp.lagMs(i)` |
| Correlation: spectrum, phase | `cp.lagSpectrumInto(lags, amp, phaseDeg, ws)` | `cp.binHz(k)` |
| QC: phase, fundamental force, peak force, frequency | `track.phaseDeg`, `track.amplitude[0]`, `track.peak`, `track.frequencyHz` and `track.referenceHz`; dim the points where `UnitSignature.judged[m]` is false | `track.timeMs` |
| Distortion: each harmonic, THD | `track.distortionInto(k, dst)`, `track.thdPct` (the harmonics it counts: `track.thdCount`) | `track.timeMs` |
| Distortion: time-variant spectrum | `sg.spectrogramInto(x, amp, ws)` (then `toDbInto`) | `sg.frameCol(i)`, `sg.binHz(k)` |
| Comparison against time | `compareTracksInto(a, b, phaseDeg, ratioDb)` | `track.timeMs` |
| Comparison against frequency | `cp.compareInto(a, b, ratioDb, phaseDeg, ws)` | `cp.binHz(k)` |
| Limits (optional) | `limitFlagsInto`, `summarize`; `UnitSignature.flags`, `.summaries`, `.judged`, `.reversed` | `track.timeMs` |
| Everything of a record | `tp.analyzeVibrators(samples, meta, units, limits, results, ws)` | |

## Roles and units

The caller says which row is which: a `VibUnit` holds each role's row (−1: none), and the
library never takes a role from a row's position. `vibUnitsInOrder(count)` builds the usual
layout, each unit's channels in the order Ref, GF, M, B (another `order` can be given), for
the caller to pass or edit.

Rows are taken in the unit the caller says they are in (`VibUnit.units`, `auRecorded` by
default; a calibrated row's from `resolveInto`, [calibration](calibration.md)). A role's
`Sensitivity` takes a row in volts on to its quantity: M and B in V/g or V/(m/s²) to m/s²,
the ground-force channel in V/N, V/kN or V/lbf to N. Nothing in the analysis depends on a
row's trace status, but a calibration does: it takes auxiliary rows to volts only, and
gives the others the seismic rules' factors (a catch-all geophone rule makes a ground-force
channel m/s, and its role's sensitivity is then refused). Wireline channels may be marked
either way, so calibrate a vibrator record to volts, every row alike: the same rules with
`target = ctVolts` (`var c = cal; c.target = ctVolts; initCalibrationPlan(c)`), then the
roles' sensitivities. (A row the file's headers say is already physical, a SEG-D Rev 3
channel set in newtons, cannot be taken to volts: calibrate such a record to physical units,
and give that role no sensitivity.)

The ground force generated from M and B is the weighted sum `Mr·a_M + Mb·a_B`, with the
reaction mass and the baseplate mass entered with their unit (`mass(2450, muKilogram)`,
`mass(5400, muPound)`): in newtons when both accelerations are in m/s². M and B must be in
one unit (after their sensitivities): a sum of m/s² and a recorded value is refused.

## Polarity

A ground-force channel is often at 180° to the reference ("this changes system to
system"), and an accelerometer can be wired either way. Each role has a polarity,
`VibUnit.polarity`, applied before every measure:

- `poAsRecorded` (the default) and `poReversed` (the row times −1), for any role;
- `poAutomatic`: reversed when the signal's mean phase to the reference, over the judged
  part of the sweep, is beyond ±90° (the circular mean weighted by the fundamental,
  `TrackSummary.meanPhaseDeg`). For the **ground force**, from its own phase. **M and B are
  never decided apart**: the baseplate moves against the mass, so it sits near 180° from it
  by physics, and deciding each from its own phase would turn the weighted sum into a
  difference. They take one polarity, from the phase of the ground force generated from
  them, and reverse together (both `poAutomatic`, which needs both rows and both masses).
  The **reference** is the phase origin: as recorded or reversed only.

The polarity used is reported: `UnitSignature.reversed` (the signals reversed, given or
decided; `vsWeightedSum` with M and B) and `TrackSummary.reversed`. A ground force at +100°
is "reversed" to −80° too: automatic corrects wiring, and a phase that far off still fails
its limits, so check the summary. The decision is only as sure as the mean phase is far from
±90°: after it, `TrackSummary.meanPhaseDeg` is within ±90°, and near ±90° (a unit whose
phase drifts there, or reverses part way through the sweep) it can go either way from one
sweep to the next. Show it as doubtful there; and once a system's polarity is known, give it
(`poAsRecorded` or `poReversed`) rather than deciding it per record. For a track alone,
`reversePolarity(track)` turns its phases by 180° (the other measures of a signal times −1
are its own) and `automaticPolarity(track, limits)` decides. The per-plot calls
(correlation, lag spectrum, comparison, spectrogram) take rows: reverse the viewer's copies
of the rows in `UnitSignature.reversed` (`reversePolarity` on the row) before them.
`UnitSignature.weightedSum` is no row: it is made from M and B in their polarity (and
negated when they were reversed automatically), so it is used as it is.

```nim
import std/math
import parseSEG, processSEG

# A ground force recorded at 180° + 4° to its pilot: as recorded it reads −176°,
# automatic reads +4° and says it reversed it.
let spec = linearSweep(10, 60, 2000, 1, initSweepTaper(200, 200))
let n = spec.sweepLen + 500
var keys = newSeq[TraceKeys](2)
var counts = newSeq[int](2)
var data = zeros[float64](2, n)
let pilot = spec.sweepSamples(float64)
let gf = linearSweep(10, 60, 2000, 1, initSweepTaper(200, 200), startPhaseDeg = 184,
  amplitude = 4e4).sweepSamples(float64)
for r in 0 ..< 2:
  keys[r] = initTraceKeys()
  keys[r].t0Ms = 0
  counts[r] = n
for j in 0 ..< pilot.len:
  data[0, j] = pilot[j]
  data[1, j] = gf[j]
let meta = initChunkMeta(rowsOf(keys, counts), dtMs = 1)
var unit = initVibUnit(0, groundForce = 1)
unit.units[vsGroundForce] = auForce
unit.polarity[vsGroundForce] = poAutomatic
let tp = initSweepTrackPlan(float64, TrackParams(), dtMs = 1, samples = n)
var ws = initWorkspace()
ws.reserve(vibratorWorkspace(tp))
var results: seq[UnitSignature[float64]]
tp.analyzeVibrators(data, meta, [unit], VibLimits(phaseDeg: 5), results, ws)
let s = results[0].summaries[vsGroundForce]
doAssert vsGroundForce in results[0].reversed and s.reversed
doAssert abs(s.meanPhaseDeg - 4) < 0.05 and s.failed == {}   # within the 5° limit
doAssert abs(results[0].tracks[vsGroundForce].phaseDeg[100] - 4) < 0.05
```

## Everything at once

`analyzeVibrators` takes a record's rows and the units, prepares each unit's reference,
tracks each of its signals and the generated force against it, and summarizes them, into
one `UnitSignature` per unit. The results are sized on the first call and refilled after,
without allocating.

```nim
import std/[complex, math]
import parseSEG, processSEG

# One unit, its channels in the usual order: Ref, GF, M, B. A 2 s sweep at 1 ms.
let spec = linearSweep(10, 60, 2000, 1, initSweepTaper(200, 200))
let n = spec.sweepLen + 500
proc sweep(amp, phaseDeg: float64): seq[float64] =
  result = linearSweep(10, 60, 2000, 1, initSweepTaper(200, 200), startPhaseDeg = phaseDeg,
    amplitude = amp).sweepSamples(float64)
  result.setLen(n)
let mr = mass(2450, muKilogram)
let mb = mass(1180, muKilogram)
let aM = sweep(20, 5)       # m/s²: the mass leads the pilot by 5°
let aB = sweep(15, -175)    # the baseplate moves against it
var force = newSeq[float64](n)
groundForceInto(aM, aB, mr, mb, force)

# The channels as recorded: volts, with the sensors' and the controller's scales.
let (sGf, sM, sB) = (sensitivity(0.25, suVPerKN), sensitivity(0.1, suVPerG),
  sensitivity(0.1, suVPerG))
var keys = newSeq[TraceKeys](4)
var counts = newSeq[int](4)
var data = zeros[float64](4, n)
for r in 0 ..< 4:
  keys[r] = initTraceKeys()
  keys[r].status = tsAuxiliary
  keys[r].t0Ms = 0
  counts[r] = n
let pilot = sweep(1, 0)
for j in 0 ..< n:
  data[0, j] = pilot[j]
  data[1, j] = force[j] * sGf.voltsPerUnit
  data[2, j] = aM[j] * sM.voltsPerUnit
  data[3, j] = aB[j] * sB.voltsPerUnit
let meta = initChunkMeta(rowsOf(keys, counts), dtMs = 1)

var units = vibUnitsInOrder(1, reactionMass = mr, baseplateMass = mb)
for (role, s) in [(vsGroundForce, sGf), (vsMass, sM), (vsBaseplate, sB)]:
  units[0].units[role] = auVolt
  units[0].sensitivity[role] = s

let tp = initSweepTrackPlan(float64, TrackParams(), dtMs = 1, samples = n)
var ws = initWorkspace()
ws.reserve(vibratorWorkspace(tp))
var results: seq[UnitSignature[float64]]
let limits = VibLimits(phaseDeg: 3) # judged without the tapers (by default)
tp.analyzeVibrators(data, meta, units, limits, results, ws)

# The ground force's fundamental: 2450 kg × 20 m/s² ∠5° + 1180 kg × 15 m/s² ∠−175°.
let want = 2450.0 * 20 * exp(complex(0.0, degToRad(5.0))) +
  1180.0 * 15 * exp(complex(0.0, degToRad(-175.0)))
let u = results[0]
let gf = u.tracks[vsGroundForce]
let m = 100                                   # the point at 1000 ms
doAssert gf.timeMs[m] == 1000 and u.units[vsGroundForce] == auForce
doAssert abs(gf.amplitude[0][m] - abs(want)) < 1e-3 * abs(want)   # N
doAssert abs(gf.phaseDeg[m] - radToDeg(phase(want))) < 0.05      # 5.0°
doAssert abs(gf.referenceHz[m] - spec.frequencyAt(1000)) < 0.05
# The force from M and B is the recorded one, and over the 3° limit.
doAssert abs(u.tracks[vsWeightedSum].amplitude[0][m] - gf.amplitude[0][m]) < 1e-6 * abs(want)
doAssert lkPhase in u.summaries[vsGroundForce].failed and lkPhase in u.flags[vsGroundForce][m]
doAssert u.summaries[vsMass].failed == {}     # M and B have no limits
# The judged part: the sweep less its tapers (200 ms each), from the pilot's envelope.
doAssert u.judged[m] and not u.judged[10] and not u.judged[195]
```

## Against sweep time

A `SweepTrackPlan` measures one signal against one reference at points every `stepMs`
(10 ms) along the sweep. The reference's phase ψ comes from its own analytic signal, so any
sweep law (linear, dB/octave, exponential, a table, a recorded pilot) is handled the same
way. At each point, harmonic `k`'s amplitude and phase are a Fourier coefficient over a
whole number of periods of the reference with a cos⁴ weight in phase: over whole periods it
is orthogonal to every other harmonic and to DC, whatever the law, which is what a vibrator
controller's tracking filter does.

**The window** is `cycles` (4) periods of the reference, but never shorter than
`minWindowMs` (100 ms): where 4 periods are shorter, it is the smallest **even** number of
periods that reaches it (4 up to 40 Hz, 6 to 60 Hz, 8 to 80 Hz, 10 to 100 Hz). Whole periods
keep the harmonics apart; the minimum time keeps the curves steady at high frequency, where
4 periods are a few tens of ms (on white noise the phase's scatter falls by √(C/4): 1.41 times
at 80 Hz); an even count lets nothing of a subharmonic at f/2 or 3f/2 (a decoupling plate)
into the fundamental, where 4 periods let in 1/6 of it and 5 or 7 periods 4 %. A step in
phase takes about 0.36 of a window to show (35 ms at 100 ms). `reference.cyclesAt(point)`
gives the window's periods at a point; `minWindowMs = 0` keeps `cycles` everywhere.

The measures, one value per point, NaN where not measured (outside the sweep, within half a
window of its ends, a harmonic above `maxHarmonicFraction` of Nyquist, the fundamental above
`maxFundamentalFraction`: 0.8 of both by default, so at 2 ms a 220 Hz sweep is measured to 200
Hz; `track.fundamentalCut` and `track.lastFundamentalMs` say so, and tell it from the signal
ending):

- `phaseDeg`: the fundamental's phase minus the reference's, degrees in (−180, 180],
  positive when the signal leads (the reference delayed by τ reads −360·f·τ);
- `amplitude[k − 1]`: harmonic k's peak amplitude; `amplitude[0]` of a ground force is the
  **fundamental force**;
- `thdPct`: total harmonic distortion, `100·√(Σ_{k≥2} A_k²)/A_1` (`thdFundamental`, the
  default) or over `√(Σ_{k≥1} A_k²)` (`thdTotal`, under 100 %), over harmonics 2 to
  `harmonics` (5): all of them by default (`thFixed`: NaN where one is past the harmonic
  limit, so THD means the same all along the sweep), or those that fit below it
  (`thAllThatFit`: THD steps down where one leaves the band); `thdCount` gives the harmonics
  summed at each point; `distortionInto(k, dst)`: one harmonic's `100·A_k/A_1`. **THD in
  the sweep's band:** `TrackParams(harmonicBandHz: topHz)` sums the harmonics with
  `k·f ≤ topHz` instead (`f` the reference's frequency at the point; up to the 16th,
  `harmonics` ignored): what a vibrator controller reports as distortion, with the sweep's
  top frequency as the edge (give it from the sweep's design; `harmonicBandAuto: true` takes the
  estimate `topFrequencyHz` in one pass and `track.bandHz` reports it, but it is a suggestion to
  confirm: see integration.md for where it is wrong; `largestChordHz` is a lower bound of it; 220 Hz sweep: up to H14 from 15 Hz). It is 0 where no
  harmonic is in band (above half the edge), and NaN where some are and none could be
  measured (past the harmonic limit; all that fit: the measured ones are summed);
- `peak`: the largest |s| within one period, harmonics and noise included, of the
  band-limited signal (the **peak force**, against the hold-down weight), within 3e-4 for a
  fundamental up to 0.8 of Nyquist;
- `referenceHz` and `frequencyHz`: the reference's instantaneous frequency (the sweep law
  as it was driven) and the signal fundamental's.

```nim
import std/math
import processSEG

# A ground force 3° ahead of its pilot, with a 2nd harmonic of 8 % and a 3rd of 3 %;
# a second unit 4 ms late. An exponential sweep at 1 ms.
let spec = exponentialSweep(8, 64, 3000, 1, initSweepTaper(250, 250))
let n = spec.sweepLen
let pilot = spec.sweepSamples(float64)
proc signal(delayMs: float64): seq[float64] =
  result = newSeq[float64](n)
  for j in 0 ..< n:
    let t = float64(j) - delayMs
    if t < 0: continue
    let w = (if t < 250: taperWeight(tpCos2, t / 250) elif t > 2750:
      taperWeight(tpCos2, (3000 - t) / 250) else: 1.0)
    let p = spec.phaseAt(t)
    result[j] = w * (sin(p + degToRad(3.0)) + 0.08 * sin(2 * p) + 0.03 * sin(3 * p))

let tp = initSweepTrackPlan(float64, TrackParams(harmonics: 3), dtMs = 1, samples = n)
var ws = initWorkspace()
ws.reserve(tp.workspaceSize)
var reference = initSweepReference(tp)
var a = initSweepTrack(tp)
var b = initSweepTrack(tp)
tp.referenceInto(pilot, reference, ws)    # once per reference
tp.trackInto(signal(0), reference, a, ws)
tp.trackInto(signal(4), reference, b, ws)

let m = 150                               # 1500 ms
let f = spec.frequencyAt(1500)
doAssert abs(a.phaseDeg[m] - 3) < 0.05 and abs(a.amplitude[0][m] - 1) < 1e-4
var hd2 = newSeq[float64](a.len)
a.distortionInto(2, hd2)
doAssert abs(hd2[m] - 8) < 0.02 and abs(a.thdPct[m] - 100 * sqrt(0.08^2 + 0.03^2)) < 0.02
doAssert abs(a.peak[m] - 0.99695) < 1e-3   # the waveform's largest |s| (the harmonics' phases)
# The second unit against the first: 360·f·4 ms behind.
var dPhase, dDb = newSeq[float64](a.len)
compareTracksInto(b, a, dPhase, dDb)
doAssert abs(wrapDeg(dPhase[m] + 360 * f * 0.004)) < 0.2 and abs(dDb[m]) < 1e-3
```

## Correlation with the reference

A `CrossCorrelationPlan` correlates a signal with its reference over the lags within
`maxLagMs` of zero (`c(m) = Σ s[j + m]·r[j]`: a delay τ peaks at +τ), as a correlation
coefficient by default (`cnCoefficient`: 1 for the reference's shape, whatever the units),
by the reference's energy (`cnReference`) or raw (`cnNone`). Its envelope peaks at the delay
whatever the phase. `lagSpectrumInto` gives the spectrum of the tapered lag window with the
phase measured from lag zero: the signal's phase relative to the reference against
frequency (a delay τ: −360·f·τ). `compareInto` compares two signals against frequency: the
ratio of their amplitude spectra in dB and the phase of one minus the other.

```nim
import std/math
import processSEG

let spec = linearSweep(10, 80, 3000, 1, initSweepTaper(200, 200))
let n = spec.sweepLen + 500
var pilot = spec.sweepSamples(float64)
pilot.setLen(n)
var late = newSeq[float64](n)    # the pilot 6 ms late, at 0.5 of its level
for j in 6 ..< n: late[j] = 0.5 * pilot[j - 6]

let cp = initCrossCorrelationPlan(float64, maxLagMs = 250, dtMs = 1, samples = n)
var ws = initWorkspace()
ws.reserve(cp.workspaceSize)
var lags, envelope = newSeq[float64](cp.lags)
cp.crossCorrelateInto(late, pilot, lags, envelope, ws)
var best = 0
for i in 0 ..< cp.lags:
  if lags[i] > lags[best]: best = i
doAssert cp.lagMs(best) == 6 and abs(lags[best] - 1) < 1e-6   # the shape is the pilot's

var amp, phaseDeg = newSeq[float64](cp.bins)
cp.lagSpectrumInto(lags, amp, phaseDeg, ws)
var ratioDb, dPhase = newSeq[float64](cp.bins)
cp.compareInto(late, pilot, ratioDb, dPhase, ws)
for k in 0 ..< cp.bins:
  let f = cp.binHz(k)
  if f > 20 and f < 70:
    doAssert abs(wrapDeg(phaseDeg[k] + 360 * f * 0.006)) < 0.5
    doAssert abs(ratioDb[k] - 20 * log10(0.5)) < 0.1
```

## Recorded sweep against its reference

Use `measureSweepMatch(reference, recorded, dtMs, ws)` after selecting equal-length
windows on the same sample grid. The function searches 2000 ms either way by default.
A positive delay means the recorded sweep starts later. Delays below 0.01 sample are
reported as zero. Read `outcome` first:

| `outcome` | What it means | What is set |
|---|---|---|
| `smMeasured` | The overlap was compared. | Everything (`phaseDeg` can still be NaN) |
| `smNoClearMatch` | The search finished and found no usable peak: the envelope's peak is at the edge of the search or below `NoClearMatch`. It is another sweep, or its delay is past the search. | `envelopePeak` |
| `smTooLittleOverlap` | The delay was found, but too few samples are left to compare. | Delay, `leftOut`, `envelopePeak` |
| `smNotFinite` | A NaN or infinite value on either side: on samples as recorded, tell the user that the recording holds a damaged sample. Calibrated samples can also hold an `unresolved` row, filled with NaN because it has no usable scale, so measure the samples as recorded, or look at the row's calibration first. | Nothing |
| `smSilent` | One side has zero amplitude, over the whole window or over the aligned overlap. | Nothing; for a silent overlap the delay, `leftOut` and `envelopePeak` |
| `smCannotJudge` | The input says nothing about the sweep, so do not report it as the wrong one: fewer than eight samples, or amplitudes too small or too large for the float32 correlation or RMS match. | Nothing; for an unreadable overlap the delay, `leftOut` and `envelopePeak` |

A NaN or infinite sample is reported before every other outcome. Input that cannot be
judged is reported before a silent side.

The shift is applied with a Kaiser-windowed sinc. The comparison leaves out the samples
shifted in at the edge, rounding that count up. By default at least half the samples must
remain.

With `smMeasured`, `differencePct` is the RMS of the aligned difference divided by the
reference's RMS, as a percentage. The amplitudes are RMS-matched with their original
polarity. `reversed` is set when the signed peak of the unscaled overlap,
`correlationPeak`, is at or below `SweepReversedPeak` (−0.99). Noise can keep a reversed
sweep above that limit: its peak is still negative and its difference near 200 %.
`phaseDeg` averages the absolute unwrapped phase difference over bins within 60 dB of
each side's spectral peak. It is NaN when no bin qualifies. Noise can make `phaseDeg`
exceed 180, because one bad bin moves every unwrapped phase after it; do not show such a
value as a phase difference. Choose acceptance limits for delay and difference in the
calling application.

Each call builds up to three FFT plans and allocates its buffers. Only the workspace is
reused from one call to the next.

## Time-variant spectrum

`SpectrogramPlan` is a short-time Fourier transform: Hann frames of `windowLen` samples
centred every `hop` samples, scaled so that a sinusoid of amplitude A on a bin reads A (also
in the frames the trace's ends cut). A frame of W ms resolves about 2/W kHz: 256 ms at 1 ms
separates lines 7.8 Hz apart. A sweep shows as a line along its law, its harmonics as the
lines at twice, three times that frequency: overlay `k·track.referenceHz`.

```nim
import std/math
import processSEG

let spec = linearSweep(10, 90, 4000, 1, initSweepTaper(200, 200))
let x = spec.sweepSamples(float64)
let sg = initSpectrogramPlan(float64, windowLen = 255, hop = 20, dtMs = 1, samples = x.len)
var ws = initWorkspace()
ws.reserve(sg.workspaceSize)
var amp = newSeq[float64](sg.frames * sg.bins)
sg.spectrogramInto(x, amp, ws)              # frame i, bin k: amp[i·bins + k]
let i = 100                                 # the frame at column 2000
var best = 0
for k in 0 ..< sg.bins:
  if amp[i * sg.bins + k] > amp[i * sg.bins + best]: best = k
doAssert sg.frameCol(i) == 2000
doAssert abs(sg.binHz(best) - spec.frequencyAt(2000)) <= sg.binHz(1)
var db = newSeq[float64](sg.bins)
toDbInto(amp.toOpenArray(i * sg.bins, (i + 1) * sg.bins - 1), db)   # 0 dB at the peak
doAssert db[best] == 0
```

## Limits

Limits are optional, all off (NaN) by default: per point, `phaseDeg` (|phase|), `thdPct`,
`harmonicPct` (any one harmonic), `forceLow` and `forceHigh` (the fundamental), `peakForce`;
over the sweep, `meanPhaseDeg`, `meanThdPct` and `meanForceLow`. For any track,
`limitFlagsInto(track, limits, flags)` gives each point the set of limits it exceeds
(`set[LimitKind]`), for the viewer to mark, and `summarize(track, limits)` the statistics
(points measured; the mean phase, circular; mean and maximum |phase| and THD; the
fundamental's mean, minimum and maximum; the largest peak), the points beyond each limit and
the limits failed, for a pass or fail table per unit. `analyzeVibrators` applies them to the
two ground forces, recorded and generated, and summarizes the other signals over the same
part of the sweep without them.

**The judged part.** Limits and summaries judge the sweep without a part at its start and
at its end, where the force ramps and the measures run to extremes (with 1 % noise, the end
taper's last 100 ms reach 2-4° of phase and 8 % more THD while the flat part stays within
0.3°). By default those parts are the **tapers**, found from the reference's envelope
(`SweepReference.extent`, `SweepTrack.extent`: where the envelope, averaged over a period,
stops rising and starts falling; within a period of a cos², linear or Blackman taper's end
in the tests, within 3 periods beside a plateau that rises or falls by 30 % over the sweep,
and an untapered sweep is judged whole). `skipStartMs` and `skipEndMs` give
them in ms instead, from the sweep's first and last sample (0: none), and `fromMs`, `toMs`
bound them further in record time. The measures outside are still returned: per point,
`UnitSignature.judged[m]` (or `judgedInto(track, limits, dst)` for a track alone) says
whether it is judged, so a plot can leave the others out or draw them dimmed. Where the
envelope keeps rising or falling all through a half of the sweep, no taper is found on that
side and the judged part runs to that end of the sweep: check `SweepTrack.extent` against
the sweep's design, and give the lengths in ms when they differ.

A summary's `points` are the judged points with a fundamental; `phasePoints` and
`thdPoints` are those with a phase and with a THD. A limit judges those alone: THD over
harmonics 2-5 is not measured where the 5th passes the harmonic limit (above 40 Hz at 2 ms),
and a dead channel has no phase, so a THD or phase limit there is neither passed nor failed.
Show a count of 0, or one well under `points`, beside the pass or fail.

**A trace shorter than its reference** (a record cut short, a stored reference longer than the
traces): the rows are zeros after their last sample, and those points are measured as a force
of 0 and fail every limit. Pass the trace's own end in `VibLimits.toMs` (its last sample's
time less half a window) to `analyzeVibrators`, `summarize`, `limitFlagsInto`, `judgedInto` and
`windowStats`: the library does not guess it from the samples.

**Windows of the sweep.** A controller's QC log gives a mean per 500 ms window, then the
mean and the worst of the windows, not the worst point. `windowStats(track, limits, windowMs =
500, minFill = 0.5)` returns, per window aligned to the sweep's start (or `originMs`, the true start or time break) (`startMs`, `points`),
the mean |phase| (`meanAbsPhaseDeg`), the mean fundamental (`meanForce`), the largest peak of
its points (`peak`: the in-window largest |signal|) and the mean THD (`meanThdPct`); and
`summary`: for each, the mean of the window means ("average") and the worst window with its
start (`maxAbsPhaseDeg` and `maxAbsPhaseAtMs`, `minForce`, `maxForce`, `maxThdPct`,
`maxPeak`). Only judged, measured points count (`limits` as for `summarize`: tapers by default,
`skipStartMs`, `fromMs`, `toMs`). A window the judged part or the measured points cut short is
averaged over the points it has and kept when they span at least `minFill` of the window
(0.5 default: a half window at a taper's edge counts, a sliver does not; 1 keeps whole
windows only).

## Conventions, and what is still to confirm

Vibrator QC systems differ in some definitions; processSEG takes these, and states them:

- **Phase:** signal minus reference, positive when the signal leads.
- **Distortion:** THD over harmonics 2 to 5 (`harmonics`) relative to the fundamental, each
  of them (`thFixed`, so that THD has one meaning along the sweep; whether a given
  controller's report counts the same harmonics is to be checked against it); `thdTotal`
  relative to the fundamental and harmonics together; `thAllThatFit` for those below the
  harmonic limit, as far as the band allows. At most 16 harmonics are tracked in this
  version (`harmonics` ≤ 16: the lanes of the running sums). THD's noise floor grows with
  the harmonics it counts, as their square root: 1 % white noise on a clean fundamental
  reads 0.29 % over harmonics 2-5 and 0.58 % over 2-16 (0.5 ms, 8-40 Hz); so a THD over all
  that fit is not comparable along a sweep where the count falls. Noise and subharmonics are
  not counted as such, but the window lets through what lies within its main lobe of a
  harmonic: noise in the harmonics' bands, and a subharmonic at f/2 or 3f/2 at 1/6 of its
  level into the fundamental and the 2nd harmonic over 4 periods (0.04 over 5, nothing over
  an even count from 6).
- **Reference:** a clean sweep (the pilot, as recorded or generated). Harmonics of its own
  bend its phase: a 5 % 2nd harmonic in the reference reads as a false 2nd harmonic of about
  3 % in every signal tracked against it. Compare two signals with `compareTracksInto`, not
  by taking one as the other's reference.
- **Peak force:** the largest |GF| per period of the fundamental, harmonics included; the
  summary also has the largest fundamental force.
- **Window:** 4 periods of the fundamental (`cycles`), never shorter than 100 ms
  (`minWindowMs`, an even count of periods), points every 10 ms (`stepMs`).
- **Ground force from M and B:** `Mr·a_M + Mb·a_B`, with M and B in their polarity
  (`VibUnit.polarity`).
- **Polarity:** as recorded by default; automatic on request, reported.
- **Judged part:** the sweep without its tapers, by default.
- **Accuracy** (the test suite, on synthetic sweeps): phase within 0.05°, harmonic levels
  within 0.02 % of the fundamental (0.04 % at the slow start of a strongly nonlinear law;
  16 harmonics within 2e-5), the fundamental within 1e-4, the peak within 2e-4, the
  frequency within 0.05 Hz, away from the sweep's ends; over 6 or more periods a clean
  fundamental's phase is within 1e-5° and its false 2nd harmonic under 1e-5. In a taper's
  first periods, where the amplitude changes within the window, the phase is off by up to
  0.1°. Near the harmonic limit (2.5 samples a period) the fundamental's phase is within 0.4°
  and its amplitude 0.5 %. With noise the ends of a sweep are the least steady part: the
  judged part leaves the tapers out.
- **NaN and infinite samples** blank the points whose window holds them, and only those.
