# Predictive deconvolution

Predictive deconvolution estimates a repeating part of a seismic trace and subtracts it.
It can shorten an impulsive minimum-phase wavelet or suppress ringing with a known period.
It has been tried on synthetic data only.

## Design and apply

Give the plan the sample interval, whole-record width and your assumption about the wavelet
phase. A time mute starts the design window at the same trace time for every row. A table or
linear moveout mute can start it at different times by offset. The time is on the trace axis,
including each row's `t0Ms`. The optional duration clips to the live samples and defaults to
the end of the trace. An offset-dependent start needs a known offset.

`designInto` fills reusable `DeconOperators` and leaves the samples in place. The evidence
for each row gives the reason, the inclusive window columns, the residual energy fraction
from 0 to 1, and the second zero crossing of the autocorrelation in ms (`waveletMs`). The
search for the crossing ends at gap plus length. `waveletMs` is NaN when there is none by
then, and `autocorrelationInto` with more lags looks further. The energy fraction is NaN
without an operator. A block operator's error ratio describes the shared autocorrelation.
Its wavelet time still comes from each row. `apply` subtracts the prediction from live
samples with operators.

This example makes a trace from random reflectivity and a damped minimum-phase wavelet.
It designs a spiking operator and prints the evidence before applying the filter.

```nim
import std/[math, random]
import parseSEG, processSEG

const
  samples = 1200
  dtMs = 2.0

let keys = [TraceKeys(status: tsLive, t0Ms: 0)]
let counts = [samples]
let meta = initChunkMeta(rowsOf(keys, counts), dtMs)
var data = newSeq[float32](samples)
var rng = initRand(81)
let feedback = 1.8 * cos(2 * PI * 30 * dtMs / 1000)
for i in 2..<samples:
  data[i] = float32(rng.rand(-1.0..1.0) +
    feedback * float64(data[i - 1]) - 0.81 * float64(data[i - 2]))

let b = rowBlock(data, 1, samples)
let spec = predictiveSpec(wpMinimum, gapMs = 0, lengthMs = 28,
  windowStart = timeMute(100), windowMs = 1500)
let plan = initDeconPlan(float32, spec, dtMs, samples)
var ws = initWorkspace()
var ops: DeconOperators[float32]
plan.designInto(b, meta, dsTrace, ops, ws)
let evidence = ops.evidence[0]
echo evidence.reason, " ", evidence.window       # drDesigned 50 .. 799
echo "Residual energy fraction ", evidence.errorRatio   # about 0.062
echo "Second zero crossing (ms) ", evidence.waveletMs    # about 25.4
ops.apply(b, meta, ws)
```

`dsTrace` estimates one operator per row. `dsBlock` estimates one from the mean of the
eligible rows' normalized autocorrelations, giving each row equal weight. This can reduce
operator variation for short, noisy windows when the wavelet is similar across the gather.
`deconvolve` combines trace-by-trace design and apply in place. Reserve `plan.workspaceSize`
before running it to avoid growing the workspace during apply. Use `designInto` to retain
the evidence.

## In a processing flow

On the synthetic input above, replace the final `ops.apply` call with a flow that
deconvolves each row and then filters it.

```nim fragment
let flow = initPipeline([deconOp(spec),
  bandPassOp(Corners(f1: 5, f2: 10, f3: 60, f4: 80))])
let compiled = flow.compile(float32, dtMs, samples)
ws.reserve(compiled)
compiled.apply(b, meta, ws)
```

`deconOp` uses whole traces and designs from the data that reaches the step. To inspect
the design evidence, call `designInto` with `dsTrace` on that same input. In a stack, a trace
whose design is refused passes through deconvolution as it arrived and is summed without a
separate refusal count. The [pipeline guide](pipelines.md#predictive-deconvolution) describes
whole-trace decoding and using stored operators for zoom windows.

## Choose the window, gap and length

Plot `autocorrelationInto` on a representative design window. Divide by the zero lag for
display when it is positive. The lag axis is `lag * dtMs`. Each sum uses only pairs inside
the window. Inspect the trace to exclude any strong first arrival from the design window.
Look for recurring peaks or troughs in the autocorrelation to estimate the ringing period.

A zero gap means one sample, the spiking case. For ringing, place a longer gap after the
main wavelet. The second zero crossing can help judge how long the wavelet lasts. Enter
`gapMs` and `lengthMs` in ms, as whole multiples of the sample interval (at 2 ms: 56, not 57
or 28). A ringing period `P` in ms is covered if `gapMs <= P` and
`gapMs + lengthMs >= P + dtMs`. The extra interval accounts for the last tap, which is one
sample before the end of the filter's reach.

For arbitrary settings, use the lag `k` read from the autocorrelation or estimate it as
`k = round(P / dtMs)`. The exact rule is `max(1, round(gapMs / dtMs)) <= k <= plan.reach - 1`.
Round halfway values up. The same millisecond settings can cover different lags at a
different sample interval.

Suppression requires covering the lag. `drDesigned` means that the solve produced an
operator. Compare the input and output autocorrelations around the period to see how much
ringing remains, and check that reflectors still look as expected.

This trace rings every 80 ms, each time with -0.6 of the amplitude before:

```nim
import std/[math, random]
import parseSEG, processSEG

const
  samples = 1600
  dtMs = 2.0
  period = 40 # samples, 80 ms
  gapMs = 56.0

let keys = [TraceKeys(status: tsLive, t0Ms: 0)]
let counts = [samples]
let meta = initChunkMeta(rowsOf(keys, counts), dtMs)
var ringing = newSeq[float32](samples)
var rng = initRand(284)
for i in 0..<samples:
  ringing[i] = rng.rand(-1.0..1.0).float32
  if i >= period:
    ringing[i] -= 0.6'f32 * ringing[i - period]

proc atPeriod(x: openArray[float32]): float64 =
  var r: array[period + 1, float64]
  autocorrelationInto(x, r)
  r[period] / r[0]

echo "before: ", atPeriod(ringing)
var ws = initWorkspace()
for lengthMs in [24.0, 26.0]:
  var data = ringing
  let spec = predictiveSpec(wpMinimum, gapMs, lengthMs, windowStart = timeMute(0))
  let plan = initDeconPlan(float32, spec, dtMs, samples)
  let firstLag = max(1, int(round(gapMs / dtMs)))
  let lastLag = plan.reach - 1
  doAssert (firstLag <= period and period <= lastLag) == (lengthMs == 26.0)
  plan.deconvolve(rowBlock(data, 1, samples), meta, ws)
  echo "lags ", firstLag, " through ", lastLag, ": ", atPeriod(data)
```

| Gap and length at 2 ms | Lags covered | Autocorrelation at lag 40, over the zero lag |
|---|---|---:|
| Before | | -0.571 |
| 56 ms and 24 ms | 28–39 | -0.565 |
| 56 ms and 26 ms | 28–40 | -0.025 |

At 4 ms, a period of 50 ms rounds to lag 13. A gap of 33 ms and a length of 21 ms
cover lags 8–12. A length of 25 ms extends that range through lag 13.

Prewhitening (0.1 percent by default) stabilizes the solve. Increasing it can preserve more
signal relative to noise at the cost of weaker sharpening.

Spiking assumes a minimum-phase wavelet. The plan refuses a one-sample gap for zero-phase
data because spiking can change reflector phase and timing. For zero-phase spectral
flattening, use a zero-phase whitening method.

A window of fewer than ten times the reach is refused, and a window near that limit is
costly. In a spiking test with a wavelet that the operator can invert exactly, the share of
the energy left off the spike was about `length / window`:

| Window, in operator lengths | Median energy left | Worst trace |
|---:|---:|---:|
| 150 | 1.0 % | 2.8 % |
| 37.5 | 2.8 % | 5.1 % |
| 10 (study result, below the library minimum) | 9.7 % | 26 % |

Use the longest window that holds the same wavelet and ringing. Noise adds to the error.

| Reason | Meaning |
|---|---|
| `drDesigned` | The row has an operator. |
| `drNotLive` | The row is dead, auxiliary or failed to decode. |
| `drNoWindow` | The start time is unknown or the window misses live samples. |
| `drShortWindow` | The clipped window holds fewer than ten times `reach` samples. |
| `drNoEnergy` | All samples in the window are zero. |
| `drNonFinite` | NaN or Inf in the window, or the solve failed on finite samples. If the samples are finite, raise the prewhitening. |

Rows without an operator keep their original sample bits. For a row with an operator,
the first gap samples pass through unchanged, and a non-finite sample outside the design
window can affect at most `reach` consecutive output samples starting at that sample.

## Apply to a zoom window

Design needs the whole record. Reuse the operators with the same rows in the same order to
apply to a zoom window. Other rows of the same count are not detected. Decode `reach - 1`
samples before the first displayed sample (or as many as exist at the true trace start), set
`ChunkMeta.firstSample` to the decoded start, apply, then discard the leading context. No
trailing context is required.

## Spectral whitening

Use whitening on correlated vibroseis data to level the spectrum while keeping the
zero-phase wavelet centred. Use predictive deconvolution to shorten a minimum-phase
impulsive wavelet or suppress predictable ringing. The measurements below use
synthetic traces.

`whitenOp` needs a band with both cuts and no corner above Nyquist. It splits the
passband into complementary cosine-squared filters, applies a centred RMS AGC to each
one, then sums them. The result has a relative amplitude scale. Use the frequencies
that carry useful signal. In a synthetic narrowing trace, the late 12–68 Hz range
fell from 19.2 to 2.0 dB. A 110 Hz interference tone started 18.4 dB below the
40 Hz signal. With an upper stop at 76 Hz it fell to 71.3 dB below the signal.
Widening the upper stop to 140 Hz brought that same tone to 16.1 dB above it.
A band that holds only rounding noise is raised too: with float32 tones at 15–20 Hz and
corners at 5, 10, 60 and 80 Hz, 45–58 Hz went from 166 to 7 dB below the tones. A larger
`epsilon` is no safeguard, since it is relative to that band's own RMS: with 0.01 those
frequencies still rose to 37 dB below the tones.

For zooms, include the plan's margin on each side. `epsilon` limits the gain relative to
each band's RMS across the decoded samples. With the default, that of `agcOp`, a quiet
window differed from the whole trace by under 0.1 % beside an arrival 30 to 60 dB stronger
outside the decoded samples (at the first and last samples of the trace by 5 to 7 %, as for
a band-pass followed by `agcOp`). A larger `epsilon` keeps quiet stretches quieter, and the zoom
then differs from the whole trace: with 0.01 by 2.7, 9.4, 27 and 71 % rms for arrivals 30,
40, 50 and 60 dB stronger.

Mute after whitening. A stretch muted before it fills with the filters' ringing, raised in
a synthetic noise trace to 4 dB below the data (3 dB for a band-pass followed by `agcOp`).

```nim
import parseSEG, processSEG

const
  dtMs = 2.0
  samples = 2001
let keys = [TraceKeys(status: tsLive, t0Ms: 0)]
let counts = [samples]
let meta = initChunkMeta(rowsOf(keys, counts), dtMs)
var data = newSeq[float32](samples)
data.addRicker(dtMs, 900, 35, amp = 1)
data.addRicker(dtMs, 2200, 24, amp = 0.1)
let band = Corners(f1: 6, f2: 12, f3: 68, f4: 76)
let flow = initPipeline([whitenOp(band)])
let plan = flow.compile(float32, dtMs, samples)
var ws = initWorkspace()
ws.reserve(plan)
plan.apply(rowBlock(data, 1, samples), meta, ws)
echo plan.amplitudeUnits  # relative
```
