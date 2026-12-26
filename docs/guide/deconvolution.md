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
from 0 to 1, and the second zero crossing in ms when one can be measured. An unavailable
energy ratio or crossing is NaN. A block operator's error ratio describes the shared
autocorrelation. Its wavelet time still comes from each row. `apply` subtracts the prediction
from live samples with operators.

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
let spec = predictiveSpec(wpMinimum, gapMs = 0, lengthMs = 20,
  windowStart = timeMute(100), windowMs = 1500)
let plan = initDeconPlan(float32, spec, dtMs, samples)
var ws = initWorkspace()
var ops: DeconOperators[float32]
plan.designInto(b, meta, dsTrace, ops, ws)
let evidence = ops.evidence[0]
echo evidence.reason, " ", evidence.window       # drDesigned 50 .. 799
echo "Residual energy fraction ", evidence.errorRatio
echo "Second zero crossing (ms) ", evidence.waveletMs
ops.apply(b, meta, ws)
```

`dsTrace` estimates one operator per row. `dsBlock` estimates one from the mean of the
eligible rows' normalized autocorrelations, giving each row equal weight. This can reduce
operator variation for short, noisy windows when the wavelet is similar across the gather.
`deconvolve` combines trace-by-trace design and apply in place. Use `designInto` to retain the
evidence.

## Choose the window, gap and length

Plot `autocorrelationInto` on a representative design window. Divide by the zero lag for
display when it is positive. The lag axis is `lag * dtMs`. Each sum uses only pairs inside
the window. Inspect the trace to exclude any strong first arrival from the design window.
Look for recurring peaks or troughs in the autocorrelation to estimate the ringing period.

A zero gap means one sample, the spiking case. For ringing, place a longer gap after the
main wavelet and choose a length that lets the largest lag reach the ringing period.
The second zero crossing can help judge how long the wavelet lasts. Compare the input and
output autocorrelations around the ringing period and check that reflectors still look as
expected. Prewhitening (0.1 percent by default) stabilizes the solve. Increasing it can
preserve more signal relative to noise at the cost of weaker sharpening.

Spiking assumes a minimum-phase wavelet. The plan refuses a one-sample gap for zero-phase
data because spiking can change reflector phase and timing. For zero-phase spectral
flattening, use a zero-phase whitening method. Choose a longer design window if it would
otherwise have fewer than ten times the reach. A short or noisy design window can give
unreliable coefficients even when it meets the minimum.

| Reason | Meaning |
|---|---|
| `drDesigned` | The row has an operator. |
| `drNotLive` | The row is dead, auxiliary or failed to decode. |
| `drNoWindow` | The start time is unknown or the window misses live samples. |
| `drShortWindow` | The clipped window holds fewer than ten times `reach` samples. |
| `drNoEnergy` | All samples in the window are zero. |
| `drNonFinite` | NaN or Inf in the window, or the numerical solve failed. |

Rows without an operator keep their original sample bits. For a row with an operator,
the first gap samples pass through unchanged, and a non-finite sample outside the design
window can affect at most `reach` consecutive output samples starting at that sample.

## Apply to a zoom window

Design needs the whole record. Reuse the operators with the same rows in the same order
to apply to a zoom window. Decode `reach - 1` samples before the first displayed sample
(or as many as exist at the true trace start), set `ChunkMeta.firstSample` to the decoded
start, apply, then discard the leading context. No trailing context is required.
