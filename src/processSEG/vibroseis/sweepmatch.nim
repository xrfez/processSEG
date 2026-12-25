## Delay and shape measurements of a recorded sweep against its reference.

import std/math
from ../core/basic import scale
from ../core/shift import sincInto
import ../core/workspace
import ../fft/spectrum
from ../gain/stats import traceStats
import ./[crosscorrelate, matchpeak]
from ./sweeptrack import wrapDeg

const
  SweepReversedPeak* = -0.99
    ## A signed peak of the overlap at or below this sets `SweepMatch.reversed`: the
    ## recorded sweep is the reference with its sign turned, and almost nothing else
    ## differs. It does not say whether a sweep is acceptable. Noise weakens the peak of
    ## a reversed sweep until it no longer reaches this; `correlationPeak` still has its sign.

  SmallestNormal = 1.1754943508222875e-38 # 2^-126; a float32 below it loses digits.

type
  SweepMatchOutcome* = enum
    ## Whether the sweep comparison could be measured, and what stopped it.
    smCannotJudge
      ## The input says nothing about the sweep: fewer than eight samples, or amplitudes
      ## float32 cannot carry through the correlation or the RMS match. The delay is set
      ## when only the aligned overlap was unreadable.
    smNotFinite
      ## A NaN or infinite sample on either side: damage in samples as recorded, but
      ## calibrated ones may instead hold an `unresolved` row (`csUnresolved`), filled
      ## with NaN for want of a usable scale. No measurement is set.
    smNoClearMatch
      ## The search finished without a usable peak: another sweep, or a delay past the search.
    smSilent
      ## Zero amplitude on at least one side, or on one side of the aligned overlap;
      ## only in the second case is the delay set.
    smTooLittleOverlap ## The measured delay leaves too few overlapping samples.
    smMeasured ## The aligned overlap was compared.

  SweepMatch* = object
    ## Delay and comparison measurements. Unavailable floating-point values are NaN.
    outcome*: SweepMatchOutcome     ## Read first: it says which fields are set.
    delayMs*: float64 = NaN         ## Positive when the recorded sweep starts later.
    delaySamples*: float64 = NaN    ## The same delay in samples.
    leftOut*: int
      ## Samples dropped because of the shift; 0 unless the delay is set.
    differencePct*: float64 = NaN   ## RMS of the difference as a percentage of reference RMS.
    reversed*: bool
      ## Whether `correlationPeak` is at or below `SweepReversedPeak`; false unless `smMeasured`.
    phaseDeg*: float64 = NaN
      ## Mean absolute unwrapped phase difference, in degrees. Noise can make it exceed
      ## 180, and it then says nothing about the sweep. NaN when no bin qualifies.
    correlationPeak*: float64 = NaN ## Signed coefficient of greatest magnitude in the overlap.
    envelopePeak*: float64 = NaN ## Peak of the search envelope, capped at 1; NaN without one.

func bandFloor(amp: openArray[float32]): float64 {.raises: [].} =
  var peak = 0.0
  for a in amp:
    if a > peak:
      peak = float64(a)
  result = if peak > 0: peak * 0.001 else: Inf

proc bandPhase[T: float32](reference, recorded: openArray[T]; dtMs: float64;
    ws: var Workspace): float64 =
  let sp = initSpectrumPlan(T, dtMs, reference.len)
  ws.reserve(sp.workspaceSize)
  var ampA, ampB, phaseA, phaseB = newSeq[T](sp.bins)
  sp.amplitudeInto(reference, ampA, phaseA, ws)
  sp.amplitudeInto(recorded, ampB, phaseB, ws)
  let (floorA, floorB) = (bandFloor(ampA), bandFloor(ampB))
  var shown = newSeq[bool](sp.bins)
  var wrapped, unwrapped = newSeq[float64](sp.bins)
  {.push boundChecks: off.}
  for k in 0..<sp.bins:
    shown[k] = ampA[k] >= floorA and ampB[k] >= floorB
    let a = float64(phaseA[k]) * 180.0 / PI
    let b = float64(phaseB[k]) * 180.0 / PI
    wrapped[k] = wrapDeg(b - a)
  {.pop.}
  unwrapPhaseInto(wrapped, shown, unwrapped)
  var sum = 0.0
  var count = 0
  for deg in unwrapped:
    if not deg.isNaN:
      sum += abs(deg)
      inc count
  result = sum / float64(count) # No drawn bins gives NaN (0/0).

func differencePct(reference, recorded: openArray[float32]): float64 {.raises: [].} =
  var signal, error = 0.0
  {.push boundChecks: off.}
  for i in 0..<reference.len:
    let a = float64(reference[i])
    let d = float64(recorded[i]) - a
    signal += a * a
    error += d * d
  {.pop.}
  let n = float64(reference.len)
  result = 100 * sqrt(error / n) / sqrt(signal / n)

func isFinite[T: float32](x: openArray[T]): bool {.raises: [].} =
  traceStats(x).maxAbs < Inf # A NaN anywhere makes it NaN.

proc compareOverlap[T: float32](reference: openArray[T]; recorded: var openArray[T];
    dtMs: float64; ws: var Workspace; measurement: var SweepMatch) =
  let rmsA = traceStats(reference).rms
  let rmsB = traceStats(recorded).rms
  if rmsA == 0 or rmsB == 0:
    measurement.outcome = smSilent
  else:
    let cp = initCrossCorrelationPlan(T, float64(reference.len - 1) * dtMs,
      dtMs, reference.len)
    ws.reserve(cp.workspaceSize)
    var correlation = newSeq[T](cp.lags)
    cp.crossCorrelateInto(recorded, reference, correlation, ws)
    let factor = rmsA / rmsB
    if correlation.isFinite and factor >= SmallestNormal and T(factor) < T(Inf):
      var peak = NaN
      var magnitude = -1.0
      for c in correlation:
        let a = abs(float64(c))
        if a > magnitude:
          peak = float64(c)
          magnitude = a
      scale(recorded, factor)
      measurement.outcome = smMeasured
      measurement.correlationPeak = peak
      measurement.reversed = peak <= SweepReversedPeak
      measurement.differencePct = differencePct(reference, recorded)
      measurement.phaseDeg = bandPhase(reference, recorded, dtMs, ws)
    else:
      measurement.outcome = smCannotJudge

# float32 only: the amplitude limits are float32's. It stays generic because a plain proc
# (a helper above too) would own the instances of `scale` and `maxAbs` that
# tests/tvectorized.nim looks for in its own build.
proc measureSweepMatch*[T: float32](reference, recorded: openArray[T]; dtMs: float64;
    ws: var Workspace; maxLagMs = 2000.0; minOverlap = 0.5): SweepMatch =
  ## Measures a recorded sweep against an equal-length reference at the same interval.
  ## The symmetric search rounds to the nearest sample and is limited to the trace's
  ## lags, with a minimum of one sample either way. A delay requires an interior peak
  ## of at least `NoClearMatch`. Delays below 0.01 sample or 1e-12 ms are set to zero.
  ## Excludes the ceiling of the absolute delay in samples from the shifted-in end.
  ## The comparison needs at least `minOverlap` of the trace and at least two samples.
  ## Reversal uses the unscaled overlap; difference and phase use RMS-matched amplitudes
  ## with the original polarity. Phase uses bins within 60 dB of both spectra's peaks.
  ## Raises `ValueError` for different lengths, a non-positive or non-finite interval
  ## or search range, an interval that makes the trace span overflow, or an overlap
  ## share outside 0..1. A NaN or infinite sample (`smNotFinite`) is reported before
  ## every other outcome, and input that cannot be judged (`smCannotJudge`) before a
  ## silent side.
  ## Each call builds up to three FFT plans (the search, the overlap's correlation and
  ## its spectra) and allocates its buffers; only `ws` is reused between calls. Each
  ## concurrent caller needs its own `ws`.
  let n = reference.len
  if n != recorded.len:
    raise newException(ValueError, "measureSweepMatch requires equal sample counts")
  if not (dtMs > 0 and float64(max(n, 2)) * dtMs < Inf):
    raise newException(ValueError,
      "measureSweepMatch requires a finite positive sample interval and span")
  if not (maxLagMs > 0 and maxLagMs < Inf and minOverlap >= 0 and minOverlap <= 1):
    raise newException(ValueError,
      "measureSweepMatch requires a finite positive search range and an overlap share in 0..1")

  result = SweepMatch()
  let (statsA, statsB) = (traceStats(reference), traceStats(recorded))
  if not (statsA.maxAbs < Inf and statsB.maxAbs < Inf):
    result.outcome = smNotFinite
  elif n < 8:
    result.outcome = smCannotJudge
  elif statsA.rms == 0 or statsB.rms == 0:
    result.outcome = smSilent
  elif float64(n) * statsA.rms * statsB.rms < SmallestNormal:
    # The spectra's products are of this size. Below it they lose digits, then vanish,
    # and an envelope of zeros would read as another sweep.
    result.outcome = smCannotJudge
  else:
    let lag = clamp(maxLagMs, dtMs, float64(n - 1) * dtMs)
    let cp = initCrossCorrelationPlan(T, lag, dtMs, n)
    ws.reserve(cp.workspaceSize)
    var correlation, envelope = newSeq[T](cp.lags)
    cp.crossCorrelateInto(recorded, reference, correlation, envelope, ws)
    if envelope.isFinite:
      var envelope64, lagsMs = newSeq[float64](cp.lags)
      for i in 0..<cp.lags:
        envelope64[i] = float64(envelope[i])
        lagsMs[i] = cp.lagMs(i)
      let peak = matchOf(envelope64, lagsMs)
      result.envelopePeak = peak.match
      if peak.verdict == mvClear and peak.match >= NoClearMatch:
        let rawSamples = if abs(peak.shiftMs) < 1e-12: 0.0 else: peak.shiftMs / dtMs
        let belowResolution = abs(rawSamples) < 0.01
        result.delaySamples = if belowResolution: 0.0 else: rawSamples
        result.delayMs = if belowResolution: 0.0 else: peak.shiftMs
        result.leftOut = int(ceil(abs(result.delaySamples)))
        let left = n - result.leftOut
        if float64(left) < max(2.0, minOverlap * float64(n)):
          result.outcome = smTooLittleOverlap
        else:
          var aligned = newSeq[T](n)
          sincInto(recorded, aligned, 0, result.delaySamples)
          let first = if result.delaySamples >= 0: 0 else: result.leftOut
          let last = first + left - 1
          compareOverlap(reference.toOpenArray(first, last), aligned.toOpenArray(first, last),
            dtMs, ws, result)
      else:
        result.outcome = smNoClearMatch
    else:
      result.outcome = smCannotJudge
