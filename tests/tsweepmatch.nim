## Comparison of a recorded sweep and its reference on a shared sample grid.
## Seen to fail with each of these removed or moved in turn: the length, interval, search
## and overlap-share checks; the eight-sample, non-finite, silent-input and smallest-product
## checks; the readable envelope and overlap correlation checks; both limits of the RMS
## factor; the lag bounds, interior-peak and coefficient checks; both zero-delay cutoffs;
## the overlap limits, the shifted-in-end selection and the silent-overlap check; the band
## floor, the phase gap omission and the signed peak selection; the reversal limit at
## −0.985 and the default search at 1500 ms. For `smNotFinite`: the reference's and the
## recorded trace's finiteness checks, and that check moved after the eight-sample or the
## silent-input check. The rows with one side alone at 1e-30 or 1e30 fail when the
## smallest-product check takes one side's RMS twice, or amplitudes above 1e20 are refused.

import std/[assertions, math, random, sequtils]
import processSEG

const
  interval = 0.8
  emptyTrace: array[0, float32] = []

func sameNumber(a, b: float64): bool =
  (a.isNaN and b.isNaN) or (a == b and signbit(a) == signbit(b))

proc sameMatch(a, b: SweepMatch; label: string) =
  doAssert (a.outcome, a.leftOut, a.reversed) == (b.outcome, b.leftOut, b.reversed),
    label & " outcome, overlap or polarity: " & $a & " vs " & $b
  for (x, y) in [(a.delayMs, b.delayMs), (a.delaySamples, b.delaySamples),
      (a.differencePct, b.differencePct), (a.phaseDeg, b.phaseDeg),
      (a.correlationPeak, b.correlationPeak), (a.envelopePeak, b.envelopePeak)]:
    doAssert sameNumber(x, y), label & " numerical result: " & $a & " vs " & $b

proc viewerCorrelation(b, a: openArray[float32]; dtMs, lagMs: float64):
    tuple[peak: Match; signed: float64] =
  let cp = initCrossCorrelationPlan(float32, lagMs, dtMs, a.len)
  var ws = initWorkspace()
  ws.reserve(cp.workspaceSize)
  var c, e = newSeq[float32](cp.lags)
  cp.crossCorrelateInto(b, a, c, e, ws)
  var xs, es = newSeq[float64](cp.lags)
  var best = -1.0
  result.signed = NaN
  for i in 0..<cp.lags:
    xs[i] = cp.lagMs(i)
    es[i] = float64(e[i])
    let y = float64(c[i])
    if y.classify notin {fcNan, fcInf, fcNegInf} and abs(y) > best:
      best = abs(y)
      result.signed = y
  result.peak = matchOf(es, xs)

proc viewerSpectrum(x: openArray[float32]; dtMs: float64):
    tuple[hz, amp, phase: seq[float64]] =
  let sp = initSpectrumPlan(float32, dtMs, x.len)
  var ws = initWorkspace()
  ws.reserve(sp.workspaceSize)
  var amp, phase = newSeq[float32](sp.bins)
  sp.amplitudeInto(x, amp, phase, ws)
  for k in 0..<sp.bins:
    if sp.binHz(k) <= 500.0 / dtMs + 1e-6:
      result.hz.add sp.binHz(k)
      result.amp.add float64(amp[k])
      result.phase.add float64(phase[k]) * 180.0 / PI

proc viewerPhase(a, b: openArray[float32]; dtMs: float64): float64 =
  let sa = viewerSpectrum(a, dtMs)
  let sb = viewerSpectrum(b, dtMs)
  let floorA = max(sa.amp) * pow(10.0, -60.0 / 20)
  let floorB = max(sb.amp) * pow(10.0, -60.0 / 20)
  var shown = newSeq[bool](sa.hz.len)
  var wrapped, unwrapped = newSeq[float64](sa.hz.len)
  for i, hz in sa.hz:
    let j = sb.hz.find(hz) # Matching frequency bins on the shared grid.
    shown[i] = floorA > 0 and floorB > 0 and sa.amp[i] >= floorA and sb.amp[j] >= floorB
    wrapped[i] = if shown[i]: wrapDeg(sb.phase[j] - sa.phase[i]) else: NaN
  unwrapPhaseInto(wrapped, shown, unwrapped)
  var sum = 0.0
  var count = 0
  for phase in unwrapped:
    if not phase.isNaN:
      sum += abs(phase)
      inc count
  result = if count > 0: sum / float64(count) else: NaN

func viewerRms(x: openArray[float64]): float64 =
  var sum = 0.0
  var n = 0
  for y in x:
    if not y.isNaN:
      sum += y * y
      inc n
  result = if n > 0: sqrt(sum / float64(n)) else: NaN

proc viewerMatch(a, b: openArray[float32]; dtMs: float64): SweepMatch =
  ## Numerical path through the sweep check and the Compare window.
  result = SweepMatch(outcome: smNoClearMatch)
  let alignment = viewerCorrelation(b, a, dtMs, clamp(2000.0, dtMs,
    float64(a.len - 1) * dtMs)).peak
  result.envelopePeak = alignment.match
  if alignment.verdict == mvClear and alignment.match >= NoClearMatch:
    let rawSamples = if abs(alignment.shiftMs) < 1e-12: 0.0 else: alignment.shiftMs / dtMs
    result.delaySamples = if abs(rawSamples) < 0.01: 0.0 else: rawSamples
    result.delayMs = if abs(rawSamples) < 0.01: 0.0 else: alignment.shiftMs
    result.leftOut = if result.delaySamples == 0: 0 else: int(ceil(abs(result.delaySamples)))
    if (a.len - result.leftOut) * 2 < a.len:
      result.outcome = smTooLittleOverlap
    else:
      var lined = newSeq[float32](a.len)
      sincInto(b, lined, 0, result.delaySamples)
      let (lo, hi) = if result.delaySamples >= 0: (0, a.len - result.leftOut)
        else: (result.leftOut, a.len)
      let aa = a[lo..<hi]
      var bb = lined[lo..<hi]
      result.correlationPeak = viewerCorrelation(bb, aa, dtMs, float64(aa.len - 1) * dtMs).signed
      scale(bb, traceStats(aa).rms / traceStats(bb).rms)
      var difference = newSeq[float64](aa.len)
      for i in 0..<aa.len:
        difference[i] = float64(bb[i]) - float64(aa[i])
      result.outcome = smMeasured
      result.differencePct = 100 * viewerRms(difference) / viewerRms(aa.mapIt(float64(it)))
      result.reversed = result.correlationPeak < 0 and result.correlationPeak <= -0.99
      result.phaseDeg = viewerPhase(aa, bb, dtMs)

proc chirp(seed: int64; lengthMs = 820.0; n = 1400; first = 0): seq[float32] =
  var rng = initRand(seed)
  let sweep = linearSweep(15 + rng.rand(15.0), 120 + rng.rand(45.0), lengthMs, interval,
    initSweepTaper(lengthMs * 0.08, lengthMs * 0.08, tpCos2))
  let samples = sweep.sweepSamples(float32)
  result = newSeq[float32](n)
  for i, x in samples:
    result[first + i] = x

proc shifted(x: openArray[float32]; samples: float64; amp = 1.0): seq[float32] =
  result = newSeq[float32](x.len)
  sincInto(x, result, 0, -samples)
  scale(result, amp)

type WorkerInput = object
  reference, recorded: array[512, float32]
  want: SweepMatch
  reuse: bool

proc worker(job: WorkerInput) {.thread.} =
  var ws = initWorkspace()
  if job.reuse:
    ws.reserve(WorkspaceSize(f32: 65536, f64: 4096))
  sameMatch(measureSweepMatch(job.reference, job.recorded, interval, ws), job.want, "thread")

proc main*() =
  var ws = initWorkspace()

  block viewer_numbers:
    for seed in 1..3:
      let a = chirp(seed, first = 128)
      for delay in [0.0, -0.004, 0.004, -0.3, 0.3, -1.0, 1.0, -115.0, 115.0]:
        let b = shifted(a, delay, if delay == 0: 1.0 else: 1.7)
        let got = measureSweepMatch(a, b, interval, ws)
        doAssert got.outcome == smMeasured, "seeded delay should measure: " & $delay & " " & $got
        sameMatch(got, viewerMatch(a, b, interval), "viewer delay " & $delay)
        if abs(delay) < 0.01:
          doAssert got.delayMs == 0 and got.delaySamples == 0 and got.leftOut == 0,
            "sub-resolution delay must leave all samples"
        else:
          doAssert abs(got.delaySamples - delay) < 0.025, "delay sign and size: " & $got
      let same = measureSweepMatch(a, a, interval, ws)
      sameMatch(same, viewerMatch(a, a, interval), "viewer identical sweep")
      doAssert same.differencePct < 1e-5 and same.phaseDeg < 1e-4, "identical sweeps: " & $same
      let opposite = shifted(a, 0, -2.0)
      let reversed = measureSweepMatch(a, opposite, interval, ws)
      sameMatch(reversed, viewerMatch(a, opposite, interval), "viewer reversed sweep")
      doAssert reversed.reversed and abs(reversed.differencePct - 200) < 1e-5 and
        abs(reversed.phaseDeg - 180) < 0.001, "reversed sweep must retain polarity"
      var b = shifted(a, 0.3, 1.5)
      var rng = initRand(seed + 10)
      for y in b.mitems:
        y += float32(rng.gauss(0, 0.02))
      let got = measureSweepMatch(a, b, interval, ws)
      sameMatch(got, viewerMatch(a, b, interval), "viewer noisy sweep")
      doAssert got.outcome == smMeasured and got.differencePct > 1 and got.phaseDeg > 0,
        "noise should give a measurable difference"

  block range_and_overlap:
    let a = chirp(5, lengthMs = 160, n = 600, first = 126)
    doAssert measureSweepMatch(a, a, interval, ws, minOverlap = 1).outcome == smMeasured,
      "a full overlap satisfies a share of one"
    for delay in [-115.0, 115.0]:
      let b = shifted(a, delay)
      let inside = measureSweepMatch(a, b, interval, ws, maxLagMs = 117 * interval)
      doAssert inside.outcome == smMeasured, "peak inside search"
      let edge = measureSweepMatch(a, b, interval, ws, maxLagMs = 115 * interval)
      doAssert edge.outcome == smNoClearMatch and edge.envelopePeak >= NoClearMatch and
        edge.delaySamples.isNaN, "endpoint peak must not be a delay"
      let beyond = measureSweepMatch(a, b, interval, ws, maxLagMs = 20 * interval)
      doAssert beyond.outcome == smNoClearMatch, "delay beyond search"
    let aLong = chirp(6, lengthMs = 160, n = 5000)
    for (delay, outcome) in [(2490.0, smMeasured), (2510.0, smNoClearMatch)]:
      # 1992 and 2008 ms.
      let got = measureSweepMatch(aLong, shifted(aLong, delay), interval, ws, minOverlap = 0.4)
      doAssert got.outcome == outcome, "the default search is 2000 ms either way: " & $got
    let bLong = shifted(aLong, 2750)
    doAssert measureSweepMatch(aLong, bLong, interval, ws).outcome == smNoClearMatch,
      "delay outside the default 2000 ms search"
    doAssert measureSweepMatch(aLong, bLong, interval, ws, maxLagMs = 2400,
      minOverlap = 0.4).outcome == smMeasured, "explicit wider search and smaller overlap"
    let short = chirp(5, lengthMs = 160, n = 600)
    for delay in [299.5, 300.5]:
      let b = shifted(short, delay)
      let got = measureSweepMatch(short, b, interval, ws)
      sameMatch(got, viewerMatch(short, b, interval), "viewer overlap")
      if delay < 300:
        doAssert got.outcome == smMeasured and got.leftOut == 300, "exactly half must measure"
      else:
        doAssert got.outcome == smTooLittleOverlap and got.leftOut == 301 and
          abs(got.delaySamples - delay) < 0.025 and got.differencePct.isNaN,
          "require at least half after dropping the fractional edge"
        doAssert measureSweepMatch(short, b, interval, ws, minOverlap = 0.49).outcome == smMeasured,
          "allow a smaller overlap when requested"

  block weak_match:
    let a = chirp(8)
    let b = linearSweep(190, 320, 820, interval, initSweepTaper(65, 65, tpCos2)).
      sweepSamples(float32)
    var other = b
    other.setLen(a.len)
    let got = measureSweepMatch(a, other, interval, ws)
    sameMatch(got, viewerMatch(a, other, interval), "viewer other sweep")
    doAssert got.outcome == smNoClearMatch and got.envelopePeak < NoClearMatch and
      got.delaySamples.isNaN, "another sweep has no usable delay"

  block ratio_only_peak:
    var a, b = newSeq[float32](2048)
    var rng = initRand(119)
    for y in b.mitems:
      y = float32(rng.rand(-0.15..0.15))
    a[512] = 1
    b[525] = 1
    let peak = viewerCorrelation(b, a, interval, (a.len - 1).float64 * interval).peak
    doAssert peak.verdict == mvClear and peak.match < NoClearMatch, "ratio-only fixture"
    let got = measureSweepMatch(a, b, interval, ws)
    doAssert got.outcome == smNoClearMatch and got.delaySamples.isNaN,
      "a sidelobe ratio alone must not supply a delay"

  block resolution_and_polarity:
    let a = chirp(11, first = 128)
    for delay in [-0.012, -0.008, 0.008, 0.012]:
      let got = measureSweepMatch(a, shifted(a, delay), interval, ws)
      doAssert (got.delaySamples == 0) == (abs(delay) < 0.01), "0.01 sample resolution"
    let tinyInterval = measureSweepMatch(a, shifted(a, 0.3), 1e-13, ws)
    doAssert tinyInterval.outcome == smMeasured and tinyInterval.delaySamples == 0,
      "sub-picosecond correlation lag is zero"
    # Peaks of −0.9907 and −0.9870, on both sides of the reversal limit.
    doAssert SweepReversedPeak == -0.99, "the reversal limit"
    for (noise, reversed) in [(0.08, true), (0.095, false)]:
      var b = shifted(a, 0, -1)
      var rng = initRand(1718)
      for y in b.mitems:
        y += float32(rng.gauss(0, noise))
      let got = measureSweepMatch(a, b, interval, ws)
      sameMatch(got, viewerMatch(a, b, interval), "viewer noisy reversed sweep")
      doAssert got.reversed == reversed and got.correlationPeak > -0.992 and
        got.correlationPeak < -0.985, "polarity near the reversal limit: " & $got
      doAssert got.phaseDeg > 180, "noise can take the unwrapped mean past 180: " & $got

  block short_silent_and_nonfinite:
    let zeros = newSeq[float32](8)
    let live = [1'f32, 2, -3, 4, 2, 1, -3, 0]
    doAssert measureSweepMatch(emptyTrace, emptyTrace, interval, ws).outcome == smCannotJudge,
      "empty input"
    for n in [1, 7]:
      let a = live[0..<n]
      let got = measureSweepMatch(a, a, interval, ws)
      doAssert got.outcome == smCannotJudge and got.envelopePeak.isNaN, "at least eight samples"
    let eight = measureSweepMatch(live, live, interval, ws, maxLagMs = interval / 2)
    doAssert eight.outcome == smMeasured and eight.delayMs == 0,
      "eight samples and a one-lag search"
    doAssert measureSweepMatch(live, zeros, interval, ws).outcome == smSilent, "silent recorded"
    doAssert measureSweepMatch(zeros, live, interval, ws).outcome == smSilent, "silent reference"
    doAssert measureSweepMatch(zeros[0..<7], zeros[0..<7], interval, ws).outcome == smCannotJudge,
      "seven silent samples are too few to judge"

  block not_finite:
    let zeros = newSeq[float32](8)
    let live = [1'f32, 2, -3, 4, 2, 1, -3, 0]
    proc damaged(reference, recorded: openArray[float32]; label: string) =
      sameMatch(measureSweepMatch(reference, recorded, interval, ws),
        SweepMatch(outcome: smNotFinite), label)
    for bad in [float32(NaN), float32(Inf), float32(NegInf)]:
      for at in [0, 3, 7]:
        let label = $bad & " at " & $at
        var invalid = live
        invalid[at] = bad
        damaged(live, invalid, label & " in the recorded trace")
        damaged(invalid, live, label & " in the reference")
        damaged(invalid, invalid, label & " in both")
        damaged(zeros, invalid, label & " beside a silent reference")
        damaged(invalid, zeros, label & " beside a silent recorded trace")
        for factor in [1e-30, 1e30]:
          var reference = live
          var recorded = invalid
          scale(reference, factor)
          scale(recorded, factor)
          damaged(reference, recorded, label & " recorded at " & $factor)
          damaged(recorded, reference, label & " reference at " & $factor)
      for n in [1, 7]:
        var invalid = @live[0..<n]
        invalid[^1] = bad
        damaged(live[0..<n], invalid, $bad & " recorded, too short")
        damaged(invalid, live[0..<n], $bad & " reference, too short")

  block unavailable_measurements:
    let flat = [1'f32, 1, 1, 1, 1, 1, 1, 1]
    let blankBand = measureSweepMatch(flat, flat, interval, ws)
    doAssert blankBand.outcome == smMeasured and blankBand.phaseDeg.isNaN,
      "demeaned flat traces have no phase bins"

  block float32_range:
    let a = chirp(19, first = 128)
    let b = shifted(a, 3.3)
    let product = float64(a.len) * traceStats(a).rms * traceStats(b).rms
    func scaled(x: openArray[float32]; factor: float64): seq[float32] =
      result = @x
      scale(result, factor)
    # Both sides around the smallest normal float32, 2^-126, for the correlation's products.
    let atLimit = sqrt(pow(2.0, -126) / product)
    let (above, aboveRecorded) = (scaled(a, 1.01 * atLimit), scaled(b, 1.01 * atLimit))
    let kept = measureSweepMatch(above, aboveRecorded, interval, ws)
    doAssert kept.outcome == smMeasured and abs(kept.delaySamples - 3.3) < 0.025,
      "amplitudes just inside float32: " & $kept
    sameMatch(kept, viewerMatch(above, aboveRecorded, interval), "viewer small amplitudes")
    for factor in [0.99 * atLimit, 1e-30, 1e18]:
      for recorded in [a, b]:
        let got = measureSweepMatch(scaled(a, factor), scaled(recorded, factor), interval, ws)
        doAssert got.outcome == smCannotJudge and got.envelopePeak.isNaN and
          got.delaySamples.isNaN, "amplitudes outside float32 at " & $factor & ": " & $got
    let unscaled = measureSweepMatch(a, b, interval, ws)
    for factor in [1e-30, 1e30]:
      for (reference, recorded, side) in [(scaled(a, factor), b, "reference"),
          (a, scaled(b, factor), "recorded trace")]:
        let got = measureSweepMatch(reference, recorded, interval, ws)
        doAssert got.outcome == smMeasured and
          abs(got.delaySamples - unscaled.delaySamples) < 1e-3,
          "only the " & side & " at " & $factor & ": " & $got
    # The factor that matches the recorded RMS to the reference's, around both its limits.
    let same = scaled(a, 1)
    for (reference, recorded, outcome) in [(1.25e-28, 1e10, smMeasured), (1.1e-28, 1e10,
        smCannotJudge), (3.3e30, 1e-8, smMeasured), (3.5e30, 1e-8, smCannotJudge)]:
      let got = measureSweepMatch(scaled(same, reference), scaled(same, recorded), interval, ws)
      doAssert got.outcome == outcome and got.delayMs == 0 and
        got.differencePct.isNaN == (outcome == smCannotJudge),
        "RMS factor " & $(reference / recorded) & ": " & $got

  block unreadable_overlap:
    # The samples left out cancel the reference's sum: only the overlap's spectrum overflows.
    const amp = 4.8e17'f32
    var a, b = newSeq[float32](60)
    for i in 0..<60:
      a[i] = if i < 40: amp else: -amp
      b[i] = if i < 20: 0 else: amp
    let got = measureSweepMatch(a, b, interval, ws)
    doAssert got.outcome == smCannotJudge and got.leftOut == 20 and got.delayMs > 0 and
      got.envelopePeak > NoClearMatch and got.correlationPeak.isNaN and got.differencePct.isNaN,
      "an unreadable overlap keeps the delay: " & $got

  block tiny_overlaps:
    let recorded = [0'f32, 0, 0, 0, 0, 0, 0, 1]
    let oneLeft = [0'f32, 1, 0, 0.25, 0, 0, 0, 0]
    let tooShort = measureSweepMatch(oneLeft, recorded, interval, ws, minOverlap = 0)
    doAssert tooShort.outcome == smTooLittleOverlap and tooShort.leftOut == 7,
      "one overlapping sample cannot be compared"
    let silentLeft = [0'f32, 0, 1, 0, 0.25, 0, 0, 0]
    let silent = measureSweepMatch(silentLeft, recorded, interval, ws, minOverlap = 0)
    doAssert silent.outcome == smSilent and silent.leftOut == 6,
      "the aligned overlap can be silent even when both full traces have amplitude"

  block invalid_arguments:
    let row = [1'f32, 2, 3, 4, 5, 6, 7, 8]
    doAssertRaises ValueError:
      discard measureSweepMatch(row, row[0..<7], interval, ws)
    for dt in [0.0, -1.0, NaN, Inf, 1e308]:
      doAssertRaises ValueError:
        discard measureSweepMatch(emptyTrace, emptyTrace, dt, ws)
      doAssertRaises ValueError:
        discard measureSweepMatch(row, row, dt, ws)
    for lag in [0.0, -1.0, NaN, Inf]:
      doAssertRaises ValueError:
        discard measureSweepMatch(row, row, interval, ws, maxLagMs = lag)
    for overlap in [-0.01, 1.01, NaN, Inf]:
      doAssertRaises ValueError:
        discard measureSweepMatch(row, row, interval, ws, minOverlap = overlap)

  block threads_and_workspaces:
    var job: WorkerInput
    let a = chirp(37, lengthMs = 260, n = job.reference.len)
    let b = shifted(a, -3.3, -1.1)
    for i in 0..<job.reference.len:
      job.reference[i] = a[i]
      job.recorded[i] = b[i]
    job.want = measureSweepMatch(a, b, interval, ws)
    var threads: array[2, Thread[WorkerInput]]
    createThread(threads[0], worker, job)
    job.reuse = true
    createThread(threads[1], worker, job)
    joinThreads(threads)
    doAssert job.reference == a and job.recorded == b, "matching leaves inputs untouched"

when isMainModule: main()
