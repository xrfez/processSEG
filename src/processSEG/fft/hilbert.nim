## The Hilbert transform and the envelope of a trace (`HilbertPlan`),
## through the real FFT: the analytic signal `z = x + i·H[x]`, whose modulus
## is the envelope and whose argument is the instantaneous phase.
##
## ```nim
## let hp = initHilbertPlan(float64, samples = 4001)
## var ws = initWorkspace()
## ws.reserve(hp.workspaceSize)
## var h, env = newSeq[float64](4001)
## hp.hilbertInto(x, h, ws)            # H[cos] = sin
## hp.envelopeInto(x, env, ws)         # |x + i·H[x]|
## ```
##
## **Definition.** `H` multiplies the spectrum by `−i·sign(f)`: it turns
## `cos(ωt)` into `sin(ωt)` and `sin(ωt)` into `−cos(ωt)`, and sets the 0 Hz
## and Nyquist bins to zero. The analytic signal `x + i·H[x]` then has no
## negative frequencies, and for `x = a(t)·cos(φ(t))` with an envelope `a`
## slower than the carrier it is `a(t)·e^{iφ(t)}`.
##
## **Ends.** The trace is zero padded to `nfft ≥ 2·samples` (by default
## `nextFastLen(2·samples)`), so the transform does not wrap: the result is
## the Hilbert transform of the trace with zeros on both sides. A trace that
## does not start and end near zero (an untapered sweep) makes `H` ring
## near its ends, over a few periods of its lowest frequency; inside, the
## transform of band-limited content is exact to rounding.
##
## **Lengths.** `x` holds up to `samples` values (zeros are assumed after
## it); the output has `x.len` values. Nothing allocates once the workspace is
## reserved, and nothing raises: a NaN in `x` makes the whole output NaN.

import std/math
import parseSEG
import ../core/workspace
import plan

{.localPassC: "-fno-math-errno".} # the envelope's sqrt vectorizes (the C file of this module)

type
  HilbertPlan*[T: SampleType] = object
    ## The Hilbert transform of traces of up to `samples` samples; see the
    ## module documentation.
    fft: FftPlan[T]
    samples: int

  FrequencyOptions* = object
    ## Controls instantaneous frequency in `analyticInto`. Invalid values
    ## raise `AssertionDefect`, even for an unused agreement threshold.
    halfWidthSamples*: int ## Nonnegative radius in samples. Zero uses the two-step estimate.
    floorDb*: float64 = -60 ## Envelope floor in dB relative to the peak, at most 0; -Inf for none.
    minAgreement*: float64 = 0.95
      ## Phase-step agreement in 0..1, used only with a positive `halfWidthSamples`.
      ## Above about 0.999999, rounding in the agreement comparison can
      ## change which samples pass between builds.

  Buf[T] = ptr UncheckedArray[T]
  PhaseStep = tuple[re, im, weight: float64]

proc initHilbertPlan*(T: typedesc[SampleType], samples: int, nfft = 0): HilbertPlan[T] =
  ## A plan for traces of up to `samples` samples, zero padded to `nfft`
  ## (0: `nextFastLen(2·samples)`). Raises `ValueError` for `samples < 1`, or
  ## an `nfft` below `2·samples` or not 2·3·5-smooth.
  if samples < 1:
    raise newException(ValueError, "a Hilbert plan needs samples ≥ 1, got " & $samples)
  let n = if nfft == 0: nextFastLen(2 * samples) else: nfft
  if n < 2 * samples:
    raise newException(ValueError, "nfft " & $n & " is below twice the samples (" &
      $(2 * samples) & "): the transform would wrap")
  result.fft = initFftPlan(T, n) # raises for a length that is not smooth
  result.samples = samples

func samples*[T](hp: HilbertPlan[T]): int {.inline, raises: [].} =
  ## The longest trace the plan takes.
  hp.samples

func nfft*[T](hp: HilbertPlan[T]): int {.inline, raises: [].} =
  ## The FFT length.
  hp.fft.len

func elems(s: WorkspaceSize, T: typedesc): int {.inline.} =
  when T is float32: s.f32 else: s.f64

func workspaceSize*[T](hp: HilbertPlan[T]): WorkspaceSize {.raises: [].} =
  ## The scratch for `hilbertInto`, `envelopeInto` and `analyticInto`.
  let extra = hp.fft.len + 2 * hp.fft.bins
  result = hp.fft.workspaceSize(batched = false)
  when T is float32: result.f32 += extra
  else: result.f64 += extra

# ------------------------------------------------------------------ kernels --

proc rotateBins[T](re {.noalias.}, im {.noalias.}: Buf[T], n: int) {.raises: [].} =
  ## `X·(−i)` for the bins `1 ..< n`: (re, im) becomes (im, −re).
  {.push boundChecks: off, overflowChecks: off.}
  for k in 1 ..< n:
    let a = re[k]
    re[k] = im[k]
    im[k] = -a
  {.pop.}

proc envelopeKernel(x, h: ptr UncheckedArray[float32], env {.noalias.}: ptr UncheckedArray[
    float32], n: int) {.noinline, raises: [].} =
  ## `env[j] = sqrt(x[j]² + h[j]²)`, float32 (non-generic, so this module's
  ## `-fno-math-errno` applies and the square roots are packed).
  {.push boundChecks: off, overflowChecks: off.}
  for j in 0 ..< n: env[j] = sqrt(x[j] * x[j] + h[j] * h[j])
  {.pop.}

proc envelopeKernel(x, h: ptr UncheckedArray[float64], env {.noalias.}: ptr UncheckedArray[
    float64], n: int) {.noinline, raises: [].} =
  ## The float64 form of `envelopeKernel`.
  {.push boundChecks: off, overflowChecks: off.}
  for j in 0 ..< n: env[j] = sqrt(x[j] * x[j] + h[j] * h[j])
  {.pop.}

proc transform[T](hp: HilbertPlan[T], x: openArray[T], ws: var Workspace): Buf[T] {.
    raises: [].} =
  ## Leave the FFT work arrays and bins free before `H[x]` for frequency steps.
  let n = hp.fft.len
  let bins = hp.fft.bins
  let at = hp.fft.workspaceSize(batched = false).elems(T)
  let re = ws.scratch(T, n + 2 * bins, at)
  let im = cast[ptr UncheckedArray[T]](addr re[bins])
  let buf = cast[ptr UncheckedArray[T]](addr re[2 * bins])
  if x.len > 0: copyMem(buf, addr x[0], x.len * sizeof(T))
  zeroMem(addr buf[x.len], (n - x.len) * sizeof(T))
  hp.fft.forward(buf.toOpenArray(0, n - 1), re.toOpenArray(0, bins - 1),
    im.toOpenArray(0, bins - 1), ws)
  re[0] = T(0)
  im[0] = T(0)
  let last = if n mod 2 == 0: bins - 1 else: bins # Nyquist, when there is one, is 0
  rotateBins(re, im, last)
  if last < bins:
    re[last] = T(0)
    im[last] = T(0)
  hp.fft.inverse(re.toOpenArray(0, bins - 1), im.toOpenArray(0, bins - 1),
    buf.toOpenArray(0, n - 1), ws)
  buf

proc checkCall[T](hp: HilbertPlan[T], x: openArray[T], outLen: int, ws: Workspace) {.
    inline, raises: [].} =
  doAssert hp.samples > 0, "a HilbertPlan must come from initHilbertPlan"
  doAssert x.len <= hp.samples, "a trace longer than the plan's samples"
  doAssert outLen == x.len, "the output needs x.len values"
  doAssert ws.fits(hp.workspaceSize), "reserve the plan's workspaceSize first"

proc hilbertInto*[T: SampleType](hp: HilbertPlan[T], x: openArray[T],
    h: var openArray[T], ws: var Workspace) {.raises: [].} =
  ## The Hilbert transform of `x` (at most `samples` values) into `h`
  ## (`x.len` values), the imaginary part of the analytic signal. Uses the
  ## sign convention `H[cos] = sin` and zeros DC and any Nyquist bin. Reserve
  ## `hp.workspaceSize` in `ws`. Invalid lengths raise `AssertionDefect`.
  hp.checkCall(x, h.len, ws)
  let buf = hp.transform(x, ws)
  if h.len > 0: copyMem(addr h[0], buf, h.len * sizeof(T))

proc envelopeInto*[T: SampleType](hp: HilbertPlan[T], x: openArray[T],
    env: var openArray[T], ws: var Workspace) {.raises: [].} =
  ## The envelope `|x + i·H[x]|` of `x` into `env` (`x.len` values). `ws`
  ## must hold `hp.workspaceSize`; other lengths are an `AssertionDefect`.
  hp.checkCall(x, env.len, ws)
  let buf = hp.transform(x, ws)
  if env.len > 0:
    envelopeKernel(cast[Buf[T]](addr x[0]), buf, cast[Buf[T]](addr env[0]), env.len)

proc wrapPi(d: float64): float64 {.inline.} =
  ## `d` brought into (−π, π].
  const two = 2 * PI
  result = d - two * floor((d + PI) / two)
  if result <= -PI: result += two
  elif result > PI: result -= two

proc twoStepFrequency(env, phaseDeg: openArray[float64], thr, dtMs: float64,
    hz: var openArray[float64]) {.raises: [].} =
  let n = env.len
  let scale = 1000 / (4 * PI * dtMs) # two steps' sum in radians per sample, to Hz
  hz[0] = NaN
  if n > 1: hz[n - 1] = NaN
  for j in 1 ..< n - 1:
    let e0 = env[j - 1]
    let e1 = env[j]
    let e2 = env[j + 1]
    if e0 <= 0 or e1 <= 0 or e2 <= 0 or e0 < thr or e1 < thr or e2 < thr:
      hz[j] = NaN
    else:
      # Each step is the argument of z[n]·conj(z[n-1]): the phase difference
      # wrapped to (−π, π], so a step up to Nyquist (π per sample) is exact.
      let back = wrapPi((phaseDeg[j] - phaseDeg[j - 1]) * PI / 180)
      let fwd = wrapPi((phaseDeg[j + 1] - phaseDeg[j]) * PI / 180)
      # The circular mean of the two steps: near ±π noise can put them on
      # opposite sides of the wrap, and their plain mean would read about 0.
      hz[j] = wrapPi(back + 0.5 * wrapPi(fwd - back)) * (2 * scale)

proc phaseSteps[T](x, h: openArray[T], env: openArray[float64], peak: float64,
    steps: var openArray[PhaseStep]) {.raises: [].} =
  # Common scaling cancels from the angle and agreement. Keep the inverse finite.
  let norm = 1.0 / max(peak, 1e-300)
  {.push boundChecks: off, overflowChecks: off.}
  for k in 0..<steps.len:
    let a = float64(x[k]) * norm
    let b = float64(h[k]) * norm
    let c = float64(x[k + 1]) * norm
    let d = float64(h[k + 1]) * norm
    steps[k] = (c * a + d * b, d * a - c * b, (env[k] * norm) * (env[k + 1] * norm))
  {.pop.}

func agrees(re, im, limit: float64): bool {.inline.} =
  ## `hypot(re, im) >= limit`, decided on the squared lengths where they are
  ## far apart and by `hypot` near the limit, so the result is hypot's. Steps
  ## are scaled by the peak, so a nonzero sum is assumed far above the range
  ## where its square underflows.
  const margin = 1e-12 # relative: the squares round by a few 1e-16
  let power = re * re + im * im
  let bound = limit * limit
  if power > bound * (1 + margin): true
  elif power < bound * (1 - margin): false
  else: hypot(re, im) >= limit

proc windowFrequency(steps: openArray[PhaseStep], env: openArray[float64],
    thr, dtMs: float64, frequency: FrequencyOptions,
    hz: var openArray[float64]) {.raises: [].} =
  let n = env.len
  let radius = min(frequency.halfWidthSamples, n)
  let scale = 1000 / (2 * PI * dtMs)
  var re, im, weight = 0.0
  {.push boundChecks: off, overflowChecks: off.}
  for k in 0 ..< radius - 1:
    let step = steps[k]
    re += step.re
    im += step.im
    weight += step.weight
  for j in 0 ..< n:
    # Slide the steps between samples j-radius and j+radius, clipped to the trace.
    if j > radius:
      let step = steps[j - radius - 1]
      re -= step.re
      im -= step.im
      weight -= step.weight
    if j < n - radius:
      let step = steps[j + radius - 1]
      re += step.re
      im += step.im
      weight += step.weight
    hz[j] = if env[j] >= thr and weight > 0 and agrees(re, im, frequency.minAgreement * weight):
      arctan2(im, re) * scale
    else:
      NaN
  {.pop.}

proc analytic[T](hp: HilbertPlan[T], x: openArray[T], dtMs: float64,
    env, phaseDeg, hz: var openArray[float64], ws: var Workspace,
    frequency: FrequencyOptions) {.raises: [].} =
  ## `analyticInto` with options its caller has checked.
  hp.checkCall(x, env.len, ws)
  doAssert phaseDeg.len == x.len and hz.len == x.len, "env, phase and hz need x.len values"
  doAssert dtMs > 0 and dtMs < Inf, "dtMs must be finite and > 0"
  let n = x.len
  if n == 0: return
  let h = hp.transform(x, ws)
  var peak = 0.0
  for j in 0 ..< n:
    let e = hypot(float64(x[j]), float64(h[j]))
    env[j] = e
    if e > peak: peak = e
    if e > 0:
      var deg = arctan2(float64(h[j]), float64(x[j])) * (180 / PI)
      if deg <= -180: deg += 360
      phaseDeg[j] = deg
    else:
      phaseDeg[j] = NaN
  let thr = peak * pow(10.0, frequency.floorDb / 20.0)
  if frequency.halfWidthSamples == 0:
    twoStepFrequency(env, phaseDeg, thr, dtMs, hz)
  else:
    # The four FFT work arrays and two bin arrays each hold at least n
    # samples. Their aligned storage fits three float64s per step even for float32.
    let storage = ws.scratch(T, (n - 1) * (sizeof(PhaseStep) div sizeof(T)))
    let steps = cast[ptr UncheckedArray[PhaseStep]](storage)
    phaseSteps(x, h.toOpenArray(0, n - 1), env, peak, steps.toOpenArray(0, n - 2))
    windowFrequency(steps.toOpenArray(0, n - 2), env, thr, dtMs, frequency, hz)

proc analyticInto*[T: SampleType](hp: HilbertPlan[T], x: openArray[T],
    dtMs: float64, env, phaseDeg, hz: var openArray[float64],
    ws: var Workspace, frequency: FrequencyOptions) {.raises: [].} =
  ## The envelope, phase and instantaneous frequency of `x` from one Hilbert
  ## transform. `env[j] = |x + i·H[x]|`. `phaseDeg` is the argument in
  ## (−180, 180], with NaN where the envelope is zero.
  ## With a positive `frequency.halfWidthSamples`, sum `z[k+1]·conj(z[k])` over the
  ## adjacent steps in the centered window, clipped to the trace. Its
  ## angle gives `hz[j]` in Hz if `env[j] ≥ peak·10^(frequency.floorDb/20)`
  ## and the magnitude of the sum reaches `frequency.minAgreement` times
  ## the sum of step magnitudes. Above about 0.999999, rounding can change
  ## which samples pass between builds. A window with no positive weight or
  ## a sample that misses either test gives NaN. A zero half-width uses the
  ## two-step estimator with `frequency.floorDb` and ignores `minAgreement`.
  ## All three outputs have `x.len` values. Reserve `hp.workspaceSize` in
  ## `ws`. Invalid lengths or a nonpositive or nonfinite `dtMs` (sample
  ## interval in ms) cause an `AssertionDefect`, as do a negative
  ## half-width, a NaN or positive `floorDb` and a `minAgreement` outside
  ## 0..1. `floorDb = -Inf` turns the envelope floor off. Nothing allocates.
  doAssert frequency.halfWidthSamples >= 0, "halfWidthSamples must be nonnegative"
  doAssert frequency.floorDb <= 0, "floorDb must be ≤ 0 and not NaN"
  doAssert frequency.minAgreement in 0.0..1.0, "minAgreement must be in 0..1"
  hp.analytic(x, dtMs, env, phaseDeg, hz, ws, frequency)

proc analyticInto*[T: SampleType](hp: HilbertPlan[T], x: openArray[T],
    dtMs: float64, env, phaseDeg, hz: var openArray[float64],
    ws: var Workspace, floorDb = -60.0) {.inline, raises: [].} =
  ## The envelope, phase in (−180°, 180°], and instantaneous Hz from one
  ## Hilbert transform. Phase is NaN at zero envelope.
  ## Frequency is the circular mean of the two adjacent one-sample steps
  ## around the sample, in (−π, π] before conversion to Hz. A clean tone
  ## reads from 0 to +Nyquist. Noise or a second component near Nyquist can
  ## make the two steps differ. The circular mean accounts for the wrap,
  ## and the reading is only as good as the phase is. It is positive for
  ## `cos(2πft)` with `f > 0`. A negative value means that the phase runs
  ## backwards. Frequency is NaN at the first and last samples and where
  ## the sample or either neighbour has envelope zero or below
  ## `peak·10^(floorDb/20)`. A zero trace gives all NaN frequencies.
  ## Supply a finite positive `dtMs` in ms, three float64 outputs of length
  ## `x.len`, and a workspace reserved to `hp.workspaceSize`. Nothing
  ## allocates. `floorDb = -Inf` turns the floor off.
  hp.analytic(x, dtMs, env, phaseDeg, hz, ws, FrequencyOptions(floorDb: floorDb))
