## Restore a moving-coil geophone's response to ground velocity. Apply to
## raw traces before correlation when possible. Correlated traces can also
## be corrected, with less reliable results near the cut at zero lag. Noise
## is raised as much as the signal. Tried on synthetic traces only, not on a
## field record.

import std/math
import ../core/[types, workspace]
import ../fft/plan
import edges

type
  Geophone* = object
    ## A geophone's natural frequency and fractional critical damping as wired.
    naturalHz, damping: float64

  GeophoneResponse* = object
    ## The velocity response evaluated at one frequency.
    gain*: float64     ## Linear amplitude ratio.
    phaseRad*: float64 ## Phase in radians, with positive phase leading.

  GeophonePlan*[T: SampleType] = object
    ## A complex FFT correction with private, immutable coefficients.
    fft: FftPlan[T]
    re, im: seq[T]
    samples, pad: int
    marginMs: float64

  ResponseParts = object
    re, im, numerator: float64

# Allow for the next fast length, FFT scratch and byte-sized offsets.
const MaxLength = high(int) div (64 * sizeof(float64))

proc badGeophone(msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, msg)

func initGeophone*(naturalHz, damping: float64): Geophone =
  ## Sets the natural frequency in Hz and damping as a fraction of critical.
  ## Raises `ValueError` unless the frequency is finite and positive and
  ## damping is in (0, 2].
  if not (naturalHz > 0 and naturalHz < Inf):
    badGeophone("the natural frequency must be finite and positive, got " & $naturalHz & " Hz")
  if not (damping > 0 and damping <= 2):
    badGeophone("damping must be a fraction of critical between 0 (exclusive) and 2, " &
      "got " & $damping & ". Enter 0.70 for 70%.")
  Geophone(naturalHz: naturalHz, damping: damping)

func checkGeophone(g: Geophone) =
  if g.naturalHz == 0:
    badGeophone("set the geophone's natural frequency and damping with initGeophone")

func checkHz(hz: float64) =
  if not (hz >= 0 and hz < Inf):
    badGeophone("the frequency must be finite and nonnegative, got " & $hz & " Hz")

func checkLowest(lowestHz: float64) =
  if not (lowestHz > 0 and lowestHz < Inf):
    badGeophone("the lowest frequency must be finite and positive, got " & $lowestHz & " Hz")

func checkLimit(limitDb: float64) =
  if not (limitDb >= 0):
    badGeophone("the lift limit must be nonnegative, got " & $limitDb & " dB")

func parts(g: Geophone, hz: float64): ResponseParts =
  # H = numerator / (re - i*im). Normalize by r^2 above resonance.
  if hz <= g.naturalHz:
    let r = hz / g.naturalHz
    result = ResponseParts(re: r * r - 1, im: 2 * g.damping * r, numerator: r * r)
  else:
    let q = g.naturalHz / hz
    result = ResponseParts(re: 1 - q * q, im: 2 * g.damping * q, numerator: 1)

func response*(g: Geophone, hz: float64): GeophoneResponse =
  ## Returns the velocity response H at a finite, nonnegative frequency in Hz.
  ## At DC the gain is zero and phase is its low-frequency limit of π.
  ## Raises `ValueError` for an invalid frequency or an uninitialized geophone.
  g.checkGeophone()
  checkHz(hz)
  let p = g.parts(hz)
  GeophoneResponse(gain: p.numerator / hypot(p.re, p.im),
    phaseRad: arctan2(p.im, p.re))

func ramp(hz, lowestHz: float64): float64 =
  let a = sin(PI / 2 * clamp(2 * (hz / lowestHz) - 1, 0, 1))
  a * a

func correctionLiftDb*(g: Geophone, hz, lowestHz: float64, limitDb = 40.0): float64 =
  ## Returns the correction's amplitude in dB at `hz`, including the limit and
  ## the transition from `lowestHz/2` to `lowestHz`. A cut frequency gives `-Inf`.
  ## `Inf` disables the limit. Raises `ValueError` for an uninitialized
  ## geophone, invalid frequency, nonpositive or nonfinite `lowestHz`, or
  ## a negative or NaN limit.
  g.checkGeophone()
  checkHz(hz)
  checkLowest(lowestHz)
  checkLimit(limitDb)
  let taper = ramp(hz, lowestHz)
  result = -Inf
  if taper > 0:
    let p = g.parts(hz)
    let inverseDb = 20 * log10(hypot(p.re, p.im)) +
      40 * (log10(g.naturalHz) - log10(min(hz, g.naturalHz)))
    result = 20 * log10(taper) + min(limitDb, inverseDb)

func geophoneMargin*(dtMs, lowestHz: float64): int =
  ## Context on each end in samples, without building an FFT plan. See the
  ## plan's `requiredMargin` for the error it leaves.
  ## Raises `ValueError` for invalid sampling or cutoff or unrepresentable padding.
  checkLowest(lowestHz)
  let nyquist = 500 / dtMs
  if not (dtMs > 0 and dtMs < Inf and nyquist > 0 and nyquist < Inf):
    badGeophone("the sample interval must give a finite and positive sample rate, got " &
      $dtMs & " ms")
  if lowestHz > nyquist:
    badGeophone("the lowest frequency " & $lowestHz & " Hz is above Nyquist (" &
      $nyquist & " Hz)")
  let pad = ceil(2400 / (lowestHz * dtMs))
  if pad > float64(MaxLength div 2):
    badGeophone("the lowest frequency requires too much zero padding, got " & $lowestHz & " Hz")
  int(pad)

proc initGeophonePlan*(T: typedesc[SampleType], g: Geophone, dtMs: float64,
    samples: int, lowestHz: float64, limitDb = 40.0): GeophonePlan[T] =
  ## Builds the correction for traces up to `samples` long at `dtMs` ms.
  ## Raises `ValueError` as `correctionLiftDb` and `geophoneMargin`, for an
  ## unsupported trace length, or if the gain overflows the sample type.
  g.checkGeophone()
  checkLimit(limitDb)
  let pad = geophoneMargin(dtMs, lowestHz)
  if samples < 1 or samples > MaxLength - 2 * pad:
    badGeophone("the trace length is outside the supported range, got " & $samples & " samples")
  let nyquist = 500 / dtMs
  result.samples = samples
  result.pad = pad
  result.marginMs = float64(pad) * dtMs
  result.fft = initFftPlan(T, nextFastLen(samples + 2 * result.pad))
  result.re = newSeq[T](result.fft.bins)
  result.im = newSeq[T](result.fft.bins)
  let last = result.fft.bins - 1
  let first = int(floor(lowestHz / nyquist * float64(last) / 2)) + 1
  let limit = pow(10.0, limitDb / 20)
  for k in first .. last:
    let hz = nyquist * (float64(k) / float64(last))
    let p = g.parts(hz)
    let norm = hypot(p.re, p.im)
    let gain = ramp(hz, lowestHz) * min(limit, norm / p.numerator)
    if not (float64(T(gain)) < Inf):
      badGeophone("the geophone correction gain overflows " & $T & " at " & $hz & " Hz")
    result.re[k] = T(gain * (p.re / norm))
    result.im[k] = T(-gain * (p.im / norm))
  # The self-conjugate Nyquist bin can only carry a real multiplier.
  result.im[last] = 0

func requiredMargin*[T](plan: GeophonePlan[T]): int {.inline, raises: [].} =
  ## Samples of context on each end, rounded up from 2.4 cycles at the cutoff.
  ## On synthetic white noise, a trace cut with this context had an rms error
  ## of 0.4 to 2.3 % with a 40 dB limit, up to 3.9 % from 1 Hz with no limit,
  ## and under 0.5 % with twice the context. A single short window can be
  ## further off.
  plan.pad

func marginMs*[T](plan: GeophonePlan[T]): float64 {.inline, raises: [].} =
  ## The required context on each end in milliseconds (`requiredMargin`).
  plan.marginMs

func workspaceSize*[T](plan: GeophonePlan[T]): WorkspaceSize {.raises: [].} =
  ## Scratch for one trace. Reserve it once per processing thread.
  result = plan.fft.workspaceSize(batched = false)
  let extra = plan.fft.len + 2 * plan.fft.bins
  when T is float32: result.f32 += extra
  else: result.f64 += extra

proc multiplySpectrum[T](re {.noalias.}, im {.noalias.}: var openArray[T],
    gainRe, gainIm: openArray[T]) {.noinline, raises: [].} =
  {.push boundChecks: off, overflowChecks: off, infChecks: off, nanChecks: off.}
  for k in 0 ..< re.len:
    let a = re[k]
    let b = im[k]
    re[k] = a * gainRe[k] - b * gainIm[k]
    im[k] = a * gainIm[k] + b * gainRe[k]
  {.pop.}

proc subtractLine[T](dst: var openArray[T], x: openArray[T], a, b: float64) {.raises: [].} =
  {.push boundChecks: off, overflowChecks: off, infChecks: off, nanChecks: off.}
  for i in 0 ..< x.len:
    dst[i] = T(float64(x[i]) - (a + b * float64(i)))
  {.pop.}

proc applyGeophone*[T: SampleType](plan: GeophonePlan[T], x: var openArray[T],
    ws: var Workspace) {.raises: [].} =
  ## Restores one trace in place. Needs a constructed plan, at most its
  ## planned sample count, and a reserved workspace. The least-squares line is
  ## removed and not restored. An empty trace is left alone. Nonfinite input
  ## makes that trace NaN.
  doAssert plan.re.len > 0, "a GeophonePlan must come from initGeophonePlan"
  doAssert x.len <= plan.samples, "a trace longer than the geophone plan's samples"
  if x.len != 0:
    let n = plan.fft.len
    let bins = plan.fft.bins
    let scratch = plan.fft.workspaceSize(batched = false)
    let at = when T is float32: scratch.f32 else: scratch.f64
    let buf = ws.scratch(T, n + 2 * bins, at)
    let reLast = n + bins - 1
    let imLast = reLast + bins
    let xp = cast[ptr UncheckedArray[T]](addr x[0])
    let (a, b) = trendOf(trLinear, xp, x.len)
    zeroMem(buf, plan.pad * sizeof(T))
    subtractLine(buf.toOpenArray(plan.pad, plan.pad + x.len - 1), x, a, b)
    let endAt = plan.pad + x.len
    zeroMem(addr buf[endAt], (n - endAt) * sizeof(T))
    plan.fft.forward(buf.toOpenArray(0, n - 1), buf.toOpenArray(n, reLast),
      buf.toOpenArray(reLast + 1, imLast), ws)
    multiplySpectrum(buf.toOpenArray(n, reLast), buf.toOpenArray(reLast + 1, imLast),
      plan.re, plan.im)
    plan.fft.inverse(buf.toOpenArray(n, reLast), buf.toOpenArray(reLast + 1, imLast),
      buf.toOpenArray(0, n - 1), ws)
    copyMem(addr x[0], addr buf[plan.pad], x.len * sizeof(T))
