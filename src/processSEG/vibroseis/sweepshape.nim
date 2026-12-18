## A reference's sweep read from its own samples: its first and last samples, the
## frequencies there and its length (`measureShape`), and whether two such sweeps are the
## same within the `Sweep*` tolerances (`compareShapes`).
##
## - The ends are read where the envelope crosses `SweepEndDb` below its peak and half the
##   peak, on the crests of `|x|` (one each half period), and taken on through the rest of a
##   cos² taper: the level lies a share of the taper in, half the peak half of it. The taper is
##   assumed to be cos²; another shape moves the ends by a share of its length. A sweep that
##   rises to that level from nothing within a half period (one starting at the record's first
##   sample, or after exact zeros) starts at its first sample that is not zero.
## - The frequencies are read off the phase of the analytic signal (`HilbertPlan`): the
##   least-squares quadratic through its unwrapped phase over `FitMs` (500 ms) from each
##   half-peak crossing inwards, taken on to the ends at its own rate. A tracked point's
##   instantaneous frequency is one sample's (±7 Hz with 20 % noise on an 8 Hz pilot); the
##   fit averages over the span.
## - `why` says why a shape is not read (`ShapeReason`); its numbers are then NaN or partial
##   and are not compared.
## - The caller holds the `HilbertPlan` beside its `Workspace`, one of each for a reference
##   length, as it holds an `FftPlan` or a `SweepTrackPlan`: `measureShape` only reads the
##   plan, and `hp.shapeWorkspace` is the scratch it needs. A row may be empty and a plan may
##   not: the plan is made for `max(x.len, 1)` samples, and an empty row reads as `srNoSweep`.
##
## ```nim
## let hp = initHilbertPlan(float32, max(x.len, 1)) # once for a reference length
## var ws = initWorkspace()
## ws.reserve(hp.shapeWorkspace)
## let shape = measureShape(x, track, dtMs, hp, ws) # track: the reference's own SweepTrack
## let diff = compareShapes(plan, shape, traceEndMs)
## ```

import std/math
import parseSEG
import ../core/workspace
import ../fft/hilbert
import sweeptrack

const
  SweepTimeSteps* = 1.0
    ## a sweep's end against a trace's agrees within this many tracked steps
    ## (`TrackParams.stepMs`, 10 ms): a sweep's first and last tracked points fall on that
    ## grid, so an identical sweep can read one step apart; two sweeps' lengths agree within
    ## one step at least (`SweepLengthShare`)
  SweepLengthShare* = 0.01
    ## two sweeps' lengths agree within this share of the planned one (10 s: 100 ms), or
    ## `SweepLengthFloorMs`, or one tracked step, whichever is the most: a taper of another
    ## length, or noise on the pilot, moves its ends by a few tens of ms
  SweepLengthFloorMs* = 50.0
    ## ... and never closer than this (a 2 s sweep: 50 ms, not 20)
  SweepHzSteps* = 1.0
    ## two sweeps' start (end) frequencies agree within this many times the frequency the
    ## sweep moves through in one tracked step at that end (8-80 Hz in 10 s: 0.07 Hz), or
    ## `SweepHzFloor`, or `SweepBandShare` of the band, whichever is the most
  SweepHzFloor* = 0.5
    ## ... and never closer than this many hertz: a frequency read off half a second of the
    ## sweep's phase and taken on through a taper to its end, whose place noise moves by a few
    ## tens of ms, is no finer
  SweepBandShare* = 0.01
    ## ... nor than this share of the planned band (8-80 Hz: 0.72 Hz)
  SweepEndDb* = -20.0
    ## a sweep's ends are read where its envelope crosses this level below its peak (and
    ## half the peak), well above the noise of a recorded pilot (-40 dB, the tracker's own
    ## level, lies in it)

  FitMs = 500.0
    ## the span of the sweep (from its half-peak point inwards) its start or end frequency is
    ## read from

type
  ShapeReason* = enum
    ## Why a sweep's shape is not read. The sentence for a value is its comment.
    srNone       ## No sentence: the shape is read.
    srNoSweep    ## its envelope is nowhere within `TrackParams().minReferenceDb` dB of its peak
    srFewPoints  ## too few points of it could be tracked
    srNoHalfPeak ## its envelope does not rise to half its peak
    srNoPhase    ## its frequency could not be read off its phase

  SweepShape* = object
    ## A reference's sweep as its own track reads it: the frequencies at the sweep's first
    ## and last samples (read off its phase near each end and taken on to them at their own
    ## rate) and its length; `why` says why there is none. Numbers not read are NaN.
    startHz*: float64 = NaN ## The frequency at the sweep's first sample.
    endHz*: float64 = NaN ## The frequency at its last sample.
    lengthMs*: float64 = NaN ## `lastMs - firstMs`.
    firstMs*: float64 = NaN ## The sweep's first sample, ms from the row's first.
    lastMs*: float64 = NaN ## Its last sample.
    startStepHz*: float64 = NaN ## The frequency moved through in one step at the start.
    endStepHz*: float64 = NaN ## ... and at the end.
    stepMs*: float64 = NaN ## The track's step (`TrackParams().stepMs` for one point).
    lastCut*: bool
      ## The envelope is still up at the row's last sample that is not zero: the sweep stops
      ## there with no taper, or the row does while the sweep runs (`compareShapes` tells
      ## which).
    why*: ShapeReason = srNoSweep ## `srNone` when the shape is read.

  ShapeDiff* = object
    ## Two read sweeps against each other (`compareShapes`); all false when either is not
    ## read.
    lengthOff*: bool ## The lengths differ beyond the tolerances.
    startOff*: bool ## The start frequencies do.
    endOff*: bool ## The end frequencies do.
    fails*: bool ## The pilot is another sweep than the plan, where its ends are read.

proc badShape(msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, msg)

func elems(s: WorkspaceSize; T: typedesc): int {.inline.} =
  when T is float32: s.f32 else: s.f64

func shapeWorkspace*[T](hp: HilbertPlan[T]): WorkspaceSize {.raises: [].} =
  ## The scratch `measureShape` needs with the plan `hp`: the plan's own `workspaceSize`,
  ## then `hp.samples` values of its sample type for the transform. Reserve it with
  ## `ws.reserve(hp.shapeWorkspace)` (`ws.reserve(hp)` holds the plan's own part only).
  ## Allocates nothing.
  result = hp.workspaceSize
  when T is float32: result.f32 += hp.samples
  else: result.f64 += hp.samples

func levelAtMs[T](x: openArray[T]; dtMs, level: float64;
    fromEnd: bool): tuple[ms: float64; rose: bool] {.raises: [].} =
  ## Where the envelope of `x` first reaches `level` (from its start, or from its end with
  ## `fromEnd`), in ms: read on the crests of `|x|` (one each half period), between the last
  ## crest below `level` and the first at it or above, so that a slow start is not late by a
  ## half period. When no crest comes before, it rose from nothing within a half period (a
  ## sweep from the record's first sample, or after exact zeros): its first sample that is not
  ## zero, `rose` true. NaN when no crest reaches it.
  {.push boundChecks: off.}
  result = (NaN, false)
  var (prevAt, prevV) = (-1, 0.0)
  for k in 1 ..< x.len - 1:
    let i = if fromEnd: x.len - 1 - k else: k
    let v = abs(float64(x[i]))
    if v > 0 and v >= abs(float64(x[i - 1])) and v >= abs(float64(x[i + 1])):
      if v >= level:
        if prevAt < 0:
          for q in 0 ..< x.len:
            let j = if fromEnd: x.len - 1 - q else: q
            if x[j] != 0: return (float64(j) * dtMs, true)
        let f = (level - prevV) / (v - prevV)
        return ((float64(prevAt) + f * float64(i - prevAt)) * dtMs, false)
      (prevAt, prevV) = (i, v)
  {.pop.}

func sweepEnds[T](x: openArray[T]; dtMs: float64): tuple[firstMs, lastMs, halfFromMs,
    halfToMs: float64; lastCut: bool] {.raises: [].} =
  ## The first and last samples (ms) of the sweep in `x`: where its envelope leaves zero, read
  ## where it crosses `SweepEndDb` below its peak and half the peak, and taken on through the
  ## rest of a cos² taper (that level lies a share of the taper in, half the peak half of it);
  ## a sweep that rises to that level from nothing within a half period starts there. With
  ## the half-peak crossings (`halfFromMs .. halfToMs`), the part of the sweep well above
  ## the noise. NaN without both levels. `lastCut`: the envelope is still at that level at
  ## the last sample that is not zero (the sweep stops there with no taper, or `x` does).
  result = (NaN, NaN, NaN, NaN, false)
  var peak = 0.0
  for v in x: peak = max(peak, abs(float64(v)))
  if not (peak > 0): return
  let low = pow(10.0, -abs(SweepEndDb) / 20)
  let share = 2 / PI * arcsin(sqrt(low)) # of the taper, at `low`
  for fromEnd in [false, true]:
    let a = levelAtMs(x, dtMs, low * peak, fromEnd)
    let b = levelAtMs(x, dtMs, 0.5 * peak, fromEnd)
    if not (a.ms.isNaN or b.ms.isNaN):
      let taper = if a.rose: 0.0 else: abs(b.ms - a.ms) / (0.5 - share)
      if fromEnd:
        (result.lastMs, result.halfToMs, result.lastCut) = (a.ms + share * taper, b.ms, a.rose)
      else: (result.firstMs, result.halfFromMs) = (a.ms - share * taper, b.ms)

func det(a, b, c, d, e, f, g, k, l: float64): float64 {.inline.} =
  a * (e * l - f * k) - b * (d * l - f * g) + c * (d * k - e * g)

func phaseLine[T](x, h: openArray[T]; lo, hi: int;
    dtMs: float64): tuple[hz, rate: float64] {.raises: [].} =
  ## The frequency (Hz) at sample `lo` and its rate (Hz per ms) of the least-squares
  ## quadratic through the unwrapped phase of the analytic signal `x + i·h` over samples
  ## `lo .. hi`: the sweep's frequency there, averaged over the span, as a tracked point's
  ## instantaneous frequency (one sample's, ±7 Hz with 20 % noise on an 8 Hz pilot) is not.
  assert lo >= 0 and hi < x.len and h.len == x.len
  var (s0, s1, s2, s3, s4, t0, t1, t2) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
  let mid = 0.5 * float64(lo + hi)
  var psi = 0.0
  {.push boundChecks: off.}
  for j in lo .. hi:
    if j > lo:
      # arg(z_j · conj(z_{j-1})): one sample's step, never a 2π jump
      let (a, b) = (float64(x[j]), float64(h[j]))
      let (c, d) = (float64(x[j - 1]), float64(h[j - 1]))
      psi += arctan2(b * c - a * d, a * c + b * d)
    let tau = (float64(j) - mid) * dtMs / 1000
    s0 += 1
    s1 += tau
    s2 += tau * tau
    s3 += tau * tau * tau
    s4 += tau * tau * tau * tau
    t0 += psi
    t1 += psi * tau
    t2 += psi * tau * tau
  {.pop.}
  # psi = c0 + c1·τ + c2·τ²: the normal equations, by Cramer's rule
  let dd = det(s0, s1, s2, s1, s2, s3, s2, s3, s4)
  if dd == 0 or dd.isNaN: return (NaN, NaN)
  let c1 = det(s0, t0, s2, s1, t1, s3, s2, t2, s4) / dd
  let c2 = det(s0, s1, t0, s1, s2, t1, s2, s3, t2) / dd
  let tauLo = (float64(lo) - mid) * dtMs / 1000
  ((c1 + 2 * c2 * tauLo) / (2 * PI), 2 * c2 / (2 * PI) / 1000)

proc measureShape*[T: SampleType](x: openArray[T]; track: SweepTrack; dtMs: float64;
    hp: HilbertPlan[T]; ws: var Workspace): SweepShape =
  ## The sweep of the reference `x` (at `dtMs`, the first sample at 0 ms) whose own track
  ## `track` is (`trackInto` of `x` against itself): its first and last samples, the
  ## frequencies there and its length (module documentation). `why` is `srNone` when the
  ## shape is read; otherwise the numbers are NaN, or partial with `srNoPhase`. An empty
  ## `x` is `srNoSweep`, whatever the track.
  ## `hp` is the caller's plan, only read: `initHilbertPlan(T, max(x.len, 1))`, held beside
  ## `ws` for each reference length. A plan for more samples takes `x` too and reads the
  ## same sweep, but its last bits can differ (the transform is padded to another length). `ws`
  ## must hold `hp.shapeWorkspace`. Neither holds anything reference-counted: both may be
  ## moved to another thread and used there.
  ## Raises `ValueError` for a `dtMs` not finite and positive, an `x` longer than the plan's
  ## samples or a workspace too small. Allocates nothing.
  if not (dtMs > 0 and dtMs < Inf):
    badShape("measureShape: dtMs must be finite and positive, got " & $dtMs)
  if x.len > hp.samples:
    badShape("measureShape: " & $x.len & " samples, the Hilbert plan takes " & $hp.samples)
  if not ws.fits(hp.shapeWorkspace):
    badShape("measureShape: the workspace holds " & $ws.capacity &
      "; reserve hp.shapeWorkspace, " & $hp.shapeWorkspace)
  result = SweepShape()
  let e = track.extent
  if x.len == 0 or e.startMs.isNaN or e.endMs.isNaN:
    result.why = srNoSweep
    return
  var tracked = 0
  for f in track.referenceHz:
    if not f.isNaN and f > 0: inc tracked
  if tracked < 3:
    result.why = srFewPoints
    return
  let ends = sweepEnds(x, dtMs)
  if ends.firstMs.isNaN or ends.lastMs.isNaN:
    result.why = srNoHalfPeak
    return
  let h = ws.scratch(T, x.len, at = hp.workspaceSize.elems(T))
  hp.hilbertInto(x, h.toOpenArray(0, x.len - 1), ws)
  let (a, b) = (int(round(ends.halfFromMs / dtMs)), int(round(ends.halfToMs / dtMs)))
  let span = int(round(FitMs / dtMs))
  if b - a < 2:
    result.why = srNoHalfPeak
    return
  let head = phaseLine(x, h.toOpenArray(0, x.len - 1), a, min(b, a + span), dtMs)
  let tailLo = max(a, b - span)
  let tail = phaseLine(x, h.toOpenArray(0, x.len - 1), tailLo, b, dtMs)
  result.stepMs = if track.len > 1: track.timeMs[1] - track.timeMs[0] else: TrackParams().stepMs
  result.startHz = head.hz - head.rate * (float64(a) * dtMs - ends.firstMs)
  result.endHz = tail.hz + tail.rate * (ends.lastMs - float64(tailLo) * dtMs)
  result.lengthMs = ends.lastMs - ends.firstMs
  (result.firstMs, result.lastMs, result.lastCut) = (ends.firstMs, ends.lastMs, ends.lastCut)
  result.startStepHz = abs(head.rate) * result.stepMs
  result.endStepHz = abs(tail.rate) * result.stepMs
  result.why = srNone
  if result.startHz.isNaN or result.endHz.isNaN or result.lengthMs.isNaN:
    # (a NaN compares as no difference: never the same sweep unread)
    result.why = srNoPhase

func compareShapes*(plan, pilot: SweepShape; traceEndMs: float64): ShapeDiff {.raises: [].} =
  ## Whether the recorded pilot's sweep `pilot` is the stored reference's `plan`: which of
  ## the length (within one tracked step, `SweepLengthShare` of the plan's length and
  ## `SweepLengthFloorMs`, the most of them), the start and the end frequency (within
  ## `SweepHzSteps` of a step's change, `SweepHzFloor` and `SweepBandShare` of the plan's
  ## band, the most of them) differ, and whether the pilot `fails`: it is another sweep, as a
  ## failing plan check is, whatever its phase where the two overlap. An end read outside the
  ## traces is no reading of the sweep's, and fails nothing (nor does the length): the
  ## pilot's end where its envelope is still up within one step of `traceEndMs` (the traces'
  ## end, the shortest of the pilot and the force traces: they stop while the sweep runs; a
  ## sweep that stops with no taper before them is read), or its start taken on to before the
  ## row's first sample (a taper that is not cos²). All false when either is not read.
  if plan.why != srNone or pilot.why != srNone: return ShapeDiff()
  let step = max(plan.stepMs, pilot.stepMs)
  let hzFloor = max(SweepHzFloor, SweepBandShare * abs(plan.endHz - plan.startHz))
  result = ShapeDiff(
    lengthOff: abs(plan.lengthMs - pilot.lengthMs) > max([SweepTimeSteps * step,
      SweepLengthShare * plan.lengthMs, SweepLengthFloorMs]),
    startOff: abs(plan.startHz - pilot.startHz) >
      max(SweepHzSteps * max(plan.startStepHz, pilot.startStepHz), hzFloor),
    endOff: abs(plan.endHz - pilot.endHz) >
      max(SweepHzSteps * max(plan.endStepHz, pilot.endStepHz), hzFloor))
  let tol = SweepTimeSteps * step
  let startRead = pilot.firstMs >= -tol
  let endRead = not (pilot.lastCut and pilot.lastMs >= traceEndMs - tol)
  result.fails = (result.startOff and startRead) or (result.endOff and endRead) or
    (result.lengthOff and startRead and endRead)
