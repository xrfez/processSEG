## Velocity analysis of one gather: how well each trial velocity flattens it
## at each time (`semblanceInto`), and where one does best (`semblancePeaks`).
##
## ```nim
## var velocities: seq[float64]
## for i in 0 .. 50: velocities.add 1500 + 50 * float64(i)
## let axis = SemblanceAxis(startMs: 0, intervalMs: 4 * meta.dtMs, count: 750)
## var ws = initWorkspace()
## ws.reserve(semblanceWorkspace(float32, meta.len, meta.dtMs, axis, windowMs = 40))
## var panel = newSeq[float32](velocities.len * axis.count) # [velocities, times]
## let used = semblanceInto(samples, meta, velocities, axis, windowMs = 40,
##   initNmoParams(maxStretch = 0.5), panel, ws)
## let best = semblancePeaks(panel, velocities, axis, minValue = 0.3,
##   minDistanceMs = 40, maxPeaks = 20)
## for p in best.peaks: echo p.timeMs, " ms ", p.velocity, " m/s ", p.value
## ```
##
## **Semblance.** The gather is NMO corrected with one RMS velocity, constant
## in time. With `N` traces `xᵢ` that have a sample at the zero-offset time
## `t`, and the window `W` of samples around an output time:
##
##     C(t) = (Σᵢ xᵢ(t))² / N      E(t) = Σᵢ xᵢ(t)²
##     β    = Σ_W C / Σ_W E
##
## `β` runs from 0 to 1: 1 for the same samples on every trace, about `1/N`
## for noise alone (the same `C` and `E` as in `qc/snr`, "Coherence SNR").
## So where a mute leaves few traces, noise alone reads higher: two traces
## can agree by chance, and one always agrees with itself. A value is judged
## only where every time of its window, from time 0 on, has `minTraces` traces
## (8 unless the caller says otherwise).
##
## **Assumption.** The amplitudes vary little with offset. A trace much
## louder than the others lowers `β` at every velocity. Nothing here gains or
## filters: run a flow (`pipeline`) on the gather first.
##
## **Samples that count.** A trace has a sample at `t` when every recorded
## sample NMO interpolates from lies in its `liveSpan` (`stack/stack`: first
## to last non-zero sample), so mutes and zero padding are no trace, not
## zeros; zeros inside the span count. Times stretched more than the
## `maxStretch` of the `NmoParams` are left out, the mute's ramp too: its
## `taperMs` is not used.
##
## **The window** holds the samples within `windowMs / 2` of the output time,
## at the gather's interval: always an odd number, one for a `windowMs` below
## two intervals. It reaches past the ends of the output axis where there is
## data, so a value does not depend on where the axis starts or ends. NMO
## stretches a wavelet more on the far traces, so a window longer than the
## wavelet's middle lobe (about 12 ms at 30 Hz) lowers the best value and
## flattens its top: the maximum then lies up to half a window from the event.
## When the event's velocity lies between two trials, the maximum can also be
## on a side lobe of the wavelet. A smaller `maxStretch` helps against both.
##
## **NaN** means the semblance cannot be judged: no time in the window has two
## traces, or those that do have no energy (or one beyond the float64 range).
##
## Cost: about one NMO (`nmoSlothInto`) of the gather per trial velocity,
## whatever the window.

import std/[algorithm, math]
import parseSEG
import ../core/[rows, types, workspace]
import ../stack/[nmo, stack]

export NmoParams, initNmoParams

# `coherentEnergy` divides under a condition: GCC packs that only when told
# that floating-point operations do not trap (nothing here reads the flags).
{.localPassC: "-fno-trapping-math".}

type
  SemblanceAxis* = object
    ## The output times of a semblance panel: `startMs + k·intervalMs` for
    ## `k` in `0 ..< count`, zero-offset times in ms.
    startMs*, intervalMs*: float64
    count*: int

  SemblancePeak* = object
    ## A local maximum of a semblance panel: zero-offset time in ms, RMS
    ## velocity, and the semblance there.
    timeMs*, velocity*, value*: float64

  SemblancePeaks* = object
    ## What `semblancePeaks` finds.
    peaks*: seq[SemblancePeak] ## From the largest value down.
    atEdge*: int
      ## Maxima left out because they lie on the first or last trial velocity:
      ## above 0, try velocities further out.

  FineAxis = object
    # The columns NMO fills: the output axis at the gather's interval, with
    # `half` more columns before its start and after its end. Output time `k`
    # is column `half + k * step`.
    startMs, dtMs: float64
    step, half, cols: int

  F64 = ptr UncheckedArray[float64]

const
  DefaultSemblanceMinTraces* = 8
    ## The `minTraces` of `semblanceInto` unless the caller says otherwise.
  colSlack = 1e-6        # a sample this near to the end of a span, in columns, is in it
  maxFineCols = 1 shl 24 # above 9 hours at 2 ms: a mistaken unit, not a panel

proc badSemblance(msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, msg)

proc checkAxis(axis: SemblanceAxis) =
  if axis.startMs.classify in {fcNan, fcInf, fcNegInf}:
    badSemblance("the axis' startMs must be finite, got " & $axis.startMs)
  if axis.intervalMs.classify != fcNormal or axis.intervalMs < 0:
    badSemblance("the axis' intervalMs must be finite and positive, got " & $axis.intervalMs)
  if axis.count < 1:
    badSemblance("the axis needs at least one time, got " & $axis.count)

func slothOf(velocity: float64): float64 {.inline, raises: [].} =
  1 / (velocity * velocity)

proc checkVelocities(velocities: openArray[float64]) =
  if velocities.len == 0:
    badSemblance("at least one trial velocity is needed")
  for i, v in velocities:
    if not (v > 0) or slothOf(v).classify != fcNormal:
      badSemblance("trial velocity " & $i & " must be finite and positive, got " & $v)

proc checkPanel(len, velocities, times: int, name: string) =
  if len div velocities != times or len mod velocities != 0:
    badSemblance(name & " holds " & $len & " values, the panel " & $velocities &
      " velocities of " & $times & " times")

proc fineAxis(axis: SemblanceAxis, dtMs, windowMs: float64): FineAxis =
  checkAxis(axis)
  if windowMs.classify != fcNormal or windowMs < 0:
    badSemblance("windowMs must be finite and positive, got " & $windowMs)
  let step = round(axis.intervalMs / dtMs)
  if step < 1 or not sameInterval(axis.intervalMs, step * dtMs):
    badSemblance("the axis' intervalMs must be a whole number of sample intervals (" & $dtMs &
      " ms), got " & $axis.intervalMs)
  let half = floor(windowMs / dtMs / 2 + colSlack)
  let cols = float64(axis.count - 1) * step + 1 + 2 * half
  if not (cols <= maxFineCols):
    badSemblance("the axis and its window span " & $cols & " samples, the most is " &
      $maxFineCols)
  FineAxis(startMs: axis.startMs - half * dtMs, dtMs: dtMs, step: int(step), half: int(half),
    cols: int(cols))

func stride(fine: FineAxis): int {.inline, raises: [].} =
  # Elements of one scratch buffer: a column more than the axis, in whole
  # cache lines for either sample type.
  (fine.cols + 1 + 15) div 16 * 16

func sizeFor(T: typedesc[SampleType], rows: int, fine: FineAxis): WorkspaceSize {.raises: [].} =
  # Float64 buffers: the sloth, Σx, Σx², the count and two block sums; one of
  # T for the corrected trace; two counters per row for its live span.
  when T is float32: WorkspaceSize(f32: fine.stride, f64: 6 * fine.stride, u32: 2 * rows)
  else: WorkspaceSize(f64: 7 * fine.stride, u32: 2 * rows)

proc semblanceWorkspace*(T: typedesc[SampleType], rows: int, dtMs: float64,
    axis: SemblanceAxis, windowMs: float64): WorkspaceSize =
  ## The scratch `semblanceInto` needs for a gather of `rows` rows of `T`
  ## sampled every `dtMs` ms (`meta.len`, `meta.dtMs`). It does not grow with
  ## the number of velocities. Raises `ValueError` for the `axis` and
  ## `windowMs` that `semblanceInto` refuses.
  sizeFor(T, rows, fineAxis(axis, dtMs, windowMs))

# ----------------------------------------------------------------- kernels --

{.push boundChecks: off, overflowChecks: off, rangeChecks: off.}

proc addTrace[T](sum {.noalias.}, energy {.noalias.}: F64,
    x {.noalias.}: ptr UncheckedArray[T], n: int) {.noinline, raises: [].} =
  # sum += x, energy += x².
  for j in 0 ..< n:
    let v = float64(x[j])
    sum[j] += v
    energy[j] += v * v

proc coherentEnergy(sum {.noalias.}, energy {.noalias.}, count {.noalias.}: F64,
    first, stop: int, least, unjudged: float64) {.noinline, raises: [].} =
  # Σx → C = (Σx)² / N. Where fewer than `least` traces have a sample, C is 0
  # and E is `unjudged`: NaN makes every window that holds the column NaN (the
  # block sums add only what lies in a window), 0 adds nothing.
  # sum · (sum / N) stays in range wherever E does.
  for j in first ..< stop:
    let judged = count[j] >= least
    let c = sum[j] * (sum[j] / count[j])
    let e = energy[j]
    sum[j] = (if judged: c else: 0.0)
    energy[j] = (if judged: e else: unjudged)

proc blockSums(v {.noalias.}, before {.noalias.}: F64, n, w: int) {.raises: [].} =
  # `v[k]` becomes the sum from `k` through the end of its block of `w`,
  # `before[k]` the sum from the block's start to before `k`. A window of `w`
  # from `a` is then `v[a] + before[a + w]`: only what lies in it is added, so
  # a quiet window after a loud one keeps its precision.
  var start = 0
  before[n] = 0
  while start < n:
    let stop = min(start + w, n)
    var sum = 0.0
    for k in start ..< stop:
      before[k] = sum
      sum += v[k]
    if stop == n and stop - start < w: before[n] = sum
    sum = 0
    for k in countdown(stop - 1, start):
      sum += v[k]
      v[k] = sum
    start = stop

{.pop.}

func finiteRow[T](x: openArray[T]): bool {.raises: [].} =
  result = true
  for v in x:
    if not (abs(v) < T(Inf)): return false

func covered(fine: FineAxis, firstMs, lastMs, moveout2: float64): Slice[int] {.raises: [].} =
  # The columns whose recorded time sqrt(t₀² + moveout2) lies in
  # firstMs .. lastMs, t₀ ≥ 0 (0 .. -1 when there are none; a NaN gives none).
  result = 0 .. -1
  let last2 = lastMs * lastMs - moveout2
  if lastMs >= 0: # a negative last2 makes b NaN
    let first2 = (if firstMs > 0: firstMs * firstMs - moveout2 else: 0.0)
    let a = ceil((sqrt(max(first2, 0.0)) - fine.startMs) / fine.dtMs - colSlack)
    let b = floor((sqrt(last2) - fine.startMs) / fine.dtMs + colSlack)
    if a < float64(fine.cols) and b >= 0:
      result = int(max(a, 0.0)) .. int(min(b, float64(fine.cols - 1)))

# --------------------------------------------------------------- semblance --

proc semblanceInto*[T: SampleType](b: RowBlock[T], meta: ChunkMeta,
    velocities: openArray[float64], axis: SemblanceAxis, windowMs: float64, nmo: NmoParams,
    dst: var openArray[float32], ws: var Workspace, stop: StopCheck = nil,
    minTraces = DefaultSemblanceMinTraces): int =
  ## The semblance of the gather `b`, as recorded (not NMO corrected), for each
  ## trial RMS velocity (in offset units per second, in any order) and each
  ## time of `axis`, into `dst[i * axis.count + k]`: 0 to 1, NaN where it
  ## cannot be judged. Changes no sample of `b`.
  ##
  ## With `siCubic` a trace has a sample one column inside each end of its
  ## `liveSpan` only, since the interpolation reads that far: at zero offset
  ## too, where the value read is a recorded sample itself.
  ##
  ## A value is NaN unless every time of its window, from time 0 on, has at
  ## least `minTraces` traces (2 or more): a few traces can agree by chance. A
  ## larger number leaves fewer noise maxima and more NaN at early times.
  ##
  ## Returns the number of rows used. Left out are rows that are not live,
  ## have an offset or `t0Ms` that is not finite, or a live sample that is not
  ## finite, or are all zero. The sign of an offset is ignored. `stop` (nil:
  ## never) is asked once per velocity, before it; true abandons the job and
  ## returns `Stopped`, and `dst` is then unspecified.
  ##
  ## Raises `ValueError` when `b` does not match `meta`; a velocity or
  ## `windowMs` is not finite and positive; the axis is empty, not finite, or
  ## its interval no whole number of `meta.dtMs`; the axis and its window span
  ## more than 2²⁴ samples; `minTraces` is below 2; `nmo` is a default; `dst` does not hold
  ## `velocities.len * axis.count` values; or `ws` is smaller than
  ## `semblanceWorkspace`. Allocates nothing.
  meta.checkShape(b)
  checkVelocities(velocities)
  if minTraces < 2:
    badSemblance("minTraces must be at least 2, got " & $minTraces)
  let fine = fineAxis(axis, meta.dtMs, windowMs)
  let mute = initNmoParams(nmo.interp, nmo.maxStretch) # raises for a default `nmo`
  checkPanel(dst.len, velocities.len, axis.count, "dst")
  if not ws.fits(sizeFor(T, b.len, fine)):
    badSemblance("the workspace holds " & $ws.capacity & "; reserve semblanceWorkspace first")
  let
    cols = fine.cols
    stride = fine.stride
    sloth = ws.scratch(float64, cols + 1)
    # Σx and Σx² of each column, then C and E, then their block sums.
    sum = ws.scratch(float64, cols, stride)
    energy = ws.scratch(float64, cols, 2 * stride)
    # The steps of N from column to column, then N.
    count = ws.scratch(float64, cols + 1, 3 * stride)
    sumBefore = ws.scratch(float64, cols + 1, 4 * stride)
    energyBefore = ws.scratch(float64, cols + 1, 5 * stride)
    # Each row's live span, first and one past the last (0, 0: not used).
    spans = ws.scratch(uint32, 2 * b.len)
    trace = when T is float32: ws.scratch(float32, cols + 1)
      else: ws.scratch(float64, cols + 1, 6 * stride)
    # Cubic interpolation reads one sample before and two after its column.
    margin = (if nmo.interp == siCubic: 1 else: 0)
    window = 2 * fine.half + 1
    # The first column at time 0 or later.
    zero = int(clamp(ceil(-fine.startMs / fine.dtMs - colSlack), 0.0, float64(cols)))
  var used = 0
  for r in 0 ..< b.len:
    spans[2 * r] = 0
    spans[2 * r + 1] = 0
    if meta.isLive(r) and abs(meta.keys(r).offset) < Inf and abs(meta.t0Ms(r)) < Inf:
      let n = meta.liveSamples(r, b.cols)
      let span = liveSpan(b.row(r, n))
      if span.len > 0 and finiteRow(b.row(r, n)):
        spans[2 * r] = uint32(span.a)
        spans[2 * r + 1] = uint32(span.b + 1)
        inc used
  for i, velocity in velocities:
    if stop != nil and stop(): return Stopped
    let s = slothOf(velocity)
    for j in 0 .. cols: sloth[j] = s
    for j in 0 ..< cols:
      sum[j] = 0
      energy[j] = 0
    for j in 0 .. cols: count[j] = 0
    for r in 0 ..< b.len:
      if spans[2 * r + 1] > 0:
        let startMs = meta.sampleTimeMs(r, 0)
        let x = 1000 * meta.keys(r).offset
        let at = fine.covered(startMs + float64(int(spans[2 * r]) + margin) * meta.dtMs,
          startMs + float64(int(spans[2 * r + 1]) - 1 - margin) * meta.dtMs, x * x * s)
        if at.len > 0:
          # One column more than is read: the stretch is measured from a
          # column to the next, and NMO mutes nothing in a lone column.
          let columns = at.len + 1
          let first = nmoSlothInto(b.row(r, meta.liveSamples(r, b.cols)), startMs,
            trace.toOpenArray(0, columns - 1), max(fine.startMs + float64(at.a) * fine.dtMs, 0.0),
            meta.dtMs, meta.keys(r).offset, sloth.toOpenArray(0, columns - 1), mute)
          if first < at.len:
            let a = at.a + first
            addTrace(cast[F64](addr sum[a]), cast[F64](addr energy[a]),
              cast[ptr UncheckedArray[T]](addr trace[first]), at.len - first)
            count[a] += 1
            count[at.b + 1] -= 1
    var n = 0.0
    for j in 0 ..< cols:
      n += count[j]
      count[j] = n
    coherentEnergy(sum, energy, count, 0, zero, float64(minTraces), 0.0)
    coherentEnergy(sum, energy, count, zero, cols, float64(minTraces), NaN)
    blockSums(sum, sumBefore, cols, window)
    blockSums(energy, energyBefore, cols, window)
    for k in 0 ..< axis.count:
      let a = k * fine.step
      let c = sum[a] + sumBefore[a + window]
      let e = energy[a] + energyBefore[a + window]
      # A NaN in E is a time with too few traces; 0 / 0 is no energy.
      dst[i * axis.count + k] = float32(c / e)
  used

proc semblanceInto*[T: SampleType](samples: Tensor[T], meta: ChunkMeta,
    velocities: openArray[float64], axis: SemblanceAxis, windowMs: float64, nmo: NmoParams,
    dst: var openArray[float32], ws: var Workspace, stop: StopCheck = nil,
    minTraces = DefaultSemblanceMinTraces): int =
  ## `semblanceInto` on a row-major `[rows, samples]` tensor.
  semblanceInto(rowBlock(samples), meta, velocities, axis, windowMs, nmo, dst, ws, stop, minTraces)

# ------------------------------------------------------------------- peaks --

func vertex(x, y: array[3, float64]): float64 {.raises: [].} =
  # Where the parabola through three points is greatest: x rises or falls, y[1]
  # is above y[0] and not below y[2], so that is between the outer two (at most
  # half way to one of them).
  let left = (x[1] - x[0]) * (y[1] - y[2])
  let right = (x[2] - x[1]) * (y[1] - y[0])
  x[1] - 0.5 * ((x[1] - x[0]) * left - (x[2] - x[1]) * right) / (left + right)

proc semblancePeaks*(panel: openArray[float32], velocities: openArray[float64],
    axis: SemblanceAxis, minValue, minDistanceMs: float64, maxPeaks: int): SemblancePeaks =
  ## The local maxima of a `panel` from `semblanceInto` with the same
  ## `velocities`, here strictly rising, and `axis`: cells of at least
  ## `minValue` that none of their neighbours (up to 8) exceeds.
  ##
  ## Peaks come from the largest value down, at most `maxPeaks`; one less than
  ## `minDistanceMs` from a larger peak is dropped, whatever its velocity (0
  ## drops none). Velocity and time lie on parabolas through the neighbours, in
  ## `1/V²` and in time, always between the two neighbours; `value` is the
  ## cell's own. A NaN neighbour is no neighbour: that velocity or time is then
  ## the cell's.
  ##
  ## A maximum on the first or last trial velocity is no peak, because the best
  ## velocity may lie outside them: it is counted in `atEdge` instead, as is one
  ## whose value continues unchanged to the last velocity. One on the first or
  ## last time of the axis is a peak with that time, though its event may lie
  ## outside the axis.
  ##
  ## Raises `ValueError` when a velocity is not finite and positive or they do
  ## not rise, the axis is empty or not finite, `panel` does not hold
  ## `velocities.len * axis.count` values, `minValue` is NaN, `minDistanceMs`
  ## is not finite or negative, or `maxPeaks` is below 1.
  checkVelocities(velocities)
  for i in 1 ..< velocities.len:
    if slothOf(velocities[i]) >= slothOf(velocities[i - 1]): # the peaks' parabolas need steps
      badSemblance("the trial velocities must rise: " & $velocities[i - 1] & " is followed by " &
        $velocities[i])
  checkAxis(axis)
  checkPanel(panel.len, velocities.len, axis.count, "panel")
  if minValue.isNaN:
    badSemblance("minValue must be a number")
  if not (minDistanceMs >= 0 and minDistanceMs < Inf):
    badSemblance("minDistanceMs must be finite and at least 0, got " & $minDistanceMs)
  if maxPeaks < 1:
    badSemblance("maxPeaks must be at least 1, got " & $maxPeaks)
  let (rows, cols) = (velocities.len, axis.count)
  template at(i, k: int): float32 = panel[i * cols + k]
  # The vertex along one direction, when it has a number on both sides.
  template refined(x, y: array[3, float64]): float64 =
    (if y[0].isNaN or y[2].isNaN: x[1] else: vertex(x, y))
  var found: seq[SemblancePeak]
  for i in 0 ..< rows:
    for k in 0 ..< cols:
      let v = at(i, k)
      if v >= minValue: # not NaN
        var greatest = true
        for ni in max(i - 1, 0) .. min(i + 1, rows - 1):
          for nk in max(k - 1, 0) .. min(k + 1, cols - 1):
            # Of equal neighbours the first is the maximum.
            let w = at(ni, nk)
            if w > v or (w == v and (ni, nk) < (i, k)): greatest = false
        if greatest:
          var last = i
          while last < rows - 1 and at(last + 1, k) == v: inc last
          if i == 0 or last == rows - 1:
            inc result.atEdge
          else:
            var timeMs = axis.startMs + float64(k) * axis.intervalMs
            if k > 0 and k < cols - 1:
              timeMs = refined([timeMs - axis.intervalMs, timeMs, timeMs + axis.intervalMs],
                [float64(at(i, k - 1)), float64(v), float64(at(i, k + 1))])
            let sloth = refined(
              [slothOf(velocities[i - 1]), slothOf(velocities[i]), slothOf(velocities[i + 1])],
              [float64(at(i - 1, k)), float64(v), float64(at(i + 1, k))])
            found.add SemblancePeak(timeMs: timeMs, velocity: 1 / sqrt(sloth), value: float64(v))
  found.sort(func (a, b: SemblancePeak): int = cmp(b.value, a.value))
  for peak in found:
    if result.peaks.len < maxPeaks:
      var apart = true
      for kept in result.peaks:
        if abs(kept.timeMs - peak.timeMs) < minDistanceMs: apart = false
      if apart: result.peaks.add peak
