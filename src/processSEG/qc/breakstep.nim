## Measures how the wave steps between traces in a caller's gather order.

import std/math
import parseSEG
import ../core/[rows, types]
import ./firstbreak

type
  WaveStepParams* = object
    ## Window and search of `waveSteps`, in ms. All times and thresholds are finite.
    beforeMs*: float64 = 50      ## Window before the model time.
    afterMs*: float64 = 100      ## Window from the model time on.
    maxStepMs*: float64 = 30     ## Reach of the search either way, in whole samples. An edge fit is
                                 ## inconclusive, so a step must be at least one sample smaller,
                                 ## before the model times' fractions of a sample are added.
    places*: int = 2             ## Later live neighbours compared with each trace, in caller order.
    minLikeness*: float64 = 0.75 ## Below it the pair cannot be judged.
    margin*: float64 = 0.08      ## Required lead over the fit with the other polarity.

  StepOutcome* = enum
    soNone     ## No pair: line end, dead or masked row, missing model, or window off the trace.
    soStep     ## The two waves are alike and `stepMs` holds.
    soOpposite ## Alike upside down, as with reversed polarity or half a cycle.
    soUnsure   ## Cannot judge: too little likeness, an edge fit, ambiguous polarity, or a
               ## search that the samples end or start too close to cover.

  WaveStep* = object
    ## One trace's wave against a later trace in the gather. Defaults to no pair.
    other*: int = -1         ## The later trace's row, or -1 for no pair.
    outcome*: StepOutcome    ## What the pair's model windows say.
    stepMs*: float64 = NaN   ## How much later the wave arrives on `other`, relative to each model.
    likeness*: float64 = NaN ## Correlation magnitude for `soStep` or `soOpposite`, in 0 .. 1.

  StepJump* = object
    ## Two picks that step where their waves do not.
    first*, second*: int ## Rows in caller order.
    jumpMs*: float64     ## The pick residual step less the wave step, in ms.
    likeness*: float64   ## Of the pair's wave step.

  LagPeak = tuple[lag, likeness: float64]

template lagSums*(a, b, sa, sb, width, cross, left, right: untyped;
    lanes: static int) =
  ## Internal sample-order sums for shot fitting and wave steps.
  template addProducts(x, y, xy, yy: untyped) =
    xy += x * y
    when lanes == 1: left += x * x
    yy += y * y
  for k in 0..<width:
    let x = float64(a[sa + k])
    when lanes == 1:
      let y = float64(b[sb + k])
      addProducts(x, y, cross, right)
    else:
      # The fixed window has the same energy at all lags.
      left += x * x
      for j in 0..<lanes:
        let y = float64(b[sb + k + j])
        addProducts(x, y, cross[j], right[j])

func lagPeaks*[T](a, b: openArray[T]; sa, sb, width, lo, hi: int):
    array[2, LagPeak] {.raises: [].} =
  ## Internal kernel. Both windows and the inclusive lag range must fit their arrays.
  {.push boundChecks: off, overflowChecks: off.}
  result = [(NaN, -Inf), (NaN, -Inf)]
  template keep(offset: int; xy, xx, yy: float64) =
    if xx > 0 and yy > 0:
      # Taking the roots first keeps a small product of energies from underflowing.
      let c = xy / (sqrt(xx) * sqrt(yy))
      if c > result[0].likeness:
        result[0] = (float64(offset), c)
      if -c > result[1].likeness:
        result[1] = (float64(offset), -c)
  # Vectorize across lags without reordering the sums for any one lag.
  const Lanes = 4
  let stop = hi - ((hi - lo + 1) mod Lanes) + 1
  var offset = lo
  while offset < stop:
    let s2 = sb + offset
    var xx = 0.0
    var xy, yy: array[Lanes, float64]
    lagSums(a, b, sa, s2, width, xy, xx, yy, Lanes)
    for j in 0..<Lanes: keep(offset + j, xy[j], xx, yy[j])
    offset += Lanes
  for offset in stop..hi:
    let s2 = sb + offset
    var xy, xx, yy = 0.0
    lagSums(a, b, sa, s2, width, xy, xx, yy, 1)
    keep(offset, xy, xx, yy)
  {.pop.}

func modelCol(meta: ChunkMeta; row: int; modelMs: float64): float64 {.inline, raises: [].} =
  let t0 = meta.t0Ms(row)
  (modelMs - (if t0.isNaN: 0.0 else: t0)) / meta.dtMs - float64(meta.firstSample)

func compareWaves[T: SampleType](a, b: openArray[T]; sa, sb, width, lag: int;
    p: WaveStepParams; other: int; roundoff, dt: float64): WaveStep {.raises: [].} =
  result = WaveStep(other: other, outcome: soUnsure)
  # A cut lag range can hide the best fit, and a cycle away the wave still looks alike.
  if sb >= lag and sb + width + lag <= b.len:
    let peaks = lagPeaks(a, b, sa, sb, width, -lag, lag)
    let opposite = peaks[1].likeness > peaks[0].likeness
    let best = peaks[int(opposite)]
    let next = peaks[int(not opposite)]
    if abs(best.lag) < float64(lag) and best.likeness >= p.minLikeness and
        best.likeness > next.likeness and best.likeness - next.likeness >= p.margin:
      result.likeness = min(1.0, best.likeness)
      result.outcome = if opposite: soOpposite else: soStep
      if not opposite:
        result.stepMs = (best.lag + roundoff) * dt

proc waveSteps*[T: SampleType](b: RowBlock[T]; meta: ChunkMeta; modelMs: openArray[float64];
    order: openArray[int]; mask: openArray[bool]; params: WaveStepParams; dst: var seq[WaveStep]) =
  ## Measures each trace's wave against its next `places` live, unmasked traces in
  ## `order`. Pass any gather order, omitting rows as needed. A -1 breaks the
  ## order at a gap or line boundary. Pairs stay within each segment.
  ##
  ## Windows use `modelMs`. An unknown trace start is taken as 0 ms. A live
  ## neighbour without a fitting model window still takes a place. Similar
  ## noise can give a step too. Reads no picks and preserves the inputs.
  ## Steps are for neighbours. On one public vibrator line, adding them up ended after
  ## a median of four places and departed from the hand-set times.
  ##
  ## Reuses `dst`, with `places` consecutive slots per block row. Each pair
  ## appears once, under its earlier row in `order`. The lag search uses whole
  ## samples within `maxStepMs` and needs an interior peak. A neighbour whose
  ## samples do not reach `maxStepMs` past both ends of its window, as in a
  ## block cut from a longer record, gives `soUnsure`.
  ##
  ## Raises `ValueError` for mismatched row counts, repeated or invalid rows in
  ## `order`, or invalid parameters. `places` and `afterMs` must be positive,
  ## `beforeMs` and `maxStepMs` non-negative, and thresholds in 0 .. 1.
  ## After a raise, call again before using `dst`.
  meta.checkShape(b)
  let n = b.len
  if modelMs.len != n or mask.len != n:
    raise newException(ValueError, "waveSteps: model and mask must match the rows")
  let p = params
  if p.places < 1 or p.places > high(int) div sizeof(WaveStep) div max(1, n) or
      not (p.beforeMs >= 0 and p.beforeMs < Inf and p.afterMs > 0 and p.afterMs < Inf and
      p.maxStepMs >= 0 and p.maxStepMs < Inf and p.minLikeness >= 0 and p.minLikeness <= 1 and
      p.margin >= 0 and p.margin <= 1):
    raise newException(ValueError, "waveSteps: invalid step parameters")

  dst.setLen(n * p.places)
  for s in dst.mitems: s = WaveStep()
  for r in order:
    if r != -1:
      if r < 0 or r >= n:
        raise newException(ValueError, "waveSteps: row outside the block")
      let slot = r * p.places
      if dst[slot].other != -1:
        raise newException(ValueError, "waveSteps: repeated row in order")
      dst[slot].other = r
  for r in order:
    if r != -1:
      dst[r * p.places].other = -1

  let dt = meta.dtMs
  let before = round(p.beforeMs / dt)
  let width = max(2.0, before + round(p.afterMs / dt))
  if width <= float64(b.cols):
    let m = int(width)
    let lag = int(min(floor(p.maxStepMs / dt), float64(b.cols)))
    for i, r in order:
      if r != -1:
        if mask[r] and meta.isLive(r):
          let na = meta.liveSamples(r, b.cols)
          let ca = modelCol(meta, r, modelMs[r])
          let a = round(ca) - before
          if a >= 0 and a <= float64(na - m):
            var place = 0
            for j in i + 1..<order.len:
              let q = order[j]
              if q == -1 or place == p.places: break
              if mask[q] and meta.isLive(q):
                let nb = meta.liveSamples(q, b.cols)
                let cb = modelCol(meta, q, modelMs[q])
                let s = round(cb) - before
                if s >= 0 and s <= float64(nb - m):
                  let roundoff = (round(cb) - cb) - (round(ca) - ca)
                  dst[r * p.places + place] = compareWaves(b.row(r, na), b.row(q, nb),
                    int(a), int(s), m, lag, p, q, roundoff, dt)
                inc place

proc sortJumps(jumps: var openArray[StepJump]) {.raises: [].} =
  # An in-place min heap yields descending magnitudes without sort scratch.
  template sift(start, stop: int) =
    var parent = start
    while parent < stop div 2:
      var child = 2 * parent + 1
      if child + 1 < stop and abs(jumps[child + 1].jumpMs) < abs(jumps[child].jumpMs):
        inc child
      if abs(jumps[parent].jumpMs) <= abs(jumps[child].jumpMs): break
      swap(jumps[parent], jumps[child])
      parent = child
  for i in countdown(jumps.len div 2 - 1, 0): sift(i, jumps.len)
  for i in countdown(jumps.high, 1):
    swap(jumps[0], jumps[i])
    sift(0, i)

proc stepJumps*(picks: openArray[FirstBreakPick]; modelMs: openArray[float64];
    steps: openArray[WaveStep]; minConfidence = 0.5; minJumpMs = 12.0; dst: var seq[StepJump]) =
  ## Lists pairs whose pick residuals step apart from the wave by more than
  ## `minJumpMs`, largest magnitude first. Both picks need at least
  ## `minConfidence`. Only `soStep` pairs are listed, so a pair that cannot be
  ## judged is absent. `modelMs` must be the array `steps` were measured about:
  ## another model can give false jumps without an error. The pair alone cannot
  ## say which pick to move. With adjacent pairs, a run of picks late together
  ## shows only at its two ends.
  ## A positive jump means the second pick is later, or the first earlier,
  ## than the wave step supports.
  ##
  ## Reuses `dst`. Raises `ValueError` for mismatched row counts, invalid
  ## partner rows on `soStep` pairs, or thresholds outside finite non-negative
  ## ms and confidence in 0 .. 1. Call again after a raise before using `dst`.
  let n = picks.len
  if modelMs.len != n or
      (if n == 0: steps.len != 0 else: steps.len < n or steps.len mod n != 0):
    raise newException(ValueError, "stepJumps: model and step rows must match the picks")
  if not (minConfidence >= 0 and minConfidence <= 1 and minJumpMs >= 0 and minJumpMs < Inf):
    raise newException(ValueError, "stepJumps: invalid jump thresholds")
  dst.setLen(0)
  if steps.len > 0:
    let places = steps.len div n
    for i, step in steps:
      if step.outcome == soStep:
        let r = i div places
        let q = step.other
        if q < 0 or q >= n or q == r:
          raise newException(ValueError, "stepJumps: invalid partner row")
        if picks[r].confidence >= minConfidence and picks[q].confidence >= minConfidence:
          let jump = (picks[q].timeMs - modelMs[q]) - (picks[r].timeMs - modelMs[r]) - step.stepMs
          if abs(jump) > minJumpMs and abs(jump) < Inf:
            dst.add StepJump(first: r, second: q, jumpMs: jump, likeness: step.likeness)
    sortJumps(dst)
