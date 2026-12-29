## Compares neighbouring picks by the waves around them on one receiver line.

import std/math
import parseSEG
import ../core/[rows, types]
import ./firstbreak

const
  MinNeighbours = 8 # Chosen for a local stack, not measured.
  NearShare = 0.3
  SweepShare = 0.5  # A window moved further than half a period sits on another cycle.

type
  CycleVerdict* = enum
    cvNone     ## Outside the line or mask, dead, failed, or without a pick.
    cvSame     ## The pick's wave agrees with its neighbours at their picks.
    cvOther    ## The wave fits better on another cycle than its neighbours.
    cvOpposite ## The wave fits upside down, as with a half cycle or reversed polarity.
    cvLate     ## The wave fits at the pick, with a local model residual jump.
    cvUnsure   ## The samples or neighbours give too little evidence.

  CycleParams* = object
    ## Window, search and comparison settings for `checkCycles`. Reach and
    ## `afterMs` are positive, `beforeMs` and `maxLagMs` are non-negative, and
    ## coherence and margin are in 0 .. 1. All times and thresholds are finite.
    reach*: int = 15 ## Places in the receiver order on each side.
    beforeMs*: float64 = 20 ## Window duration before the pick, in ms.
    afterMs*: float64 = 60 ## Window duration from the pick forward, in ms.
    maxLagMs*: float64 = 45 ## Largest tested lag in either direction, in ms.
    minCoherence*: float64 = 0.5 ## Minimum normalized correlation to judge a wave.
    margin*: float64 = 0.08 ## Required correlation advantage for another cycle.

  CycleRun* = object
    ## A span of one verdict in receiver order.
    first*, last*: int ## Inclusive positions in `order`.
    verdict*: CycleVerdict

  Window = object
    base, start, limit: int
    gain: float64

  CycleCheck* = object
    ## Cycle verdicts and reusable storage for one receiver line.
    verdict*: seq[CycleVerdict] ## One verdict per block row.
    runs*: seq[CycleRun]        ## Runs in receiver order.
    periodMs*: float64 = NaN    ## Period of the aligned stack in ms, NaN if unavailable.
    windows: seq[Window]
    stack, median: seq[float64]

func gainOf[T: SampleType](x: openArray[T]; start, width: int): float64 {.raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  let first = x[start]
  var energy = 0.0
  var varying = false
  for i in start ..< start + width:
    let v = float64(x[i])
    energy += v * v
    varying = varying or x[i] != first
  if varying and energy > 0 and energy < Inf:
    result = 1 / sqrt(energy)
  {.pop.}

proc accumulate[T: SampleType](x: openArray[T]; start: int; gain: float64;
    sum: var openArray[float64]) {.raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  for i in 0..<sum.len:
    sum[i] += gain * float64(x[start + i])
  {.pop.}

func correlation[T: SampleType](x: openArray[T]; start: int; stack: openArray[float64];
    stackGain: float64): float64 {.raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  var dot, energy = 0.0
  for i in 0..<stack.len:
    let v = float64(x[start + i])
    dot += v * stack[i]
    energy += v * v
  result = if energy > 0 and energy < Inf and stackGain > 0:
      dot / sqrt(energy) * stackGain
    else: NaN
  {.pop.}

func periodOf(stack: openArray[float64]): int {.raises: [].} =
  var crossed = false
  var peak = 0.0
  for lag in 1 ..< stack.len - 1:
    var ac = 0.0
    {.push boundChecks: off, overflowChecks: off.}
    for i in 0 ..< stack.len - lag:
      ac += stack[i] * stack[i + lag]
    {.pop.}
    crossed = crossed or ac <= 0
    if crossed and ac > peak:
      peak = ac
      result = lag

func upperMedian(values: var openArray[float64]): float64 {.raises: [].} =
  # Quickselect keeps the upper of the two middle values, as in the alignment.
  let middle = values.len div 2
  var lo = 0
  var hi = values.high
  while lo < hi:
    let pivot = values[lo + (hi - lo) div 2]
    var i = lo
    var j = hi
    while i <= j:
      while values[i] < pivot: inc i
      while values[j] > pivot: dec j
      if i <= j:
        swap(values[i], values[j])
        inc i
        dec j
    if middle <= j: hi = j
    elif middle >= i: lo = i
    else: break
  values[middle]

func sampleStart(meta: ChunkMeta; r, before, limit: int; timeMs: float64): int =
  let t0 = meta.t0Ms(r)
  let col = round((timeMs - (if t0.isNaN: 0.0 else: t0)) / meta.dtMs -
    float64(meta.firstSample)) - float64(before)
  if col >= 0 and col <= float64(limit): int(col) else: -1

proc checkParams(p: CycleParams) =
  if p.reach < 1 or not (p.beforeMs >= 0 and p.beforeMs < Inf and
      p.afterMs > 0 and p.afterMs < Inf and p.maxLagMs >= 0 and p.maxLagMs < Inf and
      p.minCoherence >= 0 and p.minCoherence <= 1 and p.margin >= 0 and p.margin <= 1):
    raise newException(ValueError, "checkCycles: invalid cycle parameters")

proc checkCycles*[T: SampleType](b: RowBlock[T]; meta: ChunkMeta;
    picks: openArray[FirstBreakPick]; modelMs: openArray[float64]; order: openArray[int];
    mask: openArray[bool]; params: CycleParams; dst: var CycleCheck) =
  ## Says which picks sit on another cycle than their neighbours. Preserves
  ## every pick and its confidence. Pass the samples used for picking, including any
  ## smoothing. Give one receiver line in `order`, for example from
  ## `stationLines`. An unknown trace start is taken as 0 ms if a pick time
  ## is supplied. The mask selects rows as in `fitBreakLine`. A nonempty
  ## `modelMs` (for example `fitBreakLine`'s trusted model) lets the check
  ## recognise alike waves with local residual jumps as `cvLate`: the residual, less
  ## the lag at which the wave fits best, is more than 0.3 of a period from the local median.
  ##
  ## Alignment searches up to half the period of the stack cut at the picks,
  ## within `maxLagMs`. If that stack has no period, alignment uses the full
  ## `maxLagMs`, as the verdict search always does.
  ##
  ## Fewer than eight usable neighbours give `cvUnsure`. Eight is a heuristic
  ## choice. A run joins consecutive places in `order` with the
  ## same `cvOther`, `cvOpposite` or `cvLate`, skipping `cvNone` within the span.
  ##
  ## Most picks can be late together, and half a line on another cycle can
  ## escape the check. Where about half the picks are on each cycle, the half named
  ## can be the earlier one. Where the breaks step by nearly the half width of a guided
  ## search window, its edge cuts the picks and right ones are named. A stronger
  ## arrival crossing the first within the window can still cause right picks to
  ## be named. A real delay and a whole lost cycle look the same.
  ##
  ## Raises `ValueError` for mismatched row counts, repeated or out-of-range
  ## rows in `order`, or invalid parameters. After a raise `dst` holds no valid
  ## result; the next call resets it.
  meta.checkShape(b)
  params.checkParams()
  let n = b.len
  if picks.len != n or mask.len != n or (modelMs.len != 0 and modelMs.len != n):
    raise newException(ValueError, "checkCycles: picks, mask and any model must match the rows")
  dst.verdict.setLen(n)
  for v in dst.verdict.mitems: v = cvNone
  dst.periodMs = NaN
  dst.runs.setLen(n)
  dst.runs.setLen(0)
  for r in order:
    if r < 0 or r >= n:
      raise newException(ValueError, "checkCycles: row outside the block")
    if dst.verdict[r] != cvNone:
      raise newException(ValueError, "checkCycles: repeated row in order")
    dst.verdict[r] = cvUnsure

  dst.windows.setLen(n)
  dst.median.setLen(n)
  dst.stack.setLen(if n > MinNeighbours: b.cols else: 0)
  if order.len == 0: return
  let dt = meta.dtMs
  let width = int(min((params.beforeMs + params.afterMs) / dt, float64(b.cols) + 1))
  let before = int(min(params.beforeMs / dt, float64(b.cols)))
  let lag = int(min(params.maxLagMs / dt, float64(b.cols)))
  let reach = min(params.reach, order.len)

  var usable = 0
  for k, r in order:
    dst.windows[k] = Window(limit: -1)
    let p = picks[r]
    if not mask[r] or not meta.isLive(r) or p.col < 0 or not (abs(p.timeMs) < Inf):
      dst.verdict[r] = cvNone
    elif width >= 2:
      let limit = meta.liveSamples(r, b.cols) - width
      let start = sampleStart(meta, r, before, limit, p.timeMs)
      if start >= 0:
        let gain = gainOf(b.row(r), start, width)
        if gain > 0:
          dst.windows[k] = Window(base: start, start: start, limit: limit, gain: gain)
          inc usable

  if usable > MinNeighbours:
    template localStack: untyped = dst.stack.toOpenArray(0, width - 1)
    template window(k: int): untyped = dst.windows[k]

    var neighbours: int
    template update(k: int; sign: int) =
      if window(k).gain > 0:
        accumulate(b.row(order[k]), window(k).start, float64(sign) * window(k).gain, localStack)
        neighbours += sign

    template beginStack() =
      neighbours = 0
      for j in 0..<width: dst.stack[j] = 0
      for k in 0 .. min(reach, order.high): update(k, 1)

    template slide(k: int) =
      if k >= reach: update(k - reach, -1)
      if k + reach < order.high: update(k + reach + 1, 1)

    template stackAll() =
      for j in 0..<width: dst.stack[j] = 0
      for k, r in order:
        if window(k).gain > 0:
          accumulate(b.row(r), window(k).start, window(k).gain, localStack)

    # Swept further than half a period from the picks, a whole stretch of windows can
    # settle together on a later arrival that crosses the first.
    stackAll()
    let pickPeriod = periodOf(localStack)
    let sweepLag = if pickPeriod > 0: min(lag, int(SweepShare * float64(pickPeriod))) else: lag

    # The sweeps update each trace in order. Center the shifts on their median
    # after each sweep so the stack stays anchored to the prevalent cycle.
    for sweep in 1..4:
      beginStack()
      for k, r in order:
        update(k, -1)
        if window(k).limit >= 0 and neighbours >= MinNeighbours:
          let stackGain = gainOf(localStack, 0, width)
          var best = -Inf
          var start = window(k).base
          for c in max(0, window(k).base - sweepLag) ..
              min(window(k).limit, window(k).base + sweepLag):
            let score = correlation(b.row(r), c, localStack, stackGain)
            if score > best:
              best = score
              start = c
          let gain = gainOf(b.row(r), start, width)
          if gain > 0:
            window(k).start = start
            window(k).gain = gain
          else:
            window(k).start = window(k).base
            window(k).gain = gainOf(b.row(r), window(k).base, width)
        update(k, 1)
        slide(k)

      dst.median.setLen(0)
      for k in 0..<order.len:
        if window(k).gain > 0:
          dst.median.add float64(window(k).start - window(k).base)
      let center = int(upperMedian(dst.median))
      for k, r in order:
        if window(k).limit >= 0:
          window(k).start -= center
          let c = window(k).start
          window(k).gain = if c >= 0 and c <= window(k).limit:
              gainOf(b.row(r), c, width)
            else: 0.0

    stackAll()
    let period = periodOf(localStack)
    if period > 0:
      dst.periodMs = float64(period) * dt
      # Rounded down: a lag past the share is another cycle, however coarse the samples.
      let near = int(NearShare * float64(period))
      beginStack()
      for k, r in order:
        update(k, -1)
        if window(k).limit >= 0 and neighbours >= MinNeighbours:
          let stackGain = gainOf(localStack, 0, width)
          var best, here, opposite = -Inf
          var bestLag, oppositeLag = 0
          let base = window(k).base
          for c in max(0, base - lag) .. min(window(k).limit, base + lag):
            let score = correlation(b.row(r), c, localStack, stackGain)
            let shift = c - base
            if score > best: (best = score; bestLag = shift)
            if -score > opposite: (opposite = -score; oppositeLag = shift)
            if abs(shift) <= near and score > here: here = score
          if opposite >= params.minCoherence and opposite > best + params.margin and
              abs(oppositeLag) <= near:
            dst.verdict[r] = cvOpposite
          elif best >= params.minCoherence:
            if abs(bestLag) <= near:
              dst.verdict[r] = cvSame
              if modelMs.len != 0:
                let residual = picks[r].timeMs - modelMs[r]
                dst.median.setLen(0)
                for q in max(0, k - reach)..min(order.high, k + reach):
                  if window(q).limit >= 0:
                    let neighbour = order[q]
                    let value = picks[neighbour].timeMs - modelMs[neighbour]
                    if abs(value) < Inf: dst.median.add value
                if dst.median.len > 0 and abs(residual) < Inf:
                  # The found lag is picking scatter within the cycle, not lateness.
                  let late = residual - upperMedian(dst.median) + float64(bestLag) * dt
                  if abs(late) > NearShare * dst.periodMs:
                    dst.verdict[r] = cvLate
            elif best - here >= params.margin:
              dst.verdict[r] = cvOther
        update(k, 1)
        slide(k)

    var active = cvNone
    for k, r in order:
      let v = dst.verdict[r]
      if v in {cvOther, cvOpposite, cvLate}:
        if active == v:
          dst.runs[^1].last = k
        else:
          dst.runs.add CycleRun(first: k, last: k, verdict: v)
      if v != cvNone: active = v

proc checkCycles*[T: SampleType](samples: Tensor[T]; meta: ChunkMeta;
    picks: openArray[FirstBreakPick]; modelMs: openArray[float64]; order: openArray[int];
    mask: openArray[bool]; params: CycleParams; dst: var CycleCheck) =
  ## `checkCycles` on a row-major `[rows, samples]` tensor.
  checkCycles(rowBlock(samples), meta, picks, modelMs, order, mask, params, dst)
