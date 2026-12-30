## Finds the wave of a given pick on other traces in a caller's order.

import std/math
from parseSEG import SampleType
import ../core/[rows, types]
from ./breakstep import lagPeaks

type
  CarryParams* = object
    ## Window and search of `carryPicks`, in ms. All finite.
    beforeMs*: float64 = 20      ## Window before the given pick.
    afterMs*: float64 = 20       ## Window after it. It must end on the peak of the wave's first
                                 ## big swing or up to 10 ms after it: a small swing ahead of a
                                 ## big one is not enough. A longer window can drift to later
                                 ## arrivals.
    maxStepMs*: float64 = 20     ## Search either side of the expected time, in whole samples.
                                 ## An upright fit on the edge is refused, so the largest step found
                                 ## is one sample less. It must cover what the model leaves between
                                 ## two stations: more at wider spacing.
    firstStepMs*: float64 = 45   ## Search reach before a carried step or model step is available.
    minLikeness*: float64 = 0.75 ## Below it the trace cannot be judged.
    maxSkipped*: int = 5         ## Traces in a row without a time that a run steps over.
                                 ## One more ends it.
    places*: int = 50            ## The farthest trace from a given pick that can get a time.

  CarryOutcome* = enum
    coNone     ## Beyond a stop, a gap or `places`, or no given pick on its piece of `order`.
    coGiven    ## The caller's pick, as given.
    coCarried  ## The picked trace's wave was found here. `timeMs` holds.
    coUnlike   ## Cannot judge: weak likeness, an upright fit at the search's edge or a
               ## time outside the representable range. `likeness` tells the first two apart.
    coOpposite ## Alike upside down, as with a reversed trace or half a cycle. No time.
    coDead     ## Dead, failed or masked row, or a window outside the samples or without energy.

  CarriedPick* = object
    ## One trace's time from a given pick. Defaults to not reached.
    outcome*: CarryOutcome
    timeMs*: float64 = NaN   ## The given or carried time, in ms. NaN for the other outcomes.
    likeness*: float64 = NaN ## Correlation in 0 .. 1; the upside-down one's magnitude for
                             ## `coOpposite`. On `coUnlike`, below `minLikeness` the fit is
                             ## too weak; at or above it, it lay at the search's edge.
    source*: int = -1        ## Row that gave `timeMs`: the nearer pick that reached this trace.
    otherMs*: float64 = NaN  ## Other pick's time: farther, or nearer on a picked row. NaN if none.

  CarryRun* = object
    ## Two successive usable picks in a piece of `order`, and whether their carries meet.
    first*, second*: int       ## Their rows.
    overlap*: int              ## Traces with both times, including the picked rows when reached.
    disagreeMs*: float64 = NaN ## Median of the second time less the first, or NaN without overlap.
    spreadMs*: float64 = NaN   ## 10 to 90 % range of those differences, or NaN without overlap.

func finite(x: float64): bool {.inline, raises: [].} =
  abs(x) < Inf

func rank(differences: var openArray[CarryRun]; k: int): float64 {.raises: [].} =
  # Partition the scratch entries in place to keep the two output buffers reusable.
  var lo = 0
  var hi = differences.high
  while lo < hi:
    let pivot = differences[lo + (hi - lo) div 2].disagreeMs
    var i = lo
    var j = hi
    while i <= j:
      while differences[i].disagreeMs < pivot: inc i
      while differences[j].disagreeMs > pivot: dec j
      if i <= j:
        swap(differences[i], differences[j])
        inc i
        dec j
    if k <= j: hi = j
    elif k >= i: lo = i
    else: break
  differences[k].disagreeMs

proc carryPicks*[T: SampleType](b: RowBlock[T]; meta: ChunkMeta;
    givenMs, modelMs: openArray[float64]; order: openArray[int]; mask: openArray[bool];
    params: CarryParams; dst: var seq[CarriedPick]; runs: var seq[CarryRun]) =
  ## Finds each given pick's wave (`givenMs[row]` finite) on the other traces of `order`,
  ## both ways. Each comparison uses the picked trace itself to limit drift. The search
  ## is centred on the last time found plus the model's step. With an empty model or
  ## a missing model time position either end of the step, it projects the last carried step
  ## per place, or searches around the given time until it has a step to project.
  ## An unknown trace start is taken as 0 ms. The match uses whole samples and keeps
  ## the given pick's fraction of a sample. A pick on a later wiggle follows that wiggle
  ## where the waves agree.
  ##
  ## Each carry ends at the next usable pick, a gap (-1 in `order`), or its reach.
  ## Omitted rows are `coNone`. A given pick on an unusable row in `order` gives
  ## `coDead` and seeds no carry. Each usable pick
  ## keeps its time. Each other trace uses the nearer pick that reached it, with ties
  ## going to the earlier pick in `order`. On a picked row, `otherMs` shows the carried
  ## time of the nearer of the picks that reached it, with the same tie rule. Where only
  ## one pick reached it, that pick's time shows.
  ##
  ## Reuses `dst` (one per row) and `runs`. Raises `ValueError` for mismatched row
  ## counts, invalid or repeated rows in `order`, or invalid parameters. `afterMs`
  ## must be positive, `beforeMs`, the search reaches, `places` and `maxSkipped`
  ## non-negative, and `minLikeness` in 0 .. 1. After a raise, call again before
  ## using the outputs.
  meta.checkShape(b)
  let n = b.len
  if givenMs.len != n or modelMs.len notin [0, n] or mask.len != n:
    raise newException(ValueError, "carryPicks: given times, model and mask must match the rows")
  let p = params
  if p.places < 0 or p.maxSkipped < 0 or
      not (p.beforeMs >= 0 and p.beforeMs < Inf and p.afterMs > 0 and p.afterMs < Inf and
      p.maxStepMs >= 0 and p.maxStepMs < Inf and p.firstStepMs >= 0 and p.firstStepMs < Inf and
      p.minLikeness >= 0 and p.minLikeness <= 1):
    raise newException(ValueError, "carryPicks: invalid carry parameters")

  runs.setLen(0)
  dst.setLen(n)
  for pick in dst.mitems: pick = CarriedPick()
  for row in order:
    if row != -1:
      if row < 0 or row >= n:
        raise newException(ValueError, "carryPicks: row outside the block")
      if dst[row].source != -1:
        raise newException(ValueError, "carryPicks: repeated row in order")
      dst[row].source = row

  let dt = meta.dtMs
  let before = round(p.beforeMs / dt)
  let width = max(2.0, round(p.beforeMs / dt + p.afterMs / dt))
  let lag = int(min(floor(p.maxStepMs / dt), float64(b.cols)))
  let firstLag = int(min(floor(p.firstStepMs / dt), float64(b.cols)))
  template origin(row: int): float64 =
    (if meta.t0Ms(row).isNaN: 0.0 else: meta.t0Ms(row)) + float64(meta.firstSample) * dt
  template window(row: int; time: float64): float64 =
    round((time - origin(row)) / dt) - before
  template fits(start: float64; samples: int): bool =
    start >= 0 and start <= float64(samples) - width

  for row in order:
    if row != -1:
      dst[row] = CarriedPick()
      if finite(givenMs[row]):
        dst[row].outcome = coDead
        if mask[row] and meta.isLive(row):
          let len = meta.liveSamples(row, b.cols)
          let start = window(row, givenMs[row])
          if fits(start, len):
            let peaks = lagPeaks(b.row(row, len), b.row(row, len), int(start), int(start),
              int(width), 0, 0)
            if peaks[0].likeness > 0:
              dst[row] = CarriedPick(outcome: coGiven, timeMs: givenMs[row], likeness: 1, source: row)

  template walk(anchor, limit, direction: int; carryAt, attempt, visit: untyped) =
    block:
      let source = order[anchor]
      let given = givenMs[source]
      let start = int(window(source, given))
      let fraction = given - (origin(source) + (float64(start) + before) * dt)
      let widthSamples = int(width)
      let sourceLen = meta.liveSamples(source, b.cols)
      var lastRow = source
      var lastAt = anchor
      var time = given
      var step = 0.0
      var carryAt = anchor
      while carryAt != limit and abs(carryAt - anchor) < p.places:
        carryAt += direction
        let row = order[carryAt]
        var attempt = CarriedPick(outcome: coDead)
        if mask[row] and meta.isLive(row) and
            (dst[row].outcome == coGiven or not finite(givenMs[row])):
          let len = meta.liveSamples(row, b.cols)
          let modeled = modelMs.len > 0 and finite(modelMs[row]) and finite(modelMs[lastRow])
          let advance = if modeled: modelMs[row] - modelMs[lastRow]
            else: step * float64(abs(carryAt - lastAt))
          let expected = window(row, time + advance - fraction)
          if fits(expected, len):
            let s = int(expected)
            let reach = if not modeled and lastAt == anchor: firstLag else: lag
            let lo = -min(reach, s)
            let hi = min(reach, len - widthSamples - s)
            let peaks = lagPeaks(b.row(source, sourceLen), b.row(row, len), start, s,
              widthSamples, lo, hi)
            if peaks[0].likeness > -Inf:
              attempt.outcome = coUnlike
              attempt.likeness = clamp(peaks[0].likeness, 0.0, 1.0)
              if peaks[1].likeness > peaks[0].likeness and peaks[1].likeness >= p.minLikeness:
                attempt.outcome = coOpposite
                attempt.likeness = min(1.0, peaks[1].likeness)
              elif peaks[0].likeness >= p.minLikeness and peaks[0].lag > float64(lo) and
                  peaks[0].lag < float64(hi):
                let found = origin(row) + (expected + peaks[0].lag + before) * dt + fraction
                if finite(found):
                  attempt = CarriedPick(outcome: coCarried, timeMs: found,
                    likeness: min(1.0, peaks[0].likeness), source: source)
                  step = (found - time) / float64(abs(carryAt - lastAt))
                  time = found
                  lastRow = row
                  lastAt = carryAt
        visit
        if abs(carryAt - lastAt) > p.maxSkipped: break

  var left = -1
  var segmentStart = 0
  var previousSpan = 0
  for right in 0..order.len:
    if right == order.len or order[right] == -1:
      if left >= 0:
        walk(left, right - 1, 1, carryAt, attempt):
          dst[order[carryAt]] = attempt
      left = -1
      segmentStart = right + 1
    elif dst[order[right]].outcome == coGiven:
      if left < 0:
        walk(right, segmentStart, -1, carryAt, attempt):
          dst[order[carryAt]] = attempt
      else:
        let first = order[left]
        let second = order[right]
        let span = right - left
        let base = runs.len
        walk(left, right, 1, carryAt, attempt):
          if carryAt == right:
            dst[second].otherMs = attempt.timeMs
          else:
            dst[order[carryAt]] = attempt
        if finite(dst[second].otherMs):
          runs.add CarryRun(disagreeMs: givenMs[second] - dst[second].otherMs)
        walk(right, left, -1, carryAt, attempt):
          let row = order[carryAt]
          if carryAt == left:
            if attempt.outcome == coCarried:
              runs.add CarryRun(disagreeMs: attempt.timeMs - givenMs[first])
              if not finite(dst[first].otherMs) or span < previousSpan:
                dst[first].otherMs = attempt.timeMs
          else:
            let prior = dst[row]
            let near = right - carryAt < carryAt - left
            if attempt.outcome == coCarried and prior.outcome == coCarried:
              runs.add CarryRun(disagreeMs: attempt.timeMs - prior.timeMs)
              if near:
                dst[row] = attempt
                dst[row].otherMs = prior.timeMs
              else:
                dst[row].otherMs = attempt.timeMs
            elif attempt.outcome == coCarried or
                (prior.outcome != coCarried and (near or prior.outcome == coNone)):
              dst[row] = attempt
        let count = runs.len - base
        var run = CarryRun(first: first, second: second, overlap: count)
        if count > 0:
          template differences: untyped = runs.toOpenArray(base, runs.high)
          run.disagreeMs = 0.5 * rank(differences, (count - 1) div 2) +
            0.5 * rank(differences, count div 2)
          run.spreadMs = rank(differences, count * 9 div 10) - rank(differences, count div 10)
        runs.setLen(base)
        runs.add run
        previousSpan = span
      left = right
