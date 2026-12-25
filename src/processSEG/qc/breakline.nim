## Fits a one- or two-segment line to a record's first-break picks.
## Chooses between a doubtful pick and its earlier onset by that line.
## Interpolates missing times by position.

import std/[math, tables]
import ../core/types
import ./[breakfit, firstbreak, shotfit]

const
  BendSigmaShare* = 1.1
    ## In `fitBreakLine`'s all-confident-pick support test, the two-segment
    ## residual sigma may be at most this share of the straight line's.
  EarlierSigmaShare = 1.5
    # `chooseByLine` takes the line of the earlier onsets when its sigma is at
    # most this share of the later line's, or of `EarlierSigmaFloorMs`.
  EarlierSigmaFloorMs = 2.0

func keepsBend(offs, times, confidence: openArray[float64]; use: openArray[bool];
    fit: ShotFit; intercept, slope: float64): bool =
  result = false
  if fit.v2 > 0 and fit.v2 < Inf and fit.crossover > 0 and fit.crossover < Inf:
    var straight, bent: seq[float64]
    var beyond = 0
    for i in 0..<use.len:
      if use[i] and not fit.modelMs[i].isNaN:
        straight.add times[i] - (intercept + slope * offs[i])
        bent.add times[i] - fit.modelMs[i]
        if offs[i] > fit.crossover: inc beyond
    let (s1, s2) = (robustSigma(straight), robustSigma(bent))
    result = keepSecond(beyond, s1, s2)
    if not result and beyond >= MinSecondPicks:
      # A trim can start on the second segment and drop most of the first.
      # Count support for the bend even among picks the trim left out.
      let (cut1, cut2) = (max(TrimFloorMs, TrimSigmas * s1), max(TrimFloorMs, TrimSigmas * s2))
      var sup1, sup2 = 0
      for i in 0..<confidence.len:
        if confidence[i] >= ConfidentPick and not fit.modelMs[i].isNaN:
          if abs(times[i] - (intercept + slope * offs[i])) <= cut1: inc sup1
          if abs(times[i] - fit.modelMs[i]) <= cut2: inc sup2
      result = sup2 >= sup1 + MinSecondPicks and s2 <= BendSigmaShare * s1

proc fitBreakLine*(meta: ChunkMeta; picks: openArray[FirstBreakPick];
    mask: openArray[bool]): tuple[trimmed: Trimmed; fit: ShotFit] {.gcsafe, raises: [ValueError].} =
  ## Trims first-break picks in ms against absolute header offsets from `meta`.
  ## The shot fit uses row live status and spread positions from the source and
  ## receiver coordinates, with signed offsets, channels or row order as fallbacks.
  ## Only picks marked by `mask` count. Leave dead and failed rows out of
  ## `mask`, since the shot fit skips them but the straight-line fit can use them.
  ## A bend must pass `keepSecond`, or have at least `MinSecondPicks` picks past
  ## the crossover and that many more confident picks within the trim
  ## cutoff, with a residual sigma within `BendSigmaShare` of the line's.
  ## A single segment has `v2 = NaN` and `crossover = Inf`.
  ## `trimmed.trusted` indicates a usable trimmed model. `fit` describes the
  ## last successful fit, or is empty if none was made. Its diagnostics
  ## come from `fitShot` before the straight-line fallback.
  ## Raises `ValueError` unless all three inputs have the same row count.
  let n = meta.len
  if picks.len != n or mask.len != n:
    raise newException(ValueError, "fitBreakLine: " & $n & " rows, " & $picks.len &
      " picks, " & $mask.len & " mask entries")
  var offs, times, confidence = newSeq[float64](n)
  for i in 0..<n:
    offs[i] = abs(meta.keys(i).offset)
    times[i] = picks[i].timeMs
    confidence[i] = if mask[i]: picks[i].confidence else: 0.0
  var candidate = @picks
  var last: ShotFit
  # A rejected restart in trimmedModel can request the first result's mask again.
  var fitted = initTable[seq[bool], ShotFit]()
  let fitMask = proc (use: openArray[bool]): seq[float64] {.gcsafe, raises: [ValueError].} =
    let key = @use
    if key notin fitted:
      for i in 0..<n:
        candidate[i].confidence = if use[i]: confidence[i] else: 0.0
      var fit: ShotFit
      fitShot(meta, candidate, ShotFitParams(), fit)
      if fit.v1 > 0 and fit.v1 < Inf:
        let one = lineFit(offs, times, use)
        if one.ok:
          if not keepsBend(offs, times, confidence, use, fit, one.interceptMs, one.msPerUnit):
            fit.interceptMs = one.interceptMs
            fit.v1 = 1000 / one.msPerUnit
            fit.v2 = NaN
            fit.crossover = Inf
            for i in 0..<n:
              if not fit.modelMs[i].isNaN:
                fit.modelMs[i] = one.interceptMs + one.msPerUnit * offs[i]
        fitted[key] = fit
      else:
        fitted[key] = ShotFit()
    let fit = fitted[key]
    if fit.modelMs.len > 0: last = fit
    result = fit.modelMs
  # Only the local callback above is passed through ModelFn's broader effects.
  {.cast(gcsafe), cast(raises: [ValueError]).}:
    result.trimmed = trimmedModel(offs, times, confidence, fitMask)
  result.fit = last

func isDoubtful(pick, onset: FirstBreakPick): bool {.inline.} =
  # Two different times and no confidence: what `pickInto` gives a pick behind
  # an earlier onset. False for a NaN time, so for `noPick()` in either.
  pick.confidence == 0 and (pick.timeMs < onset.timeMs or onset.timeMs < pick.timeMs)

proc chooseByLine*(meta: ChunkMeta; picks, earlier: var openArray[FirstBreakPick];
    mask: openArray[bool]; params: FirstBreakParams): int {.gcsafe, raises: [ValueError].} =
  ## Gives each doubtful pick the one of its two times that the record's line
  ## supports, and returns the number of traces chosen. `picks` and `earlier`
  ## are one record's, as the `pickInto` with `earlier` fills them, and must be
  ## two arrays. `params` are the picker's (`plan.params`). `mask` is that of
  ## `fitBreakLine`: leave dead and failed rows out of it.
  ##
  ## A trace is doubtful when `mask` marks it, its pick has confidence 0 and
  ## `earlier` holds an onset at another time. No other trace is changed, and no
  ## pick moves to a time the picker did not find.
  ##
  ## `fitBreakLine` fits two lines: one with every doubtful trace on its later
  ## time, one with every doubtful trace on its earlier time, each with the
  ## confidence its `snrDb` gives (`confidence(params, snrDb)`). The earlier
  ## line is taken when it is trusted and its sigma is at most 1.5 times the
  ## later line's, or 3 ms if that is more or the later line is not trusted.
  ## Otherwise the later line is taken if it is trusted. Without a line nothing
  ## changes and the result is 0.
  ##
  ## A doubtful trace gets the time nearer the line taken (the later of two
  ## equally near), if it lies within `max(TrimFloorMs, TrimSigmas * sigma)` of
  ## it, with the confidence of its own SNR. `earlier` gets the other one, which
  ## after a choice of the earlier onset is the later pick. A trace with neither
  ## time that near, or without an offset, stays doubtful.
  ##
  ## Wrong when noise before the breaks lines up across the traces as tightly
  ## as the breaks do: the noise is then chosen, with confidence. The number of
  ## picks on a line does not count, so noise on part of the traces can do it.
  ##
  ## Costs two calls of `fitBreakLine`, and none without a doubtful trace.
  ## Raises `ValueError` unless all four inputs have the same row count.
  let n = meta.len
  if picks.len != n or earlier.len != n or mask.len != n:
    raise newException(ValueError, "chooseByLine: " & $n & " rows, " & $picks.len &
      " picks, " & $earlier.len & " earlier onsets, " & $mask.len & " mask entries")
  result = 0
  var doubtful: seq[int] = @[]
  var (late, early) = (@picks, @picks)
  for i in 0..<n:
    if mask[i] and isDoubtful(picks[i], earlier[i]):
      doubtful.add i
      # By time, not by array: a trace chosen before may have them swapped.
      if earlier[i].timeMs < picks[i].timeMs: early[i] = earlier[i]
      else: late[i] = earlier[i]
      late[i].confidence = confidence(params, late[i].snrDb)
      early[i].confidence = confidence(params, early[i].snrDb)
  if doubtful.len > 0:
    let lateLine = fitBreakLine(meta, late, mask).trimmed
    let earlyLine = fitBreakLine(meta, early, mask).trimmed
    # A line that is not trusted has a NaN sigma: as the earlier one it is never
    # taken, as the later one it leaves the floor (`max` passes over a NaN).
    let takeEarly =
      earlyLine.sigmaMs <= EarlierSigmaShare * max(lateLine.sigmaMs, EarlierSigmaFloorMs)
    if takeEarly or lateLine.trusted:
      let line = if takeEarly: earlyLine else: lateLine
      let cut = max(TrimFloorMs, TrimSigmas * line.sigmaMs)
      for i in doubtful:
        let earlyOff = abs(early[i].timeMs - line.model[i])
        let lateOff = abs(late[i].timeMs - line.model[i])
        if min(earlyOff, lateOff) <= cut: # false for a NaN model time
          if earlyOff < lateOff:
            picks[i] = early[i]
            earlier[i] = late[i]
          else:
            picks[i] = late[i]
            earlier[i] = early[i]
          inc result

func fillGaps*(times: openArray[float64]; maxGap = 5):
    tuple[times: seq[float64]; filled: int] =
  ## Copies finite times and fills non-finite positions by linear interpolation
  ## between the nearest finite times on either side. Each neighbour must be
  ## at most `maxGap` positions away. Other positions are NaN. Returns the
  ## times and the number of positions filled. Zero leaves gaps unfilled.
  ## Raises `ValueError` if `maxGap` is negative.
  if maxGap < 0:
    raise newException(ValueError, "fillGaps maxGap must be at least zero, got " & $maxGap)
  result = (newSeq[float64](times.len), 0)
  var previous = -1
  for i, time in times:
    if time.classify in {fcNan, fcInf, fcNegInf}:
      result.times[i] = NaN
    else:
      result.times[i] = time
      if previous >= 0:
        let left = times[previous]
        {.push boundChecks: off.}
        for k in previous + 1..<i:
          if k - previous <= maxGap and i - k <= maxGap:
            result.times[k] = left + (time - left) *
              float64(k - previous) / float64(i - previous)
            inc result.filled
        {.pop.}
      previous = i
