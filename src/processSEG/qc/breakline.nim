## Fits a one- or two-segment line to a record's first-break picks.
## Chooses between a doubtful pick and its earlier onset by that line.
## Interpolates missing times by position.

import std/[math, sequtils, tables]
import ../core/types
import ./[breakfit, firstbreak, shotfit]

const
  BendSigmaShare* = 1.1
    ## In `fitBreakLine`'s all-confident-pick support test, the two-segment
    ## residual sigma may be at most this share of the straight line's.
  TightSigmaShare = 1.5
    # For `chooseByLine` a line is tight when its sigma is at most this share of
    # the other line's, or of `TightSigmaFloorMs`.
  TightSigmaFloorMs = 2.0

type
  LineVerdict* = enum
    ## What the two lines of `chooseByLine` say of a record.
    lvNoDoubt   ## No doubtful trace: no line was fitted.
    lvNoLine    ## No line to choose by.
    lvLater     ## The line with every doubtful trace on its later time was taken.
    lvEarlier   ## The line with every doubtful trace on its earlier time was taken.
    lvCompeting ## Both are good and they disagree: the library takes neither.

  PreferredLine* = enum
    ## The caller's word on which of two competing lines `chooseByLine` takes.
    plNone    ## Neither: the doubtful traces stay doubtful.
    plLater   ## The line of the later times.
    plEarlier ## The line of the earlier times.

  LineChoice* = object
    ## The result of `chooseByLine`.
    verdict*: LineVerdict
    chosen*: int ## The doubtful traces that were given a time.
    laterLine*, earlierLine*: Trimmed
      ## The line with every doubtful trace on its later time, and on its earlier
      ## time: the picks it keeps (`kept`, `used`), its `sigmaMs` and its times
      ## (`model`). Empty with a NaN sigma under `lvNoDoubt`.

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

proc fitBreakLineAt(meta: ChunkMeta; picks: openArray[FirstBreakPick];
    mask: openArray[bool]; minConfidence: float64):
    tuple[trimmed: Trimmed; fit: ShotFit] {.gcsafe, raises: [ValueError].} =
  let n = meta.len
  if picks.len != n or mask.len != n:
    raise newException(ValueError, "fitBreakLine: " & $n & " rows, " & $picks.len &
      " picks, " & $mask.len & " mask entries")
  var offs, times, confidence = newSeq[float64](n)
  for i in 0..<n:
    offs[i] = abs(meta.keys(i).offset)
    times[i] = picks[i].timeMs
    # The trim, bend support and shot fit use confidence only to admit a pick.
    confidence[i] = float64(mask[i] and picks[i].confidence >= minConfidence)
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
  if result.trimmed.trusted:
    result.trimmed.minConfidence = minConfidence
    result.fit.modelMs = result.trimmed.model
  else:
    result.fit.modelMs = newSeqWith(n, NaN)

proc fitBreakLine*(meta: ChunkMeta; picks: openArray[FirstBreakPick];
    mask: openArray[bool]; retryFrom = ConfidentPick):
    tuple[trimmed: Trimmed; fit: ShotFit] {.gcsafe, raises: [ValueError].} =
  ## Trims first-break picks in ms against absolute header offsets from `meta`.
  ## The shot fit uses row live status and spread positions from the source and
  ## receiver coordinates, with signed offsets, channels or row order as fallbacks.
  ## Only picks marked by `mask` count. Leave dead and failed rows out of
  ## `mask`, since the shot fit skips them but the straight-line fit can use them.
  ## A bend must pass `keepSecond`, or have at least `MinSecondPicks` picks past
  ## the crossover and that many more confident picks within the trim
  ## cutoff, with a residual sigma within `BendSigmaShare` of the line's.
  ## A single segment has `v2 = NaN` and `crossover = Inf`.
  ## The fit uses picks with confidence at or above `ConfidentPick` (0.5).
  ##
  ## Give a `retryFrom` below 0.5 only for records you know to be clean. If
  ## the picks from 0.5 give no trusted line, a second fit uses the picks at or
  ## above `retryFrom`. Its line is taken if it is trusted and keeps more than
  ## half the rows marked by `mask`. The measured value is 0.25 (9.5 dB with the
  ## default `FirstBreakParams`). At the default no second fit is made.
  ##
  ## The second line can lie on a later arrival stronger than the first. The
  ## share of rows it keeps does not tell: keeping more than half only rules out
  ## lines through noise. In 1,728 STA/LTA fits of short synthetic spreads with
  ## such an arrival, 163 lines from 0.5 lay on it, and 692 with a second fit
  ## from 0.25.
  ## `trimmed.minConfidence` gives the returned line's cutoff. Each pick keeps
  ## its SNR and confidence.
  ##
  ## The line follows the picks' place on the wavelet, not the onset, so its
  ## intercept and its times carry the picker's lag.
  ## `trimmed.trusted` indicates a fit usable on rows with finite model times.
  ## Both `trimmed.model` and `fit.modelMs` hold those times, with NaN at
  ## unsupported rows (`trimmedModel` says which). A record that is not trusted
  ## has an empty `trimmed.model`, and a `fit` that describes the last successful
  ## fit at 0.5, if any, with a NaN `modelMs` for every row. The diagnostics come
  ## from `fitShot` before the straight-line fallback.
  ## Raises `ValueError` unless `meta`, `picks` and `mask` have the same row
  ## count and `retryFrom` is above 0 and at most 0.5.
  if not (retryFrom > 0 and retryFrom <= ConfidentPick): # also refuses NaN
    raise newException(ValueError, "fitBreakLine: retryFrom must be above 0 and at most " &
      $ConfidentPick & ", got " & $retryFrom)
  result = fitBreakLineAt(meta, picks, mask, ConfidentPick)
  if retryFrom < ConfidentPick and not result.trimmed.trusted:
    let retry = fitBreakLineAt(meta, picks, mask, retryFrom)
    if retry.trimmed.trusted and retry.trimmed.used > mask.count(true) div 2:
      result = retry

func isDoubtful(pick, onset: FirstBreakPick): bool {.inline.} =
  # Two different times and no confidence: what `pickInto` gives a pick behind
  # an earlier onset. False for a NaN time, so for `noPick()` in either.
  pick.confidence == 0 and (pick.timeMs < onset.timeMs or onset.timeMs < pick.timeMs)

func isTight(line, other: Trimmed): bool {.inline.} =
  # False for a line that is not trusted, whose sigma is NaN. An untrusted
  # `other` leaves the floor, since `max` passes over a NaN.
  line.sigmaMs <= TightSigmaShare * max(other.sigmaMs, TightSigmaFloorMs)

func areApart(a, b: Trimmed; rows: openArray[int]): bool =
  # Whether two trusted lines differ by more than the trim's cut of the tighter
  # one on any of `rows`. False for a NaN model time.
  result = false
  let cut = max(TrimFloorMs, TrimSigmas * min(a.sigmaMs, b.sigmaMs))
  for i in rows:
    if abs(a.model[i] - b.model[i]) > cut: result = true

proc chooseByLine*(meta: ChunkMeta; picks, earlier: var openArray[FirstBreakPick];
    mask: openArray[bool]; params: FirstBreakParams;
    prefer = plNone): LineChoice {.gcsafe, raises: [ValueError].} =
  ## Gives each doubtful pick the one of its two times that the record's line
  ## supports, if the record has one such line. `picks` and `earlier` are one
  ## record's, as the `pickInto` with `earlier` fills them, and must be two
  ## arrays. `params` are the picker's (`plan.params`). `mask` is that of
  ## `fitBreakLine`: leave dead and failed rows out of it.
  ##
  ## A trace is doubtful when `mask` marks it, its pick has confidence 0 and
  ## `earlier` holds an onset at another time. No other trace is changed, and no
  ## pick moves to a time the picker did not find.
  ##
  ## Fit two lines at a minimum confidence of 0.5. One puts every doubtful
  ## trace on its later time and one puts every doubtful trace on its earlier
  ## time, each with the confidence its `snrDb` gives (`confidence(params, snrDb)`).
  ## A line is tight when it is trusted and its sigma is at most 1.5 times the
  ## other's, or 3 ms if that is more or the other is not trusted. The verdict is:
  ##
  ## - `lvCompeting`: both are tight and support a doubtful trace where they lie
  ##   more than `max(TrimFloorMs, TrimSigmas * sigma)` apart, with the smaller sigma.
  ##   Nothing changes unless `prefer` names a line, which is then taken;
  ## - `lvEarlier`: otherwise, the earlier line is tight and is taken;
  ## - `lvLater`: otherwise, the later line is trusted and is taken;
  ## - `lvNoLine`: otherwise. Nothing changes.
  ##
  ## `prefer` is used under `lvCompeting` only and does not change the verdict.
  ##
  ## With a line taken, a doubtful trace gets the time nearer it (the later of
  ## two equally near) if it lies within `TrimFloorMs` of it and has confidence
  ## above 0. Under `lvCompeting` the distance allowed is
  ## `max(TrimFloorMs, TrimSigmas * sigma)`. A trace where the line has no time
  ## (NaN) stays doubtful.
  ## `earlier` gets the other time, which after a choice of the earlier onset is
  ## the later pick. Every other trace stays doubtful, as one without an offset.
  ##
  ## A trace that was given a time keeps it, whatever a later call prefers. A trace
  ## left doubtful may be judged by a later call, from its own lines. `lvNoDoubt`
  ## comes only when no doubtful trace is left. Keep copies of `picks` and `earlier`
  ## before the call, or pick again, to change or undo a choice. Where two lines
  ## compete the result can depend on the order of the rows.
  ##
  ## Wrong when noise before the breaks lines up across the traces and only its
  ## line is tight: the noise is then chosen, with confidence.
  ##
  ## Costs two fits, and none without a doubtful trace.
  ## Raises `ValueError` unless all four inputs have the same row count.
  let n = meta.len
  if picks.len != n or earlier.len != n or mask.len != n:
    raise newException(ValueError, "chooseByLine: " & $n & " rows, " & $picks.len &
      " picks, " & $earlier.len & " earlier onsets, " & $mask.len & " mask entries")
  result = LineChoice(verdict: lvNoDoubt, laterLine: Trimmed(sigmaMs: NaN),
    earlierLine: Trimmed(sigmaMs: NaN))
  var doubtful: seq[int] = @[]
  var laterPicks, earlierPicks: seq[FirstBreakPick] = @[]
  for i in 0..<n:
    if mask[i] and isDoubtful(picks[i], earlier[i]):
      if doubtful.len == 0: (laterPicks, earlierPicks) = (@picks, @picks)
      doubtful.add i
      # By time, not by array: a trace chosen before may have them swapped.
      if earlier[i].timeMs < picks[i].timeMs: earlierPicks[i] = earlier[i]
      else: laterPicks[i] = earlier[i]
      laterPicks[i].confidence = confidence(params, laterPicks[i].snrDb)
      earlierPicks[i].confidence = confidence(params, earlierPicks[i].snrDb)
  if doubtful.len > 0:
    result.laterLine = fitBreakLineAt(meta, laterPicks, mask, ConfidentPick).trimmed
    result.earlierLine = fitBreakLineAt(meta, earlierPicks, mask, ConfidentPick).trimmed
    let earlierTight = isTight(result.earlierLine, result.laterLine)
    result.verdict =
      if earlierTight and isTight(result.laterLine, result.earlierLine) and
          areApart(result.laterLine, result.earlierLine, doubtful): lvCompeting
      elif earlierTight: lvEarlier
      elif result.laterLine.trusted: lvLater
      else: lvNoLine
    let takeEarlier = result.verdict == lvEarlier or
      (result.verdict == lvCompeting and prefer == plEarlier)
    let takeLater = result.verdict == lvLater or
      (result.verdict == lvCompeting and prefer == plLater)
    if takeEarlier or takeLater:
      let line = if takeEarlier: result.earlierLine else: result.laterLine
      # The library's own choice does not get looser with a loose line.
      let cut = if result.verdict == lvCompeting: max(TrimFloorMs, TrimSigmas * line.sigmaMs)
                else: TrimFloorMs
      for i in doubtful:
        let model = line.model[i]
        let earlierOff = abs(earlierPicks[i].timeMs - model)
        let laterOff = abs(laterPicks[i].timeMs - model)
        if min(earlierOff, laterOff) <= cut: # false for a NaN model time
          let onset = earlierOff < laterOff
          let taken = if onset: earlierPicks[i] else: laterPicks[i]
          if taken.confidence > 0:
            picks[i] = taken
            earlier[i] = if onset: laterPicks[i] else: earlierPicks[i]
            inc result.chosen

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
