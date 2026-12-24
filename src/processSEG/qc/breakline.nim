## Fits a one- or two-segment line to a record's first-break picks.
## Interpolates missing times by position.

import std/[math, tables]
import ../core/types
import ./[breakfit, firstbreak, shotfit]

const
  BendSigmaShare* = 1.1
    ## In `fitBreakLine`'s all-confident-pick support test, the two-segment
    ## residual sigma may be at most this share of the straight line's.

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
    mask: openArray[bool]): tuple[tr: Trimmed; fit: ShotFit] =
  ## Trims first-break picks in ms against absolute header offsets. Only
  ## picks marked by `mask` count toward the fit or bend support. A bend
  ## must pass `keepSecond`, or have at least `MinSecondPicks` picks past
  ## the crossover and that many more confident picks within the trim
  ## cutoff, with a residual sigma within `BendSigmaShare` of the line's.
  ## A single segment has `v2 = NaN` and `crossover = Inf`.
  ## `tr.trusted` indicates a usable trimmed model. `fit` describes the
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
  let fitMask = proc (use: openArray[bool]): seq[float64] =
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
  result.tr = trimmedModel(offs, times, confidence, fitMask)
  result.fit = last

func centresAround*(own: openArray[float64]; maxGap: Natural = 5):
    tuple[centres: seq[float64]; interpolated: int] {.raises: [].} =
  ## Copies finite times and fills non-finite positions by linear interpolation
  ## between the nearest finite times on either side. Each neighbour must be
  ## at most `maxGap` positions away. Other positions are NaN. Returns the
  ## times and the number of positions filled.
  result = (newSeq[float64](own.len), 0)
  var previous = -1
  for i, time in own:
    if time.classify in {fcNan, fcInf, fcNegInf}:
      result.centres[i] = NaN
    else:
      result.centres[i] = time
      if previous >= 0:
        let left = own[previous]
        {.push boundChecks: off.}
        for k in previous + 1..<i:
          if k - previous <= maxGap and i - k <= maxGap:
            result.centres[k] = left + (time - left) *
              float64(k - previous) / float64(i - previous)
            inc result.interpolated
        {.pop.}
      previous = i
