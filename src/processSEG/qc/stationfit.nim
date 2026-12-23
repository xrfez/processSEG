## Estimates a receiver position from its gather's first breaks. Assumes fixed shot positions
## and arrival times of the form constant plus distance divided by one apparent velocity.

import std/[algorithm, math]
from ./breakfit import medianIfCloser, MadToSigma
from ./breakrule import LeanMinTraces, LeanMinSpanDeg, MinLeanEigen, GuideMaxMs,
  LimitFloorMs, LimitSigmas

type
  StationFitWhy* = enum
    sfSuggested   ## A displacement is resolved and within reach.
    sfInPlace     ## The recorded position is within the ellipse or movement tolerance.
    sfTooFew      ## Too few usable picks with directions from the receiver.
    sfOneSided    ## The shot azimuths span too little of the circle.
    sfAlongLine   ## The shots are collinear or their directions poorly constrain one axis.
    sfNoBetter    ## No resolved fit with positive velocity improves on the recorded position.
    sfBeyondReach ## The fit requires a move beyond the guided picks' reach.

  StationFitParams* = object
    ## Limits for fitting and reporting a receiver position.
    minPicks*: int = LeanMinTraces           ## Minimum usable picks (at least five).
    minSpanDeg*: float64 = LeanMinSpanDeg    ## Minimum azimuth span in degrees (0 to 360).
    minAzimuthEigen*: float64 = MinLeanEigen ## Minimum azimuth scatter eigenvalue (0 to 0.5).
    minMoveM*: float64 = 5.0                 ## Displacement tolerance in metres.
    guideHalfWindowMs*: float64 = GuideMaxMs ## Half-window used to pick the gather, in ms.
    outlierFloorMs*: float64 = LimitFloorMs  ## Minimum absolute residual trim limit in ms.
    outlierSigmas*: float64 = LimitSigmas    ## Residual MAD sigmas used for the trim limit.

  StationFit* = object
    ## Fit and evidence. On refusal, only the reason, counts, available span and reach hold.
    why*: StationFitWhy = sfTooFew               ## Fit verdict.
    x*, y*: float64 = NaN                        ## Estimated easting and northing in metres.
    moveBy*: float64 = NaN                       ## Displacement from the recorded position in metres.
    bearing*: float64 = NaN ## Movement clockwise from north in degrees, NaN for zero movement.
    semiMajorM*, semiMinorM*: float64 = NaN      ## Semi-axes of the joint 95% ellipse in metres.
    ellipseBearing*: float64 = NaN               ## Major-axis bearing clockwise from north, in [0, 180).
    used*, leftOut*: int                         ## Retained picks and remaining input rows, including masked rows.
    sigmaBeforeMs*, sigmaAfterMs*: float64 = NaN ## RMS residuals on the same retained picks.
    velocity*: float64 = NaN                     ## Fitted apparent velocity in metres per second.
    constantMs*: float64 = NaN                   ## Fitted zero-distance intercept in ms.
    spanDeg*: float64 = NaN                      ## Azimuth span of retained picks in degrees, when evaluated.
    reachM*: float64 = NaN ## Guided half-window times fitted velocity, when evaluated (metres).

  Pick = object
    x, y, time: float64

  ArrivalModel = object
    x, y, constant, slope: float64

  Equations = object
    matrix: array[4, array[7, float64]]
    count: int
    rss: float64

  Solution = object
    step: array[4, float64]
    xx, xy, yy: float64
    ok: bool

  Coverage = object
    count: int
    spanDeg, eigen: float64
    collinear: bool

const SeedPicks = 384

func finite(value: float64): bool {.inline, raises: [].} =
  value.classify notin {fcNan, fcInf, fcNegInf}

proc badParams(message: string) {.noinline, noreturn.} =
  raise newException(ValueError, "fitStation: " & message)

func distance(p: Pick; x, y: float64): float64 {.inline, raises: [].} =
  sqrt((p.x - x)^2 + (p.y - y)^2)

func seedScore(picks: openArray[Pick]; trial: var ArrivalModel): float64 {.raises: [].} =
  # Fit a median of pair slopes, then a median intercept. Use the same fixed sample at
  # every grid point so changes in the score come from geometry.
  var ranges, scratch: array[SeedPicks, float64]
  let stride = (picks.len - 1) div SeedPicks + 1
  let n = (picks.len - 1) div stride + 1
  for i in 0..<n:
    ranges[i] = picks[i * stride].distance(trial.x, trial.y)
  var state = 42'u64
  var slopes = 0
  for pair in 0..<64:
    state = state * 6364136223846793005'u64 + 1
    let a = int((state shr 32) mod uint64(n))
    state = state * 6364136223846793005'u64 + 1
    let b = int((state shr 32) mod uint64(n))
    let delta = ranges[b] - ranges[a]
    if abs(delta) > 1e-10:
      let slope = (picks[b * stride].time - picks[a * stride].time) / delta
      if slope.finite:
        scratch[slopes] = slope
        inc slopes
  result = Inf
  if slopes > 0:
    trial.slope = medianIfCloser(scratch.toOpenArray(0, slopes - 1), Inf)
    if trial.slope > 0:
      for i in 0..<n:
        scratch[i] = picks[i * stride].time - trial.slope * ranges[i]
      trial.constant = medianIfCloser(scratch.toOpenArray(0, n - 1), Inf)
      for i in 0..<n:
        scratch[i] = abs(picks[i * stride].time - trial.constant - trial.slope * ranges[i])
      result = medianIfCloser(scratch.toOpenArray(0, n - 1), Inf)

func robustStart(picks: openArray[Pick]; halfWindowMs: float64): ArrivalModel {.raises: [].} =
  var origin = ArrivalModel()
  var best = seedScore(picks, origin)
  result = origin
  let reach = if best.finite: min(1.0, halfWindowMs / origin.slope) else: 1.0
  for step in [reach, reach * 0.5]:
    for ix in -1..1:
      for iy in -1..1:
        if ix != 0 or iy != 0:
          let az = hypot(float64(ix), float64(iy))
          var trial = ArrivalModel(x: step * float64(ix) / az, y: step * float64(iy) / az)
          let score = seedScore(picks, trial)
          if score < best:
            best = score
            result = trial
  if not best.finite:
    result.slope = NaN

func residuals(picks: openArray[Pick]; model: ArrivalModel;
    errors, scratch: var openArray[float64]) {.raises: [].} =
  {.push boundChecks: off.}
  for i, p in picks:
    let e = p.time - model.constant - model.slope * p.distance(model.x, model.y)
    errors[i] = e
    scratch[i] = e
  {.pop.}

func linearize(picks: openArray[Pick]; model: ArrivalModel; params: StationFitParams;
    errors, scratch: var openArray[float64]; kept: var openArray[bool]): Equations {.raises: [].} =
  residuals(picks, model, errors, scratch)
  let center = medianIfCloser(scratch, Inf)
  {.push boundChecks: off.}
  for i, e in errors:
    scratch[i] = abs(e - center)
  {.pop.}
  let sigma = MadToSigma * medianIfCloser(scratch, Inf)
  let limit = max(params.outlierFloorMs, params.outlierSigmas * sigma)
  {.push boundChecks: off.}
  for i, p in picks:
    let e = errors[i]
    kept[i] = abs(e - center) <= limit
    if kept[i]:
      let r = p.distance(model.x, model.y)
      let inverseR = if r > 0.0: 1.0 / r else: 0.0
      # The position columns are scaled by the slowness to put the normal
      # equations on comparable scales. Undo this scaling on the step and ellipse.
      let j = [(model.x - p.x) * inverseR, (model.y - p.y) * inverseR, 1.0, r]
      for a in 0..3:
        for b in 0..a:
          result.matrix[a][b] += j[a] * j[b]
        result.matrix[a][4] += j[a] * e
      result.rss += e * e
      inc result.count
  {.pop.}
  for a in 0..3:
    for b in 0..<a:
      result.matrix[b][a] = result.matrix[a][b]
  result.matrix[0][5] = 1
  result.matrix[1][6] = 1

func solve(equations: Equations): Solution {.raises: [].} =
  # Solve for the step and the first two columns of the inverse of J'J.
  # They give the position covariance with the intercept and slope free.
  var m = equations.matrix
  result.ok = true
  for c in 0..3:
    var p = c
    for r in c + 1 .. 3:
      if abs(m[r][c]) > abs(m[p][c]): p = r
    if not (abs(m[p][c]) > float64(equations.count) * 1e-12):
      result.ok = false
      break
    swap(m[c], m[p])
    let pivot = m[c][c]
    for k in c..6:
      m[c][k] /= pivot
    for r in 0..3:
      if r != c:
        let f = m[r][c]
        for k in c..6:
          m[r][k] -= f * m[c][k]
  if result.ok:
    for c in 0..3:
      result.step[c] = m[c][4]
    (result.xx, result.xy, result.yy) = (m[0][5], (m[0][6] + m[1][5]) / 2, m[1][6])

func squaredErrors(picks: openArray[Pick]; kept: openArray[bool];
    model: ArrivalModel): float64 {.raises: [].} =
  {.push boundChecks: off.}
  for i, p in picks:
    if kept[i]:
      result += (p.time - model.constant - model.slope * p.distance(model.x, model.y))^2
  {.pop.}

func refine(picks: openArray[Pick]; params: StationFitParams; model: var ArrivalModel;
    errors, scratch: var openArray[float64]; kept: var openArray[bool]): Equations {.raises: [].} =
  result = linearize(picks, model, params, errors, scratch, kept)
  for round in 0..<20:
    let s = solve(result)
    if not s.ok:
      break
    let dx = s.step[0] / model.slope
    let dy = s.step[1] / model.slope
    var fraction = 1.0
    var improved = false
    while fraction >= 1.0 / 128:
      let candidate = ArrivalModel(x: model.x + fraction * dx, y: model.y + fraction * dy,
        constant: model.constant + fraction * s.step[2], slope: model.slope + fraction * s.step[3])
      if candidate.slope > 0.0 and squaredErrors(picks, kept, candidate) < result.rss:
        model = candidate
        improved = true
        break
      fraction *= 0.5
    if not improved:
      break
    result = linearize(picks, model, params, errors, scratch, kept)
    if fraction * max(abs(dx), abs(dy)) < 1e-9 and
        fraction * max(abs(s.step[2]), abs(s.step[3])) < 1e-7:
      break

func coverage(picks: openArray[Pick]; kept: openArray[bool]; model: ArrivalModel;
    angles: var openArray[float64]): Coverage {.raises: [].} =
  result.spanDeg = NaN
  var x, y, xx, xy, yy, cc, cs, ss = 0.0
  var n = 0
  {.push boundChecks: off.}
  for i, p in picks:
    if kept[i]:
      x += p.x
      y += p.y
      xx += p.x * p.x
      xy += p.x * p.y
      yy += p.y * p.y
      inc n
      let dx = p.x - model.x
      let dy = p.y - model.y
      let r = sqrt(dx * dx + dy * dy)
      if r > 0.0:
        let c = dx / r
        let s = dy / r
        cc += c * c
        cs += c * s
        ss += s * s
        angles[result.count] = arctan2(dy, dx)
        inc result.count
  {.pop.}
  if n > 0:
    # A line of shots admits reflected receiver positions even when it misses the receiver.
    xx -= x * x / float64(n)
    xy -= x * y / float64(n)
    yy -= y * y / float64(n)
    result.collinear = xx * yy - xy * xy <= 1e-12 * (xx + yy)^2
  if result.count > 0:
    template sorted: untyped = angles.toOpenArray(0, result.count - 1)
    sorted.sort()
    var gap = sorted[0] + 2 * PI - sorted[^1]
    for i in 1..<sorted.len:
      gap = max(gap, sorted[i] - sorted[i - 1])
    result.spanDeg = 360.0 - radToDeg(gap)
    result.eigen = (cc + ss - hypot(cc - ss, 2 * cs)) / (2 * float64(result.count))

func fixedErrors(picks: openArray[Pick]; kept: openArray[bool]; count: int): float64 {.raises: [].} =
  # Refit the two travel-time terms at the recorded position on the same picks.
  var d, t, dd, dt = 0.0
  {.push boundChecks: off.}
  for i, p in picks:
    if kept[i]:
      let r = p.distance(0.0, 0.0)
      d += r
      t += p.time
      dd += r * r
      dt += r * p.time
  {.pop.}
  let variance = dd - d * d / float64(count)
  let slope = if variance > 1e-12 * float64(count):
      max(0.0, (dt - d * t / float64(count)) / variance)
    else: 0.0
  let constant = (t - slope * d) / float64(count)
  result = squaredErrors(picks, kept, ArrivalModel(slope: slope, constant: constant))

func fitStation*(farX, farY, pickMs: openArray[float64]; use: openArray[bool];
    x, y: float64; params = StationFitParams()): StationFit =
  ## Fits receiver x/y (metres), zero-distance time (ms) and apparent velocity (m/s) together.
  ## The positions use a projected grid with eastings in x and northings in y. The 95% ellipse
  ## assumes independent, approximately normal errors about a single distance-time line.
  ## Pass equal-length arrays. Masked rows and nonfinite times or shot coordinates are left
  ## out. Invalid options and mismatched lengths raise ValueError.
  ## On refusal, `used` and `leftOut` describe the last selection and `spanDeg` describes
  ## its azimuth coverage if measured. `reachM` is available for `sfBeyondReach`. All
  ## other numeric outputs are NaN on refusal.
  if farX.len != pickMs.len or farY.len != pickMs.len or use.len != pickMs.len:
    badParams("coordinate, pick and mask lengths differ")
  if params.minPicks < 5 or
      not (params.minSpanDeg >= 0 and params.minSpanDeg <= 360) or
      not (params.minAzimuthEigen >= 0 and params.minAzimuthEigen <= 0.5) or
      not (params.minMoveM.finite and params.minMoveM >= 0) or
      not (params.guideHalfWindowMs.finite and params.guideHalfWindowMs > 0) or
      not (params.outlierFloorMs.finite and params.outlierFloorMs >= 0) or
      not (params.outlierSigmas.finite and params.outlierSigmas > 0):
    badParams("limits outside their documented ranges")

  result = StationFit(why: sfNoBetter, leftOut: pickMs.len)
  if x.finite and y.finite:
    var picks = newSeqOfCap[Pick](pickMs.len)
    var scale = 0.0
    {.push boundChecks: off.}
    for i, t in pickMs:
      let dx = farX[i] - x
      let dy = farY[i] - y
      if use[i] and t.finite and dx.finite and dy.finite:
        picks.add Pick(x: dx, y: dy, time: t)
        scale = max(scale, max(abs(dx), abs(dy)))
    {.pop.}
    result.used = picks.len
    result.leftOut = pickMs.len - result.used
    if picks.len < params.minPicks or scale == 0.0:
      result.why = sfTooFew
    else:
      for p in picks.mitems:
        p.x /= scale
        p.y /= scale
      var model = robustStart(picks, params.guideHalfWindowMs)
      if model.slope.finite:
        var errors = newSeq[float64](picks.len)
        var scratch = newSeq[float64](picks.len)
        var kept = newSeq[bool](picks.len)
        let equations = refine(picks, params, model, errors, scratch, kept)
        result.used = equations.count
        result.leftOut = pickMs.len - result.used
        let az = coverage(picks, kept, model, scratch)
        result.spanDeg = az.spanDeg
        if az.count < params.minPicks:
          result.why = sfTooFew
        elif az.collinear:
          result.why = sfAlongLine
        elif az.spanDeg < params.minSpanDeg:
          result.why = sfOneSided
        elif az.eigen < params.minAzimuthEigen:
          result.why = sfAlongLine
        else:
          let s = solve(equations)
          let metresPerMs = scale / model.slope
          let move = hypot(model.x, model.y) * scale
          let reach = params.guideHalfWindowMs * metresPerMs
          if s.ok and move.finite and reach.finite and (1000 * metresPerMs).finite:
            let df = float64(equations.count - 4)
            # The 95% joint region uses 2 * F(2, df), with df residual degrees of freedom.
            let confidence = df * (exp(-2 * ln(0.05) / df) - 1)
            let spread = hypot(s.xx - s.yy, 2 * s.xy)
            let major = metresPerMs * sqrt(confidence * (equations.rss / df) *
              ((s.xx + s.yy + spread) / 2))
            let minor = metresPerMs * sqrt(confidence * (equations.rss / df) *
              ((s.xx + s.yy - spread) / 2))
            let angle = arctan2(2 * s.xy, s.xx - s.yy) / 2
            let along = scale * (model.x * cos(angle) + model.y * sin(angle))
            let across = scale * (model.y * cos(angle) - model.x * sin(angle))
            let before = fixedErrors(picks, kept, equations.count)
            let inPlace = move <= params.minMoveM or
              (along / major)^2 + (across / minor)^2 <= 1.0
            if major.finite and minor.finite and before.finite and
                (x + model.x * scale).finite and (y + model.y * scale).finite:
              if move > reach:
                result.why = sfBeyondReach
                result.reachM = reach
              elif inPlace or before > equations.rss:
                result.why = if inPlace: sfInPlace else: sfSuggested
                result.x = x + model.x * scale
                result.y = y + model.y * scale
                result.moveBy = move
                if move > 0: result.bearing = (radToDeg(arctan2(model.x, model.y)) + 360) mod 360
                result.semiMajorM = major
                result.semiMinorM = minor
                result.ellipseBearing = (90 - radToDeg(angle) + 180) mod 180
                result.sigmaBeforeMs = sqrt(before / float64(equations.count))
                result.sigmaAfterMs = sqrt(equations.rss / float64(equations.count))
                result.velocity = 1000 * metresPerMs
                result.constantMs = model.constant
                result.reachM = reach
