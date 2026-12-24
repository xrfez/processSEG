## Estimates a receiver position from its gather's first breaks. Assumes fixed shot positions
## and one arrival branch with times of the form constant plus distance divided by one
## apparent velocity.

import std/[algorithm, math]
from ./breakfit import medianIfCloser, MadToSigma
from ./breakrule import LeanMinTraces, LeanMinSpanDeg, MinLeanEigen, GuideMaxMs,
  LimitFloorMs, LimitSigmas

type
  StationFitWhy* = enum
    sfSuggested   ## A displacement is resolved and within reach.
    sfInPlace     ## The recorded position is within the ellipse or movement tolerance. A large
                  ## ellipse means the move is not resolved, not that the position is confirmed.
    sfTooFew      ## Too few usable picks with directions from the receiver.
    sfOneSided    ## The shot azimuths span too little of the circle.
    sfAlongLine   ## The shots are collinear or their directions poorly constrain one axis.
    sfNoBetter    ## No resolved fit with positive velocity improves on the recorded position,
                  ## a detected bend exceeds the limit, or the recorded position is nonfinite
                  ## (nothing used).
    sfBeyondReach ## The fit requires a move beyond the guided picks' reach.

  StationFitParams* = object
    ## Limits for fitting and reporting a receiver position.
    minPicks*: int = LeanMinTraces           ## Minimum usable picks (at least five).
    minSpanDeg*: float64 = LeanMinSpanDeg    ## Minimum azimuth span in degrees (0 to 360).
    minAzimuthEigen*: float64 = MinLeanEigen ## Minimum smaller azimuth scatter eigenvalue (0 to 0.5).
    minMoveM*: float64 = 5.0                 ## Finite nonnegative movement tolerance, in metres.
    guideHalfWindowMs*: float64 = GuideMaxMs ## Picking half-window in ms, finite and positive.
    outlierFloorMs*: float64 = LimitFloorMs  ## Finite nonnegative minimum trim limit in ms.
    outlierSigmas*: float64 = LimitSigmas    ## Finite positive multiple of MAD-scaled scatter.
                                             ## Trim beyond the larger limit, measured from
                                             ## the median residual.
    maxBendSigmas*: float64 = 4.5            ## Positive bend limit in standard errors.
                                             ## Inf disables bend refusal.

  StationFit* = object
    ## Fit and evidence. On refusal, the verdict, bend flag, counts, available span and reach hold.
    why*: StationFitWhy = sfTooFew               ## Fit verdict.
    x*, y*: float64 = NaN                        ## Estimated easting and northing in metres.
    moveBy*: float64 = NaN                       ## Metres from the recorded position.
    bearing*: float64 = NaN ## Movement clockwise from north in degrees, NaN for zero movement.
    semiMajorM*, semiMinorM*: float64 = NaN      ## Semi-axes of the joint 95% ellipse in metres.
    ellipseBearing*: float64 = NaN               ## Major axis clockwise from north, [0, 180).
    used*, leftOut*: int                         ## Retained picks, and all the other rows.
    sigmaBeforeMs*, sigmaAfterMs*: float64 = NaN ## RMS residuals in ms on the same retained picks.
                                                 ## Both fits allow velocity and intercept to vary.
    velocity*: float64 = NaN                     ## Fitted apparent velocity in metres per second.
    constantMs*: float64 = NaN                   ## Fitted zero-distance intercept in ms.
    spanDeg*: float64 = NaN                      ## 360° minus the widest gap in retained azimuths.
    reachM*: float64 = NaN                       ## Guided half-window times velocity, in metres.
    bent*: bool                                  ## True only on refusal for a detected bend.

  Pick = object
    x, y, time: float64

  ArrivalModel = object
    x, y, constant, slope: float64

  Equations = object
    matrix: array[4, array[7, float64]]
    count: int
    rss: float64
    center, limit: float64 # picks within `limit` of the median residual `center` are kept

  Solution = object
    step: array[4, float64]
    xx, xy, yy: float64
    ok: bool

  Coverage = object
    count: int
    spanDeg, eigen: float64
    collinear: bool

const
  SeedPicks = 384
  RefinedStarts = 4 # crossing shot lines have up to four minima, mirrored in the lines
  BendFloorMs = 0.1 # scatter assumed at least, so that rounding in exact times is no bend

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
    # A pair at one range gives an infinite slope or NaN.
    let slope = (picks[b * stride].time - picks[a * stride].time) / (ranges[b] - ranges[a])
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

func robustStarts(picks: openArray[Pick]; halfWindowMs: float64):
    array[RefinedStarts, ArrivalModel] {.raises: [].} =
  # The grid points with the least scores, best first. Unused places have a NaN slope.
  var scores: array[RefinedStarts, float64]
  for k in 0..<RefinedStarts:
    scores[k] = Inf
    result[k].slope = NaN
  template offer(trial: ArrivalModel; score: float64) =
    if score < scores[^1]:
      var k = scores.high
      while k > 0 and score < scores[k - 1]:
        scores[k] = scores[k - 1]
        result[k] = result[k - 1]
        dec k
      scores[k] = score
      result[k] = trial
  var origin = ArrivalModel()
  let atOrigin = seedScore(picks, origin)
  offer(origin, atOrigin)
  let reach = if atOrigin.finite: min(1.0, halfWindowMs / origin.slope) else: 1.0
  for step in [reach, reach * 0.5]:
    for ix in -1..1:
      for iy in -1..1:
        if ix != 0 or iy != 0:
          let az = hypot(float64(ix), float64(iy))
          var trial = ArrivalModel(x: step * float64(ix) / az, y: step * float64(iy) / az)
          let score = seedScore(picks, trial)
          offer(trial, score)

func residuals(picks: openArray[Pick]; model: ArrivalModel;
    errors, scratch: var openArray[float64]) {.raises: [].} =
  {.push boundChecks: off.}
  for i, p in picks:
    let e = p.time - model.constant - model.slope * p.distance(model.x, model.y)
    errors[i] = e
    scratch[i] = e
  {.pop.}

func derivatives(p: Pick; model: ArrivalModel; r: float64): array[4, float64] {.inline,
    raises: [].} =
  # The position columns are scaled by the slowness to put the normal
  # equations on comparable scales. Undo this scaling on the step and ellipse.
  let inverseR = if r > 0.0: 1.0 / r else: 0.0
  [(model.x - p.x) * inverseR, (model.y - p.y) * inverseR, 1.0, r]

func addRow(equations: var Equations; j: array[4, float64]; value: float64) {.inline, raises: [].} =
  # Only the lower triangle: `mirror` completes the matrix.
  for a in 0..3:
    for b in 0..a:
      equations.matrix[a][b] += j[a] * j[b]
    equations.matrix[a][4] += j[a] * value
  inc equations.count

func mirror(equations: var Equations) {.inline, raises: [].} =
  for a in 0..3:
    for b in 0..<a:
      equations.matrix[b][a] = equations.matrix[a][b]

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
  result = Equations(center: center, limit: limit)
  {.push boundChecks: off.}
  for i, p in picks:
    let e = errors[i]
    kept[i] = abs(e - center) <= limit
    if kept[i]:
      result.addRow(p.derivatives(model, p.distance(model.x, model.y)), e)
      result.rss += e * e
  {.pop.}
  result.mirror()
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

func bendSigmas(picks: openArray[Pick]; kept: openArray[bool]; model: ArrivalModel;
    trim: Equations): float64 {.raises: [].} =
  # How many standard errors the times bend with distance: the size of a term that flattens
  # with range, r / (1 + r), fitted beside the other four. A second arrival line can be trimmed
  # until the picks kept are straight, so all picks take part, their residuals clipped at the
  # trim limit. NaN for five picks, which five terms always fit.
  var farthest = 0.0
  {.push boundChecks: off.}
  for i, p in picks:
    if kept[i]:
      farthest = max(farthest, p.distance(model.x, model.y))
  {.pop.}
  var line = Equations()
  var bend: array[4, float64]
  var ee, eq, qq = 0.0
  for p in picks:
    let r = p.distance(model.x, model.y)
    let e = clamp(p.time - model.constant - model.slope * r - trim.center, -trim.limit, trim.limit)
    # A pick left out for an absurd distance would outweigh all others.
    let near = min(r, farthest)
    let q = near / (1.0 + near)
    var j = p.derivatives(model, r)
    j[3] = near
    line.addRow(j, e)
    for a in 0..3:
      bend[a] += j[a] * q
    ee += e * e
    eq += e * q
    qq += q * q
  line.mirror()
  var curve = line
  for a in 0..3:
    curve.matrix[a][4] = bend[a]
  # What the line's four terms explain is taken out of the three sums.
  let onLine = solve(line).step
  let onCurve = solve(curve).step
  for a in 0..3:
    ee -= onLine[a] * line.matrix[a][4]
    eq -= onCurve[a] * line.matrix[a][4]
    qq -= onCurve[a] * bend[a]
  let variance = max((ee - eq * eq / qq) / float64(picks.len - 5), BendFloorMs^2)
  result = if picks.len > 5: abs(eq) / sqrt(qq * variance) else: NaN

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

func fixedErrors(picks: openArray[Pick]; kept: openArray[bool]; count: int): float64 {.
    raises: [].} =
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
  ## Fits receiver x/y (metres), zero-distance time (ms) and apparent velocity (m/s) on one
  ## arrival branch. The positions use a projected grid with eastings in x and northings in y.
  ## Assumes fixed shots and one apparent velocity. A common shift in shot positions or delays
  ## that vary with azimuth can appear as receiver displacement. Reweighted least squares
  ## refines the four best grid starts. The retained fit keeps the most picks, with residual
  ## sum of squares breaking ties.
  ##
  ## To select the last branch, set `use` for picks whose recorded offsets exceed an upper
  ## estimate of the last crossover plus a bound on the receiver's position error, in metres.
  ## The remaining shots need enough azimuth coverage. If the suggested move exceeds the
  ## bound, recompute the offsets and mask from the suggested position and refit from there.
  ## The second verdict, `moveBy`, `bearing` and `sigmaBeforeMs` refer to the first suggestion.
  ## An `sfInPlace` verdict applies to that suggestion. Measure the total move from the original
  ## recorded coordinates to the final fitted position. If the second fit refuses, discard
  ## the suggestion.
  ##
  ## The 95% ellipse is centred on the fitted position with velocity and intercept free.
  ## It reflects pick scatter, assuming independent, approximately normal errors
  ## about the selected branch. Shot delays that slope across the spread can mimic a move
  ## outside the ellipse. At 20 ms/km, synthetic gathers with a receiver in place gave apparent
  ## moves of about 24 to 44 m across two setups, a ring of shots 200 to 2000 m away at 1800 m/s
  ## and a square with an 850 m half-width at 2000 m/s. For a given layout, the move grows in
  ## proportion to the fitted velocity. Its size also depends on shot layout. After the false move
  ## the lean fell below the reporting threshold.
  ##
  ## The bend check is a backstop and can miss mixed branches. A bend detected above
  ## `maxBendSigmas` gives `sfNoBetter` with `bent` true. Inf disables bend refusal.
  ## The bend term flattens with distance and uses all usable picks. Residuals are clipped
  ## to the trim limit and the scatter has a 0.1 ms floor.
  ##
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
      not (params.outlierSigmas.finite and params.outlierSigmas > 0) or
      not (params.maxBendSigmas > 0):
    badParams("limits outside their documented ranges")

  result = StationFit(why: sfNoBetter, leftOut: pickMs.len)
  if x.finite and y.finite:
    var picks = newSeqOfCap[Pick](pickMs.len)
    var scratch = newSeqOfCap[float64](pickMs.len)
    {.push boundChecks: off.}
    for i, t in pickMs:
      let dx = farX[i] - x
      let dy = farY[i] - y
      if use[i] and t.finite and dx.finite and dy.finite:
        picks.add Pick(x: dx, y: dy, time: t)
        let offset = max(abs(dx), abs(dy))
        if offset > 0.0: scratch.add offset
    {.pop.}
    # The median offset: one absurd coordinate must not set the scale of the others.
    let scale = if scratch.len > 0: medianIfCloser(scratch, Inf) else: 0.0
    result.used = picks.len
    result.leftOut = pickMs.len - result.used
    if picks.len < params.minPicks or scale == 0.0:
      result.why = sfTooFew
    else:
      for p in picks.mitems:
        p.x /= scale
        p.y /= scale
      scratch.setLen(picks.len)
      var errors = newSeq[float64](picks.len)
      var kept = newSeq[bool](picks.len)
      var model = ArrivalModel(slope: NaN)
      var best = Equations()
      for start in robustStarts(picks, params.guideHalfWindowMs):
        # A start without a slope keeps no pick.
        var trial = start
        let fit = refine(picks, params, trial, errors, scratch, kept)
        if fit.count > best.count or (fit.count == best.count and fit.rss < best.rss):
          best = fit
          model = trial
      if model.slope.finite:
        # Once more at the best model, for its selection of picks.
        let equations = linearize(picks, model, params, errors, scratch, kept)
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
        elif not (bendSigmas(picks, kept, model, equations) > params.maxBendSigmas):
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
        else:
          result.bent = true
