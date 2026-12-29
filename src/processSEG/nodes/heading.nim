## Estimates heading from first arrivals. Use calibrated traces. Bearings
## run clockwise from grid north and point from the source to the node.

import std/[algorithm, math]
import parseSEG
from ../fft/spectrum import circularMeanDeg
from ../qc/breakfit import robustSigma
import ./frame

type
  MotionWhy* = enum
    ## Whether a shot window supplied usable first motion.
    smWindowOutside ## The window leaves a supplied trace or has fewer than two samples.
    smDeadComponent ## A supplied component has zero or nonfinite window variance.
    smOk            ## The window supplied a horizontal principal axis.

  ShotMotion* = object
    ## First-motion evidence for one shot. Holds no trace data.
    why*: MotionWhy ## Window outcome. A default value has no usable window.
    axisDeg: float64
    pressureSense, verticalSense: int8
    opposes: bool

  HeadingWhy* = enum
    ## Refusals and reservations can occur together.
    hfTooFew           ## Too few usable shots to judge the heading.
    hfOneSided         ## The shots lie to one side, where a once-round term can turn the heading.
    hfScattered        ## The individual headings have insufficient agreement.
    hfDeadComponent    ## At least one shot was left out for a dead or nonfinite component.
    hfAlongLine        ## Bearings gather along one axis, so unequal X and Y turn it unseen.
    hfMirrored         ## The opposite handedness fits, and the requested handedness does not.
    hfPolarityMismatch ## The hydrophone and vertical do not reliably oppose on steep shots.
    hfAxisOnly         ## No hydrophone sense is usable. The result is an unoriented axis.
    hfFewSteep         ## Pressure supplies the sense, with too few steep shots to check it.
    hfHandednessOpen   ## Both handednesses fit. The heading holds only if `handed` is right.

  HeadingParams* = object
    ## The sensor frame hypothesis. The default is right-handed.
    handed*: Handedness ## Use the same handedness with `initRotation`.

  HeadingFit* = object
    ## Heading evidence. Bearings are clockwise from grid north.
    why*: set[HeadingWhy]    ## Empty when the heading has no reservations.
    headingDeg*: float64     ## Bearing of sensor X in [0, 360), NaN on refusal.
    otherDeg*: float64       ## Opposite bearing when sense is open, NaN otherwise.
    errorDeg*: float64       ## Standard error with a free once-round term, NaN if unresolved.
    spreadDeg*: float64      ## RMS angular residual of retained shots under the requested frame.
    otherSpreadDeg*: float64 ## RMS under the opposite handedness, NaN if unavailable.
    onceRoundDeg*: float64   ## Once-round amplitude. A tilt or wrong position raises it. Or NaN.
    spanDeg*: float64        ## Retained bearing coverage, 360° minus the largest gap, or NaN.
    used*, leftOut*: int     ## Counts kept for the reported evidence and left out of it.
    steepShots*: int         ## Kept shots strictly nearer than the water depth.

  Observation = object
    azimuth, axis: float64
    pressureSense, verticalSense: int8
    steep, opposes: bool

  Candidate = object
    mean, spread: float64
    kept: seq[int]

  VerticalAgreement = enum
    vaUnknown, vaSplit, vaAgrees

  Geometry = object
    span, amplitude, error, inflation, reach, concentration: float64
    narrow: bool

const
  # The 20-shot trials can lose one shot to trimming; the 40-shot trials have room.
  MinShots = 19
  MinSteep = 8
  # A half circle supports the once-round fit; a quarter circle does not.
  MinSpan = 150.0
  MaxLineWidth = 15.0
  # Retains tilted gathers while rejecting most half-peak-noise gathers.
  MaxSpread = 16.0
  # Wide but clustered layouts can also leave the intercept poorly determined.
  MaxInflation = 16.0
  # Degrees the once-round term can move the mean, combined with two standard errors.
  # Of 4000 synthetic level half circles 96 % pass; of 4000 with a tilt or a wrong node position
  # at most 1 in 300 is answered more than 5° wrong without a reservation.
  MaxReach = 3.9
  # Length of the mean twice-round bearing vector: 0 all round, 1 on a line. It scales the turn
  # from unequal sensitivities, which reaches 6.4° with Y at 0.8 of X. Of 3200 synthetic nodes with
  # 40 shots all round none passes the limit; of 3200 on four parallel lines all do, from 0.64 up.
  MaxConcentration = 0.5
  # Float32 samples perturb a clean principal direction by a few microdegrees.
  AngleRoundoff = 1e-5

func finite(x: float64): bool {.inline.} = abs(x) < Inf

func sense(x: float64): int8 {.inline.} = int8(x > 0) - int8(x < 0)

func windowMotion[T: SampleType](x, y, z, p: openArray[T], lo, hi: int,
    withPressure: static bool): ShotMotion {.raises: [].} =
  let
    x0 = float64(x[lo])
    y0 = float64(y[lo])
    z0 = float64(z[lo])
    p0 = when withPressure: float64(p[lo]) else: 0.0
    n = float64(hi - lo + 1)
  var sx, sy, sz, sp, xx, yy, zz, pp, xy, xz, yz, xp, yp, zp = 0.0
  {.push boundChecks: off, overflowChecks: off.}
  for i in lo..hi:
    let
      a = float64(x[i]) - x0
      b = float64(y[i]) - y0
      c = float64(z[i]) - z0
    sx += a
    sy += b
    sz += c
    xx += a * a
    yy += b * b
    zz += c * c
    xy += a * b
    xz += a * c
    yz += b * c
    when withPressure:
      let d = float64(p[i]) - p0
      sp += d
      pp += d * d
      xp += a * d
      yp += b * d
      zp += c * d
  {.pop.}
  let
    vx = xx - sx / n * sx
    vy = yy - sy / n * sy
    vz = zz - sz / n * sz
    vp = when withPressure: pp - sp / n * sp else: 1.0
  result = ShotMotion(why: smDeadComponent)
  if vx > 0 and vx.finite and vy > 0 and vy.finite and vz > 0 and vz.finite and
      vp > 0 and vp.finite:
    let
      # Halve both arguments to keep twice the covariance representable.
      angle = 0.5 * arctan2(xy - sx / n * sy, 0.5 * vx - 0.5 * vy)
      c = cos(angle)
      s = sin(angle)
    result = ShotMotion(why: smOk, axisDeg: radToDeg(angle),
      verticalSense: sense(c * (xz - sx / n * sz) + s * (yz - sy / n * sz)))
    when withPressure:
      # Outward horizontal motion opposes a pressure rise in the recorded polarity.
      result.pressureSense = sense(-(c * (xp - sx / n * sp) + s * (yp - sy / n * sp)))
      result.opposes = zp - sz / n * sp < 0

proc motionOf*[T: SampleType](x, y, z, pressure: openArray[T], dtMs, t0Ms,
    arrivalMs: float64, beforeMs = 12.0, afterMs = 34.0): ShotMotion =
  ## Reads samples inside the inclusive arrival window. All times and durations are ms.
  ##
  ## All traces share `dtMs` and start at `t0Ms`. Use empty `pressure` for three components.
  ##
  ## Returns a window or component reason on unusable data. Allocates nothing on valid arguments.
  ##
  ## Raises `ValueError` for a nonfinite start time, interval or duration.
  ##
  ## A nonpositive interval or a negative duration also raises `ValueError`.
  if not (dtMs > 0 and dtMs.finite and t0Ms.finite and
      beforeMs >= 0 and beforeMs.finite and afterMs >= 0 and afterMs.finite):
    raise newException(ValueError, "motionOf needs a finite start, positive interval and " &
      "nonnegative finite window durations")
  let
    n = min(min(x.len, y.len), min(z.len, if pressure.len == 0: z.len else: pressure.len))
    arrival = arrivalMs - t0Ms
    first = (arrival - beforeMs) / dtMs
    last = (arrival + afterMs) / dtMs
  result = ShotMotion(why: smWindowOutside)
  if first >= 0 and last <= float64(n - 1):
    let
      lo = int(ceil(first))
      hi = int(floor(last))
    if lo < hi:
      if pressure.len == 0:
        result = windowMotion(x, y, z, pressure, lo, hi, false)
      else:
        result = windowMotion(x, y, z, pressure, lo, hi, true)

func wrapped(angle, period: float64): float64 =
  let a = floorMod(angle, period)
  result = if a >= period: 0.0 else: a

func difference(a, b, period: float64): float64 {.inline.} =
  floorMod(a - b + period / 2, period) - period / 2

proc medoid(angles: seq[float64], period: float64): float64 =
  # Sum shortest arcs to each observed angle using sorted prefix sums.
  let sorted = angles.sorted()
  let n = sorted.len
  var prefix = newSeq[float64](n + 1)
  for i, angle in sorted:
    prefix[i + 1] = prefix[i] + angle
  var best = Inf
  for i, angle in sorted:
    let
      lo = sorted.lowerBound(angle - period / 2)
      hi = sorted.upperBound(angle + period / 2)
      left = angle * float64(i) - prefix[i]
      right = prefix[n] - prefix[i] - angle * float64(n - i)
      wrapLeft = float64(lo) * (period - 2 * angle) + 2 * prefix[lo]
      wrapRight = float64(n - hi) * (period + 2 * angle) - 2 * (prefix[n] - prefix[hi])
      distance = left + right + wrapLeft + wrapRight
    if distance < best:
      result = angle
      best = distance

func shotHeading(o: Observation, handed: Handedness, direction: int8): float64 {.inline.} =
  let sign = if handed == hdRight: 1.0 else: -1.0
  result = o.azimuth - sign * o.axis + 180 * float64(direction < 0)

proc candidate(obs: openArray[Observation], handed: Handedness, pressure: bool): Candidate =
  let period = if pressure: 360.0 else: 180.0
  var angles, directed: seq[float64] = @[]
  var axial = newSeq[bool](obs.len)
  for i, o in obs:
    axial[i] = o.pressureSense == 0
    angles.add wrapped(shotHeading(o, handed, o.pressureSense), period)
    if not axial[i]:
      directed.add angles[i]
  if directed.len > 0 and directed.len < angles.len:
    let anchor = medoid(directed, period)
    for i, a in angles.mpairs:
      if axial[i]:
        a = wrapped(anchor + difference(a, anchor, 180), period)

  let center = medoid(angles, period)
  var residuals = newSeq[float64](angles.len)
  for i, angle in angles:
    residuals[i] = difference(angle, center, period)
  let cutoff = max(AngleRoundoff, 3 * robustSigma(residuals))
  var keptAngles: seq[float64] = @[]
  for i, angle in angles:
    if abs(residuals[i]) <= cutoff:
      result.kept.add i
      keptAngles.add angle * (360 / period)
  result.mean = wrapped(circularMeanDeg(keptAngles).meanDeg * (period / 360), period)
  var squares = 0.0
  for i in result.kept:
    squares += difference(angles[i], result.mean, period) ^ 2
  result.spread = sqrt(squares / float64(result.kept.len))

func coherent(c: Candidate, n: int): bool =
  # A tightly clustered minority cannot speak for the other shots.
  c.mean.finite and c.spread <= MaxSpread and c.kept.len >= n - n div 3

func verticalAgreement(obs: openArray[Observation], c: Candidate,
    handed: Handedness): VerticalAgreement =
  # Check the two senses together: the vertical polarity itself may be reversed.
  var count, aligned = 0
  for i in c.kept:
    let o = obs[i]
    if o.steep and o.verticalSense != 0:
      inc count
      aligned += int(abs(difference(shotHeading(o, handed, o.verticalSense), c.mean, 360)) < 90)
  result = vaUnknown
  if count >= MinSteep:
    result = if max(aligned, count - aligned) >= count - count div 3: vaAgrees else: vaSplit

func coverage(bearings: openArray[float64], period: float64): float64 =
  # The input is sorted and nonempty.
  var gap = period + bearings[0] - bearings[^1]
  for i in 1..<bearings.len:
    gap = max(gap, bearings[i] - bearings[i - 1])
  result = period - gap

proc geometry(obs: openArray[Observation], c: Candidate, handed: Handedness): Geometry =
  result = Geometry(span: NaN, amplitude: NaN, error: NaN, inflation: Inf, reach: NaN)
  if c.kept.len > 0:
    let n = float64(c.kept.len)
    var bearings, axes: seq[float64] = @[]
    var cs, sn, residuals: seq[float64] = @[]
    var sumC, sumS, sumC2, sumS2, sumR = 0.0
    for i in c.kept:
      let
        o = obs[i]
        period = if o.pressureSense == 0: 180.0 else: 360.0
        r = difference(shotHeading(o, handed, o.pressureSense), c.mean, period)
      bearings.add o.azimuth
      axes.add wrapped(o.azimuth, 180)
      cs.add cos(degToRad(o.azimuth))
      sn.add sin(degToRad(o.azimuth))
      residuals.add r
      sumC += cs[^1]
      sumS += sn[^1]
      sumC2 += cos(degToRad(2 * o.azimuth))
      sumS2 += sin(degToRad(2 * o.azimuth))
      sumR += r
    axes.sort()
    result.span = coverage(bearings, 360)
    result.narrow = coverage(axes, 180) <= MaxLineWidth
    result.concentration = hypot(sumC2, sumS2) / n
    let
      meanC = sumC / n
      meanS = sumS / n
      meanR = sumR / n
    var cc, ss, sc, rc, rs = 0.0
    for i in 0..<cs.len:
      cs[i] -= meanC
      sn[i] -= meanS
      residuals[i] -= meanR
      cc += cs[i] * cs[i]
      ss += sn[i] * sn[i]
      sc += sn[i] * cs[i]
      rc += residuals[i] * cs[i]
      rs += residuals[i] * sn[i]
    let det = cc * ss - sc * sc
    if not result.narrow and det > 1e-12 * n * n and c.kept.len > 3:
      let
        a = (ss * rc - sc * rs) / det
        b = (cc * rs - sc * rc) / det
        leverage = 1 / n + (ss * meanC ^ 2 - 2 * sc * meanC * meanS + cc * meanS ^ 2) / det
      var squares = 0.0
      for i in 0..<cs.len:
        squares += (residuals[i] - a * cs[i] - b * sn[i]) ^ 2
      result.amplitude = hypot(a, b)
      result.reach = result.amplitude * hypot(meanC, meanS)
      result.error = sqrt(squares / (n - 3) * leverage)
      result.inflation = n * leverage

proc fitHeading*(shots: openArray[ShotMotion], azimuthDeg, offsetM: openArray[float64],
    depthM: float64, params = HeadingParams()): HeadingFit =
  ## Fits a heading from source-to-node bearings clockwise from grid north.
  ##
  ## Give one bearing and positive horizontal offset in metres per shot, in any order.
  ##
  ## Leaves out shots with unusable windows or geometry.
  ##
  ## Raises `ValueError` for unequal array lengths or a nonpositive or nonfinite depth in metres.
  ##
  ## `errorDeg` uses the residual scatter after fitting a free once-round term.
  ##
  ## Systematic biases such as unequal horizontal sensitivities are outside that error.
  ##
  ## The heading is NaN on refusal. When polarity is open, the caller gets both bearings.
  if shots.len != azimuthDeg.len or shots.len != offsetM.len or
      not (depthM > 0 and depthM.finite):
    raise newException(ValueError, "fitHeading needs equal array lengths and positive finite depth")
  result = HeadingFit(headingDeg: NaN, otherDeg: NaN, errorDeg: NaN, spreadDeg: NaN,
    otherSpreadDeg: NaN, onceRoundDeg: NaN, spanDeg: NaN)
  var obs: seq[Observation] = @[]
  var pressure = false
  for i, shot in shots:
    if shot.why == smDeadComponent:
      result.why.incl hfDeadComponent
    elif shot.why == smOk and azimuthDeg[i].finite and offsetM[i] > 0 and offsetM[i].finite:
      let steep = offsetM[i] < depthM
      obs.add Observation(azimuth: wrapped(azimuthDeg[i], 360), axis: shot.axisDeg,
        pressureSense: shot.pressureSense, verticalSense: shot.verticalSense,
        steep: steep, opposes: shot.opposes)
      pressure = pressure or shot.pressureSense != 0
  result.used = obs.len
  if obs.len < MinShots:
    result.why.incl hfTooFew
  else:
    # A fixed reduction order makes the result independent of shot and chunk order.
    obs.sort(proc(a, b: Observation): int =
      cmp((a.azimuth, a.axis, a.pressureSense, a.verticalSense, a.steep, a.opposes),
        (b.azimuth, b.axis, b.pressureSense, b.verticalSense, b.steep, b.opposes)))
    let
      otherHand = if params.handed == hdRight: hdLeft else: hdRight
      primary = candidate(obs, params.handed, pressure)
      alternate = candidate(obs, otherHand, pressure)
    var
      fits = primary.coherent(obs.len)
      otherFits = alternate.coherent(obs.len)
    if not pressure and fits and otherFits:
      let
        inFrame = verticalAgreement(obs, primary, params.handed)
        inMirror = verticalAgreement(obs, alternate, otherHand)
      fits = inFrame != vaSplit or inMirror != vaAgrees
      otherFits = inMirror != vaSplit or inFrame != vaAgrees
    let
      mirrored = not fits and otherFits
      picked = if mirrored: alternate else: primary
      pickedHand = if mirrored: otherHand else: params.handed
      g = geometry(obs, picked, pickedHand)
    result.used = picked.kept.len
    result.spreadDeg = primary.spread
    result.otherSpreadDeg = alternate.spread
    result.spanDeg = g.span
    var checked, opposed, signed = 0
    for i in picked.kept:
      let o = obs[i]
      signed += int(o.pressureSense != 0)
      if o.steep:
        inc result.steepShots
        checked += int(o.pressureSense != 0)
        opposed += int(o.pressureSense != 0 and o.opposes)
    if not (fits or otherFits):
      result.why.incl hfScattered
    elif result.used < MinShots:
      result.why.incl hfTooFew
    elif g.span < MinSpan or (not g.narrow and
        (g.inflation > MaxInflation or hypot(g.reach, 2 * g.error) > MaxReach)):
      result.why.incl hfOneSided
    elif mirrored:
      result.why.incl hfMirrored
    else:
      result.headingDeg = picked.mean
      result.errorDeg = g.error
      result.onceRoundDeg = g.amplitude
      if g.concentration > MaxConcentration:
        result.why.incl hfAlongLine
      if otherFits:
        result.why.incl hfHandednessOpen
      if signed == 0:
        result.why.incl hfAxisOnly
        result.headingDeg = wrapped(result.headingDeg, 180)
        result.otherDeg = result.headingDeg + 180
      elif checked < MinSteep:
        result.why.incl hfFewSteep
      elif opposed <= checked div 2:
        result.why.incl hfPolarityMismatch
        result.otherDeg = wrapped(result.headingDeg + 180, 360)
  result.leftOut = shots.len - result.used
