## Estimates heading from first arrivals. Use calibrated traces. Bearings
## run clockwise from grid north and point from the source to the node.

import std/[algorithm, math, sequtils]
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
    axisDeg, verticalSlope: float64
    pressureSense, verticalSense: int8
    opposes: bool

  HeadingWhy* = enum
    ## Refusals and reservations can occur together.
    hfTooFew           ## Too few usable shots to judge the heading.
    hfScattered        ## The shot headings scatter beyond 16° RMS or a third were trimmed.
                       ## Scatter that the stated sizes explain is refused too.
    hfDeadComponent    ## At least one shot was left out for a dead or nonfinite component.
    hfPolarityMismatch ## The hydrophone and vertical do not reliably oppose on steep shots.
    hfAxisOnly         ## No hydrophone sense is usable. The result is an unoriented axis.
    hfFewSteep         ## Pressure supplies the sense, with too few steep shots to check it.

  HandWhy* = enum
    ## What the bearings say about the set's handedness.
    hwOpen  ## The shots cannot tell the frames apart. A frame's heading holds only if the set
            ## has that handedness.
    hwRight ## The shots fit a right-handed set and not its mirror.
    hwLeft  ## The shots fit a left-handed set and not its mirror. A right-handed set with one
            ## horizontal reversed looks the same.

  FrameHeading* = object
    ## Heading evidence for one handedness. Bearings are clockwise from grid north.
    why*: set[HeadingWhy]    ## Empty when this heading has no reservations.
    headingDeg*: float64     ## Bearing of sensor X in [0, 360), NaN on refusal.
    otherDeg*: float64       ## Opposite bearing when sense is open, NaN otherwise.
    errorDeg*: float64       ## Standard error of the mean of the kept shot headings:
                             ## scatter only. NaN on refusal.
    spreadDeg*: float64      ## RMS angular residual of the kept shots, also on refusal.
                             ## NaN with too few usable shots.
    turnDeg*: float64        ## Most the stated tilt, position error and sensitivity ratio can
                             ## turn the heading on these shots, to first order. NaN on refusal.
    spanDeg*: float64        ## Retained bearing coverage, 360° minus the largest gap, or NaN.
    handSlope*: float64      ## Slope of the shots' motion direction on their bearing: +1 when
                             ## they fit this frame, -1 its mirror. NaN on refusal or when all
                             ## bearings are equal.
    handSlopeError*: float64 ## Most the stated sizes can move the slope on these shots, plus four
                             ## standard errors from the scatter. The frames are told apart when
                             ## `handSlope` exceeds it.
    used*: int               ## Shots kept in this frame after trimming.
    steepShots*: int         ## Kept shots strictly nearer than the water depth.

  HeadingFit* = object
    ## Headings for both handednesses, and which of them the shots support.
    why*: set[HeadingWhy] ## `hfTooFew` for too few usable shots, `hfDeadComponent`, or empty.
    hand*: HandWhy        ## The handedness the shots support.
    frames*: array[Handedness, FrameHeading]
      ## The heading for each handedness. Use the frame `hand` names, or the stated one when it
      ## is `hwOpen`, with the same handedness in `initRotation`.
    leftOut*: int ## Shots neither frame could use. Trimmed shots are not among them.

  Observation = object
    azimuth, axis, offset, verticalSlope: float64
    pressureSense, verticalSense: int8
    steep, opposes: bool

  Candidate = object
    mean, spread, axisReference, period: float64
    angles: seq[float64]
    kept: seq[int]

  VerticalAgreement = enum
    vaUnknown, vaSplit, vaAgrees

const
  # The 20-shot trials can lose one shot to trimming; the 40-shot trials have room.
  MinShots = 19
  MinSteep = 8
  # Retains tilted gathers while rejecting most half-peak-noise gathers.
  MaxSpread = 16.0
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
      covXY = xy - sx / n * sy
      angle = 0.5 * arctan2(covXY, 0.5 * vx - 0.5 * vy)
      c = cos(angle)
      s = sin(angle)
      verticalCov = c * (xz - sx / n * sz) + s * (yz - sy / n * sz)
      axisVariance = c * c * vx + (2 * c * s) * covXY + s * s * vy
    result = ShotMotion(why: smOk, axisDeg: radToDeg(angle),
      verticalSense: sense(verticalCov), verticalSlope: verticalCov / axisVariance)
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

proc circularMean(angles: openArray[float64], kept: openArray[int], period: float64): float64 =
  var fullCircle: seq[float64] = @[]
  for i in kept:
    fullCircle.add angles[i] * (360 / period)
  result = wrapped(circularMeanDeg(fullCircle).meanDeg * (period / 360), period)

proc candidate(obs: openArray[Observation], handed: Handedness, pressure: bool): Candidate =
  let period = if pressure: 360.0 else: 180.0
  var angles, directed: seq[float64] = @[]
  var axial = newSeq[bool](obs.len)
  for i, o in obs:
    axial[i] = o.pressureSense == 0
    angles.add wrapped(shotHeading(o, handed, o.pressureSense), period)
    if not axial[i]:
      directed.add angles[i]
  var anchor = 0.0
  if directed.len > 0 and directed.len < angles.len:
    anchor = medoid(directed, period)
    for i, a in angles.mpairs:
      if axial[i]:
        a = wrapped(anchor + difference(a, anchor, 180), period)

  let center = medoid(angles, period)
  var residuals = newSeq[float64](angles.len)
  for i, angle in angles:
    residuals[i] = difference(angle, center, period)
  let cutoff = max(AngleRoundoff, 3 * robustSigma(residuals))
  result = Candidate(period: period)
  for i, residual in residuals:
    if abs(residual) <= cutoff:
      result.kept.add i
  result.mean = circularMean(angles, result.kept, period)
  result.axisReference = if pressure: anchor else: result.mean
  var squares = 0.0
  for i in result.kept:
    squares += difference(angles[i], result.mean, period) ^ 2
  result.spread = sqrt(squares / float64(result.kept.len))
  result.angles = angles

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

func coverage(bearings: openArray[float64]): float64 =
  # The input is sorted and nonempty.
  var gap = 360 + bearings[0] - bearings[^1]
  for i in 1..<bearings.len:
    gap = max(gap, bearings[i] - bearings[i - 1])
  result = 360 - gap

func headingTurn(obs: openArray[Observation], c: Candidate, handed: Handedness,
    weights: openArray[float64], tiltDeg, positionM, sensitivityRatio: float64): float64 =
  # Most the stated sizes can add to the mean of weight times heading over the kept shots.
  var tiltN, tiltE, posN, posE, gainN, gainE = 0.0
  for k, i in c.kept:
    let
      o = obs[i]
      weight = weights[k]
      az = degToRad(o.azimuth)
      north = cos(az)
      east = sin(az)
      # Where pressure leaves the sense open, use the direction aligned with the fit.
      direction =
        if o.pressureSense != 0: o.pressureSense
        else:
          let delta = difference(shotHeading(o, handed, 1), c.axisReference, 360)
          if delta >= -90 and delta < 90: 1'i8 else: -1'i8
      slope = weight * o.verticalSlope * float64(direction)
    tiltN += slope * north
    tiltE += slope * east
    posN += weight * north / o.offset
    posE += weight * east / o.offset
    gainN += weight * cos(2 * az)
    gainE += weight * sin(2 * az)
  let
    tilt = sin(degToRad(tiltDeg)) * hypot(tiltN, tiltE)
    position = positionM * hypot(posN, posE)
    sensitivity = arcsin((sensitivityRatio - 1) / (sensitivityRatio + 1)) * hypot(gainN, gainE)
  result = radToDeg((tilt + position + sensitivity) / float64(c.kept.len))

func refusedFrame(why: set[HeadingWhy], used: int): FrameHeading =
  FrameHeading(why: why, headingDeg: NaN, otherDeg: NaN, errorDeg: NaN, spreadDeg: NaN,
    turnDeg: NaN, spanDeg: NaN, handSlope: NaN, handSlopeError: NaN, used: used)

proc frameHeading(obs: openArray[Observation], own, mirror: Candidate, handed: Handedness,
    tiltDeg, positionM, sensitivityRatio: float64): FrameHeading =
  result = refusedFrame({}, own.kept.len)
  result.spreadDeg = own.spread
  var bearings: seq[float64] = @[]
  var checked, opposed, signed = 0
  for i in own.kept:
    let o = obs[i]
    bearings.add o.azimuth
    signed += int(o.pressureSense != 0)
    if o.steep:
      inc result.steepShots
      checked += int(o.pressureSense != 0)
      opposed += int(o.pressureSense != 0 and o.opposes)
  result.spanDeg = coverage(bearings)
  if not own.coherent(obs.len):
    result.why.incl hfScattered
  elif result.used < MinShots:
    result.why.incl hfTooFew
  else:
    let n = float64(result.used)
    result.headingDeg = own.mean
    result.errorDeg = result.spreadDeg / sqrt(n)
    result.turnDeg = headingTurn(obs, own, handed, newSeqWith(result.used, 1.0), tiltDeg,
      positionM, sensitivityRatio)
    # A shot's residuals in the two frames add up to twice its bearing from the mean bearing.
    var
      mirrorMean = circularMean(mirror.angles, own.kept, mirror.period)
      doubled = newSeq[float64](result.used)
      mirrorSquares, doubledSquares = 0.0
    if not mirrorMean.finite:
      # Evenly spread shots cancel in the mirror. No centre is better there than another.
      mirrorMean = mirror.angles[own.kept[0]]
    for k, i in own.kept:
      let inMirror = difference(mirror.angles[i], mirrorMean, mirror.period)
      doubled[k] = difference(own.angles[i], own.mean, own.period) + inMirror
      mirrorSquares += inMirror ^ 2
      doubledSquares += doubled[k] ^ 2
    let meanSquare = doubledSquares / n
    # Rounding leaves equal bearings, or one exact line, a tiny difference and a random slope.
    if meanSquare > AngleRoundoff ^ 2:
      result.handSlope = (mirrorSquares / n - own.spread ^ 2) / meanSquare
      result.handSlopeError = 2 * headingTurn(obs, own, handed, doubled, tiltDeg, positionM,
        sensitivityRatio) / meanSquare + 4 * 2 * own.spread / sqrt(n * meanSquare)
    if signed == 0:
      result.why.incl hfAxisOnly
      result.headingDeg = wrapped(result.headingDeg, 180)
      result.otherDeg = result.headingDeg + 180
    elif checked < MinSteep:
      result.why.incl hfFewSteep
    elif opposed <= checked div 2:
      result.why.incl hfPolarityMismatch
      result.otherDeg = wrapped(result.headingDeg + 180, 360)

proc fitHeading*(shots: openArray[ShotMotion], azimuthDeg, offsetM: openArray[float64],
    depthM, tiltDeg, positionM, sensitivityRatio: float64): HeadingFit =
  ## Fits a heading from source-to-node bearings clockwise from grid north.
  ##
  ## Give one bearing and positive horizontal offset in metres per shot, in any order.
  ##
  ## State what may still be wrong: `tiltDeg`, the tilt left in the traces; `positionM`, the
  ## error of the node's position; `sensitivityRatio`, the larger horizontal sensitivity over
  ## the smaller.
  ##
  ## A tilt turns a shot's heading by its vertical over radial first motion and a position
  ## error by one over its offset, both once round the compass; unlike sensitivities turn it
  ## by up to arcsin((ratio - 1) / (ratio + 1)), twice round. `turnDeg` is their sum for these
  ## shots: shots all round cancel all three, two lines at right angles the last.
  ##
  ## It is a figure for the stated sizes, not a limit of error: larger ones turn the heading
  ## further and nothing in the scatter shows it. Noise of a tenth of the peak raised the
  ## turn by up to a fifth on synthetic nodes.
  ##
  ## Raises `ValueError` for unequal array lengths, a nonpositive or nonfinite depth, a
  ## negative or nonfinite tilt or position error, or a ratio below 1.
  ##
  ## Leaves out shots with unusable windows or geometry.
  ##
  ## A refused frame's heading is NaN. When polarity is open, the frame holds both bearings.
  ##
  ## Fits both handednesses. On one line of shots, or on lines at right angles without a
  ## hydrophone, the bearings cannot tell them apart: `hand` is `hwOpen`, unless the
  ## verticals of steep shots settle it. `hand` rests on the stated sizes as `turnDeg` does.
  ## Pass the three sizes by name: a swapped tilt and position are both valid numbers.
  if shots.len != azimuthDeg.len or shots.len != offsetM.len or
      not (depthM > 0 and depthM.finite):
    raise newException(ValueError, "fitHeading needs equal array lengths and positive finite depth")
  if tiltDeg < 0 or not tiltDeg.finite:
    raise newException(ValueError, "fitHeading needs a nonnegative finite tilt in degrees")
  if positionM < 0 or not positionM.finite:
    raise newException(ValueError, "fitHeading needs a nonnegative finite position error in metres")
  if sensitivityRatio < 1 or not sensitivityRatio.finite:
    raise newException(ValueError, "fitHeading needs a finite sensitivity ratio of at least 1")
  result = HeadingFit()
  var obs: seq[Observation] = @[]
  var pressure = false
  for i, shot in shots:
    if shot.why == smDeadComponent:
      result.why.incl hfDeadComponent
    elif shot.why == smOk and azimuthDeg[i].finite and offsetM[i] > 0 and offsetM[i].finite:
      let steep = offsetM[i] < depthM
      obs.add Observation(azimuth: wrapped(azimuthDeg[i], 360), axis: shot.axisDeg,
        pressureSense: shot.pressureSense, verticalSense: shot.verticalSense,
        steep: steep, opposes: shot.opposes, offset: offsetM[i], verticalSlope: shot.verticalSlope)
      pressure = pressure or shot.pressureSense != 0
  result.leftOut = shots.len - obs.len
  if obs.len < MinShots:
    result.why.incl hfTooFew
    for frame in result.frames.mitems:
      frame = refusedFrame({hfTooFew}, obs.len)
  else:
    # A fixed reduction order makes the result independent of shot and chunk order.
    obs.sort(proc(a, b: Observation): int =
      cmp((a.azimuth, a.axis, a.pressureSense, a.verticalSense, a.steep, a.opposes,
          a.offset, a.verticalSlope),
        (b.azimuth, b.axis, b.pressureSense, b.verticalSense, b.steep, b.opposes,
          b.offset, b.verticalSlope)))
    let
      right = candidate(obs, hdRight, pressure)
      left = candidate(obs, hdLeft, pressure)
      inRight = frameHeading(obs, right, left, hdRight, tiltDeg, positionM, sensitivityRatio)
      inLeft = frameHeading(obs, left, right, hdLeft, tiltDeg, positionM, sensitivityRatio)
      # A NaN slope supports neither frame.
      fitsRight = inRight.handSlope > inRight.handSlopeError
      fitsLeft = inLeft.handSlope > inLeft.handSlopeError
    result.frames = [hdRight: inRight, hdLeft: inLeft]
    if fitsRight != fitsLeft:
      result.hand = if fitsRight: hwRight else: hwLeft
    elif not pressure and inRight.headingDeg.finite and inLeft.headingDeg.finite:
      let
        rightVertical = verticalAgreement(obs, right, hdRight)
        leftVertical = verticalAgreement(obs, left, hdLeft)
      if rightVertical == vaAgrees and leftVertical == vaSplit:
        result.hand = hwRight
      elif rightVertical == vaSplit and leftVertical == vaAgrees:
        result.hand = hwLeft
