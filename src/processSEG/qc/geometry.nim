## Geometry QC from the trace keys: the header offset against the
## source–receiver distance of the coordinates, zero, negative and missing
## offsets, missing coordinates and a header midpoint that is not halfway
## between the source and the receiver, as a set of flags per trace.
##
## Compares paired station positions with `positionUnitMismatch` for a
## feet/metres mismatch and `commonShift` for a shared horizontal shift.
##
## ```nim
## var checks = newSeq[GeometryCheck](meta.len)  # once; reused
## checkGeometryInto(meta, checks)               # one per row
## for row in flaggedRows(checks):               # rows with a `badGeometry` flag
##   echo row, " ", checks[row].flags, " ", checks[row].offsetError
## ```
##
## **What the keys hold.** parseSEG fills a missing or zero SEG-Y header
## offset, and a missing midpoint, from the coordinates when both ends are
## known (`deriveGeometry`), so a zero header offset is seen only without
## coordinates or with coincident ones, and a derived offset always agrees
## with the distance. SEG-D and SEG-2 offsets come from the coordinates.
##
## **Signs.** SEG-Y offsets are signed (negative on one side of a split
## spread): `gfNegativeOffset` reports the sign and is not in `badGeometry`.
## The comparison uses `|offset|`.
##
## **Tolerance.** An offset or midpoint mismatches when it is off by more
## than `max(tolerance, relTolerance · distance)` (in the coordinates'
## units): coordinates are often rounded, and the header offset to whole
## units. An infinite coordinate is not an unknown one (NaN): its distance
## is infinite, which no offset or midpoint matches.
##
## **Units.** The comparison is in the coordinates' units, which must be
## those of the offset: parseSEG does not convert SEG-Y coordinates given
## in arc-seconds or degrees (coordinate units 2-4), so such a file
## mismatches on every trace.
##
## **Midpoints.** The CDP X/Y of a processed or binned file is often the
## bin centre, not the midpoint (up to half a bin diagonal away), so
## `gfMidpointMismatch` is not in `badGeometry`.
##
## Non-live rows (dead, auxiliary, failed) are not checked: their flags are
## empty and their values NaN. That holds for a `ChunkMeta` and for a
## `TraceRows` view alike (a view has no failed rows); `checkGeometry` on a
## trace's keys checks them whatever its status.

import std/math
import parseSEG
import ../core/types
from ./breakfit import median

type
  GeometryFlag* = enum
    ## A finding on one trace's geometry.
    gfNoOffset         ## The offset is unknown (NaN).
    gfZeroOffset       ## The offset is 0, or the source and receiver coincide
                       ## (their distance is within `tolerance`, so a real 0.5 m
                       ## offset counts with the default of 1).
    gfNegativeOffset   ## A signed (SEG-Y) offset below 0: normal on one side of a split spread.
    gfNoCoordinates    ## The source or the receiver coordinates are unknown.
    gfOffsetMismatch   ## `|offset|` differs from the source–receiver distance.
    gfMidpointMismatch ## The header midpoint is not halfway between source and receiver.

  GeometryFlags* = set[GeometryFlag] ## The findings on one trace.

  GeometryQc* = object
    ## The tolerances of `checkGeometry` (see the module documentation).
    tolerance*: float64 = 1.0     ## Absolute, in the coordinates' units.
    relTolerance*: float64 = 0.01 ## Relative to the distance.

  GeometryCheck* = object
    ## One trace's findings.
    flags*: GeometryFlags
    distance*: float64    ## Source–receiver distance from the coordinates; NaN unknown.
    offsetError*: float64 ## `|offset| − distance`; NaN when either is unknown.
    midpointError*: float64
      ## Distance of the header midpoint from the halfway point; NaN unknown.

  StationPosition* = object
    ## Planar coordinates of one station.
    x*, y*: float64 ## Coordinates in the caller's chosen planar units.

  PositionUnitMismatch* = enum
    ## Evidence of a scale difference between header and survey positions.
    pumNone         ## Neither conversion met the agreement rule.
    pumHeaderFeet   ## Headers look like feet and the survey like metres.
    pumHeaderMetres ## Headers look like metres and the survey like feet.

  PositionUnitResult* = object
    ## The unit mismatch and its evidence from paired station positions.
    kind*: PositionUnitMismatch ## The conversion that met the agreement rule, if any.
    count*: int                 ## Number of pairs agreeing with `kind`, zero for `pumNone`.
    compared*: int              ## Number of usable pairs, even for `pumNone`.

  PositionShift* = object
    ## The common displacement from the survey positions to the header positions.
    count*: int       ## Number of agreeing pairs, zero when there is no common shift.
    dx*, dy*: float64 ## Shift in the positions' units, both zero when `count` is zero.
    compared*: int    ## Number of usable pairs, even when there is no common shift.

const
  FeetPerMetre = 3.28084
  MetresPerFoot = 0.3048
  UnitRelativeTolerance = 0.01
  AgreementShare = 0.8
  MinShiftPairs = 5

const badGeometry* = {gfNoOffset, gfZeroOffset, gfOffsetMismatch}
  ## The flags `flaggedRows` selects by default: geometry that is wrong or
  ## missing for processing. A negative offset and missing coordinates
  ## alone are not, nor a midpoint mismatch (processed and 3D SEG-Y often
  ## hold the bin centre as the CDP X/Y: add `gfMidpointMismatch` when the
  ## file holds true midpoints).

func uncheckedGeometry(): GeometryCheck {.inline.} =
  GeometryCheck(distance: NaN, offsetError: NaN, midpointError: NaN)

proc checkTolerances(qc: GeometryQc) =
  if not (qc.tolerance >= 0 and qc.tolerance < Inf and qc.relTolerance >= 0 and
      qc.relTolerance < Inf):
    raise newException(ValueError, "geometry tolerances must be finite and ≥ 0, got " &
      $qc.tolerance & " and " & $qc.relTolerance)

func checkGeometry*(k: TraceKeys, qc = GeometryQc()): GeometryCheck {.raises: [].} =
  ## The findings on the trace with keys `k`, whatever its status. Negative
  ## or NaN tolerances flag every comparable trace (`checkGeometryInto`
  ## validates them).
  result = uncheckedGeometry()
  if k.offset.isNaN: result.flags.incl gfNoOffset
  elif k.offset == 0: result.flags.incl gfZeroOffset
  elif k.offset < 0: result.flags.incl gfNegativeOffset
  if not (k.hasSourceXY and k.hasReceiverXY):
    result.flags.incl gfNoCoordinates
    return
  let d = hypot(k.rcvX - k.srcX, k.rcvY - k.srcY)
  result.distance = d
  # An infinite coordinate makes the distance infinite: the relative part
  # would then accept any offset, so only the absolute one applies.
  let tol = if d < Inf: max(qc.tolerance, qc.relTolerance * d) else: qc.tolerance
  if d <= qc.tolerance: result.flags.incl gfZeroOffset
  if not k.offset.isNaN:
    result.offsetError = abs(k.offset) - d
    if not (abs(result.offsetError) <= tol): result.flags.incl gfOffsetMismatch
  if not (k.cmpX.isNaN or k.cmpY.isNaN):
    result.midpointError = hypot(k.cmpX - (k.srcX + k.rcvX) / 2,
      k.cmpY - (k.srcY + k.rcvY) / 2)
    if not (result.midpointError <= tol): result.flags.incl gfMidpointMismatch

proc checkGeometryInto*(meta: ChunkMeta, dst: var openArray[GeometryCheck],
    qc = GeometryQc()) =
  ## `checkGeometry` of every live row of `meta` into `dst[row]`; non-live
  ## rows get no flags and NaN values. Raises `ValueError` when `dst` is not
  ## `meta.len` long or a tolerance is negative, NaN or infinite.
  qc.checkTolerances
  if dst.len != meta.len:
    raise newException(ValueError, "dst holds " & $dst.len & " checks, the meta " &
      $meta.len & " rows")
  for row in 0 ..< meta.len:
    dst[row] = if meta.isLive(row): checkGeometry(meta.keys(row), qc)
               else: uncheckedGeometry()

proc checkGeometryInto*(rows: TraceRows, dst: var openArray[GeometryCheck],
    qc = GeometryQc()) =
  ## `checkGeometry` of every live row of `rows` (status live or unknown)
  ## into `dst[row]`, as the `ChunkMeta` form: dead and auxiliary rows get no
  ## flags and NaN values. Raises `ValueError` as that form, and when the
  ## view has no keys.
  qc.checkTolerances
  if not rows.hasKeys: raise newException(ValueError, "the rows have no keys")
  if dst.len != rows.len:
    raise newException(ValueError, "dst holds " & $dst.len & " checks, the view " &
      $rows.len & " rows")
  for row in 0 ..< rows.len:
    let k = rows.keysAt(row)
    dst[row] = if k.status in {tsLive, tsUnknown}: checkGeometry(k, qc)
               else: uncheckedGeometry()

func flaggedRows*(checks: openArray[GeometryCheck], flags = badGeometry): seq[int] =
  ## The rows whose findings include one of `flags`, ascending.
  for row, c in checks:
    if (c.flags * flags) != {}: result.add row

func checkPositionLengths(header, survey: openArray[StationPosition]) =
  if header.len != survey.len:
    raise newException(ValueError, "station position lists must have equal lengths, got " &
      $header.len & " header and " & $survey.len & " survey positions")

func usable(p: StationPosition): bool {.inline, raises: [].} =
  abs(p.x) < Inf and abs(p.y) < Inf and (p.x != 0 or p.y != 0)

func scaleAgrees(header, survey: StationPosition; factor: float64): bool {.inline, raises: [].} =
  # Scale both positions by a power of two near the float64 limit so the norm
  # and its one-percent tolerance stay representable even for the larger factor.
  let scale = if max(abs(survey.x), abs(survey.y)) > 1e307: 0.125 else: 1.0
  let x = (survey.x * scale) * factor
  let y = (survey.y * scale) * factor
  hypot(header.x * scale - x, header.y * scale - y) <= UnitRelativeTolerance * hypot(x, y)

func enoughAgreement(agree, total: int): bool {.inline, raises: [].} =
  float64(agree) > AgreementShare * float64(total)

func positionUnitMismatch*(header, survey: openArray[StationPosition]): PositionUnitResult =
  ## Checks for a feet/metres mismatch between corresponding stations.
  ## Tries 3.28084 times the survey position first, then 0.3048 times it.
  ## A pair agrees within 1% of the scaled position's distance from the origin.
  ## More than 80% must agree, which requires all pairs when there are fewer than five.
  ## A pair with NaN, infinity or `(0, 0)` in either position is excluded from both counts.
  ## Returns the agreeing pair count for the selected factor and the usable pair count.
  ## If neither factor meets the rule, `kind` is `pumNone` and `count` is zero.
  ## Raises `ValueError` for unequal list lengths.
  checkPositionLengths(header, survey)
  var used, feet, metres: int
  {.push boundChecks: off, overflowChecks: off.}
  for i in 0..<header.len:
    if usable(header[i]) and usable(survey[i]):
      inc used
      feet += int(scaleAgrees(header[i], survey[i], FeetPerMetre))
      metres += int(scaleAgrees(header[i], survey[i], MetresPerFoot))
  {.pop.}
  result = PositionUnitResult(compared: used)
  if enoughAgreement(feet, used):
    result.kind = pumHeaderFeet
    result.count = feet
  elif enoughAgreement(metres, used):
    result.kind = pumHeaderMetres
    result.count = metres

func commonShift*(header, survey: openArray[StationPosition]; tolerance: float64): PositionShift =
  ## Finds a common header-minus-survey shift between corresponding stations.
  ## With at least five usable pairs, takes the median difference on each axis,
  ## averaging the middle two values for an even number of pairs. Returns the shift
  ## and number of agreeing pairs if the shift is longer than `tolerance` and more
  ## than 80% are within `tolerance` of it. Otherwise `dx`, `dy` and `count` are zero.
  ## `compared` gives the number of usable pairs in either case.
  ## A pair with NaN, infinity or `(0, 0)` in either position is excluded from both counts.
  ## Positions, shift and tolerance use the same planar units. Raises `ValueError`
  ## for unequal list lengths or a tolerance that is negative, NaN or infinite.
  checkPositionLengths(header, survey)
  if not (tolerance >= 0 and tolerance < Inf):
    raise newException(ValueError, "commonShift tolerance must be finite and at least zero, got " &
      $tolerance)
  var xs = newSeqOfCap[float64](header.len)
  var ys = newSeqOfCap[float64](header.len)
  {.push boundChecks: off.}
  for i in 0..<header.len:
    if usable(header[i]) and usable(survey[i]):
      xs.add(header[i].x - survey[i].x)
      ys.add(header[i].y - survey[i].y)
  {.pop.}
  result = PositionShift(compared: xs.len)
  if xs.len >= MinShiftPairs:
    let (dx, dy) = (median(xs), median(ys))
    if hypot(dx, dy) > tolerance:
      var count = 0
      {.push boundChecks: off, overflowChecks: off.}
      for i, x in xs:
        count += int(hypot(x - dx, ys[i] - dy) <= tolerance)
      {.pop.}
      if enoughAgreement(count, xs.len):
        result.count = count
        result.dx = dx
        result.dy = dy
