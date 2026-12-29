## Field QC of shot records in a SEG-Y file against an SPS survey.

import std/[algorithm, math, monotimes, sets, strformat, strutils, tables, times]
import parseSEG, processSEG

const
  StationToleranceM = 5.0 # Leave room for rounding and small positioning differences.
  MetresPerFoot = 0.3048  # SEG-Y measurement system 2 denotes feet.
  MaxBins = 1_000_000     # Bound the two fold maps if the survey grid has stray stations.
  WorstRecords = 5        # Keep the lowest-SNR end of the report short.
  Inputs = 4              # SEG-Y, source points, receiver points, and X relations.

func lengthUnit(stated, other: int64): tuple[metres: float64; text: string] =
  ## The unit of a SEG-Y measurement system: 1 metres, 2 feet, else the other file's or metres.
  let known = stated in 1..2
  result = if (if known: stated else: other) == 2: (MetresPerFoot, "feet") else: (1.0, "metres")
  if not known:
    result.text = &"unit not stated ({result.text} assumed, " &
      (if other in 1..2: "as the other file states)" else: "neither file states one)")

proc comparePositions(names: seq[string]; header, survey: seq[StationPosition]; output: File) =
  ## Reports a unit mix-up, or a common shift and the stations off it. Positions are in metres.
  let units = positionUnitMismatch(header, survey)
  if units.kind != pumNone:
    let ratio = if units.kind == pumHeaderFeet: 1 / MetresPerFoot else: MetresPerFoot
    output.writeLine(&"FEET/METRES MIX-UP: header positions are {ratio:.4f} times the survey's " &
      &"at {units.count} of {units.compared} stations. Correct the unit to compare stations.")
  else:
    let shift = commonShift(header, survey, StationToleranceM)
    var odd: seq[string]
    for i, name in names:
      let error = hypot(header[i].x - survey[i].x - shift.dx, header[i].y - survey[i].y - shift.dy)
      if error > StationToleranceM: odd.add &"{name} shifted station residual={error:.2f} m"
    if odd.len * 2 > names.len: # No shift fits most stations: none can be called the odd one.
      odd = @[&"{odd.len} stations disagree: check the map projection and the survey files"]
    output.writeLine(&"Header minus survey shift=({shift.dx:.2f}, {shift.dy:.2f}) m " &
      &"stations={shift.compared}")
    for line in odd: output.writeLine("  ", line)

proc inspect(args: openArray[string]; output: File) =
  let started = getMonoTime()
  var g = initSurveyGeometry()
  g.trailingDigits = true
  for i in 1..<Inputs: g.addSps(args[i])
  if g.log.hasErrors or g.recordCount == 0:
    raise newException(ValueError, "SPS survey is incomplete or invalid: " & $g.log)
  for diagnostic in g.log: output.writeLine(diagnostic)

  var f = openSeismic(args[0], keys = true)
  defer: f.close()
  if f.log.hasErrors or f.len == 0:
    raise newException(ValueError, "SEG-Y index is incomplete or invalid: " & $f.log)
  let fileSystem = f.fileField("binary.measurementSystem").intVal
  let headerUnit = lengthUnit(fileSystem, g.gridUnit.measurementSystem)
  let surveyUnit = lengthUnit(g.gridUnit.measurementSystem, fileSystem)
  var shots: OrderedTable[float64, seq[int]]
  for i in 0..<f.len: shots.mgetOrPut(f.traceKeys(i).record, @[]).add i

  let grid = surveyGrid(g, maxBins = MaxBins)
  let origin = grid.location(0)
  let planned = preplotFold(g, grid, maxBins = MaxBins)
  var actual = initFoldMap(grid, maxBins = MaxBins)
  var
    checks: seq[RecordCompleteness]
    ranking: seq[tuple[snr: float64; ffid: float64]]
    unranked, wrongPoints, names: seq[string]
    headerAt, surveyAt: seq[StationPosition]
    placed: HashSet[tuple[station: string; x, y: float64]]
    ws = initWorkspace()
    failed: seq[int]
    inferredAux, pointsCompared, confidentTotal, changedTotal, chosenTotal: int
    joins: array[JoinMatch, int]
    flags: array[AmplitudeFlag, int]

  for ffid, traces in shots:
    let raw = f.rowsOf(traces)
    var keys = newSeq[TraceKeys](raw.len)
    var counts = newSeq[int](raw.len)
    for i in 0..<raw.len:
      keys[i] = raw.keysAt(i)
      counts[i] = raw.numSamples(i)
      if keys[i].status == tsUnknown and keys[i].channel.isNaN and
          f.traceField(traces[i], "trace.traceNumberInField").intVal < 0:
        keys[i].status = tsAuxiliary
        inc inferredAux
    let cols = max(counts)
    var samples = newTraceTensor[float32](raw.len, cols)
    discard f.readTracesInto(traces, samples, failed)
    let meta = initChunkMeta(rowsOf(keys, counts), intervalMs(raw), failed = failed)
    # By record number first: a wrong header source point would find another X record.
    var check = recordCompleteness(g, meta, rmFieldRecord)
    if check.xpsRecord < 0: check = recordCompleteness(g, meta)
    checks.add check
    output.writeLine(check)
    for station in check.missingStations: output.writeLine("  missing station ", station)

    let point = check.xpsSource.point
    var hasPoint = false
    var wrong = "" # The last header point of the record that is not the survey's.
    for i, k in keys.mpairs:
      if k.isSeismic:
        let header = k
        let trace = &"record {ffid:g} channel {k.channel:g}"
        if check.xpsRecord >= 0 and not k.srcPoint.isNaN:
          hasPoint = true
          # A whole-number header field holds point 99.5 as 100.
          if round(k.srcPoint) != round(point):
            wrong = &"record {ffid:g}: header {k.srcPoint:g}, survey {point:g}"
            (k.srcLine, k.srcPoint, k.srcIndex) = (NaN, NaN, 0'i16)
        (k.srcX, k.srcY, k.rcvX, k.rcvY, k.cmpX, k.cmpY) = (NaN, NaN, NaN, NaN, NaN, NaN)
        let joined = k.joinStations(g)
        inc joins[joined]
        discard k.applySurvey(g, overwrite = true)
        if joined in {jmConflict, jmAmbiguous, jmUnmatched}:
          output.writeLine(trace, " station join: ", joined)
        # Coordinate units 2 to 4 are angles, which have no length to compare.
        if f.traceField(traces[i], "trace.coordinateUnits").intVal in 0'i64..1'i64:
          for (station, hx, hy, sx, sy) in [
              (&"source {k.srcLine:g}/{k.srcPoint:g}", header.srcX, header.srcY, k.srcX, k.srcY),
              (&"receiver {k.rcvLine:g}/{k.rcvPoint:g}", header.rcvX, header.rcvY, k.rcvX, k.rcvY)]:
            if abs(hx + hy + sx + sy) < Inf and not placed.containsOrIncl((station, hx, hy)):
              names.add &"{trace} ({station})"
              headerAt.add StationPosition(x: hx * headerUnit.metres, y: hy * headerUnit.metres)
              surveyAt.add StationPosition(x: sx * surveyUnit.metres, y: sy * surveyUnit.metres)
    pointsCompared += int(hasPoint)
    if wrong.len > 0: wrongPoints.add wrong

    let plan = initFirstBreakPlan(float32, FirstBreakParams(), meta.dtMs, cols)
    ws.reserve(plan.workspaceSize)
    ws.reserve(traceAmplitudeWorkspace(cols))
    ws.reserve(recordAmplitudeWorkspace(meta.len))
    var amps = newSeq[TraceAmplitude](meta.len)
    samples.traceAmplitudeInto(meta, AmplitudeParams(), amps, ws)
    let amplitude = recordAmplitude(amps, AmplitudeParams(), ws)
    for flag in AmplitudeFlag: flags[flag] += amplitude.counts[flag]
    var
      picks, earlier: seq[FirstBreakPick] = newSeq[FirstBreakPick](meta.len)
      mask = newSeq[bool](meta.len)
      refs = newSeq[float64](meta.len)
      confident, changed = 0
    plan.pickInto(samples, meta, picks, earlier, ws)
    for i, a in amps:
      if a.flags != {} or meta.keys(i).status == tsDead or meta.isFailed(i):
        output.writeLine(&"  record {ffid:g} channel {keys[i].channel:g} {a.flags}",
          (if meta.isFailed(i): " decode failed"
            elif keys[i].status == tsDead: " header dead" else: ""))
      if afDead in a.flags: keys[i].status = tsDead
      mask[i] = meta.isLive(i)
      if picks[i].confidence > 0: inc confident
      refs[i] = picks[i].timeMs

    actual.addFold(meta)
    let choice = chooseByLine(meta, picks, earlier, mask, plan.params)
    for i, pick in picks:
      if pick.confidence > 0 and refs[i] != pick.timeMs: inc changed
      refs[i] = if pick.confidence > 0: pick.timeMs else: NaN
    var powers = newSeq[WindowPowers](meta.len)
    samples.windowPowersInto(meta, WindowSnrParams(), refs, powers)
    var used: seq[int]
    for i, p in powers:
      if abs(p.signal) < Inf and abs(p.noise) < Inf: used.add i
    let snr = unitSnrDb(powers, used)
    if abs(snr) < Inf: ranking.add (snr, ffid)
    else: unranked.add &"{ffid:g}"
    confidentTotal += confident
    changedTotal += changed
    chosenTotal += choice.chosen
    output.writeLine(&"  first breaks confident={confident} line-chosen={choice.chosen} " &
      &"moved={changed} verdict={choice.verdict} SNR={snr:.2f} dB rows={used.len}")

  let summary = summarize(g, checks)
  output.writeLine(&"Records={summary.records} matched={summary.matched} " &
    &"traces={f.len} present={summary.present} expected-in-matched={summary.expected} " &
    &"unknown negative-channel auxiliary={inferredAux}")
  output.writeLine("Missing records: ", summary.xpsWithoutData)
  let allWrong = pointsCompared > 1 and wrongPoints.len == pointsCompared
  output.writeLine("Header source points unlike the survey's, joined by record and channel: ",
    &"{wrongPoints.len} of {pointsCompared} records",
    if allWrong: &", all of them, as in {wrongPoints[0]}" else: "")
  if not allWrong:
    for wrong in wrongPoints: output.writeLine("  WRONG SOURCE POINT ", wrong)
  for kind in jmStations..jmUnmatched: output.writeLine("Station joins ", kind, "=", joins[kind])
  output.writeLine(&"First breaks confident={confidentTotal} " &
    &"line-chosen={chosenTotal} moved={changedTotal}")
  output.writeLine("  Confidence is not accuracy: the default picker runs without a guide here. " &
    "Check picks by eye; SNR and the worst records rest on them.")
  for flag in AmplitudeFlag: output.writeLine(flag, " traces=", flags[flag])
  if names.len == 0:
    output.writeLine("Header positions: none to compare (absent, or given as angles)")
  else:
    output.writeLine(&"Header positions: {headerUnit.text}; survey: {surveyUnit.text}")
    comparePositions(names, headerAt, surveyAt, output)

  let diff = foldDifference(planned, actual)
  var different = 0
  for i in 0..<grid.inlines:
    for j in 0..<grid.crosslines:
      let (pre, seen) = (planned.fold[i, j], actual.fold[i, j])
      if pre != 0 or seen != 0:
        output.writeLine(&"Bin {i + 1}/{j + 1} planned={pre} live={seen} delta={diff[i, j]}")
      different += int(diff[i, j] != 0)
  output.writeLine(&"Fold planned={planned.binned} live={actual.binned} " &
    &"differing bins={different} outside={planned.outside}/{actual.outside} " &
    &"no position={planned.noCoordinates}/{actual.noCoordinates} " &
    &"grid={grid.inlines}x{grid.crosslines} " &
    &"along/across={grid.crosslineSpacing:.12f}/{grid.inlineSpacing:.12f} " &
    &"azimuth={grid.azimuthDeg:.12f} origin=({origin.x:.12f}, {origin.y:.12f}) {surveyUnit.text}")
  ranking.sort()
  output.writeLine("Worst records by measurable SNR")
  for (db, ffid) in ranking[0..<min(ranking.len, WorstRecords)]:
    output.writeLine(&"  record {ffid:g} SNR={db:.2f} dB")
  if unranked.len > 0:
    output.writeLine("  no SNR (no live trace or no usable pick): records ", unranked.join(", "))
  output.writeLine(&"Elapsed {(getMonoTime() - started).inMilliseconds} ms")

proc run*(args: openArray[string]; output = stdout; errors = stderr): int =
  ## Writes the report for four file paths. Returns 2 for bad usage and 1 for input errors.
  if args.len != Inputs:
    errors.writeLine("Usage: lineqc <file.sgy> <s-file> <r-file> <x-file>")
    result = 2
  else:
    try:
      inspect(args, output)
    except CatchableError as e:
      errors.writeLine("lineqc: ", e.msg)
      result = 1

when isMainModule:
  import std/cmdline
  quit(run(commandLineParams()))
