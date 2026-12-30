## lineqc reads one SEG-Y file of shot records and the S, R and X files of its survey, and takes
## the SEG-Y as the whole survey. For each check it prints what it counted, or one line
## `not checked: <reason>`. It names a fault only where it measured one. It exits 1 when a file
## cannot be read and 2 for bad usage.
import std/[algorithm, math, monotimes, sequtils, strformat, strutils, tables, times]
import parseSEG, processSEG
when isMainModule: import std/cmdline
const
  MaxBins = 1_000_000 # Bound the two fold maps if the survey grid has stray stations.
  WorstRecords = 5    # Keep the lowest-SNR end of the report short.
type Report = object
  checks: seq[RecordCompleteness]
  ranking: seq[tuple[snr, ffid: float64]]
  unranked, wrongPoints: seq[string]
  ws: Workspace
  inferredAux, positioned, pointsCompared, confident, changed, chosen: int
  joins: array[JoinMatch, int]
  flags: array[AmplitudeFlag, int]
proc inferAuxiliary(k: var TraceKeys; f: SeismicFile; row: int): bool =
  # A negative raw channel without a status is auxiliary even if its channel key is missing.
  result = k.status == tsUnknown and k.channel.isNaN and
    f.traceField(row, "trace.traceNumberInField").intVal < 0
  if result: k.status = tsAuxiliary
proc records(g: SurveyGeometry; meta: ChunkMeta; r: var Report; output: File): RecordCompleteness =
  result = recordCompleteness(g, meta, rmFieldRecord)
  if result.xpsRecord < 0: result = recordCompleteness(g, meta)
  r.checks.add result
  output.writeLine(result)
  for station in result.missingStations: output.writeLine("  missing station ", station)
proc eraseWrongSourcePoint(k: var TraceKeys; point: float64; wrong: var string) =
  # A different header point would select the wrong station; erase it to join by record and channel.
  # A whole-number header field holds point 99.5 as 100.
  if round(k.srcPoint) != round(point):
    wrong = &"record {k.record:g}: header {k.srcPoint:g}, survey {point:g}"
    (k.srcLine, k.srcPoint, k.srcIndex) = (NaN, NaN, 0'i16)
proc sourcePoints(g: SurveyGeometry; keys: var openArray[TraceKeys]; check: RecordCompleteness;
    r: var Report; output: File) =
  var hasPoint = false
  var wrong = ""
  for k in keys.mitems:
    r.positioned += int(k.hasSourceXY or k.hasReceiverXY or not (k.cmpX.isNaN or k.cmpY.isNaN))
    if k.isSeismic:
      if check.xpsRecord >= 0 and not k.srcPoint.isNaN:
        hasPoint = true
        eraseWrongSourcePoint(k, check.xpsSource.point, wrong)
      (k.srcX, k.srcY, k.rcvX, k.rcvY, k.cmpX, k.cmpY) = (NaN, NaN, NaN, NaN, NaN, NaN)
      let joined = k.joinStations(g)
      inc r.joins[joined]
      discard k.applySurvey(g, overwrite = true)
      if joined in {jmConflict, jmAmbiguous, jmUnmatched}:
        output.writeLine(&"record {k.record:g} channel {k.channel:g} station join: ", joined)
  r.pointsCompared += int(hasPoint)
  if wrong.len > 0: r.wrongPoints.add wrong
proc amplitudes(samples: Tensor[float32]; meta: ChunkMeta; keys: var openArray[TraceKeys];
    r: var Report; output: File) =
  r.ws.reserve(max(traceAmplitudeWorkspace(samples.shape[1]), recordAmplitudeWorkspace(meta.len)))
  var amps = newSeq[TraceAmplitude](meta.len)
  samples.traceAmplitudeInto(meta, AmplitudeParams(), amps, r.ws)
  let amplitude = recordAmplitude(amps, AmplitudeParams(), r.ws)
  for flag in AmplitudeFlag: r.flags[flag] += amplitude.counts[flag]
  for i, a in amps:
    let k = meta.keys(i)
    if a.flags != {} or k.status == tsDead or meta.isFailed(i):
      output.writeLine(&"  record {k.record:g} channel {k.channel:g} {a.flags}",
        (if meta.isFailed(i): " decode failed" elif k.status == tsDead: " header dead" else: ""))
    if afDead in a.flags: keys[i].status = tsDead
proc firstBreaksAndSnr(samples: Tensor[float32]; meta: ChunkMeta; r: var Report; output: File) =
  let plan = initFirstBreakPlan(float32, FirstBreakParams(), meta.dtMs, samples.shape[1])
  r.ws.reserve(plan.workspaceSize)
  var picks, earlier = newSeq[FirstBreakPick](meta.len)
  plan.pickInto(samples, meta, picks, earlier, r.ws)
  let mask = (0..<meta.len).mapIt(meta.isLive(it))
  let confident = picks.countIt(it.confidence > 0)
  var refs = picks.mapIt(it.timeMs)
  let choice = chooseByLine(meta, picks, earlier, mask, plan.params)
  var changed = 0
  for i, pick in picks:
    if pick.confidence > 0 and refs[i] != pick.timeMs: inc changed
    refs[i] = if pick.confidence > 0: pick.timeMs else: NaN
  var powers = newSeq[WindowPowers](meta.len)
  samples.windowPowersInto(meta, WindowSnrParams(), refs, powers)
  var used: seq[int]
  for i, p in powers:
    if abs(p.signal) < Inf and abs(p.noise) < Inf: used.add i
  let (snr, ffid) = (unitSnrDb(powers, used), meta.keys(0).record)
  if abs(snr) < Inf: r.ranking.add (snr, ffid)
  else: r.unranked.add &"{ffid:g}"
  r.confident += confident
  r.changed += changed
  r.chosen += choice.chosen
  output.writeLine(&"  first breaks confident={confident} line-chosen={choice.chosen} " &
    &"moved={changed} verdict={choice.verdict} SNR={snr:.2f} dB rows={used.len}")
proc fold(g: SurveyGeometry; planned, actual: FoldMap; output: File) =
  let grid = planned.binning
  let origin = grid.location(0)
  var different = 0
  for i in 0..<grid.inlines:
    for j in 0..<grid.crosslines:
      let (pre, seen) = (planned.fold[i, j], actual.fold[i, j])
      if pre != seen:
        inc different
        output.writeLine(&"Bin {i + 1}/{j + 1} planned={pre} live={seen} delta={pre - seen}")
  let unit = g.gridUnit
  let unitText = if unit.name.len > 0: unit.name
    elif unit.known: &"{unit.metres:g} m per survey unit" else: "unit not stated"
  output.writeLine(&"Fold planned={planned.binned} live={actual.binned} " &
    &"differing bins={different} outside={planned.outside}/{actual.outside} no position=" &
    &"{planned.noCoordinates}/{actual.noCoordinates} grid={grid.inlines}x{grid.crosslines} " &
    &"along/across={grid.crosslineSpacing:.12f}/{grid.inlineSpacing:.12f} " &
    &"azimuth={grid.azimuthDeg:.12f} origin=({origin.x:.12f}, {origin.y:.12f}) {unitText}")
func recordRanges(ids: openArray[int64]): seq[string] =
  var i = 0
  while i < ids.len:
    let first = ids[i]
    while i < ids.high and ids[i + 1] == ids[i] + 1: inc i
    result.add(if ids[i] == first: $first else: &"{first}-{ids[i]}")
    inc i
proc summarizeReport(g: SurveyGeometry; traces: int; r: var Report; output: File) =
  let summary = summarize(g, r.checks)
  output.writeLine(&"Records={summary.records} matched={summary.matched} traces={traces}",
    &" present={summary.present} expected-in-matched={summary.expected}",
    " unknown negative-channel auxiliary=", r.inferredAux)
  output.writeLine(&"Missing records: {summary.xpsWithoutData.len} of {g.recordCount}")
  if summary.xpsWithoutData.len > 0:
    output.writeLine("  ", recordRanges(summary.xpsWithoutData).join(", "))
  let allWrong = r.pointsCompared > 1 and r.wrongPoints.len == r.pointsCompared
  output.writeLine("Header source points unlike the survey's, joined by record and channel: ",
    &"{r.wrongPoints.len} of {r.pointsCompared} records",
    if allWrong: &", all of them, as in {r.wrongPoints[0]}" else: "")
  if not allWrong:
    for wrong in r.wrongPoints: output.writeLine("  WRONG SOURCE POINT ", wrong)
  for kind in jmStations..jmUnmatched: output.writeLine("Station joins ", kind, "=", r.joins[kind])
  output.writeLine(&"First breaks confident={r.confident} line-chosen={r.chosen} moved={r.changed}")
  output.writeLine("  Confidence is not accuracy: the default picker runs without a guide here. " &
    "Check picks by eye; SNR and the worst records rest on them.")
  for flag in AmplitudeFlag: output.writeLine(flag, " traces=", r.flags[flag])
  output.writeLine("Header positions: ", if r.positioned == 0: "none"
    else: &"not checked: lineqc does not compare them ({r.positioned} traces carry one; " &
      "docs/guide/qc.md, Comparing station positions)")

proc inspect(args: openArray[string]; output: File) =
  let started = getMonoTime()
  var g = initSurveyGeometry()
  g.trailingDigits = true
  for i in 1..args.high: g.addSps(args[i])
  if g.log.hasErrors or g.recordCount == 0:
    raise newException(ValueError, "SPS survey is incomplete or invalid: " & $g.log)
  for diagnostic in g.log: output.writeLine(diagnostic)
  var f = openSeismic(args[0], keys = true)
  defer: f.close()
  if f.log.hasErrors or f.len == 0:
    raise newException(ValueError, "SEG-Y index is incomplete or invalid: " & $f.log)
  var grid: Binning
  try: grid = surveyGrid(g, maxBins = MaxBins)
  except ValueError as e:
    output.writeLine("Fold: not checked: no bin grid from these survey files (", e.msg, ")")
  template withGrid(body: untyped) = (if grid.inlines > 0: body)
  var planned, actual: FoldMap
  withGrid:
    planned = preplotFold(g, grid, maxBins = MaxBins)
    actual = initFoldMap(grid, maxBins = MaxBins)
  var shots: OrderedTable[float64, seq[int]]
  for i in 0..<f.len: shots.mgetOrPut(f.traceKeys(i).record, @[]).add i
  var r = Report(ws: initWorkspace())
  var failed: seq[int]
  for traces in shots.values:
    let raw = f.rowsOf(traces)
    var keys = traces.mapIt(f.traceKeys(it))
    let counts = (0..<raw.len).mapIt(raw.numSamples(it))
    for i, k in keys.mpairs: r.inferredAux += int(inferAuxiliary(k, f, traces[i]))
    var samples = newTraceTensor[float32](raw.len, max(counts))
    discard f.readTracesInto(traces, samples, failed)
    # meta borrows keys, counts and failed. Later edits to keys intentionally show through it.
    let meta = initChunkMeta(rowsOf(keys, counts), intervalMs(raw), failed = failed)
    let check = records(g, meta, r, output)
    sourcePoints(g, keys, check, r, output)
    amplitudes(samples, meta, keys, r, output)
    firstBreaksAndSnr(samples, meta, r, output)
    withGrid: actual.addFold(meta)
  summarizeReport(g, f.len, r, output)
  withGrid: fold(g, planned, actual, output)
  r.ranking.sort()
  output.writeLine("Worst records by measurable SNR")
  for (db, ffid) in r.ranking[0..<min(r.ranking.len, WorstRecords)]:
    output.writeLine(&"  record {ffid:g} SNR={db:.2f} dB")
  if r.unranked.len > 0:
    output.writeLine("  no SNR (no live trace or no usable pick): records ", r.unranked.join(", "))
  output.writeLine(&"Elapsed {(getMonoTime() - started).inMilliseconds} ms")
proc run*(args: openArray[string]; output = stdout; errors = stderr): int =
  ## Reports a survey even without a bin grid. Returns 2 for bad usage and 1 for input errors.
  if args.len != 4:
    result = 2
    errors.writeLine("Usage: lineqc <file.sgy> <s-file> <r-file> <x-file>")
  else:
    try: inspect(args, output)
    except CatchableError as e:
      errors.writeLine("lineqc: ", e.msg)
      result = 1
when isMainModule: quit(run(commandLineParams()))
