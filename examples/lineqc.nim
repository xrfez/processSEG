## lineqc is for one SEG-Y file of shot records, one record number per shot, and the S, R and X
## files of its survey; it takes the SEG-Y as the whole survey. It tests that first, from the
## headers alone: for another kind of file it prints one sentence that says which, and exits 3.
## For each check it then prints what it counted, or one line `not checked: <reason>`. Where two
## numbers disagree it prints both and calls neither wrong. It exits 1 when a file cannot be read
## and 2 for bad usage.
import std/[algorithm, math, monotimes, sequtils, strformat, strutils, sugar, tables, times]
import parseSEG, processSEG
when isMainModule: import std/cmdline
const
  MaxBins = 1_000_000 # Bound the two fold maps if the survey grid has stray stations.
  WorstRecords = 5    # Keep the lowest-SNR end of the report short.
type
  NotForThisFile = object of CatchableError
  Shot = object
    traces: Slice[int]
    check: RecordCompleteness
    dtMs: float64
  Report = object
    checks: seq[RecordCompleteness]
    ranking: seq[tuple[snr, ffid: float64]]
    unranked, otherSources: seq[string]
    ws: Workspace
    inferredAux, positioned, pointsCompared, confident, changed, chosen: int
    joins: array[JoinMatch, int]
    flags: array[AmplitudeFlag, int]

func num(x: float64): string = ($x).dup(removeSuffix(".0"))

func text(s: StationKey): string =
  &"{num(s.line)}/{num(s.point)}" & (if s.index > 1: &".{s.index}" else: "")

proc inferAuxiliary(k: var TraceKeys; f: SeismicFile; row: int): bool =
  # A negative raw channel without a status is auxiliary even if its channel key is missing.
  result = k.status == tsUnknown and k.channel.isNaN and
    f.traceField(row, "trace.traceNumberInField").intVal < 0
  if result: k.status = tsAuxiliary

proc preconditions(g: SurveyGeometry; f: SeismicFile): seq[Shot] =
  template refuse(sentence: string) = raise newException(NotForThisFile, sentence)
  var seen: Table[string, string]
  for s in f.gathers:
    let (id, traces) = (num(f.traceKeys(s.traces.a).record), &"{s.traces.a + 1}-{s.traces.b + 1}")
    if s.kind notin {gkUnknown, gkShot, gkOther}: refuse &"the file is sorted as {s.kind} gathers"
    if s.sources > 1:
      refuse &"traces {traces} are not one shot ({s.sources} sources under record number {id})"
    if id in seen: refuse &"record number {id} comes twice (traces {seen[id]} and {traces})"
    seen[id] = traces
    let stated = f.traceKeys(s.traces).mapIt(it.intervalUs).filterIt(it > 0).deduplicate
    if stated.len > 1:
      refuse &"record {id} states two sample intervals ({num(stated[0])} and {num(stated[1])} µs)"
    let us = if stated.len == 1: stated[0] else: f.index.segy.binary.effectiveSampleInterval
    if us <= 0: refuse &"record {id} states no sample interval, nor does the binary header"
    var check = recordCompleteness(g, f.rowsOf(s.traces), rmFieldRecord)
    if check.xpsRecord < 0: check = recordCompleteness(g, f.rowsOf(s.traces))
    result.add Shot(traces: s.traces, check: check, dtMs: us / 1000)
  for record in g.records:
    let sources = toSeq(g.relationRuns(record)).mapIt(it.fixed)
    for s in sources:
      if not sameStation(s, sources[0]):
        refuse &"the X file lists record {record} for two sources ({sources[0].text} and {s.text})"
  let both = result.mapIt(it.check).filterIt(it.sourceMismatch and g.recordsAt(it.source).len > 0)
  if both.len > 0:
    refuse &"record {num(both[0].fieldRecord)} is source {both[0].xpsSource.text} by its number " &
      &"and {both[0].source.text} by its header, both shots of this survey ({both.len} of " &
      &"{result.len} records so); nothing says which is right"

proc records(g: SurveyGeometry; meta: ChunkMeta; match: RecordMatch; r: var Report; output: File) =
  # Needs the failed rows and the keys before `clearOtherSource`. `match` is the check's.
  let check = recordCompleteness(g, meta, match)
  r.checks.add check
  output.writeLine(check)
  for station in check.missingStations: output.writeLine("  missing station ", station)

proc clearOtherSource(keys: var openArray[TraceKeys]; check: RecordCompleteness; r: var Report) =
  # A header source unlike the X record's finds no station: without it the traces join by record
  # and channel. A point without a line is a whole-number field, which holds 99.5 as 100.
  let known = keys.filterIt(it.isSeismic and not it.srcPoint.isNaN)
  if known.len > 0 and check.xpsRecord >= 0:
    inc r.pointsCompared
    let (k, x) = (known[0], check.xpsSource) # `preconditions` saw one source in the shot.
    if (if k.srcLine.isNaN: round(k.srcPoint) != round(x.point) else: check.sourceMismatch):
      let header = if k.srcLine.isNaN: num(k.srcPoint) else: check.source.text
      r.otherSources.add &"record {num(k.record)}: header {header}, X file {x.text}"
      for k in keys.mitems: (k.srcLine, k.srcPoint, k.srcIndex) = (NaN, NaN, 0'i16)

proc sourcePoints(g: SurveyGeometry; keys: var openArray[TraceKeys]; r: var Report; output: File) =
  # Needs `clearOtherSource` on these keys. A meta that borrows them sees the joined stations.
  for k in keys.mitems:
    r.positioned += int(k.hasSourceXY or k.hasReceiverXY or not (k.cmpX.isNaN or k.cmpY.isNaN))
    if k.isSeismic:
      (k.srcX, k.srcY, k.rcvX, k.rcvY, k.cmpX, k.cmpY) = (NaN, NaN, NaN, NaN, NaN, NaN)
      let joined = k.joinStations(g)
      inc r.joins[joined]
      discard k.applySurvey(g, overwrite = true)
      if joined in {jmConflict, jmAmbiguous, jmUnmatched}:
        output.writeLine(&"record {k.record:g} channel {k.channel:g} station join: ", joined)

proc amplitudes(samples: Tensor[float32]; meta: ChunkMeta; keys: var openArray[TraceKeys];
    r: var Report; output: File) =
  # Needs the decoded samples. meta borrows `keys`: a trace marked dead here is dead to the rest.
  r.ws.reserve(max(traceAmplitudeWorkspace(samples.shape[1]), recordAmplitudeWorkspace(meta.len)))
  var amps = newSeq[TraceAmplitude](meta.len)
  samples.traceAmplitudeInto(meta, AmplitudeParams(), amps, r.ws)
  for flag, n in recordAmplitude(amps, AmplitudeParams(), r.ws).counts: r.flags[flag] += n
  for i, a in amps:
    let k = meta.keys(i)
    if a.flags != {} or k.status == tsDead or meta.isFailed(i):
      output.writeLine(&"  record {k.record:g} channel {k.channel:g} {a.flags}",
        (if meta.isFailed(i): " decode failed" elif k.status == tsDead: " header dead" else: ""))
    if afDead in a.flags: keys[i].status = tsDead

proc firstBreaksAndSnr(samples: Tensor[float32]; meta: ChunkMeta; r: var Report; output: File) =
  # Needs `sourcePoints` for the offsets and `amplitudes` for the dead traces in meta's keys.
  let plan = initFirstBreakPlan(float32, FirstBreakParams(), meta.dtMs, samples.shape[1])
  r.ws.reserve(plan.workspaceSize)
  var picks, earlier = newSeq[FirstBreakPick](meta.len)
  plan.pickInto(samples, meta, picks, earlier, r.ws)
  let (first, live) = (picks, (0..<meta.len).mapIt(meta.isLive(it)))
  let choice = chooseByLine(meta, picks, earlier, live, plan.params)
  let changed = zip(first, picks).countIt(it[1].confidence > 0 and it[1].timeMs != it[0].timeMs)
  let confident = first.countIt(it.confidence > 0)
  let refs = picks.mapIt(if it.confidence > 0: it.timeMs else: NaN)
  var w = newSeq[WindowPowers](meta.len)
  samples.windowPowersInto(meta, WindowSnrParams(), refs, w)
  let used = toSeq(0..<w.len).filterIt(w[it].signal.abs < Inf and w[it].noise.abs < Inf)
  let (snr, ffid) = (unitSnrDb(w, used), meta.keys(0).record)
  if abs(snr) < Inf: r.ranking.add (snr, ffid)
  else: r.unranked.add &"{ffid:g}"
  r.confident += confident
  r.changed += changed
  r.chosen += choice.chosen
  output.writeLine(&"  first breaks confident={confident} line-chosen={choice.chosen} " &
    &"moved={changed} verdict={choice.verdict} SNR={snr:.2f} dB rows={used.len}")

proc fold(g: SurveyGeometry; actual: FoldMap; output: File) =
  # Needs every shot added to `actual` after `sourcePoints` and `amplitudes`. Borrows nothing.
  let (grid, origin) = (actual.binning, actual.binning.location(0))
  let planned = preplotFold(g, grid, maxBins = MaxBins)
  var different = 0
  for i in 0..<grid.inlines:
    for j in 0..<grid.crosslines:
      let (pre, seen) = (planned.fold[i, j], actual.fold[i, j])
      if pre != seen:
        inc different
        output.writeLine(&"Bin {i + 1}/{j + 1} planned={pre} live={seen} delta={pre - seen}")
  let unit = if g.gridUnit.name.len > 0: g.gridUnit.name
    elif g.gridUnit.known: &"{g.gridUnit.metres:g} m per survey unit" else: "unit not stated"
  output.writeLine(&"Fold planned={planned.binned} live={actual.binned} " &
    &"differing bins={different} outside={planned.outside}/{actual.outside} no position=" &
    &"{planned.noCoordinates}/{actual.noCoordinates} grid={grid.inlines}x{grid.crosslines} " &
    &"along/across={grid.crosslineSpacing:.12f}/{grid.inlineSpacing:.12f} " &
    &"azimuth={grid.azimuthDeg:.12f} origin=({origin.x:.12f}, {origin.y:.12f}) {unit}")

func recordRanges(ids: openArray[int64]): string =
  for i, id in ids:
    if i == 0 or ids[i - 1] != id - 1: result.add (if i > 0: ", " else: "") & $id
    elif i == ids.high or ids[i + 1] != id + 1: result.add "-" & $id

proc summarizeReport(g: SurveyGeometry; traces: int; r: Report; output: File) =
  let s = summarize(g, r.checks)
  output.writeLine(&"Records={s.records} matched={s.matched} traces={traces} present={s.present} " &
    &"expected-in-matched={s.expected} unknown negative-channel auxiliary={r.inferredAux}")
  output.writeLine(&"Missing records: {s.xpsWithoutData.len} of {g.recordCount}")
  if s.xpsWithoutData.len > 0: output.writeLine("  ", recordRanges(s.xpsWithoutData))
  let allDiffer = r.pointsCompared > 1 and r.otherSources.len == r.pointsCompared
  output.writeLine("Header source points unlike the survey's, joined by record and channel: ",
    &"{r.otherSources.len} of {r.pointsCompared} records",
    if allDiffer: &", all of them, as in {r.otherSources[0]}" else: "")
  if not allDiffer:
    for differs in r.otherSources: output.writeLine("  source differs: ", differs)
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
  var g = SurveyGeometry(trailingDigits: true)
  for i in 1..args.high: g.addSps(args[i])
  if g.log.hasErrors or g.recordCount == 0:
    raise newException(ValueError, "SPS survey is incomplete or invalid: " & $g.log)
  var f = openSeismic(args[0], keys = true)
  defer: f.close()
  if f.log.hasErrors or f.len == 0:
    raise newException(ValueError, "SEG-Y index is incomplete or invalid: " & $f.log)
  let shots = preconditions(g, f)
  let silent = shots.filterIt(f.traceKeys(it.traces).allIt(it.intervalUs <= 0))
  if silent.len > 0: output.writeLine(&"Sample interval: {num(silent[0].dtMs)} ms from the " &
    &"binary header (the traces of {silent.len} records state none)")
  for diagnostic in g.log: output.writeLine(diagnostic)
  var actual: FoldMap
  try: actual = initFoldMap(surveyGrid(g, maxBins = MaxBins), maxBins = MaxBins)
  except ValueError as e:
    output.writeLine("Fold: not checked: no bin grid from these survey files (", e.msg, ")")
  var r = Report(ws: initWorkspace())
  var failed: seq[int]
  for shot in shots:
    var keys = f.traceKeys(shot.traces)
    let counts = f.index.entries[shot.traces].mapIt(int(it.numSamples))
    for i, k in keys.mpairs: r.inferredAux += int(inferAuxiliary(k, f, shot.traces.a + i))
    var samples = newTraceTensor[float32](keys.len, max(counts))
    discard f.readTracesInto(shot.traces, samples, failed)
    # meta borrows keys, counts and failed. Later edits to keys intentionally show through it.
    let meta = initChunkMeta(rowsOf(keys, counts), shot.dtMs, failed = failed)
    records(g, meta, shot.check.recordMatch, r, output)
    clearOtherSource(keys, shot.check, r)
    sourcePoints(g, keys, r, output)
    amplitudes(samples, meta, keys, r, output)
    firstBreaksAndSnr(samples, meta, r, output)
    actual.addFold(meta) # Without a grid it bins nothing.
  summarizeReport(g, f.len, r, output)
  if actual.binning.inlines > 0: fold(g, actual, output)
  output.writeLine("Worst records by measurable SNR")
  for (db, ffid) in r.ranking.sorted[0..<min(r.ranking.len, WorstRecords)]:
    output.writeLine(&"  record {ffid:g} SNR={db:.2f} dB")
  if r.unranked.len > 0:
    output.writeLine("  no SNR (no live trace or no usable pick): records ", r.unranked.join(", "))
  output.writeLine(&"Elapsed {(getMonoTime() - started).inMilliseconds} ms")

proc run*(args: openArray[string]; output = stdout; errors = stderr): int =
  ## Returns 1 for input errors, 2 for bad usage and 3 for files of another kind.
  if args.len != 4:
    result = 2
    errors.writeLine("Usage: lineqc <file.sgy> <s-file> <r-file> <x-file>")
  else:
    try: inspect(args, output)
    except NotForThisFile as e:
      errors.writeLine("lineqc: not for this file: ", e.msg)
      result = 3
    except CatchableError as e:
      errors.writeLine("lineqc: ", e.msg)
      result = 1

when isMainModule: quit(run(commandLineParams()))
