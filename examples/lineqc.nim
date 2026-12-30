## Checks one SEG-Y line of shot records with one record number per shot and its S, R and X files.
## Reports each count or the reason a check was skipped, and prints both values at a disagreement.
## A source is counted by station, with index 0 unknown and positions left out.
## `noiseQc` uses the shot line and picks to judge high RMS outside the source's exclusion area.
import std/[algorithm, math, monotimes, sequtils, sets, strformat, strutils, sugar, tables, times]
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
    noWindow, zeroNoise, otherSources: seq[string]
    ws: Workspace
    inferredAux, positioned, pointsCompared, firstConfident, confident: int
    joins: array[JoinMatch, int]
    flags: array[AmplitudeFlag, int]
    noise: array[NoiseState, int]

func num(x: float64): string = ($x).dup(removeSuffix(".0"))
func recordCount(n: int): string = $n & (if n == 1: " record" else: " records")
func text(s: StationKey): string =
  &"{num(s.line)}/{num(s.point)}" & (if s.index > 1: &".{s.index}" else: "")
func sourceCount(keys: openArray[TraceKeys]): int =
  var stations: Table[StationKey, HashSet[int16]]
  for k in keys:
    if k.isSeismic and not k.srcPoint.isNaN:
      let line = if k.srcLine.isNaN: Inf else: k.srcLine
      stations.mgetOrPut(stationKey(line, k.srcPoint, 0), default(HashSet[int16])).incl k.srcIndex
  for indices in stations.values:
    result += indices.len - int(indices.len > 1 and 0'i16 in indices)
proc preconditions(g: SurveyGeometry; f: SeismicFile): seq[Shot] =
  template refuse(sentence: string) = raise newException(NotForThisFile, sentence)
  var seen: Table[string, string]
  for s in f.gathers:
    let (id, traces) = (num(f.traceKeys(s.traces.a).record), &"{s.traces.a + 1}-{s.traces.b + 1}")
    let sources = sourceCount(f.traceKeys(s.traces))
    if s.kind notin {gkUnknown, gkShot, gkOther} and
        (s.kind != gkReceiver or s.sources <= 1 or f.index.segy.binary.traceSorting == 6):
      refuse &"the file is sorted as {s.kind} gathers"
    if sources > 1:
      refuse &"traces {traces} are not one shot ({sources} sources under record number {id})"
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
      &"{recordCount(result.len)} so); nothing says which is right"
proc sourcePoints(g: SurveyGeometry; keys: var openArray[TraceKeys]; check: RecordCompleteness;
    r: var Report; output: File) =
  # Clear a differing header source to join by record and channel. A bare point is rounded.
  let known = keys.filterIt(it.isSeismic and not it.srcPoint.isNaN)
  if known.len > 0 and check.xpsRecord >= 0:
    inc r.pointsCompared
    let (k, x) = (known[0], check.xpsSource) # `preconditions` saw one source in the shot.
    if (if k.srcLine.isNaN: round(k.srcPoint) != round(x.point) else: check.sourceMismatch):
      let header = if k.srcLine.isNaN: num(k.srcPoint) else: check.source.text
      r.otherSources.add &"record {num(k.record)}: header {header}, X file {x.text}"
      for k in keys.mitems: (k.srcLine, k.srcPoint, k.srcIndex) = (NaN, NaN, 0'i16)
  for k in keys.mitems:
    r.positioned += int(k.hasSourceXY or k.hasReceiverXY or not (k.cmpX.isNaN or k.cmpY.isNaN))
    if k.isSeismic:
      (k.srcX, k.srcY, k.rcvX, k.rcvY, k.cmpX, k.cmpY) = (NaN, NaN, NaN, NaN, NaN, NaN)
      let joined = k.joinStations(g)
      inc r.joins[joined]
      discard k.applySurvey(g, overwrite = true)
      if joined in {jmConflict, jmAmbiguous, jmUnmatched}:
        output.writeLine(&"record {num(k.record)} channel {k.channel:g} station join: ", joined)

proc traceQc(samples: Tensor[float32]; meta: ChunkMeta; keys: var openArray[TraceKeys];
    r: var Report; output: File) =
  const amp = AmplitudeParams()
  let b = rowBlock(samples)
  r.ws.reserve(max(traceAmplitudeWorkspace(b.cols), noiseWorkspace(meta.len)))
  var amps = newSeq[TraceAmplitude](meta.len)
  b.traceAmplitudeInto(meta, amp, amps, r.ws)
  for i, a in amps:
    if afDead in a.flags: keys[i].status = tsDead # meta sees the edits to keys.
  let plan = initFirstBreakPlan(float32, FirstBreakParams(), meta.dtMs, b.cols)
  r.ws.reserve(plan)
  var picks = newSeq[FirstBreakPick](meta.len)
  plan.pickInto(b, meta, picks, r.ws)
  let first = picks.countIt(it.confidence >= 0.5)
  var fit: ShotFit
  fitShot(meta, picks, ShotFitParams(), fit)
  if fit.v1 < Inf: # fitShot returns a positive velocity or NaN.
    let second = initFirstBreakPlan(float32,
      FirstBreakParams(searchStartMs: -60, searchEndMs: 60), meta.dtMs, b.cols)
    r.ws.reserve(second)
    for i, modelMs in fit.modelMs:
      let t0Ms = meta.sampleTimeMs(i, 0) - modelMs
      if abs(t0Ms) < Inf:
        picks[i] = second.pick(b.row(i, meta.liveSamples(i, b.cols)), r.ws, t0Ms = t0Ms)
        picks[i].timeMs += modelMs
  var roles = newSeq[TraceRole](meta.len)
  var noise: NoiseResult
  meta.traceRolesInto(gdCommonSource, [], roles)
  noiseQc(meta, amps, picks, fit, roles, amp, ExclusionParams(), gdCommonSource, noise, r.ws)
  for state in noise.state: inc r.noise[state]
  for i, a in amps:
    let k = meta.keys(i)
    for flag in a.flags: inc r.flags[flag]
    if a.flags != {} or k.status == tsDead or meta.isFailed(i):
      output.writeLine(&"  record {num(k.record)} channel {k.channel:g} {a.flags}",
        (if meta.isFailed(i): " decode failed"
          elif k.status == tsDead and afDead notin a.flags: " header dead" else: ""))
  let refs = picks.mapIt(if it.confidence >= 0.5: it.timeMs else: NaN)
  var w = newSeq[WindowPowers](meta.len)
  samples.windowPowersInto(meta, WindowSnrParams(), refs, w)
  let used = toSeq(0..<w.len).filterIt(w[it].signal.abs < Inf and w[it].noise.abs < Inf)
  let (snr, ffid) = (unitSnrDb(w, used), meta.keys(0).record)
  if abs(snr) < Inf: r.ranking.add (snr, ffid)
  elif used.len == 0: r.noWindow.add num(ffid) else: r.zeroNoise.add num(ffid)
  let final = picks.countIt(it.confidence >= 0.5)
  r.firstConfident += first
  r.confident += final
  output.writeLine(&"  first breaks confident={first}->{final} SNR={snr:.2f} dB rows={used.len}")
proc fold(g: SurveyGeometry; actual: FoldMap; output: File) =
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
    &"{r.otherSources.len} of {recordCount(r.pointsCompared)}",
    if allDiffer: &", all of them, as in {r.otherSources[0]}" else: "")
  if not allDiffer:
    for differs in r.otherSources: output.writeLine("  source differs: ", differs)
  for kind in jmStations..jmUnmatched: output.writeLine("Station joins ", kind, "=", r.joins[kind])
  output.writeLine(&"First breaks confident={r.firstConfident}->{r.confident}")
  output.writeLine("  Local SNR sets confidence. A later arrival can score high. Check the overlay.")
  for flag in AmplitudeFlag: output.writeLine(flag, " traces=", r.flags[flag])
  for state in NoiseState: output.writeLine("  ", state, ": ", r.noise[state], " traces")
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
    &"binary header (the traces of {recordCount(silent.len)} state none)")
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
    for i, k in keys.mpairs:
      if k.status == tsUnknown and k.channel.isNaN and
          f.traceField(shot.traces.a + i, "trace.traceNumberInField").intVal < 0:
        k.status = tsAuxiliary
        inc r.inferredAux
    var samples = newTraceTensor[float32](keys.len, max(counts))
    discard f.readTracesInto(shot.traces, samples, failed)
    let meta = initChunkMeta(rowsOf(keys, counts), shot.dtMs, failed = failed) # Borrows keys.
    r.checks.add recordCompleteness(g, meta, shot.check.recordMatch)
    output.writeLine(r.checks[^1])
    for station in r.checks[^1].missingStations: output.writeLine("  missing station ", station)
    sourcePoints(g, keys, shot.check, r, output)
    traceQc(samples, meta, keys, r, output)
    actual.addFold(meta) # Without a grid it bins nothing.
  summarizeReport(g, f.len, r, output)
  if actual.binning.inlines > 0: fold(g, actual, output)
  output.writeLine("Worst records by measurable SNR")
  for (db, ffid) in r.ranking.sorted[0..<min(r.ranking.len, WorstRecords)]:
    output.writeLine(&"  record {num(ffid)} SNR={db:.2f} dB")
  for (why, ids) in [("no eligible window", r.noWindow), ("zero noise power", r.zeroNoise)]:
    if ids.len > 0: output.writeLine("  no SNR (", why, "): records ", ids.join(", "))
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
