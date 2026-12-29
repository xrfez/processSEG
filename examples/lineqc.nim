## Field QC of shot records in a SEG-Y file against an SPS survey.

import std/[algorithm, math, monotimes, strformat, tables, times]
import parseSEG, processSEG

const
  StationToleranceM = 5.0 # Leave room for rounding and small positioning differences.
  MetresPerFoot = 0.3048  # SEG-Y measurement system 2 denotes feet.
  MaxBins = 1_000_000     # Bound the two fold maps if the survey grid has stray stations.
  WorstRecords = 5        # Keep the lowest-SNR end of the report short.
  Inputs = 4              # SEG-Y, source points, receiver points, and X relations.

type
  PositionError = object
    trace, station: string
    dx, dy: float64

func isFinite(x: float64): bool = abs(x) < Inf

func metresPerUnit(system: int64): float64 =
  case system
  of 1: 1.0
  of 2: MetresPerFoot
  else: NaN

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
  let fileMetres = metresPerUnit(f.fileField("binary.measurementSystem").intVal)
  let surveyMetres = if g.gridUnit.metres > 0: g.gridUnit.metres
    else: metresPerUnit(g.gridUnit.measurementSystem)
  var shots: OrderedTable[float64, seq[int]]
  for i in 0..<f.len: shots.mgetOrPut(f.traceKeys(i).record, @[]).add i

  let grid = surveyGrid(g, maxBins = MaxBins)
  let origin = grid.location(0)
  let planned = preplotFold(g, grid, maxBins = MaxBins)
  var actual = initFoldMap(grid, maxBins = MaxBins)
  var
    checks: seq[RecordCompleteness]
    ranking: seq[tuple[snr: float64; ffid: float64]]
    positions: seq[PositionError]
    east, north: seq[float64]
    ws = initWorkspace()
    failed: seq[int]
    inferredAux, pointOnly, confidentTotal, changedTotal, chosenTotal: int
    joins: array[JoinMatch, int]
    flags: array[AmplitudeFlag, int]

  for ffid, traces in shots:
    let raw = f.rowsOf(traces)
    var keys = newSeq[TraceKeys](raw.len)
    var counts = newSeq[int](raw.len)
    var cols = 0
    for i in 0..<raw.len:
      keys[i] = raw.keysAt(i)
      counts[i] = raw.numSamples(i)
      cols = max(cols, counts[i])
      if keys[i].status == tsUnknown and keys[i].channel.isNaN:
        let channel = f.traceField(traces[i], "trace.traceNumberInField").intVal
        if channel < 0:
          keys[i].status = tsAuxiliary
          inc inferredAux
    var samples = newTraceTensor[float32](raw.len, cols)
    discard f.readTracesInto(traces, samples, failed)
    let meta = initChunkMeta(rowsOf(keys, counts), intervalMs(raw), failed = failed)
    let check = recordCompleteness(g, meta)
    checks.add check
    output.writeLine(check)
    for station in check.missingStations: output.writeLine("  missing station ", station)

    for i, k in keys.mpairs:
      if k.isSeismic:
        let rawKey = k
        let label = &"record {ffid:g} channel {k.channel:g}"
        (k.srcX, k.srcY, k.rcvX, k.rcvY, k.cmpX, k.cmpY) = (NaN, NaN, NaN, NaN, NaN, NaN)
        # A point-only SEG-Y key can be an energy-source number with no survey line.
        var joined = k.joinStations(g)
        if joined == jmConflict and k.srcLine.isNaN and k.srcPoint.isFinite:
          k.srcPoint = NaN
          joined = k.joinStations(g)
          pointOnly += int(joined in {jmSource, jmReceiver, jmRecord})
        inc joins[joined]
        discard k.applySurvey(g, overwrite = true)
        if joined in {jmConflict, jmAmbiguous, jmUnmatched}:
          output.writeLine(label, " station join: ", joined)
        if not (fileMetres.isNaN or surveyMetres.isNaN) and
            (rawKey.hasSourceXY or rawKey.hasReceiverXY):
          if f.traceField(traces[i], "trace.coordinateUnits").intVal == 1:
            for (hx, hy, sx, sy, station) in [
                (rawKey.srcX, rawKey.srcY, k.srcX, k.srcY, &"source {k.srcLine:g}/{k.srcPoint:g}"),
                (rawKey.rcvX, rawKey.rcvY, k.rcvX, k.rcvY,
                    &"receiver {k.rcvLine:g}/{k.rcvPoint:g}")]:
              if hx.isFinite and hy.isFinite and sx.isFinite and sy.isFinite:
                let dx = hx * fileMetres - sx * surveyMetres
                let dy = hy * fileMetres - sy * surveyMetres
                positions.add PositionError(trace: label, station: station, dx: dx, dy: dy)
                east.add dx
                north.add dy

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
      if p.signal.isFinite and p.noise.isFinite: used.add i
    let snr = unitSnrDb(powers, used)
    if snr.isFinite: ranking.add (snr, ffid)
    confidentTotal += confident
    changedTotal += changed
    chosenTotal += choice.chosen
    output.writeLine(&"  first breaks confident={confident} line-chosen={choice.chosen} " &
      &"moved={changed} verdict={choice.verdict} SNR={snr:.2f} dB rows={used.len}")

  let summary = summarize(g, checks)
  output.writeLine(&"Records={summary.records} matched={summary.matched} " &
    &"traces={f.len} present={summary.present} expected-in-matched={summary.expected}")
  output.writeLine("Missing records: ", summary.xpsWithoutData)
  output.writeLine(&"Unknown negative-channel auxiliary={inferredAux} " &
    &"point-only header conflicts using FFID/channel={pointOnly}")
  for kind in jmStations..jmUnmatched: output.writeLine("Station joins ", kind, "=", joins[kind])
  output.writeLine(&"First breaks confident={confidentTotal} " &
    &"line-chosen={chosenTotal} moved={changedTotal}")
  for flag in AmplitudeFlag: output.writeLine(flag, " traces=", flags[flag])
  if positions.len == 0:
    output.writeLine("Header position comparison unavailable (coordinates or length units absent)")
  else:
    east.sort()
    north.sort()
    let (dx, dy) = (east[east.len div 2], north[north.len div 2])
    output.writeLine(&"Header minus survey shift=({dx:.2f}, {dy:.2f}) m pairs={positions.len}")
    for p in positions:
      let error = hypot(p.dx - dx, p.dy - dy)
      if error > StationToleranceM:
        output.writeLine(&"  {p.trace} shifted station residual={error:.2f} m ({p.station})")

  let diff = foldDifference(planned, actual)
  var expected, live, different = 0
  for i in 0..<grid.inlines:
    for j in 0..<grid.crosslines:
      let (pre, seen) = (planned.fold[i, j], actual.fold[i, j])
      if pre != 0 or seen != 0:
        output.writeLine(&"Bin {i + 1}/{j + 1} planned={pre} live={seen} delta={diff[i, j]}")
      expected += pre
      live += seen
      different += int(diff[i, j] != 0)
  output.writeLine(&"Fold planned={expected} live={live} differing bins={different} " &
    &"outside={planned.outside}/{actual.outside} no position={planned.noCoordinates}/" &
    &"{actual.noCoordinates} grid={grid.inlines}x{grid.crosslines} " &
    &"along/across={grid.crosslineSpacing:.12f}/{grid.inlineSpacing:.12f} " &
    &"azimuth={grid.azimuthDeg:.12f} origin=({origin.x:.12f}, {origin.y:.12f})")
  ranking.sort()
  output.writeLine("Worst records by measurable SNR")
  for (db, ffid) in ranking[0..<min(ranking.len, WorstRecords)]:
    output.writeLine(&"  record {ffid:g} SNR={db:.2f} dB")
  output.writeLine(&"Elapsed {(getMonoTime() - started).inMilliseconds} ms")

proc run*(args: openArray[string]; output = stdout; errors = stderr): int =
  ## Writes the report for four file paths. Returns 2 for bad usage and 1 for input errors.
  if args.len != Inputs:
    errors.writeLine("Usage: lineqc <file.sgy> <s-file> <r-file> <x-file>")
    result = 2
  else:
    try:
      inspect(args, output)
      result = 0
    except CatchableError as e:
      errors.writeLine("lineqc: ", e.msg)
      result = 1

when isMainModule:
  import std/cmdline
  quit(run(commandLineParams()))
