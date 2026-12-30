## Stack correlated land shots in one SEG-Y with S, R and X survey files in metres.
## Requires contiguous, uniquely numbered shots on a common zero-start sample axis.
import std/[algorithm, math, monotimes, os, sequtils, sets, strformat, strutils, times]
import parseSEG, processSEG
import picture
when isMainModule: import std/cmdline
const
  Replacement = 2000.0 # m/s
  MutePad = 80.0       # ms after the pick, including the taper
  MuteTaper = 32.0     # ms
  GainWindow = 500.0   # ms
  Stretch = 0.3
  StretchTaper = 20.0  # ms
  ScanRows = 128
type
  OtherInput = object of ValueError
  Edits = tuple[bad, noPick, failed: int]
when defined(linux):
  import std/posix
  proc peakKiB(): uint64 =
    var usage: Rusage
    if getrusage(RUSAGE_SELF, addr usage) == 0: result = uint64(usage.ru_maxrss)
elif defined(windows):
  type MemoryCounters {.importc: "PROCESS_MEMORY_COUNTERS",
      header: "<windows.h>\n#include <psapi.h>".} = object
    peak {.importc: "PeakWorkingSetSize".}: csize_t
  proc getCurrentProcess(): pointer {.importc: "GetCurrentProcess", header: "<windows.h>".}
  proc getMemoryInfo(process: pointer; counters: var MemoryCounters; bytes: uint32): cint {.
    importc: "K32GetProcessMemoryInfo", header: "<psapi.h>".}
  proc peakKiB(): uint64 =
    var counters: MemoryCounters
    if getMemoryInfo(getCurrentProcess(), counters, uint32(sizeof(counters))) != 0:
      result = uint64(counters.peak) div 1024
else:
  func peakKiB(): uint64 = 0
func live(k: TraceKeys): bool = k.status in {tsLive, tsUnknown}
proc checkShots(f: SeismicFile; shots: seq[Gather]; ns: int; us: float64) =
  var seen: HashSet[float64]
  for shot in shots:
    if shot.kind notin {gkUnknown, gkShot, gkOther} or shot.sources > 1:
      raise newException(OtherInput, &"The input contains {shot.kind} or multi-source gathers.")
    let record = f.traceKeys(shot.traces.a).record
    if not (abs(record) < Inf) or record in seen:
      raise newException(OtherInput, &"Missing or repeated shot record number ({record:g}).")
    seen.incl record
    for i in shot.traces:
      let k = f.traceKeys(i)
      if us <= 0 or k.intervalUs != us or k.t0Ms != 0 or
          int(f.index.entries[i].numSamples) != ns:
        raise newException(OtherInput, &"Trace {i + 1} lacks the common zero-start sample axis.")
proc joinLine(f: SeismicFile; survey: SurveyGeometry; bins: Binning; output: File):
    seq[TraceKeys] =
  result = f.traceKeys(0..<f.len)
  var auxiliary, unjoined, disputed: int
  for i, k in result.mpairs:
    if k.status == tsUnknown and k.channel.isNaN and
        f.traceField(i, "trace.traceNumberInField").intVal < 0:
      k.status = tsAuxiliary
    if k.status == tsAuxiliary: inc auxiliary
    elif k.live:
      let header = k
      k = initTraceKeys()
      (k.record, k.channel, k.status, k.t0Ms) = (header.record, header.channel, header.status, 0.0)
      let matched = k.joinStations(survey)
      discard k.applySurvey(survey, overwrite = true)
      if matched != jmRecord or bins.binOf(k) < 0 or
          not (abs(k.offset) < Inf and abs(k.srcZ) < Inf and abs(k.rcvZ) < Inf):
        inc unjoined
        k.status = tsDead
      elif abs(header.srcPoint) < Inf and round(header.srcPoint) != round(k.srcPoint):
        inc disputed
        if disputed == 1:
          output.writeLine(&"Source point example: FFID {k.record:g}, header {header.srcPoint:g}, " &
            &"SPS {k.srcPoint:g}")
  output.writeLine(&"SPS by FFID/channel: {auxiliary} auxiliary, {unjoined} without usable " &
    &"survey geometry, {disputed} traces with different source point numbers")

iterator prepared(f: SeismicFile; shots: seq[Gather]; joined: seq[TraceKeys]; ns: int;
    dt: float64; datum: DatumStatics; useStatics, useGain: bool; edits: var Edits):
    tuple[keys: seq[TraceKeys]; data: Tensor[float32]] =
  var ws = initWorkspace()
  let first = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: pmStaLta), dt, ns)
  let gain = initAgcPlan(max(GainWindow, 3 * dt), dt, ns)
  ws.reserve(max(first.workspaceSize, max(gain.workspaceSize, traceAmplitudeWorkspace(ns))))
  for shot in shots:
    var keys = joined[shot.traces]
    var samples = newTraceTensor[float32](keys.len, ns)
    var failed: seq[int]
    edits.failed += f.readTracesInto(shot.traces, samples, failed)
    let counts = newSeqWith(keys.len, ns)
    let meta = initChunkMeta(rowsOf(keys, counts), dt, failed = failed)
    var amplitudes = newSeq[TraceAmplitude](keys.len)
    samples.traceAmplitudeInto(meta, AmplitudeParams(), amplitudes, ws)
    for i, a in amplitudes:
      if meta.isLive(i) and (a.flags * {afDead, afNonFinite, afConstant} != {}):
        keys[i].status = tsDead
        inc edits.bad
    for i in failed: keys[i].status = tsDead
    let b = rowBlock(samples)
    var picks = newSeq[FirstBreakPick](keys.len)
    first.pickInto(b, meta, picks, ws)
    var fit: ShotFit
    fitShot(meta, picks, ShotFitParams(), fit)
    for i in 0..<keys.len:
      if meta.isLive(i):
        let t = fit.modelMs[i]
        if abs(t) < Inf:
          let guided = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: pmEnergyRatio,
            searchStartMs: t - 60, searchEndMs: t + 60), dt, ns)
          picks[i] = guided.pick(b.row(i), ws)
        if picks[i].confidence > 0:
          muteTop(b.row(i), (picks[i].timeMs + MutePad) / dt, MuteTaper / dt)
        else: inc edits.noPick
        if useGain: gain.agc(b.row(i), ws)
    if useStatics: samples.applyStatics(meta, datum, siCubic)
    yield (keys, samples)
proc scan(f: SeismicFile; shots: seq[Gather]; joined: seq[TraceKeys]; bins: Binning;
    ns: int; dt: float64; datum: DatumStatics; useStatics: bool; nmo: NmoParams;
    output: File): seq[VelocityPick] =
  var folds = newSeq[int](bins.len)
  for k in joined:
    if k.live and bins.binOf(k) >= 0: inc folds[bins.binOf(k)]
  var nodes: seq[int]
  let parts = min(3, bins.len)
  for part in 0..<parts:
    let span = (part * bins.len div parts)..<((part + 1) * bins.len div parts)
    var best = span.a
    for i in span:
      if folds[i] > folds[best]: best = i
    nodes.add best
  var keys = newSeq[seq[TraceKeys]](nodes.len)
  let panels = newSeqWith(nodes.len, newTraceTensor[float32](ScanRows, ns))
  var edits: Edits
  for (shotKeys, data) in prepared(f, shots, joined, ns, dt, datum, useStatics, false, edits):
    let b = rowBlock(data)
    for r, k in shotKeys:
      let node = nodes.find(bins.binOf(k))
      if node >= 0 and k.live:
        if keys[node].len < ScanRows:
          let row = keys[node].len
          keys[node].add k
          let gather = rowBlock(panels[node])
          for j in 0..<ns: gather.row(row)[j] = b.row(r)[j]
  let step = max(1, int(round(8 / dt)))
  let axis = SemblanceAxis(startMs: (ns div 6).float64 * dt,
    intervalMs: step.float64 * dt, count: max(1, (ns * 3 div 4) div step))
  let velocities = toSeq(countup(1200, 4200, 100)).mapIt(it.float64)
  output.writeLine(&"Semblance: 1200..4200 m/s by 100, {axis.startMs:g} ms start, " &
    &"{axis.intervalMs:g} ms step, {axis.count} times, 24 ms window, at least 4 traces, threshold 0.12")
  var ws = initWorkspace()
  for i, bin in nodes:
    let cdp = float64(bin + 1)
    var knots: seq[VelocityKnot]
    if keys[i].len >= 4:
      let counts = newSeqWith(keys[i].len, ns)
      let meta = initChunkMeta(rowsOf(keys[i], counts), dt)
      ws.reserve(semblanceWorkspace(float32, meta.len, dt, axis, 24))
      var panel = newSeq[float32](velocities.len * axis.count)
      discard semblanceInto(rowBlock(panels[i]).sub(0..<meta.len), meta, velocities,
        axis, 24, nmo, panel, ws, minTraces = 4)
      let peaks = semblancePeaks(panel, velocities, axis, 0.12, 0, panel.len)
      for part in 0..2:
        for p in peaks.peaks:
          let fraction = (p.timeMs - axis.startMs) / (axis.count.float64 * axis.intervalMs)
          if min(2, max(0, int(fraction * 3))) == part:
            knots.add VelocityKnot(tMs: p.timeMs, vrms: p.velocity)
            output.writeLine(&"CDP {cdp:g}: {p.timeMs:.1f} ms, {p.velocity:.0f} m/s, " &
              &"semblance {p.value:.3f} ({meta.len} traces)")
            break
    if knots.len == 0: output.writeLine(&"CDP {cdp:g}: no bracketed pick ({keys[i].len} traces)")
    else: result.add VelocityPick(cdp: cdp, inline: NaN, crossline: NaN, velocity: rmsVelocity(knots))

proc stackLine(args: openArray[string]; output: File) =
  let (started, prefix) = (getMonoTime(), args[4])
  block:
    let input = open(args[0])
    defer: input.close()
    var header: array[3728, byte]
    let count = input.readBuffer(addr header[0], header.len)
    if detectKind(header.toOpenArray(0, count - 1)) != skSegy:
      raise newException(OtherInput, "The input is not a SEG-Y file of shot records.")
  var f = openSeismic(args[0], keys = true, opts = OpenOptions(kind: skSegy, access: faUnmapped))
  defer: f.close()
  if f.len == 0 or f.log.hasErrors: raise newException(IOError, $f.log)
  let (shots, ns, us) = (f.gathers, int(f.index.entries[0].numSamples), f.traceKeys(0).intervalUs)
  f.checkShots(shots, ns, us)
  if fileExists(prefix & ".sgy") and sameFile(args[0], prefix & ".sgy"):
    raise newException(ValueError, "The output SEG-Y would overwrite the input SEG-Y.")
  var survey = SurveyGeometry(trailingDigits: true)
  for path in args.toOpenArray(1, 3): survey.addSps(path)
  if survey.log.hasErrors or survey.recordCount == 0:
    raise newException(ValueError, "Incomplete SPS survey: " & $survey.log)
  for record in survey.records:
    let runs = toSeq(survey.relationRuns(record))
    if runs.anyIt(not sameStation(it.fixed, runs[0].fixed)):
      raise newException(OtherInput, &"SPS record {record} lists more than one source.")
  if survey.gridUnit.known and survey.gridUnit.measurementSystem != 1:
    raise newException(OtherInput, "The input survey coordinates are not in metres.")
  for d in survey.log: output.writeLine(d)
  let grid = surveyGrid(survey)
  let origin = grid.location(grid.inlines div 2 * grid.crosslines)
  let spacing = grid.crosslineSpacing
  let bins = lineBinning(origin.x, origin.y, grid.azimuthDeg, spacing, grid.crosslines)
  let joined = f.joinLine(survey, bins, output)
  let heights = joined.filterIt(it.live).mapIt((it.srcZ + it.rcvZ) / 2).sorted()
  if heights.len == 0: raise newException(ValueError, "No live traces joined to the SPS survey.")
  let (useStatics, useGain) = ("--no-statics" notin args, "--no-gain" notin args)
  let datumZ = heights[heights.len div 2]
  let (dt, datum) = (us / 1000, datumStatics(datumZ, Replacement))
  let nmo = initNmoParams(siCubic, maxStretch = Stretch, taperMs = StretchTaper)
  output.writeLine(&"{shots.len} shots, {f.len} traces, {ns} samples at {dt:g} ms; shot chunks")
  output.writeLine(&"{bins.len} CDPs at {spacing:.3f} m, azimuth " &
    &"{grid.azimuthDeg:.3f}°, origin ({origin.x:.3f}, {origin.y:.3f}); " &
    (if survey.gridUnit.known: "metres" else: "SPS units unstated, assuming metres"))
  output.writeLine(&"STA/LTA then energy ratio within ±60 ms of shot fit; mute {MutePad:g} ms " &
    &"after pick, {MuteTaper:g} ms taper; RMS AGC {useGain} ({max(GainWindow, 3 * dt):g} ms)")
  output.writeLine(&"Datum statics {useStatics} ({datumZ:g} m, " &
    &"{Replacement:g} m/s); cubic NMO, stretch {Stretch:g}, {StretchTaper:g} ms taper; mean fold")
  let picks = if args.len > 5 and not args[5].startsWith("--"):
      parseVelocityCsv(readFile(args[5]))
    else: scan(f, shots, joined, bins, ns, dt, datum, useStatics, nmo, output)
  if picks.len == 0: raise newException(ValueError, "No semblance picks; supply a velocity CSV.")
  let field = initVelocityField(picks, dt, (ns - 1).float64 * dt)
  field.checkSuits(bins)
  output.writeLine("cdp,tMs,vrms")
  for p in picks:
    for k in p.velocity.knots: output.writeLine(&"{p.cdp:g},{k.tMs:.6f},{k.vrms:.6f}")
  var columns = newSeqWith(bins.len, newSeq[float64](ns))
  for i, v in columns.mpairs: field.vrmsInto(float64(i + 1), 0, dt, v)
  var (acc, corrected) = (initStackAccumulator[float32](bins.len, ns, dt), newSeq[float32](ns))
  var edits: Edits
  for (keys, samples) in prepared(f, shots, joined, ns, dt, datum, useStatics, useGain, edits):
    let b = rowBlock(samples)
    for r, k in keys:
      if k.live:
        let bin = bins.binOf(k)
        discard nmoInto(b.row(r), 0, corrected, 0, dt, k.offset, columns[bin], nmo)
        discard acc.addLive(bin, corrected)
  var section = finishBruteStack(acc, bins)
  section.intervalUs = us
  for d in writeStack(prefix & ".sgy", section, SegyOutputOptions(measurementSystem: 1)):
    output.writeLine(d)
  output.writeLine(&"Stacked {section.stacked} traces; {edits.bad} bad amplitudes, " &
    &"{edits.failed} decode failures, {edits.noPick} live traces without a mute pick")
  output.writeLine("PNG display clip ±", writePicture(prefix & ".png", section))
  output.writeLine(&"Elapsed {(getMonoTime() - started).inMilliseconds} ms; peak RSS {peakKiB()} KiB")
proc run*(args: openArray[string]; output = stdout; errors = stderr): int =
  ## Returns 1 for processing errors, 2 for bad usage and 3 for another input kind.
  let firstOption = if args.len > 5 and not args[5].startsWith("--"): 6 else: 5
  if args.len < 5 or args[firstOption..^1].anyIt(it notin ["--no-statics", "--no-gain"]):
    errors.writeLine("Usage: linestack input.sgy input.sps input.rps input.xps output-prefix " &
      "[velocities.csv] [--no-statics] [--no-gain]")
    result = 2
  else:
    try: stackLine(args, output)
    except CatchableError as e:
      errors.writeLine(e.msg)
      result = if e of OtherInput: 3 else: 1
when isMainModule: quit(run(commandLineParams()))
