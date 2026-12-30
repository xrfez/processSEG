## Stacks one 2-D land line with the user's velocities: correlated shots in one SEG-Y, with S, R
## and X in metres. Requires uniquely numbered shots on a common zero-start sample axis.
import std/[algorithm, math, os, parseutils, sequtils, sets, strformat, strutils]
import parseSEG, processSEG
import picture
when isMainModule: import std/cmdline
const
  MutePad = 80.0      # ms after the pick, including the taper
  MuteTaper = 32.0    # ms
  GainWindow = 500.0  # ms
  Stretch = 0.3
  StretchTaper = 20.0 # ms
  PanelWindow = 24.0  # ms
type
  OtherInput = object of ValueError
  Edits = tuple[bad, noPick, failed: int]
  Options = object
    noStatics, noGain: bool
    offLine, datum, replacement = NaN # as the user gave them; NaN: not given
  Place = object ## A bin with the prepared live traces of it and of two bins each side.
    bin: int
    keys: seq[TraceKeys]
    samples: seq[float32]
func live(k: TraceKeys): bool = k.status in {tsLive, tsUnknown}
func fitsRev1*(us: float64; ns: int): bool =
  ## Whether SEG-Y Rev 1 holds `ns` samples per trace at a positive interval of `us` µs.
  # The writer's tolerance: an interval converted from ms can be 1000.9999999999999 for 1001 µs.
  abs(us - round(us)) <= 1e-9 * us and round(us) <= float64(high(uint16)) and
    ns <= int(high(uint16))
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
proc joinLine(f: SeismicFile; survey: SurveyGeometry; needElevations: bool;
    output: File): seq[TraceKeys] =
  result = f.traceKeys(0..<f.len)
  var auxiliary, unjoined, disputed, missingCount = 0
  var missing = ""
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
      let hasZ = abs(k.srcZ) < Inf and abs(k.rcvZ) < Inf
      if matched != jmRecord or not (abs(k.offset) < Inf):
        inc unjoined; k.status = tsDead
      elif needElevations and not hasZ:
        if missingCount == 0: missing = &"source {k.srcPoint:g}, receiver {k.rcvPoint:g}"
        inc missingCount; inc unjoined; k.status = tsDead
      elif abs(header.srcPoint) < Inf and round(header.srcPoint) != round(k.srcPoint):
        inc disputed
        if disputed == 1:
          output.writeLine(&"Source point example: FFID {k.record:g}, header {header.srcPoint:g}," &
            &" SPS {k.srcPoint:g}")
  output.writeLine(&"SPS by FFID/channel: {auxiliary} auxiliary, {unjoined} without usable " &
    &"survey geometry, {disputed} traces with different source point numbers")
  if missingCount > 0:
    raise newException(ValueError, &"Missing SPS elevations ({missing}; {missingCount} traces).")
proc fitLine(joined: seq[TraceKeys]; shots: seq[Gather]; binSize, limit: float64;
    output: File): Binning =
  ## The least-squares line through the live midpoints, CDP 1 at the end nearest the first trace.
  ## Prints how far they lie from it and raises above `limit` metres; NaN is no limit.
  var x, y: seq[float64]
  for shot in shots:
    for i in shot.traces:
      if joined[i].live: x.add joined[i].cmpX; y.add joined[i].cmpY
  let fit = fitLineBinning(x, y, binSize)
  case fit.kind
  of lfTooFew:
    raise newException(OtherInput, "All midpoints lie at one place, which gives no line.")
  of lfNoDirection:
    raise newException(OtherInput, "The midpoints lie as wide as long, which gives no line.")
  of lfFitted:
    let (median, largest) = (fit.medianOffLine, fit.maxOffLine)
    let said = &"Midpoints lie a median {median:.1f} m ({median / binSize:.2f} bins) and at " &
      &"most {largest:.1f} m ({largest / binSize:.2f} bins) from the line through them"
    if largest > limit: raise newException(OtherInput, &"{said}: above --off-line={limit:g}.")
    output.writeLine(said & "; the stack mixes the ground over that width.")
    result = fit.binning
proc datumFor(joined: seq[TraceKeys]; o: Options; output: File): DatumStatics =
  ## The user's datum and replacement velocity; without them assumptions, printed as such.
  var (z, v) = (o.datum, o.replacement)
  if z.isNaN:
    var heights = newSeq[float64]()
    for k in joined:
      if k.live and abs(k.srcZ) < Inf and abs(k.rcvZ) < Inf: heights.add((k.srcZ + k.rcvZ) / 2)
    heights.sort()
    z = if heights.len == 0: 0.0 else: heights[heights.len div 2]
    output.writeLine(&"Assumed datum: {z:g} m, the median over the live traces of the mean of " &
      "source and receiver elevation; set it with --datum=120m.")
  if v.isNaN:
    v = 2000
    output.writeLine("Assumed replacement velocity: 2000 m/s; set it with --replacement=2000m/s.")
  datumStatics(z, v)
proc userVelocities(given: string; bins: Binning; dt, tMaxMs: float64;
    output: File): VelocityField =
  ## The user's velocities: one with its unit (`2200m/s`) or a `cdp,tMs,vrms` file. Prints them
  ## in the file's form, to save, edit and give back.
  var v: float64
  let picks = parseVelocityCsv(
    if given.endsWith("m/s") and parseFloat(given, v) == given.len - 3: &"1,0,{v}"
    else: readFile(given))
  if picks.len == 0: raise newException(ValueError, &"{given} holds no velocity.")
  for p in picks:
    if p.cdp != trunc(p.cdp):
      raise newException(OtherInput, &"Velocity CDP {p.cdp:g} is not a whole number.")
    if p.cdp < 1 or p.cdp > float64(bins.len):
      raise newException(OtherInput, &"Velocity CDP {p.cdp:g} is outside CDPs 1..{bins.len}.")
  result = initVelocityField(picks, dt, tMaxMs)
  result.checkSuits(bins)
  output.writeLine("cdp,tMs,vrms")
  for p in picks:
    for k in p.velocity.knots: output.writeLine(&"{p.cdp:g},{k.tMs:.6f},{k.vrms:.6f}")
func fullestBins(joined: seq[TraceKeys]; bins: Binning): seq[Place] =
  ## The bin with the most live traces in each third of the line, the first of equals.
  var folds = newSeq[int](bins.len)
  for k in joined:
    if k.live: inc folds[bins.binOf(k)]
  let parts = min(3, bins.len)
  for part in 0..<parts:
    var best = part * bins.len div parts
    for i in best..<((part + 1) * bins.len div parts):
      if folds[i] > folds[best]: best = i
    result.add Place(bin: best)
proc whereToLook(places: seq[Place]; ns: int; dt: float64; nmo: NmoParams; path: string;
    output: File) =
  ## Draws each place's semblance over the whole record to `path` and prints its largest value
  ## per 200 ms. A person reads velocities off them; the program takes none.
  let step = max(1, int(10 / dt)) # 10 ms or just under: 200 ms is whole rows at 1, 2 and 4 ms
  let axis = SemblanceAxis(intervalMs: step.float64 * dt, count: max(1, (ns - 1) div step))
  let velocities = toSeq(countup(1200, 4200, 50)).mapIt(it.float64)
  let cdps = places.mapIt(it.bin + 1)
  var ws = initWorkspace()
  var panels = newSeqWith(places.len, newSeq[float32](velocities.len * axis.count))
  for i, p in places:
    let counts = newSeqWith(p.keys.len, ns)
    let meta = initChunkMeta(rowsOf(p.keys, counts), dt)
    ws.reserve(semblanceWorkspace(float32, meta.len, dt, axis, PanelWindow))
    discard semblanceInto(rowBlock(p.samples, meta.len, ns), meta, velocities, axis, PanelWindow,
      nmo, panels[i], ws)
  let black = writeSemblancePicture(path, panels, cdps, velocities, axis)
  output.writeLine(&"Semblance of the {places.mapIt($it.keys.len).join(\", \")} live traces at " &
    &"CDP {cdps.join(\", \")} and two bins each side: every {axis.intervalMs:g} ms of the " &
    &"record in {PanelWindow:g} ms windows, {velocities[0]:g} to {velocities[^1]:g} m/s every " &
    &"{velocities[1] - velocities[0]:g} m/s, judged where " &
    &"{DefaultSemblanceMinTraces} traces or more have samples. In {path} black is {black:.3f}.")
  output.writeLine("Largest semblance per 200 ms: where to look, not picks.")
  output.writeLine("from ms  " & cdps.mapIt(alignLeft(&"CDP {it}", 14)).join.strip)
  let perRow = max(1, int(round(200 / axis.intervalMs)))
  for first in countup(0, axis.count - 1, perRow):
    var line = alignLeft(&"{first.float64 * axis.intervalMs:g}", 9)
    for panel in panels:
      var (best, at) = (-1'f32, 0)
      for i in 0..<velocities.len:
        for k in first..<min(axis.count, first + perRow):
          if panel[i * axis.count + k] > best: (best, at) = (panel[i * axis.count + k], i)
      line.add alignLeft(if best < 0: "not judged" else: &"{velocities[at]:g} {best:.3f}", 14)
    output.writeLine(line.strip(leading = false))
iterator prepared(f: SeismicFile; shots: seq[Gather]; joined: seq[TraceKeys]; ns: int;
    dt: float64; datum: DatumStatics; o: Options; edits: var Edits):
    tuple[keys: seq[TraceKeys]; data: Tensor[float32]] =
  ## Each shot edited, muted after its first breaks, gained and moved to the datum.
  var ws = initWorkspace()
  let first = initFirstBreakPlan(float32, FirstBreakParams(), dt, ns)
  let second = initFirstBreakPlan(float32,
    FirstBreakParams(searchStartMs: -60, searchEndMs: 60), dt, ns)
  let gain = initAgcPlan(max(GainWindow, 3 * dt), dt, ns)
  ws.reserve(max(max(first.workspaceSize, second.workspaceSize),
    max(gain.workspaceSize, traceAmplitudeWorkspace(ns))))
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
        keys[i].status = tsDead; inc edits.bad
    for i in failed: keys[i].status = tsDead
    let b = rowBlock(samples)
    var picks = newSeq[FirstBreakPick](keys.len)
    first.pickInto(b, meta, picks, ws)
    var fit: ShotFit
    fitShot(meta, picks, ShotFitParams(), fit)
    if fit.v1 < Inf: # fitShot returns a positive velocity or NaN.
      for i, modelMs in fit.modelMs:
        let t0Ms = meta.sampleTimeMs(i, 0) - modelMs
        if abs(t0Ms) < Inf:
          picks[i] = second.pick(b.row(i, meta.liveSamples(i, b.cols)), ws, t0Ms = t0Ms)
          picks[i].timeMs += modelMs
    for i in 0..<keys.len:
      if meta.isLive(i):
        if picks[i].confidence > 0:
          muteTop(b.row(i), (picks[i].timeMs + MutePad) / dt, MuteTaper / dt)
        else: inc edits.noPick
        if not o.noGain: gain.agc(b.row(i), ws)
    if not o.noStatics: samples.applyStatics(meta, datum, siCubic)
    yield (keys, samples)
proc stackLine(args: openArray[string]; o: Options; output: File) =
  let prefix = args[4]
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
  let (ns, us) = (int(f.index.entries[0].numSamples), f.traceKeys(0).intervalUs)
  f.checkShots(f.gathers, ns, us)
  # In record order, so that the line, its CDP numbers and every sum are those of the survey
  # whatever the order of the shots in the file.
  let shots = f.gathers.sortedByIt(f.traceKeys(it.traces.a).record)
  for inn in [args[0], args[1], args[2], args[3], args[5]]:
    for outp in [prefix & ".sgy", prefix & ".png", prefix & "-velocity.png"]:
      var same = inn.absolutePath == outp.absolutePath
      if not same and fileExists(inn) and fileExists(outp): same = sameFile(inn, outp)
      if same: raise newException(ValueError, "The output would overwrite an input file.")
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
  if not survey.gridUnit.known and f.index.segy.binary.measurementSystem == 2:
    raise newException(OtherInput, "The SEG-Y header says feet and the SPS files do not.")
  output.writeLine("Stacking one 2-D land line with the velocities given.")
  for d in survey.log: output.writeLine(d)
  let joined = f.joinLine(survey, not o.noStatics, output)
  if not joined.anyIt(it.live):
    raise newException(ValueError, "No live traces joined to the SPS survey.")
  if shots.countIt(joined[it.traces].anyIt(it.live)) < 2:
    raise newException(OtherInput, "A stack needs at least two shot positions.")
  let spacing = surveyGrid(survey).crosslineSpacing
  let bins = fitLine(joined, shots, spacing, o.offLine, output)
  var datum: DatumStatics
  if not o.noStatics: datum = datumFor(joined, o, output)
  let dt = us / 1000
  let nmo = initNmoParams(siCubic, maxStretch = Stretch, taperMs = StretchTaper)
  output.writeLine(&"{shots.len} shots, {f.len} traces, {ns} samples at {dt:g} ms; shot chunks")
  output.writeLine(&"{bins.len} CDPs at {spacing:.3f} m, azimuth {bins.azimuthDeg:.3f}°; " &
    (if survey.gridUnit.known: "metres" else: "SPS units unstated, assuming metres"))
  output.writeLine(&"Mute {MutePad:g}+{MuteTaper:g} ms; AGC {not o.noGain}; statics " &
    &"{not o.noStatics}; NMO stretch {Stretch:g}")
  let revision =
    if fitsRev1(us, ns):
      output.writeLine("Output SEG-Y Rev 1.")
      if ns > int(high(int16)):
        output.writeLine(&"This stack has {ns} samples per trace. Counts above 32,767 need a " &
          "reader that takes the field as unsigned.")
      SegyRevision(major: 1)
    else:
      output.writeLine("Output SEG-Y Rev 2.1. Rev 1 needs a whole number of microseconds " &
        "up to 65,535 and at most 65,535 samples per trace. " &
        &"This stack has {us:g} µs and {ns} samples per trace.")
      output.writeLine("Programs that read only Rev 0 or 1 may refuse it or show wrong traces.")
      SegyRevision(major: 2, minor: 1)
  output.writeLine("Positions are mean midpoints in CDP X/Y (bytes 181-188), with scalar in " &
    "bytes 71-72; 0, 0 for a CDP without traces. The source and receiver fields are empty.")
  let field = userVelocities(args[5], bins, dt, (ns - 1).float64 * dt, output)
  var columns = newSeqWith(bins.len, newSeq[float64](ns))
  for i, v in columns.mpairs: field.vrmsInto(float64(i + 1), 0, dt, v)
  var places = fullestBins(joined, bins)
  var (acc, corrected) = (initStackAccumulator[float32](bins.len, ns, dt), newSeq[float32](ns))
  var edits: Edits; var stretched = 0
  for (keys, samples) in prepared(f, shots, joined, ns, dt, datum, o, edits):
    let b = rowBlock(samples)
    for r, k in keys:
      if k.live:
        let (bin, had) = (bins.binOf(k), liveSpan(b.row(r)).b >= 0)
        for p in places.mitems: # as prepared, before NMO: the panels try every velocity
          if abs(bin - p.bin) <= 2: p.keys.add k; p.samples.add b.row(r)
        let first = nmoInto(b.row(r), 0, corrected, 0, dt, k.offset, columns[bin], nmo)
        if had and (first == ns or liveSpan(corrected).b < 0): inc stretched
        discard acc.addLive(bin, corrected)
        acc.addMidpoint(bin, k.cmpX, k.cmpY)
  var section = finishBruteStack(acc, bins, meanMidpoints = true)
  section.intervalUs = us
  for d in writeStack(prefix & ".sgy", section, SegyOutputOptions(revision: revision,
    measurementSystem: 1)):
    output.writeLine(d)
  output.writeLine(&"Stacked {section.stacked} traces; stretch mute removed {stretched}; " &
    &"{edits.bad} bad amplitudes, {edits.failed} decode failures, {edits.noPick} no mute pick")
  output.writeLine("PNG display clip ±", writePicture(prefix & ".png", section))
  whereToLook(places, ns, dt, nmo, prefix & "-velocity.png", output)
func number(arg, name: string; value: var float64; unit = ""): bool =
  ## Whether `arg` is `name`, one finite number and then `unit` or nothing; sets `value`.
  let text = if arg.endsWith(unit): arg[0 ..< arg.len - unit.len] else: arg
  text.len > name.len and text.startsWith(name) and
    parseFloat(text, value, name.len) == text.len - name.len and abs(value) < Inf
proc run*(args: openArray[string]; output = stdout; errors = stderr): int =
  ## Returns 1 for processing errors, 2 for bad usage and 3 for another input kind.
  const usage = "Usage: linestack input.sgy input.sps input.rps input.xps output-prefix " &
    "velocities.csv|<v>m/s [--off-line=<m>] [--datum=<m>] [--replacement=<m/s>] " &
    "[--no-statics] [--no-gain]"
  var (o, bare) = (Options(), 0.0)
  if args.len < 6 or args[5].startsWith("--"):
    errors.writeLine(usage & "\nGive one velocity with its unit, such as 2200m/s, for a first " &
      "section; read better ones off output-prefix-velocity.png and give them as a file.")
    result = 2
  elif parseFloat(args[5], bare) == args[5].len:
    errors.writeLine(&"Velocity {args[5]} has no unit: write {args[5]}m/s."); result = 2
  elif args[5].endsWith("m/s") and parseFloat(args[5], bare) != args[5].len - 3:
    errors.writeLine(&"Velocity {args[5]} is not a number directly followed by m/s."); result = 2
  else:
    for i in 6..<args.len:
      if args[i] == "--no-statics": o.noStatics = true
      elif args[i] == "--no-gain": o.noGain = true
      elif not (args[i].number("--off-line=", o.offLine) or
          args[i].number("--datum=", o.datum, "m") or
          args[i].number("--replacement=", o.replacement, "m/s")): result = 2
    if result == 2: errors.writeLine(usage)
    else:
      try: stackLine(args, o, output)
      except CatchableError as e:
        errors.writeLine(e.msg)
        result = if e of OtherInput: 3 else: 1
when isMainModule: quit(run(commandLineParams()))
