## Exercises the example with synthetic shot SEG-Y and SPS.
## Removing the shot-kind guard opens nonexistent SPS for a stacked input.
## Skipping the datum shift moves the flat reflection on the planted hill.
## Omitting the amplitude edit admits the planted constant trace.
## Ignoring --no-statics flattens the hill where the delay should still be visible.
## Ignoring --no-gain changes the planted reflection's amplitude.
## Removing file-kind, axis, repeated record, overwrite or option checks changes their refusals.
## Skipping the live-row check adds a trace that was edited out.
## Bypassing the SPS and velocity checks changes the errors or admits unusable geometry.
## Removing the top mute or the stretch limit fills a sample the stack leaves quiet.
## Skipping the second pick round leaves the fooled trace unmuted, and counted.
## Inverting the grey scale makes the planted peak light.
## Accepting a run without a velocity, or a number without its unit, changes exit 2 and its
## sentence.
## Reading the options past their number, or ignoring them, changes the usage refusal, the moved
## reflection and the printed assumptions.
## Dropping the test for an empty velocity file changes its sentence to the library's.
## Removing the `--off-line` comparison lets the bent line pass its limit; dropping either other
## outcome of the line fit changes its sentence.
## Stacking in file order renumbers the CDPs of the reversed file.
## Bin centres as positions, or no midpoints added, move the written CDP X/Y on the bent line.
## Gathering one bin each side, or judging from two traces, changes the counts and "not judged".
## Feeding the largest semblance to the stack flattens the 2600 m/s event the 2000 m/s run leaves.
## Printing "mean fold" without a number, or leaving the assumptions in a form the options refuse,
## changes the report lines checked below.
## Reading `2000 m/s` as a file, or CDP 1.5 as outside the line, changes its sentence and exit.
## Refusing `--replacement=2000m/s` or `--datum=120m` as usage changes the run that must stack.
## Dropping the guard on a shot without a positive velocity gives it a second round: the count of
## traces with no mute pick changes from 2.
## Counting shot positions by SPS sources instead of joined records lets one shot stack.
## Omitting the output revision changes the Rev 1 file size. Forcing Rev 1 makes the shallow
## stack fail to write. Moving either limit of `fitsRev1` by one, or asking for an exactly whole
## interval, fails at its edges. Printing the unsigned count always, never or from another count
## fails at 32,767, 32,768 or 40,000 samples.
import std/[assertions, math, os, sequtils, strformat, strutils, tempfiles]
import parseSEG, processSEG
import ../examples/linestack
import utils/synth

const
  Samples = 701
  Dt = 2.0
  Shots = 15
  Channels = 19

type Shape = enum shStraight, shBent, shOnePlace, shSquare

func elevation(station: int): float64 =
  if station in 5..8: 132.0 else: 100.0

func dip(midpoint: float64): float64 = 950 + 0.1 * (midpoint - 1000)

func station(shape: Shape; n: int; source: bool): (float64, float64) =
  ## Easting and northing of source or receiver station `n`.
  case shape
  of shStraight: (1000.0 + 100 * n.float64, 500.0)
  of shBent: # a right angle after station 8
    if n > 8: (1800.0, 500.0 + 100 * (n - 8).float64) else: (1000.0 + 100 * n.float64, 500.0)
  of shOnePlace: # two shots of one channel, each at the other's receiver: one midpoint
    if source: (1000.0 + 200 * n.float64, 500.0) else: (1200.0 - 200 * n.float64, 500.0)
  of shSquare: # two shots of two channels whose four midpoints are the corners of a square
    if source: (1000.0, 500.0 + 200 * n.float64) else: (1000.0 + 200 * float64(n == 0), 500.0)

proc midpoints(shape: Shape; shotCount = Shots; channels = Channels): tuple[x, y: seq[float64]] =
  ## The planted midpoints in record order, the constant trace left out.
  for s in 0..<shotCount:
    for ch in 0..<channels:
      let r = s + ch - channels div 2
      if not (s == 7 and r == 7):
        let (a, b) = (shape.station(s, true), shape.station(r, false))
        result.x.add (a[0] + b[0]) / 2
        result.y.add (a[1] + b[1]) / 2

proc fixture(args: seq[string]; repeated = false; delayed = false; units = "Metres";
    missing = false; twoSources = false; measure = 1; shape = shStraight; shotCount = Shots;
    blankElev = false; channels = Channels; reversed = false; noiseAlone = false;
    fooled = false; spareSource = false; inverted = false; intervalUs = Dt * 1000;
    samples = Samples) =
  let half = channels div 2
  var sources, receivers, relations: SpsFile
  if units.len > 0:
    sources.headers.add SpsHeader(code: "20", description: "Map grid units", data: units)
  var writer = openSeismicWriter(args[0],
    SegyOutputOptions(traceSorting: 1, measurementSystem: int16(measure)))
  for r in -half..shotCount + channels - half - 2:
    var k = initSpsPoint(pkReceiver)
    (k.line, k.point) = (1.0, float64(r + 20))
    let (east, north) = shape.station(r, false)
    (k.easting, k.northing, k.elevation) = (east, north, elevation(r))
    receivers.points.add k
  for s in 0..<shotCount + int(spareSource): # a source point no shot of the file was shot at
    var k = initSpsPoint(pkSource)
    (k.line, k.point) = (1.0, s.float64 + 1)
    let (east, north) = shape.station(s, true)
    (k.easting, k.northing, k.elevation) =
      (east, north, if blankElev and s == 0: NaN else: elevation(s))
    sources.points.add k
    var rel = initSpsRelation()
    (rel.fieldRecord, rel.srcLine, rel.srcPoint) = (int64(101 + s), k.line, k.point)
    (rel.fromChannel, rel.toChannel, rel.channelIncrement) = (1'i64, channels.int64, 1)
    (rel.rcvLine, rel.fromReceiver, rel.toReceiver) =
      (1.0, float64(s + 20 - half), float64(s + 19 + channels - half))
    relations.relations.add rel
    if twoSources and s == 1:
      rel.fieldRecord = 101
      relations.relations.add rel
  for n in 0..<shotCount:
    let s = if reversed: shotCount - 1 - n else: n # only the order in the file changes
    for ch in 0..<channels:
      let r = s + ch - half
      let offset = 100.0 * abs(r - s).float64
      let midpoint = 1000 + 50.0 * (s + r).float64
      let late = (elevation(s) + elevation(r) - 200) / 2           # 2000 m/s
      var trace = zeroSignal[float32](samples)
      if s == 7 and r == 7:
        trace.addDc(500)
      else:
        trace.addNoise(0.003, seed = 1 + ch + s * Channels)
        if not noiseAlone:
          # Shot 3 of `inverted`: its breaks fall with the offset, so its fit has no velocity.
          trace.addOnset(Dt, (if inverted and s == 3: 400 - offset / 3.2 else: 70 + offset / 3.2) +
            late, 10, amp = 2.0, decayMs = 45)
          let early = int(round(nmoTime(offset, 2000, 80) / Dt))
          if early in 0..<Samples and not (inverted and s == 3): trace.addSpike(early, 8.0)
          trace.addRicker(Dt, nmoTime(offset, 2000, 500) + late, 28)
          trace.addRicker(Dt, nmoTime(offset, 2600, dip(midpoint)) + late, 28, amp = 0.7)
          if offset >= 700: trace.addRicker(Dt, nmoTime(offset, 2000, 300), 28, amp = 6.0)
          # A burst before the first break of one near trace: the first round finds no pick.
          if fooled and s == 3 and r == 4: trace.addOnset(Dt, 12, 80, amp = 10.0, decayMs = 2)
      var header = initTraceKeys()
      (header.record, header.channel) = (101.0 + s.float64, 1.0 + ch.float64)
      (header.srcPoint, header.t0Ms, header.intervalUs, header.status) =
        (300.0 + s.float64, 0.0, intervalUs, tsLive)
      if repeated and s == Shots - 1: header.record = 101
      if delayed and s == 1 and ch == 0: header.t0Ms = 8
      if missing and s == 6 and r == 8: header.channel = 999
      writer.writeTrace(header, trace)
  doAssert not writer.close().hasErrors
  doAssert not sources.writeSps(args[1]).hasErrors
  doAssert not receivers.writeSps(args[2]).hasErrors
  doAssert not relations.writeSps(args[3]).hasErrors

proc runExample(args: seq[string]; dir: string): tuple[code: int; log: string; errors: string] =
  let (outPath, errPath) = (dir / "stdout", dir / "stderr")
  block:
    let output = open(outPath, fmWrite)
    defer: output.close()
    let errors = open(errPath, fmWrite)
    defer: errors.close()
    result.code = linestack.run(args, output, errors)
  (result.log, result.errors) = (readFile(outPath), readFile(errPath).strip)

proc lookTable(log: string): seq[seq[string]] =
  ## The rows of the where-to-look table split at blanks: the time, then two words per place.
  let start = log.find("\nfrom ms")
  doAssert start > 0 and
    "Largest semblance per 200 ms: where to look, not picks.\nfrom ms" in log, log
  for line in log.substr(start + 1).splitLines[1..^1]:
    if line.len > 0: result.add line.splitWhitespace

proc near(v, target: float64): bool = abs(v - target) / target <= 0.05

proc pngGrey(png: string): seq[char] =
  let idat = png.find("IDAT")
  doAssert idat > 4
  var i = idat + 4
  doAssert png[i] == '\x78'
  i += 2
  while i < png.len:
    let last = int(png[i])
    let count = int(uint8(png[i + 1])) + int(uint8(png[i + 2])) shl 8
    i += 5
    result.add png[i..<i + count]
    i += count
    if last == 1: break

func bigEndian(bytes: string; start, count: int): uint32 =
  result = 0
  for i in start..<start + count:
    result = (result shl 8) or uint32(ord(bytes[i]))

proc checkRev1(path: string) =
  let bytes = readFile(path)
  const TraceBytes = 240 + 4 * Samples
  # A shot at each end, one zero-offset trace per shot, and an empty bin in the middle.
  let positions = [(1000'i32, 500'i32), (0'i32, 0'i32), (1100'i32, 500'i32)]
  doAssert bytes.len == 3600 + positions.len * TraceBytes,
    "Rev 1 stack must have only a 3,600-byte file header and 240 bytes per trace header"
  doAssert bytes[3500..3501] == "\x01\x00", "expected a Rev 1 stack"
  doAssert bigEndian(bytes, 3504, 2) == 0, "Rev 1 stack has no extended text"
  doAssert bigEndian(bytes, 3224, 2) == 5, "expected IEEE float32 samples"
  doAssert bigEndian(bytes, 3228, 2) == 4, "expected CDP stack sorting"
  for i, (x, y) in positions:
    let base = 3600 + i * TraceBytes
    let scalar = cast[int16](uint16(bigEndian(bytes, base + 70, 2)))
    let cdpX = cast[int32](bigEndian(bytes, base + 180, 4))
    let cdpY = cast[int32](bigEndian(bytes, base + 184, 4))
    doAssert bigEndian(bytes, base + 20, 4) == uint32(i + 1), "wrong CDP number"
    doAssert bigEndian(bytes, base + 32, 2) == uint32(i != 1), "wrong fold at CDP " & $(i + 1)
    doAssert scalar == -1000, "expected millimetre coordinate precision"
    doAssert (cdpX, cdpY) == (x * -scalar.int32, y * -scalar.int32),
      "wrong midpoint at CDP " & $(i + 1)
    doAssert bytes[base + 72..base + 87] == repeat('\0', 16), "expected empty source and receiver"
    doAssert bigEndian(bytes, base + 114, 2) == Samples.uint32, "wrong sample count"
    doAssert bigEndian(bytes, base + 116, 2) == 2000, "wrong interval in microseconds"
    var expected = zeroSignal[float32](Samples)
    if i != 1: expected.addNoise(0.003, seed = 1 + (i div 2) * Channels)
    for j in 0..<Samples:
      let sample = cast[float32](bigEndian(bytes, base + 240 + 4 * j, 4))
      doAssert cast[uint32](sample) == cast[uint32](expected[j]),
        &"wrong sample {j} at CDP {i + 1}"

proc checkSection(path: string; useStatics = true; useGain = true; expectedFold = 8) =
  var f = openSeismic(path, keys = true)
  defer: f.close()
  doAssert not f.log.hasErrors
  doAssert f.len == 47 and f.index.segy.binary.traceSorting == 4
  var traces = newTraceTensor[float32](f.len, Samples)
  var failed: seq[int]
  doAssert f.readTracesInto(0..<f.len, traces, failed) == 0
  for x in [1300, 1700, 2100]:
    let i = (x - 550) div 50
    let key = f.traceKeys(i)
    doAssert key.ensemble == float64(i + 1) and key.intervalUs == 2000
    doAssert abs(key.cmpX - x.float64) < 0.01 and abs(key.cmpY - 500) < 0.01
    if x == 1700:
      let fold = f.traceField(i, "trace.numHorzStacked").intVal
      doAssert fold == expectedFold, "planted trace edit gave fold " & $fold
    for time in [500.0, dip(x.float64)]:
      let at = int(round(time / Dt))
      var peak = at - 20
      for j in (at - 20)..(at + 20):
        if traces[i, j] > traces[i, peak]: peak = j
      if not useStatics and x == 1700 and time == 500:
        doAssert traces[i, at + 16] > 0.07,
          "--no-statics lost the hill's delayed pulse: " & $traces[i, at + 16]
      elif useStatics:
        doAssert abs(peak - at) <= 2 and traces[i, peak] > 0.1,
          "CDP " & $key.ensemble & " event at " & $time & " ms peaked at " & $(peak.float64 * Dt)
      if not useGain:
        doAssert traces[i, peak] < 1.05, "--no-gain changed the reflection amplitude"
    if useStatics and x == 1300 and not useGain:
      doAssert abs(traces[i, 40]) < 0.12, "top mute left " & $traces[i, 40]
      doAssert abs(traces[i, 150]) < 0.15, "stretch mute left " & $traces[i, 150]

proc eventMs(path: string; bin: int; nearMs: float64): tuple[ms: float64; amp: float32] =
  ## The time and size of the largest sample within 60 ms of `nearMs` on the stacked trace `bin`.
  var f = openSeismic(path, keys = true)
  defer: f.close()
  var traces = newTraceTensor[float32](f.len, Samples)
  var failed: seq[int]
  doAssert f.readTracesInto(0..<f.len, traces, failed) == 0
  let at = int(round(nearMs / Dt))
  var peak = at - 30
  for j in (at - 30)..(at + 30):
    if traces[bin, j] > traces[bin, peak]: peak = j
  (peak.float64 * Dt, traces[bin, peak])

proc main*() =
  let scratch = currentSourcePath().parentDir.parentDir / ".scratch"
  createDir(scratch)
  let dir = createTempDir("fieldstack_", "", scratch)
  defer: removeDir(dir)
  let args = @[dir / "test.sgy", dir / "test.sps", dir / "test.rps", dir / "test.xps",
    dir / "first"]
  proc to(args: seq[string]; prefix: string): seq[string] =
    result = args
    result[4] = dir / prefix

  # With zero offsets and no corrections, the two live bins keep their synthetic input samples.
  let legacy = args.to("legacy")
  fixture(legacy, shotCount = 2, channels = 1, noiseAlone = true)
  let compatible = runExample(legacy & @["2000m/s", "--no-statics", "--no-gain"], dir)
  doAssert compatible.code == 0 and "2 no mute pick" in compatible.log,
    compatible.errors & "\n" & compatible.log
  checkRev1(legacy[4] & ".sgy")

  for (us, ns, fits) in [(65_535.0, 65_535, true), (65_536.0, 65_535, false),
      (65_535.0, 65_536, false), (31.25, Samples, false), (1000.9999999999999, Samples, true)]:
    doAssert fitsRev1(us, ns) == fits, &"wrong Rev 1 choice for {us} µs and {ns} samples"

  # The writer rounds such an interval, so it replaces 1001.5 in the input's float64 fields.
  let converted = args.to("converted")
  fixture(converted, shotCount = 2, channels = 1, noiseAlone = true, intervalUs = 1001.5,
    samples = 32)
  let fractional = readFile(converted[0])
  const (Fraction, Below) = ("\x40\x8F\x4C\0\0\0\0\0", "\x40\x8F\x47\xFF\xFF\xFF\xFF\xFF")
  writeFile(converted[0], fractional.replace(Fraction, Below))
  block:
    var f = openSeismic(converted[0], keys = true)
    defer: f.close()
    doAssert f.traceKeys(0).intervalUs == 1000.9999999999999
  let nearWhole = runExample(converted & @["2000m/s", "--no-statics", "--no-gain"], dir)
  doAssert nearWhole.code == 0 and "Output SEG-Y Rev 1." in nearWhole.log, $nearWhole
  let nearWholeStack = readFile(converted[4] & ".sgy")
  doAssert nearWholeStack[3500..3501] == "\x01\x00" and
    bigEndian(nearWholeStack, 3716, 2) == 1001, "expected a Rev 1 stack at 1001 µs"

  # The missing velocity file stops the run after its assumptions, before the slow panels.
  for (ns, told) in [(32_767, false), (32_768, true), (40_000, true)]:
    let long = args.to("long")
    fixture(long, shotCount = 2, channels = 1, noiseAlone = true, intervalUs = 32, samples = ns)
    let run = runExample(long & @[dir / "missing.csv"], dir)
    doAssert run.code == 1 and "Output SEG-Y Rev 1." in run.log, $run
    doAssert (&"This stack has {ns} samples per trace. Counts above 32,767 need a reader that " &
      "takes the field as unsigned." in run.log) == told, &"{ns} samples: " & run.log

  for (name, us, ns) in [("shallow", 31.25, Samples), ("wide interval", 65_536.0, 32)]:
    let fallback = args.to(name)
    fixture(fallback, shotCount = 2, channels = 1, noiseAlone = true, intervalUs = us,
      samples = ns)
    let run = runExample(fallback & @["2000m/s", "--no-statics", "--no-gain"], dir)
    doAssert run.code == 0 and run.errors.len == 0,
      name & " stack must write as Rev 2.1: " & run.errors
    let bytes = readFile(fallback[4] & ".sgy")
    doAssert bytes[3500..3501] == "\x02\x01", name & " stack must be Rev 2.1"
    doAssert "Output SEG-Y Rev 2.1." in run.log and
      &"This stack has {us:g} µs and {ns} samples" in run.log, run.log
    doAssert "Programs that read only Rev 0 or 1 may refuse it or show wrong traces." in run.log,
      run.log

  fixture(args)

  # A first run with one number: a section, the user's velocity printed as a file, the table.
  let first = runExample(args & @["2000m/s"], dir)
  doAssert first.code == 0, first.errors & "\n" & first.log
  doAssert first.log.startsWith("Stacking one 2-D land line with the velocities given."), first.log
  doAssert "cdp,tMs,vrms\n1,0.000000,2000.000000\n" in first.log, first.log
  doAssert "1 bad amplitudes" in first.log and "0 without usable survey geometry" in first.log,
    first.log
  doAssert first.log.count("Source point example:") == 1 and
    "285 traces with different source point numbers" in first.log, first.log
  doAssert "stretch mute removed" in first.log and "no mute pick" in first.log, first.log
  doAssert "median 0.0 m (0.00 bins) and at most 0.0 m (0.00 bins) from the line through them; " &
    "the stack mixes the ground over that width." in first.log, first.log
  doAssert "Assumed datum: 100 m, the median" in first.log and
    "Assumed replacement velocity: 2000 m/s" in first.log, first.log
  doAssert "set it with --datum=120m." in first.log and
    "set it with --replacement=2000m/s." in first.log, first.log
  doAssert "mean fold" notin first.log, first.log

  # Where to look: every live trace of the fullest bin of each third and of two bins each side.
  var folds = newSeq[int](47)
  for s in 0..<Shots:
    for ch in 0..<Channels: inc folds[2 * s + ch]
  var cdps, counts: seq[string]
  for part in 0..<3:
    var best = part * 47 div 3
    for i in best..<((part + 1) * 47 div 3):
      if folds[i] > folds[best]: best = i
    cdps.add $(best + 1)
    # less the constant trace, which is in bin 23
    counts.add $(sum(folds[best - 2..best + 2]) - int(abs(best - 23) <= 2))
  doAssert &"Semblance of the {counts.join(\", \")} live traces at CDP {cdps.join(\", \")} and " &
    "two bins each side: every 10 ms of the record in 24 ms windows, 1200 to 4200 m/s every " &
    "50 m/s, judged where 8 traces or more have samples." in first.log, first.log
  let table = lookTable(first.log)
  doAssert table.len == 7 and table.allIt(it.len == 7), $table
  doAssert table.mapIt(it[0]) == @["0", "200", "400", "600", "800", "1000", "1200"], $table
  doAssert near(parseFloat(table[2][3]), 2000) and parseFloat(table[2][4]) > 0.5, $table[2]
  doAssert near(parseFloat(table[5][3]), 2600) and parseFloat(table[5][4]) > 0.4, $table[5]
  for word in ["straight", "doubtful", "found"]:
    doAssert word notin first.log.toLowerAscii, first.log
  let panels = readFile(args[4] & "-velocity.png")
  doAssert panels.startsWith("\x89PNG\r\n\x1a\n") and panels.len in 200_000..300_000
  let look = pngGrey(panels)
  # The middle panel, 500 ms: dark at 2000 m/s, light at 4000 m/s.
  doAssert int(look[146 * 705 + 1 + 315]) + 60 < int(look[146 * 705 + 1 + 447]),
    $int(look[146 * 705 + 1 + 315]) & " against " & $int(look[146 * 705 + 1 + 447])

  # A second run with a file, as a viewer brings one. Nothing of the table entered the first
  # stack: the 2600 m/s event it shows is flat only with the file.
  let csv = dir / "vel.csv"
  writeFile(csv, "cdp,tMs,vrms\n24,500,2000\n24,1020,2600\n")
  let typed = runExample(args.to("typed") & @[csv], dir)
  doAssert typed.code == 0 and "24,500.000000,2000.000000" in typed.log, typed.errors
  checkSection(dir / "typed.sgy")
  doAssert lookTable(typed.log) == table, typed.log
  let given = eventMs(dir / "typed.sgy", 23, 1020).amp
  let constant = eventMs(args[4] & ".sgy", 23, 1020).amp
  doAssert given > 1.3 * constant, $given & " against " & $constant
  let manual = runExample(args.to("manual") & @[csv, "--no-gain"], dir)
  doAssert manual.code == 0, manual.errors
  checkSection(dir / "manual.sgy", useGain = false)
  let png = readFile(dir / "typed.png")
  doAssert png.startsWith("\x89PNG\r\n\x1a\n") and png.len in 200_000..300_000
  let grey = pngGrey(png)
  let peakPx = int(grey[145 * 705 + 1 + 362])
  doAssert peakPx < 80, "positive peak is not dark: " & $peakPx
  doAssert int(grey[148 * 705 + 1 + 362]) > 140, "Ricker side lobe is not light"

  let unstatic = runExample(args.to("no-statics") & @[csv, "--no-statics"], dir)
  doAssert unstatic.code == 0 and "Assumed" notin unstatic.log, unstatic.errors & unstatic.log
  checkSection(dir / "no-statics.sgy", useStatics = false)

  # The assumptions are what the options give when they are typed; other values move the section.
  let stated = runExample(args.to("stated") & @[csv, "--datum=100", "--replacement=2000"], dir)
  doAssert stated.code == 0 and "Assumed" notin stated.log, stated.errors & stated.log
  doAssert readFile(dir / "stated.sgy") == readFile(dir / "typed.sgy")
  let unitForms = runExample(args.to("unit-forms") & @[csv, "--datum=100m",
    "--replacement=2000m/s"], dir)
  doAssert unitForms.code == 0 and readFile(dir / "unit-forms.sgy") == readFile(dir / "typed.sgy"),
    unitForms.errors & unitForms.log
  let raised = runExample(args.to("raised") & @[csv, "--datum=120m"], dir)
  doAssert raised.code == 0 and "Assumed datum" notin raised.log and
    "Assumed replacement velocity: 2000 m/s" in raised.log, raised.errors & raised.log
  let later = eventMs(dir / "raised.sgy", 15, 500).ms
  doAssert abs(later - 520) <= 4, $later
  let slow = runExample(args.to("slow") & @[csv, "--replacement=1000"], dir)
  doAssert slow.code == 0 and "Assumed datum: 100 m" in slow.log and
    "Assumed replacement" notin slow.log, slow.errors & slow.log
  # Half the traces of CDP 24 have an end on the hill: its correction doubled, they stack apart.
  let apart = eventMs(dir / "slow.sgy", 23, 500).amp
  let flat = eventMs(dir / "typed.sgy", 23, 500).amp
  doAssert apart < 0.8 * flat, $apart & " against " & $flat

  # No velocity, a number without its unit, an option the program does not have.
  const hint = "Give one velocity with its unit, such as 2200m/s"
  for missing in [args, args & @["--no-gain"]]:
    let none = runExample(missing, dir)
    doAssert none.code == 2 and none.errors.startsWith("Usage: linestack") and
      hint in none.errors and none.log.len == 0, $none
  let bare = runExample(args & @["2000"], dir)
  doAssert bare.code == 2 and bare.errors == "Velocity 2000 has no unit: write 2000m/s.", $bare
  let spaced = runExample(args & @["2000 m/s"], dir)
  doAssert spaced.code == 2 and
    spaced.errors == "Velocity 2000 m/s is not a number directly followed by m/s.", $spaced
  for options in [@["--unrecognized"], @["--datum=high"], @["--off-line="],
      @["--replacement=2000mm/s"], @["--datum=100m/s"], @["--datum=100", "--datum="]]:
    let usage = runExample(args & @["2000m/s"] & options, dir)
    doAssert usage.code == 2 and usage.errors.startsWith("Usage: linestack") and
      hint notin usage.errors, $usage

  var other = args.to("refused")
  other[0] = dir / "typed.sgy"
  other[1] = dir / "missing.sps"
  let refused = runExample(other & @[csv], dir)
  doAssert refused.code == 3 and refused.log.len == 0 and
    refused.errors == "The input contains stack or multi-source gathers.",
    $refused

  other[0] = dir / "other.dat"
  writeFile(other[0], "unknown field format")
  let unknown = runExample(other & @[csv], dir)
  doAssert unknown.code == 3 and
    unknown.errors == "The input is not a SEG-Y file of shot records.", $unknown

  var malformed = @[dir / "wrong-input.sgy", dir / "wrong.sps", dir / "wrong.rps",
    dir / "wrong.xps", dir / "wrong"]
  fixture(malformed, repeated = true)
  let duplicate = runExample(malformed & @[csv], dir)
  doAssert duplicate.code == 3 and "Missing or repeated shot record number" in duplicate.errors,
    $duplicate
  fixture(malformed, delayed = true)
  let delay = runExample(malformed & @[csv], dir)
  doAssert delay.code == 3 and "lacks the common zero-start sample axis" in delay.errors,
    $delay

  fixture(malformed, twoSources = true)
  let two = runExample(malformed & @[csv], dir)
  doAssert two.code == 3 and "SPS record 101 lists more than one source." in two.errors, $two
  fixture(malformed, units = "Feet")
  let feet = runExample(malformed & @[csv], dir)
  doAssert feet.code == 3 and feet.log.len == 0 and
    feet.errors == "The input survey coordinates are not in metres.", $feet
  fixture(malformed, missing = true)
  malformed[4] = dir / "unjoined"
  let unjoined = runExample(malformed & @[csv], dir)
  doAssert unjoined.code == 0 and "1 without usable survey geometry" in unjoined.log,
    $unjoined
  checkSection(malformed[4] & ".sgy", expectedFold = 7)

  writeFile(malformed[3], "")
  let emptySps = runExample(malformed & @[csv], dir)
  doAssert emptySps.code == 1 and "Incomplete SPS survey" in emptySps.errors, $emptySps

  let emptyCsv = dir / "empty.csv"
  writeFile(emptyCsv, "cdp,tMs,vrms\n")
  let noVelocity = runExample(args & @[emptyCsv], dir)
  doAssert noVelocity.code == 1 and noVelocity.errors == emptyCsv & " holds no velocity.",
    $noVelocity

  var same = args
  same[4] = changeFileExt(args[0], "")
  let overwrite = runExample(same & @[csv], dir)
  doAssert overwrite.code == 1 and "would overwrite an input file" in overwrite.errors,
    $overwrite
  copyFile(csv, dir / "kept-velocity.png") # a velocity file where the panels would be written
  let kept = runExample(args.to("kept") & @[dir / "kept-velocity.png"], dir)
  doAssert kept.code == 1 and "would overwrite an input file" in kept.errors and
    readFile(dir / "kept-velocity.png") == readFile(csv), $kept

  # A burst before the first break of one near trace leaves the first round without a pick
  # there; the second round, beside the shot's fitted line, finds the break and mutes it.
  fixture(args.to("fooled"), fooled = true)
  let fooled = runExample(args.to("fooled") & @[csv, "--no-gain"], dir)
  doAssert fooled.code == 0 and "0 no mute pick" in fooled.log, fooled.errors & fooled.log
  let leftover = eventMs(dir / "fooled.sgy", 16, 80).amp
  doAssert leftover < 0.12, "the fooled trace kept its first break: " & $leftover

  # Shot 3 has no positive velocity (its breaks fall with the offset): it takes no second round,
  # so the two traces it has no first pick for keep none, and the count says so.
  fixture(args.to("inverted"), fooled = true, inverted = true)
  let inverted = runExample(args.to("inverted") & @[csv, "--no-gain"], dir)
  doAssert inverted.code == 0 and "2 no mute pick" in inverted.log, inverted.errors & inverted.log

  # Too few traces to judge: every cell says so, and the section is still written.
  fixture(args.to("thin"), shotCount = 2, channels = 3)
  let thin = runExample(args.to("thin") & @["2000m/s"], dir)
  doAssert thin.code == 0, thin.errors & "\n" & thin.log
  let unjudged = lookTable(thin.log)
  doAssert unjudged.len == 7 and
    unjudged.allIt(it[1..^1] == @["not", "judged", "not", "judged", "not", "judged"]), thin.log

  # Noise alone: the table prints what it measured and names nothing.
  fixture(args.to("noise"), noiseAlone = true)
  let noise = runExample(args.to("noise") & @["2000m/s"], dir)
  doAssert noise.code == 0, noise.errors & "\n" & noise.log
  for row in lookTable(noise.log):
    for cell in countup(1, 5, 2):
      doAssert parseFloat(row[cell]) in 1200.0..4200.0 and parseFloat(row[cell + 1]) < 0.3, $row
  for word in ["straight", "doubtful", "found", "reflect"]:
    doAssert word notin noise.log.toLowerAscii, noise.log

  # Shots in reverse order in the file: the same line, table and section.
  fixture(args.to("reversed"), reversed = true)
  let reversed = runExample(args.to("reversed") & @[csv], dir)
  doAssert reversed.code == 0, reversed.errors & "\n" & reversed.log
  doAssert lookTable(reversed.log) == table, reversed.log
  doAssert readFile(dir / "reversed.sgy") == readFile(dir / "typed.sgy")
  fixture(args)

  var feetHeader = args.to("feet-header")
  fixture(feetHeader, units = "", measure = 2)
  let headerFeet = runExample(feetHeader & @[csv], dir)
  doAssert headerFeet.code == 3 and "feet" in headerFeet.errors and headerFeet.log.len == 0,
    $headerFeet

  # A bent line: the measured distances, no verdict; the user's limit stops it with both numbers.
  let bent = args.to("bent")
  fixture(bent, shape = shBent)
  let (bx, by) = midpoints(shBent)
  var (allX, allY) = (bx, by) # the fit is made before the constant trace is edited out
  allX.insert(1700, 7 * Channels + 9 - 2)
  allY.insert(500, 7 * Channels + 9 - 2)
  let fit = fitLineBinning(allX, allY, 50)
  doAssert fit.kind == lfFitted and fit.maxOffLine > 250
  let (median, largest) = (fit.medianOffLine, fit.maxOffLine)
  let measured = &"Midpoints lie a median {median:.1f} m ({median / 50:.2f} bins) and at most " &
    &"{largest:.1f} m ({largest / 50:.2f} bins) from the line through them"
  let crooked = runExample(bent & @["2000m/s"], dir)
  doAssert crooked.code == 0 and measured & "; the stack mixes the ground" in crooked.log and
    "straight" notin crooked.log.toLowerAscii, $crooked
  let wide = runExample(bent & @["2000m/s", "--off-line=5000"], dir)
  doAssert wide.code == 0 and measured in wide.log, $wide
  let limited = runExample(bent & @["2000m/s", "--off-line=250"], dir)
  doAssert limited.code == 3 and limited.errors == measured & ": above --off-line=250.", $limited
  # The positions written are the mean midpoints of the traces stacked, not the bin centres.
  var (sumX, sumY, n) = (newSeq[float64](fit.binning.len), newSeq[float64](fit.binning.len),
    newSeq[int](fit.binning.len))
  for i in 0..<bx.len:
    let bin = fit.binning.binAt(bx[i], by[i])
    sumX[bin] += bx[i]; sumY[bin] += by[i]; inc n[bin]
  var written = openSeismic(dir / "bent.sgy", keys = true)
  defer: written.close()
  doAssert written.len == fit.binning.len
  var offCentre = 0
  for bin in 0..<written.len:
    let (key, centre) = (written.traceKeys(bin), fit.binning.location(bin))
    if n[bin] > 0:
      doAssert abs(key.cmpX - sumX[bin] / n[bin].float64) < 0.01 and
        abs(key.cmpY - sumY[bin] / n[bin].float64) < 0.01, "CDP " & $(bin + 1) & ": " & $key.cmpX
      if hypot(key.cmpX - centre.x, key.cmpY - centre.y) > 10: inc offCentre
  doAssert offCentre > 5, $offCentre

  # The line fit's two other outcomes.
  fixture(args.to("one-place"), shape = shOnePlace, shotCount = 2, channels = 1)
  let onePlace = runExample(args.to("one-place") & @["2000m/s"], dir)
  doAssert onePlace.code == 3 and
    onePlace.errors == "All midpoints lie at one place, which gives no line.", $onePlace
  fixture(args.to("square"), shape = shSquare, shotCount = 2, channels = 2)
  let square = runExample(args.to("square") & @["2000m/s"], dir)
  doAssert square.code == 3 and
    square.errors == "The midpoints lie as wide as long, which gives no line.", $square

  fixture(args.to("one-shot"), shotCount = 1)
  let single = runExample(args.to("one-shot") & @["2000m/s"], dir)
  doAssert single.code == 3 and "at least two shot positions" in single.errors, $single
  # Two SPS source points, one shot in the file: still one shot position to stack.
  fixture(args.to("spare"), shotCount = 1, spareSource = true)
  let spare = runExample(args.to("spare") & @["2000m/s"], dir)
  doAssert spare.code == 3 and "at least two shot positions" in spare.errors, $spare

  fixture(args.to("no-elev"), blankElev = true)
  let noElev = runExample(args.to("no-elev") & @[csv], dir)
  doAssert noElev.code == 1 and "source" in noElev.errors and "receiver" in noElev.errors,
    $noElev
  let noElevStatic = runExample(args.to("no-elev") & @[csv, "--no-statics"], dir)
  doAssert noElevStatic.code == 0, noElevStatic.errors

  fixture(args)
  writeFile(dir / "outside.csv", "cdp,tMs,vrms\n5000,500,2000\n")
  let outsideCdp = runExample(args & @[dir / "outside.csv"], dir)
  doAssert outsideCdp.code == 3 and "5000" in outsideCdp.errors and "1.." in outsideCdp.errors,
    $outsideCdp
  writeFile(dir / "fraction.csv", "cdp,tMs,vrms\n1.5,500,2000\n")
  let fraction = runExample(args & @[dir / "fraction.csv"], dir)
  doAssert fraction.code == 3 and fraction.errors == "Velocity CDP 1.5 is not a whole number.",
    $fraction

when isMainModule: main()
