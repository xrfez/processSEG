## Exercises the example with synthetic shot SEG-Y and SPS.
## Removing the shot-kind guard opens nonexistent SPS for a stacked input.
## Skipping the datum shift moves the flat reflection on the planted hill.
## Omitting the amplitude edit admits the planted constant trace.
## Ignoring --no-statics flattens the hill where the delay should still be visible.
## Ignoring --no-gain changes the planted reflection's amplitude.
## Removing file-kind, axis, repeated record, overwrite or option checks changes their refusals.
## Skipping the live-row check adds a trace that was edited out.
## Bypassing the SPS and velocity checks changes the errors or admits unusable geometry.
## Removing scan gain or the trace minimum admits a planted false velocity.
## Removing the top mute or the stretch limit fills a sample the stack leaves quiet.
## Inverting the grey scale makes the planted peak light.
## Removing the off-line limit lets the right-angle line pass.
## Removing the V²·t rise check keeps the planted late slow peak.
## Removing the empty-scan sentence leaves a 0-pick line with no way to a velocity file.
import std/[assertions, math, os, strutils, tempfiles]
import parseSEG, processSEG
import ../examples/linestack
import utils/synth

const
  Samples = 701
  Dt = 2.0
  Shots = 15
  Channels = 19

func elevation(station: int): float64 =
  if station in 5..8: 132.0 else: 100.0

func dip(midpoint: float64): float64 = 950 + 0.1 * (midpoint - 1000)

proc fixture(args: seq[string]; repeated = false; delayed = false; units = "Metres";
    missing = false; twoSources = false; measure = 1; bend = false; shotCount = Shots;
    blankElev = false; contrast = false; lateSlow = false; channels = Channels) =
  let half = channels div 2
  var sources, receivers, relations: SpsFile
  if units.len > 0:
    sources.headers.add SpsHeader(code: "20", description: "Map grid units", data: units)
  var writer = openSeismicWriter(args[0],
    SegyOutputOptions(traceSorting: 1, measurementSystem: int16(measure)))
  for r in -half..shotCount + channels - half - 2:
    var k = initSpsPoint(pkReceiver)
    (k.line, k.point) = (1.0, float64(r + 20))
    var (east, north) = (1000.0 + 100 * r.float64, 500.0)
    if bend and r > 8: (east, north) = (1800.0, 500.0 + 100 * (r - 8).float64)
    (k.easting, k.northing, k.elevation) = (east, north, elevation(r))
    receivers.points.add k
  for s in 0..<shotCount:
    var k = initSpsPoint(pkSource)
    (k.line, k.point) = (1.0, s.float64 + 1)
    var srcZ = if blankElev and s == 0: NaN else: elevation(s)
    var (east, north) = (1000.0 + 100 * s.float64, 500.0)
    if bend and s > 8: (east, north) = (1800.0, 500.0 + 100 * (s - 8).float64)
    (k.easting, k.northing, k.elevation) = (east, north, srcZ)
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
    for ch in 0..<channels:
      let r = s + ch - half
      let offset = 100.0 * abs(r - s).float64
      let midpoint = 1000 + 50.0 * (s + r).float64
      let late = (elevation(s) + elevation(r) - 200) / 2           # 2000 m/s
      var trace = zeroSignal[float32](Samples)
      if s == 7 and r == 7:
        trace.addDc(500)
      else:
        trace.addNoise(0.003, seed = 1 + ch + s * Channels)
        trace.addOnset(Dt, 70 + offset / 3.2 + late, 10, amp = 2.0, decayMs = 45)
        let early = int(round(nmoTime(offset, 2000, 80) / Dt))
        if not lateSlow and early in 0..<Samples: trace.addSpike(early, 8.0)
        trace.addRicker(Dt, nmoTime(offset, 2000, 500) + late, 28)
        if not lateSlow:
          trace.addRicker(Dt, nmoTime(offset, 2600, dip(midpoint)) + late, 28, amp = 0.7)
          if offset >= 700: trace.addRicker(Dt, nmoTime(offset, 2000, 300), 28, amp = 6.0)
        if lateSlow and abs(r - s) <= 6:
          trace.addRicker(Dt, nmoTime(offset, 1200, 1000), 28, amp = 4.0)
        if contrast and abs(r - s) <= 2:
          trace.addRicker(Dt, nmoTime(offset, 1300, 280), 28, amp = 4.0)
        if contrast and s == 7 and abs(r - s) <= 1:
          for j in 0..<trace.len: trace[j] *= 40
          trace.addRicker(Dt, nmoTime(offset, 1400, 500), 28, amp = 80)
      var header = initTraceKeys()
      (header.record, header.channel) = (101.0 + s.float64, 1.0 + ch.float64)
      (header.srcPoint, header.t0Ms, header.intervalUs, header.status) =
        (300.0 + s.float64, 0.0, 2000.0, tsLive)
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

proc peakLines(log: string): seq[seq[string]] =
  for line in log.splitLines:
    if line.startsWith("CDP") and "semblance" in line and "traces" notin line:
      let parts = line.split
      if parts.len >= 6: result.add parts

proc strongVelocities(log: string): seq[float64] =
  for parts in peakLines(log):
    if parseFloat(parts[5]) >= 0.5: result.add parseFloat(parts[3])

proc near(v, target: float64): bool = abs(v - target) / target <= 0.05

proc hasNear(vs: seq[float64]; target: float64): bool =
  for v in vs:
    if near(v, target): result = true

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

proc main*() =
  let scratch = currentSourcePath().parentDir.parentDir / ".scratch"
  createDir(scratch)
  let dir = createTempDir("fieldstack_", "", scratch)
  defer: removeDir(dir)
  let args = @[dir / "test.sgy", dir / "test.sps", dir / "test.rps", dir / "test.xps", dir / "auto"]
  fixture(args)
  let auto = runExample(args, dir)
  doAssert auto.code == 0, auto.errors & "\n" & auto.log
  doAssert "semblance" in auto.log and "cdp,tMs,vrms" in auto.log, auto.log
  doAssert "1 bad amplitudes" in auto.log and "0 without usable survey geometry" in auto.log,
    auto.log
  doAssert auto.log.count("Source point example:") == 1 and
    "285 traces with different source point numbers" in auto.log, auto.log
  checkSection(args[4] & ".sgy")
  let csv = dir / "vel.csv"
  writeFile(csv, "cdp,tMs,vrms\n24,500,2000\n24,1020,2600\n")
  var typed = args
  typed[4] = dir / "manual"
  let manual = runExample(typed & @[csv, "--no-gain"], dir)
  doAssert manual.code == 0 and "24,500.000000,2000.000000" in manual.log, manual.errors
  checkSection(typed[4] & ".sgy", useGain = false)
  let png = readFile(args[4] & ".png")
  doAssert png.startsWith("\x89PNG\r\n\x1a\n") and png.len in 200_000..300_000
  let grey = pngGrey(png)
  let peakPx = int(grey[145 * 705 + 1 + 362])
  doAssert peakPx < 80, "positive peak is not dark: " & $peakPx
  doAssert int(grey[148 * 705 + 1 + 362]) > 140, "Ricker side lobe is not light"

  typed[4] = dir / "no-statics"
  let unstatic = runExample(typed & @[csv, "--no-statics"], dir)
  doAssert unstatic.code == 0, unstatic.errors
  checkSection(typed[4] & ".sgy", useStatics = false)

  var other = args
  other[0] = args[4] & ".sgy"
  other[1] = dir / "missing.sps"
  other[4] = dir / "refused"
  let refused = runExample(other, dir)
  doAssert refused.code == 3 and refused.log.len == 0 and
    refused.errors == "The input contains stack or multi-source gathers.",
    $refused

  other[0] = dir / "other.dat"
  writeFile(other[0], "unknown field format")
  let unknown = runExample(other, dir)
  doAssert unknown.code == 3 and
    unknown.errors == "The input is not a SEG-Y file of shot records.", $unknown

  var malformed = @[dir / "wrong-input.sgy", dir / "wrong.sps", dir / "wrong.rps",
    dir / "wrong.xps", dir / "wrong"]
  fixture(malformed, repeated = true)
  let duplicate = runExample(malformed, dir)
  doAssert duplicate.code == 3 and "Missing or repeated shot record number" in duplicate.errors,
    $duplicate
  fixture(malformed, delayed = true)
  let delay = runExample(malformed, dir)
  doAssert delay.code == 3 and "lacks the common zero-start sample axis" in delay.errors,
    $delay

  fixture(malformed, twoSources = true)
  let two = runExample(malformed, dir)
  doAssert two.code == 3 and "SPS record 101 lists more than one source." in two.errors, $two
  fixture(malformed, units = "Feet")
  let feet = runExample(malformed, dir)
  doAssert feet.code == 3 and feet.log.len == 0 and
    feet.errors == "The input survey coordinates are not in metres.", $feet
  fixture(malformed, missing = true)
  malformed[4] = dir / "unjoined"
  let unjoined = runExample(malformed & @[csv], dir)
  doAssert unjoined.code == 0 and "1 without usable survey geometry" in unjoined.log,
    $unjoined
  checkSection(malformed[4] & ".sgy", expectedFold = 7)

  writeFile(malformed[3], "")
  let emptySps = runExample(malformed, dir)
  doAssert emptySps.code == 1 and "Incomplete SPS survey" in emptySps.errors, $emptySps

  let emptyCsv = dir / "empty.csv"
  writeFile(emptyCsv, "cdp,tMs,vrms\n")
  let noVelocity = runExample(args & @[emptyCsv], dir)
  doAssert noVelocity.code == 1 and "No semblance picks; supply a velocity CSV." in
      noVelocity.errors,
    $noVelocity

  let usage = runExample(args & @["--unrecognized"], dir)
  doAssert usage.code == 2 and usage.errors.startsWith("Usage: linestack"), $usage
  var same = args
  same[4] = changeFileExt(args[0], "")
  let overwrite = runExample(same, dir)
  doAssert overwrite.code == 1 and "would overwrite an input file" in overwrite.errors,
    $overwrite
  doAssert auto.log.startsWith("Stacking one straight 2-D land line."), auto.log
  doAssert "Straight" in auto.log and "largest off-line" in auto.log, auto.log
  doAssert "stretch mute removed" in auto.log, auto.log
  let picked = strongVelocities(auto.log)
  doAssert hasNear(picked, 2000) and hasNear(picked, 2600), $picked
  for line in auto.log.splitLines:
    if " 1 picks" in line: doAssert "only one velocity was found here" in line, line
    if " 0 picks" in line: doAssert "No velocity was found here" in line, line
  var thin = args
  thin[4] = dir / "thin"
  fixture(thin, shotCount = 2, channels = 3)
  let thinRun = runExample(thin, dir)
  var sawEmpty = false
  for line in thinRun.log.splitLines:
    if " 0 picks" in line:
      sawEmpty = true
      doAssert "No velocity was found here" in line, line
  doAssert sawEmpty, thinRun.log

  var contrastArgs = args
  contrastArgs[4] = dir / "contrast"
  fixture(contrastArgs, contrast = true)
  let contrast = runExample(contrastArgs, dir)
  doAssert contrast.code == 0, contrast.errors & "\n" & contrast.log
  let falsePick = strongVelocities(contrast.log)
  doAssert hasNear(falsePick, 2000) and hasNear(falsePick, 2600), $falsePick
  for v in falsePick:
    doAssert not near(v, 1400) and not near(v, 1300), "false velocity " & $v
  var lateArgs = args
  lateArgs[4] = dir / "late"
  fixture(lateArgs, lateSlow = true)
  let late = runExample(lateArgs, dir)
  doAssert late.code == 0, late.errors & "\n" & late.log
  doAssert hasNear(strongVelocities(late.log), 2000), late.log
  var keptSlow = false
  for parts in peakLines(late.log):
    if parseFloat(parts[2]) > 800 and parseFloat(parts[3]) < 1500: keptSlow = true
  doAssert not keptSlow, late.log

  var feetHeader = args
  feetHeader[4] = dir / "feet-header"
  fixture(feetHeader, units = "", measure = 2)
  let headerFeet = runExample(feetHeader, dir)
  doAssert headerFeet.code == 3 and "feet" in headerFeet.errors and headerFeet.log.len == 0,
    $headerFeet

  var bent = args
  bent[4] = dir / "bent"
  fixture(bent, bend = true)
  let crooked = runExample(bent, dir)
  doAssert crooked.code == 3 and "off the straight line" in crooked.errors, $crooked
  doAssert "Straight" in crooked.log and "largest off-line" in crooked.log, crooked.log

  var one = args
  one[4] = dir / "one-shot"
  fixture(one, shotCount = 1)
  let single = runExample(one, dir)
  doAssert single.code == 3 and "at least two shot positions" in single.errors, $single

  var bare = args
  bare[4] = dir / "no-elev"
  fixture(bare, blankElev = true)
  let noElev = runExample(bare, dir)
  doAssert noElev.code == 1 and "source" in noElev.errors and "receiver" in noElev.errors,
    $noElev
  let noElevStatic = runExample(bare & @[csv, "--no-statics"], dir)
  doAssert noElevStatic.code == 0, noElevStatic.errors

  fixture(args)
  writeFile(dir / "outside.csv", "cdp,tMs,vrms\n5000,500,2000\n")
  let outsideCdp = runExample(args & @[dir / "outside.csv"], dir)
  doAssert outsideCdp.code == 3 and "5000" in outsideCdp.errors and "1.." in outsideCdp.errors,
    $outsideCdp
  writeFile(dir / "fraction.csv", "cdp,tMs,vrms\n1.5,500,2000\n")
  let fraction = runExample(args & @[dir / "fraction.csv"], dir)
  doAssert fraction.code == 3 and "1.5" in fraction.errors, $fraction

when isMainModule: main()
