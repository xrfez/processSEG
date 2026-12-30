## Exercises lineqc on synthetic SEG-Y and SPS files without a download.
## Removing the differing-bin filter, missing-record output or range grouping, or the
## sample-dead status update changes the corresponding report. So do removing the header
## source test, its clearing, all-record summary, source fallback, join warning or auxiliary
## status. Without its guard in `preconditions`, each row of not_for_this_file gets a report or
## another sentence. Comparing the point alone breaks source_line_differs, and leaving out the
## binary header's interval breaks interval_in_binary_header.
## Removing grid recovery or its availability check breaks the one-shot report. Removing the
## header position count or its absence case, the stated grid unit, or the SNR ranking also fails.
## The reference reports preserve the geometry and completeness lines from the original program.
## Fail-first: the old gather source count rejects varying positions and unknown indices.
## The old report rounds large record numbers, uses the plural for one record,
## calls a loud near-source trace noisy, and has no second pass beside a shot fit.
## Each of these alone fails its block: leaving out the second round, adding no model time back
## to its picks, dropping the check for a finite velocity or for a finite trace time, letting
## doubtful picks into the SNR, and counting every trace as judged for noise.
## Arrivals, trace levels and record SNRs differ on purpose. Where they were equal, rounding
## chose the fit, the noisy trace or the ranking, and release builds gave another report.
## A constant background is zero noise power, not a missing window. Dropping that split
## fails zero_noise_power or the dead-record check, each on its own message.
## The stack example's output lacked the revision and which header fields carry positions.

import std/[assertions, math, os, parseutils, sequtils, strutils, tempfiles]
import parseSEG, processSEG
import ../examples/lineqc {.all.} # traceQc: a SEG-Y header always gives a time and an offset.
import ../examples/linestack
import utils/synth

const
  Channels = 6
  MetresPerFoot = 0.3048
  SlownessMsPerM = 0.32 ## Four samples between stations, so every onset is on a sample.

type
  Survey = object
    ## Records `numbers` shot at points `firstPoint`, `firstPoint + 1`, ...
    numbers = @[10, 11, 12, 13]
    channels = Channels
    firstPoint = 100.0
    unit = "Metres"    ## H20, or "" when no name is stated.
    unitFactor: string ## H201, when only a conversion to metres is stated.

  Change = proc (k: var TraceKeys; x: var seq[float32]) ## Plants a fault in one trace.
  Patch = proc (bytes: var string; headers: seq[int])
    ## Edits the written file. `headers` holds the offset of each trace header.

proc writeSurvey(paths: openArray[string]; survey: Survey) =
  var sources, receivers, relations: SpsFile
  if survey.unit.len > 0:
    sources.headers.add SpsHeader(code: "20", description: "Map grid units", data: survey.unit)
  if survey.unitFactor.len > 0:
    sources.headers.add SpsHeader(code: "201", description: "Grid unit to metres",
        data: survey.unitFactor)
  for i, number in survey.numbers:
    var s = initSpsPoint(pkSource)
    (s.line, s.point) = (1.0, survey.firstPoint + i.float64)
    (s.easting, s.northing) = (1000.0 + 50.0 * i.float64, 1000.0)
    sources.points.add s
    var x = initSpsRelation()
    (x.fieldRecord, x.srcLine, x.srcPoint) = (number.int64, s.line, s.point)
    (x.fromChannel, x.toChannel, x.channelIncrement) = (1'i64, survey.channels.int64, 1)
    (x.rcvLine, x.fromReceiver, x.toReceiver) = (1.0, 1.0, survey.channels.float64)
    relations.relations.add x
  for i in 0..<survey.channels:
    var r = initSpsPoint(pkReceiver)
    (r.line, r.point) = (1.0, 1.0 + i.float64)
    (r.easting, r.northing) = (1025.0 + 25.0 * i.float64, 1000.0)
    receivers.points.add r
  doAssert not sources.writeSps(paths[1]).hasErrors
  doAssert not receivers.writeSps(paths[2]).hasErrors
  doAssert not relations.writeSps(paths[3]).hasErrors

proc writeRecords(path: string; survey: Survey; measurementSystem: int16; stations: bool;
    change: Change; auxRecord = -1; patch: Patch = nil) =
  ## Writes the survey's records with right headers, in metres, but for what `change` does.
  ## `stations` writes line and point; without it a header has the source point alone.
  var writer = openSeismicWriter(path, SegyOutputOptions(measurementSystem: measurementSystem,
    stationHeader: stations))
  for record, number in survey.numbers:
    if record == auxRecord:
      var aux = initTraceKeys()
      (aux.record, aux.channel, aux.intervalUs) = (number.float64, -1.0, 2000.0)
      writer.writeTrace(aux, newSeq[float32](200))
    for i in 0..<survey.channels:
      var k = stationKeys(1000.0 + 50.0 * record.float64, 1025.0 + 25.0 * i.float64, 0, 0, 2)
      (k.srcY, k.rcvY) = (1000.0, 1000.0)
      (k.record, k.channel) = (number.float64, 1.0 + i.float64)
      (k.srcLine, k.srcPoint) = (1.0, survey.firstPoint + record.float64)
      (k.rcvLine, k.rcvPoint) = (1.0, 1.0 + i.float64)
      var x = newSeq[float32](200)
      # The background falls 0.2 dB a record: equal SNRs would be ranked by rounding alone.
      let background = float32(0.01 * pow(10, -0.01 * record.float64))
      for j in 0..<x.len: x[j] = if j mod 2 == 0: background else: -background
      x.addOnset(2, 80 + SlownessMsPerM * abs(k.offset), 30)
      # Between equal levels, rounding alone would decide which trace is noisy.
      for sample in x.mitems: sample *= float32(1 + 0.01 * i.float64)
      change(k, x)
      writer.writeTrace(k, x)
  doAssert not writer.close().hasErrors
  if patch != nil:
    var f = openSeismic(path)
    let headers = f.index.entries.mapIt(int(it.offset))
    f.close()
    var bytes = readFile(path)
    patch(bytes, headers)
    writeFile(path, bytes)

const
  HeaderPositions = "Header positions: not checked: lineqc does not compare them (24 traces carry one; " &
    "docs/guide/qc.md, Comparing station positions)"
  CleanReport = """
warning unsupportedRevision [<input>/test.sps]: no SPS revision in H00; read as 2.1 from the column layout (set SpsOptions.revision to choose)
warning unsupportedRevision [<input>/test.rps]: no SPS revision in H00; read as 2.1 from the column layout (set SpsOptions.revision to choose)
warning unsupportedRevision [<input>/test.xps]: no SPS revision in H00; read as 2.1 from the column layout (set SpsOptions.revision to choose)
XPS 10 (by FFID 10, traces by channel): 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed
  first breaks confident=6->6 SNR=31.67 dB rows=6
XPS 11 (by FFID 11, traces by channel): 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed
  first breaks confident=6->6 SNR=31.87 dB rows=6
XPS 12 (by FFID 12, traces by channel): 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed
  first breaks confident=6->6 SNR=32.07 dB rows=6
XPS 13 (by FFID 13, traces by channel): 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed
  first breaks confident=6->6 SNR=32.27 dB rows=6
Records=4 matched=4 traces=24 present=24 expected-in-matched=24 unknown negative-channel auxiliary=0
Missing records: 0 of 4
Header source points unlike the survey's, joined by record and channel: 0 of 4 records
Station joins by stations=0
Station joins via the source=0
Station joins via the receiver=0
Station joins by record number=24
Station joins ambiguous=0
Station joins conflicting=0
Station joins unmatched=0
First breaks confident=24->24
  Local SNR sets confidence. A later arrival can score high. Check the overlay.
non-finite traces=0
dead traces=0
constant traces=0
clipped traces=0
spiky traces=0
dc offset traces=0
weak traces=0
noisy traces=0
  judged: 24 traces
  not judged: inside the exclusion area: 0 traces
  not judged: no usable samples: 0 traces
  not judged: node incomplete: 0 traces
  not judged: sensor or station unknown: 0 traces
""" & HeaderPositions & """

Fold planned=24 live=24 differing bins=0 outside=0/0 no position=0/0 grid=1x12 along/across=12.500000000000/25.000000000000 azimuth=90.000000000000 origin=(1012.500000000000, 1000.000000000000) Metres
Worst records by measurable SNR
  record 10 SNR=31.67 dB
  record 11 SNR=31.87 dB
  record 12 SNR=32.07 dB
  record 13 SNR=32.27 dB
"""
  PlantedReport = """
XPS 10 (by FFID 10, traces by station): 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 7: 6 live, 0 dead, 1 aux, 0 failed
  record 10 channel 2 {dead}
  first breaks confident=5->5 SNR=31.67 dB rows=5
Records=1 matched=1 traces=7 present=6 expected-in-matched=6 unknown negative-channel auxiliary=1
Header source points unlike the survey's, joined by record and channel: 1 of 1 record
  source differs: record 10: header 77, X file 1/100
Station joins by stations=0
Station joins via the source=0
Station joins via the receiver=0
Station joins by record number=6
Station joins ambiguous=0
Station joins conflicting=0
Station joins unmatched=0
First breaks confident=5->5
  Local SNR sets confidence. A later arrival can score high. Check the overlay.
non-finite traces=0
dead traces=1
constant traces=0
clipped traces=0
spiky traces=0
dc offset traces=0
weak traces=0
noisy traces=0
  judged: 5 traces
  not judged: inside the exclusion area: 0 traces
  not judged: no usable samples: 2 traces
  not judged: node incomplete: 0 traces
  not judged: sensor or station unknown: 0 traces
Worst records by measurable SNR
  record 10 SNR=31.67 dB
"""

proc checkReport(actual, expected, name: string) =
  # Select the displayed decimal precision for SNR and the grid. All other text must match.
  let got = actual.splitLines()
  let want = expected.splitLines()
  doAssert got.len == want.len, name & ": unexpected report lines\n" & actual
  for i, line in want:
    var a, b = 0
    while a < got[i].len and b < line.len:
      var number: float64
      let n = parseutils.parseFloat(line, number, b)
      let token = line.substr(b, b + n - 1)
      let dot = token.find('.')
      if dot >= 0 and (line.startsWith("Fold planned=") or "SNR=" in line):
        var other: float64
        let m = parseutils.parseFloat(got[i], other, a)
        let tolerance = if line.startsWith("Fold planned="): 1e-9 else: 0.011
        doAssert m > 0 and abs(other - number) <= tolerance, name & ": " & got[i]
        a += m
        b += n
      else:
        doAssert got[i][a] == line[b], name & ": " & got[i] & "\nexpected " & line
        inc a
        inc b
    doAssert a == got[i].len and b == line.len, name & ": " & got[i] & "\nexpected " & line

proc main*() =
  let scratch = currentSourcePath().parentDir.parentDir / ".scratch"
  createDir(scratch)
  let dir = createTempDir("lineqc input-", "", scratch)
  defer: removeDir(dir)
  let paths = [dir / "test.sgy", dir / "test.sps", dir / "test.rps", dir / "test.xps"]
  let report = dir / "stdout"
  let errors = dir / "stderr"

  proc run(args: openArray[string]): int =
    let output = open(report, fmWrite)
    defer: output.close()
    let err = open(errors, fmWrite)
    defer: err.close()
    result = lineqc.run(args, output, err)

  proc noChange(k: var TraceKeys; x: var seq[float32]) = discard

  block stack_report:
    let survey = Survey()
    writeSurvey(paths, survey)
    for (intervalUs, revision) in [(2000.0, "1"), (31.25, "2.1")]:
      let us = intervalUs
      writeRecords(paths[0], survey, 1, false, proc (k: var TraceKeys; x: var seq[float32]) =
        k.intervalUs = us)
      block:
        let output = open(report, fmWrite)
        defer: output.close()
        let err = open(errors, fmWrite)
        defer: err.close()
        doAssert linestack.run(@paths & @[dir / "stack", "2000m/s", "--no-statics"],
          output, err) == 0
      let log = readFile(report)
      doAssert "Output SEG-Y Rev " & revision & "." in log, "missing the stack revision"
      doAssert "Positions are mean midpoints in CDP X/Y (bytes 181-188), with scalar in bytes " &
        "71-72; 0, 0 for a CDP without traces. The source and receiver fields are empty." in log,
        "missing the stack position fields"
      if revision == "2.1":
        doAssert "This stack has 31.25 µs and 200 samples per trace." in log,
          "missing the sample axis in the Rev 2.1 explanation"
        doAssert "Programs that read only Rev 0 or 1 may refuse it or show wrong traces." in log,
          "missing the warning for Rev 0 and 1 readers"

  proc inFeet(k: var TraceKeys; x: var seq[float32]) =
    k.srcX /= MetresPerFoot
    k.srcY /= MetresPerFoot
    k.rcvX /= MetresPerFoot
    k.rcvY /= MetresPerFoot

  proc reportOf(survey = Survey(); recorded = Survey(); change: Change = noChange;
      stations = false; auxRecord = -1; measurementSystem = 1'i16;
      name = "clean_survey"; patch: Patch = nil): string =
    writeSurvey(paths, survey)
    writeRecords(paths[0], recorded, measurementSystem, stations, change, auxRecord, patch)
    doAssert run(paths) == 0, name & ": " & readFile(errors)
    doAssert readFile(errors) == "", name & ": unexpected stderr"
    for line in readFile(report).splitLines:
      if line.len > 0 and not line.startsWith("Elapsed "):
        result.add line.replace(dir & $DirSep, "<input>/") & "\n"

  proc refused(sentence: string; survey = Survey(); recorded = Survey();
      change: Change = noChange; stations = false; auxRecord = -1; patch: Patch = nil) =
    writeSurvey(paths, survey)
    writeRecords(paths[0], recorded, 1, stations, change, auxRecord, patch)
    let code = run(paths)
    doAssert code == 3 and readFile(report) == "" and
      readFile(errors) == "lineqc: not for this file: " & sentence & "\n",
      "not_for_this_file: expected exit 3 and `" & sentence & "`, got exit " & $code & ", `" &
      readFile(errors) & "` and the report\n" & readFile(report)

  const
    RecordSummary = "Records=4 matched=4 traces=24 present=24 expected-in-matched=24"
    PointSummary = "Header source points unlike the survey's, joined by record and channel: "
    Pick = "  first breaks confident=6->6 SNR=31.67 dB rows=6\n"
    Pick11 = "  first breaks confident=6->6 SNR=31.87 dB rows=6\n"
    Pick13 = "  first breaks confident=6->6 SNR=32.27 dB rows=6\n"
    RecordCounts = ": 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, " &
      "0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed\n"
    FoldCounts = "Fold planned=24 live=24 differing bins=0 outside=0/0 no position=0/0"
    One = Survey(numbers: @[10])
    ByStation = "traces by station"

  block source_station_ignores_positions_and_unknown_index:
    proc varying(k: var TraceKeys; x: var seq[float32]) =
      k.srcX += k.channel
      (k.rcvX, k.rcvPoint) = (1025.0, 1.0)
      if k.channel > 1: k.srcIndex = 1
    discard reportOf(One, One, varying, stations = true, name = "one source station")
    proc receiverSort(bytes: var string; headers: seq[int]) = bytes[3229] = chr(6)
    refused("the file is sorted as receiver gathers", One, One, varying, stations = true,
      patch = receiverSort)
    proc auxiliary(k: var TraceKeys; x: var seq[float32]) =
      if k.channel == 2: (k.status, k.traceCode, k.srcPoint) = (tsAuxiliary, 4'i16, 77.0)
      if k.channel >= 3: (k.srcLine, k.srcPoint) = (NaN, NaN)
    discard reportOf(One, One, auxiliary, stations = true, name = "missing source points")
    proc different(k: var TraceKeys; x: var seq[float32]) =
      if k.channel == 1: k.srcIndex = 1
      if k.channel == 3: k.srcIndex = 2
    refused("traces 1-6 are not one shot (2 sources under record number 10)", One, One,
      different, stations = true)

  block full_record_number_and_singular:
    let large = Survey(numbers: @[1_234_567])
    proc deadFirst(k: var TraceKeys; x: var seq[float32]) =
      if k.channel == 1: x = newSeq[float32](x.len)
    let text = reportOf(large, large, deadFirst, name = "large record")
    doAssert "  record 1234567 channel 1 {dead}\n" in text and
      "  record 1234567 SNR=" in text and "0 of 1 record\n" in text, text

  block loud_near_the_source:
    proc loud(k: var TraceKeys; x: var seq[float32]) =
      if k.channel <= 4 or k.channel == 25:
        for sample in x.mitems: sample *= 50
    let spread = Survey(numbers: @[10], channels: 30)
    let text = reportOf(spread, spread, loud, name = "near-source level")
    doAssert "noisy traces=1\n  judged: 26 traces\n  not judged: inside the exclusion area: " &
      "4 traces\n" in text and "  record 10 channel 25 {noisy}\n" in text, text

  proc arrive(x: var seq[float32]; onsetMs: float64) =
    for j in 0..<x.len: x[j] = if j mod 2 == 0: 0.01'f32 else: -0.01'f32
    x.addOnset(2, onsetMs, 30)

  proc checkPicks(text, expected, name: string) =
    checkReport(text.splitLines.filterIt(it.startsWith("  first breaks ")).join("\n"),
      "  first breaks " & expected, name)

  block fit_guides_second_round:
    # Channel 6 breaks 130 ms behind the line. Its second pick is doubtful, so SNR leaves it out.
    proc late(k: var TraceKeys; x: var seq[float32]) =
      if k.channel == 6: x.arrive(80 + SlownessMsPerM * k.offset + 130)
    checkPicks(reportOf(One, One, late), "confident=6->5 SNR=31.67 dB rows=5", "late trace")

  block doubtful_pick_is_not_in_snr:
    # A background 25 times stronger on channel 6 leaves its pick a time but little confidence.
    proc faint(k: var TraceKeys; x: var seq[float32]) =
      if k.channel == 6:
        for j in 0..<x.len: x[j] += (if j mod 2 == 0: 0.25'f32 else: -0.25'f32)
    checkPicks(reportOf(One, One, faint), "confident=5->5 SNR=31.67 dB rows=5", "doubtful pick")

  block no_model_time_keeps_first_pick:
    # Without the time of its first sample, channel 7 has a pick but no model time.
    var keys = newSeq[TraceKeys](7)
    var samples = newTraceTensor[float32](keys.len, 200)
    for i, k in keys.mpairs:
      k = initTraceKeys()
      (k.channel, k.offset, k.status) = (1.0 + i.float64, 25.0 * (1 + i).float64, tsLive)
      k.t0Ms = if i == 6: NaN else: 0.0
      var x = newSeq[float32](200)
      x.arrive(80 + SlownessMsPerM * k.offset)
      for j, sample in x: samples[i, j] = sample
    let counts = newSeqWith(keys.len, 200) # rowsOf borrows counts; a temporary dangles.
    let meta = initChunkMeta(rowsOf(keys, counts), 2.0)
    var r: Report
    let output = open(report, fmWrite)
    traceQc(samples, meta, keys, r, output)
    output.close()
    checkPicks(readFile(report), "confident=7->7 SNR=31.67 dB rows=6", "trace without a time")

  block zero_noise_power:
    # Constant 0.01 and a 30 Hz onset: mean removal leaves zero noise power, with
    # live traces and confident picks. Calling that a missing window fails this block.
    proc constant(k: var TraceKeys; x: var seq[float32]) =
      for j in 0..<x.len: x[j] = 0.01
      x.addOnset(2, 80 + SlownessMsPerM * abs(k.offset), 30)
    let text = reportOf(One, One, constant, name = "constant background")
    doAssert "confident=6->6" in text and "rows=6" in text, text
    doAssert "no SNR (zero noise power): records 10\n" in text, text
    doAssert "no eligible window" notin text, text

  block falling_line_keeps_first_picks:
    # Times fall with offset, so the fit has model times but no velocity.
    proc falling(k: var TraceKeys; x: var seq[float32]) =
      x.arrive(200 - SlownessMsPerM * k.offset + (if k.channel == 6: 130.0 else: 0.0))
    checkPicks(reportOf(One, One, falling), "confident=6->6 SNR=31.67 dB rows=6", "falling line")

  block clean_survey:
    checkReport(reportOf(), CleanReport, "clean_survey")

  block each_fault_alone:
    block missing_record:
      let expected = CleanReport.multiReplace([
        ("XPS 13 (by FFID 13, traces by channel)" & RecordCounts & Pick13, ""),
        (RecordSummary, "Records=3 matched=3 traces=18 present=18 expected-in-matched=18"),
        ("Missing records: 0 of 4\n", "Missing records: 1 of 4\n  13\n"),
        (PointSummary & "0 of 4", PointSummary & "0 of 3"),
        ("Station joins by record number=24", "Station joins by record number=18"),
        ("First breaks confident=24->24", "First breaks confident=18->18"),
        ("judged: 24 traces", "judged: 18 traces"),
        (HeaderPositions, HeaderPositions.replace("24 traces", "18 traces")),
        (FoldCounts, """Bin 1/7 planned=3 live=2 delta=1
Bin 1/8 planned=3 live=2 delta=1
Bin 1/9 planned=2 live=1 delta=1
Bin 1/10 planned=2 live=1 delta=1
Bin 1/11 planned=1 live=0 delta=1
Bin 1/12 planned=1 live=0 delta=1
Fold planned=24 live=18 differing bins=6 outside=0/0 no position=0/0"""),
        ("  record 13 SNR=32.27 dB\n", "")])
      checkReport(reportOf(recorded = Survey(numbers: @[10, 11, 12])), expected, "missing_record")

    block dead_trace:
      proc dead(k: var TraceKeys; x: var seq[float32]) =
        if k.record == 11 and k.channel == 2: x = newSeq[float32](x.len)
      let record = "XPS 11 (by FFID 11, traces by channel)" & RecordCounts
      let expected = CleanReport.multiReplace([
        (record & Pick11, record & "  record 11 channel 2 {dead}\n" &
          Pick11.multiReplace([("confident=6->6", "confident=5->5"), ("rows=6", "rows=5")])),
        ("First breaks confident=24->24", "First breaks confident=23->23"),
        ("dead traces=0", "dead traces=1"),
        ("judged: 24 traces", "judged: 23 traces"),
        ("usable samples: 0 traces", "usable samples: 1 traces"),
        (FoldCounts, "Bin 1/4 planned=2 live=1 delta=1\n" &
          "Fold planned=24 live=23 differing bins=1 outside=0/0 no position=0/0")])
      checkReport(reportOf(change = dead), expected, "dead_trace")
      proc deadRecord(k: var TraceKeys; x: var seq[float32]) =
        if k.record == 12: x = newSeq[float32](x.len)
      let deadText = reportOf(change = deadRecord)
      doAssert "no SNR (no eligible window): records 12\n" in deadText,
        "the dead record was left out of the worst records: " & deadText
      doAssert "zero noise power" notin deadText, deadText

    block header_source_differs:
      proc pointInRecord11(point: float64): Change =
        result = proc (k: var TraceKeys; x: var seq[float32]) =
          if k.record == 11: k.srcPoint = point
      # 1/102 is another shot of the survey, but a point without a line does not say so.
      for point in [77, 102]:
        checkReport(reportOf(change = pointInRecord11(point.float64)), CleanReport.replace(
          PointSummary & "0 of 4 records\n", PointSummary & "1 of 4 records\n" &
          "  source differs: record 11: header " & $point & ", X file 1/101\n"),
          "header_source_differs without line")
      let withLine = CleanReport.replace("traces by channel", ByStation).multiReplace([
        ("XPS 11 (by FFID 11, traces by station)",
          "XPS 11 (by FFID 11, traces by station); X source 1/101 differs from header 1/77"),
        (PointSummary & "0 of 4 records\n", PointSummary &
          "1 of 4 records\n  source differs: record 11: header 1/77, X file 1/101\n"),
        ("Station joins by stations=0", "Station joins by stations=18"),
        ("Station joins by record number=24", "Station joins by record number=6")])
      checkReport(reportOf(change = pointInRecord11(77), stations = true), withLine,
        "header_source_differs with line")
      proc wholePoint(k: var TraceKeys; x: var seq[float32]) = k.srcPoint += 0.5
      let halfPoints = Survey(firstPoint: 99.5)
      doAssert PointSummary & "0 of 4 records\n" in
        reportOf(halfPoints, halfPoints, wholePoint), "a rounded half point was called wrong"

    block every_source_point_differs:
      proc wrong(k: var TraceKeys; x: var seq[float32]) = k.srcPoint -= 60
      let expected = CleanReport.replace(PointSummary & "0 of 4 records", PointSummary &
        "4 of 4 records, all of them, as in record 10: header 40, X file 1/100")
      checkReport(reportOf(change = wrong), expected, "every_source_point_differs")

    block auxiliary_without_code:
      let record = "XPS 10 (by FFID 10, traces by channel)" & RecordCounts
      let expected = CleanReport.multiReplace([
        (record, record.replace("traces 6: 6 live, 0 dead, 0 aux",
            "traces 7: 6 live, 0 dead, 1 aux")),
        ("traces=24 present=24", "traces=25 present=24"),
        ("negative-channel auxiliary=0", "negative-channel auxiliary=1"),
        ("usable samples: 0 traces", "usable samples: 1 traces")])
      checkReport(reportOf(auxRecord = 0), expected, "auxiliary_without_code")

    block unlisted_record:
      proc renumbered(k: var TraceKeys; x: var seq[float32]) =
        if k.record == 11: k.record = 21
      let expected = CleanReport.multiReplace([
        ("XPS 11 (by FFID 11, traces by channel)" & RecordCounts,
          """no X record (by FFID 21, traces by channel): 0 expected, 0 present (0 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed
record 21 channel 1 station join: unmatched
record 21 channel 2 station join: unmatched
record 21 channel 3 station join: unmatched
record 21 channel 4 station join: unmatched
record 21 channel 5 station join: unmatched
record 21 channel 6 station join: unmatched
"""),
        (RecordSummary, "Records=4 matched=3 traces=24 present=18 expected-in-matched=18"),
        ("Missing records: 0 of 4\n", "Missing records: 1 of 4\n  11\n"),
        (PointSummary & "0 of 4", PointSummary & "0 of 3"),
        ("Station joins by record number=24", "Station joins by record number=18"),
        ("Station joins unmatched=0", "Station joins unmatched=6"),
        (FoldCounts, """Bin 1/3 planned=2 live=1 delta=1
Bin 1/4 planned=2 live=1 delta=1
Bin 1/5 planned=3 live=2 delta=1
Bin 1/6 planned=3 live=2 delta=1
Bin 1/7 planned=3 live=2 delta=1
Bin 1/8 planned=3 live=2 delta=1
Fold planned=24 live=18 differing bins=6 outside=0/0 no position=0/6"""),
        ("  record 11 SNR=", "  record 21 SNR=")])
      checkReport(reportOf(change = renumbered), expected, "unlisted_record without station")
      let byStation = reportOf(change = renumbered, stations = true)
      doAssert "XPS 11 (by source 1/101, traces by station); FFID 21 differs" in byStation and
        "Missing records: 0 of 4\n" in byStation, "unlisted_record: source fallback was lost"

  block source_line_differs:
    proc line7(k: var TraceKeys; x: var seq[float32]) = k.srcLine = 7
    var expected = CleanReport.replace(PointSummary & "0 of 4 records", PointSummary &
      "4 of 4 records, all of them, as in record 10: header 7/100, X file 1/100")
    for i in 0..3:
      expected = expected.replace("(by FFID " & $(10 + i) & ", traces by channel)", "(by FFID " &
        $(10 + i) & ", traces by station); X source 1/" & $(100 + i) & " differs from header 7/" &
        $(100 + i))
    checkReport(reportOf(change = line7, stations = true), expected, "source_line_differs")

  proc noInterval(traces: Slice[int]): Patch =
    result = proc (bytes: var string; headers: seq[int]) =
      for i in traces: (bytes[headers[i] + 116], bytes[headers[i] + 117]) = ('\0', '\0')

  block interval_in_binary_header:
    const First = "Sample interval: 2 ms from the binary header (the traces of "
    checkReport(reportOf(patch = noInterval(0..23)), First & "4 records state none)\n" &
      CleanReport, "interval_in_binary_header")
    checkReport(reportOf(patch = noInterval(6..11)), First & "1 record state none)\n" &
      CleanReport, "interval_in_binary_header of one record")
    checkReport(reportOf(patch = noInterval(7..7)), CleanReport, "one trace without an interval")

  block not_for_this_file:
    block several_sources:
      proc unnumbered(k: var TraceKeys; x: var seq[float32]) = k.record = 0
      refused("traces 1-24 are not one shot (4 sources under record number 0)",
        change = unnumbered, stations = true)
      proc oneTrace(k: var TraceKeys; x: var seq[float32]) =
        if k.record == 11 and k.channel == 1: k.srcPoint = 77
      refused("traces 7-12 are not one shot (2 sources under record number 11)",
        change = oneTrace)

    block sorted_otherwise:
      proc sorting(code: int): Patch =
        result = proc (bytes: var string; headers: seq[int]) = bytes[3229] = chr(code)
      for (code, kind) in {2: "cmp", 4: "stack", 6: "receiver", 7: "offset"}:
        refused("the file is sorted as " & kind & " gathers", patch = sorting(code))

    block repeated_number:
      let restarted = Survey(numbers: @[10, 11, 12, 10])
      refused("record number 10 comes twice (traces 1-6 and 19-24)", restarted, restarted)

    block two_sources_in_x_file:
      refused("the X file lists record 10 for two sources (1/100 and 1/103)",
        Survey(numbers: @[10, 11, 12, 10]), Survey(numbers: @[10, 11, 12]))

    block numbers_one_ahead:
      refused("record 11 is source 1/101 by its number and 1/100 by its header, both shots of " &
        "this survey (3 of 4 records so); nothing says which is right",
        recorded = Survey(numbers: @[11, 12, 13, 14]), stations = true)

    block intervals:
      proc nowhere(bytes: var string; headers: seq[int]) =
        noInterval(0..23)(bytes, headers)
        (bytes[3216], bytes[3217]) = ('\0', '\0')
      refused("record 10 states no sample interval, nor does the binary header", patch = nowhere)
      proc two(k: var TraceKeys; x: var seq[float32]) =
        if k.record == 11 and k.channel > 3: k.intervalUs = 4000
      refused("record 11 states two sample intervals (2000 and 4000 µs)", change = two)

  block one_shot_survey:
    let text = reportOf(One, One, name = "one_shot_survey")
    doAssert "XPS 10 (by FFID 10, traces by channel)" & RecordCounts in text and Pick in text and
      "Missing records: 0 of 1\n" in text and "dead traces=0\n" in text and
      "Fold: not checked: no bin grid from these survey files (surveyGrid:" in text and
      text.count("Fold: not checked:") == 1 and "Fold planned=" notin text and "\nBin " notin
          text and
      "Worst records by measurable SNR\n  record 10" in text,
      "one_shot_survey: grid refusal suppressed a check or its reason"

  block one_shot_of_four:
    let text = reportOf(recorded = One)
    doAssert "Missing records: 3 of 4\n  11-13\n" in text and
      "Fold planned=24 live=6 differing bins=10" in text, "one_shot_of_four: missing range or fold"

    proc gap(k: var TraceKeys; x: var seq[float32]) =
      if k.record in [11.0, 13.0]: k.record += 100
    doAssert "Missing records: 2 of 4\n  11, 13\n" in reportOf(change = gap),
      "one_shot_of_four: nonconsecutive records were joined into one range"

  block header_positions:
    proc shifted(k: var TraceKeys; x: var seq[float32]) =
      k.srcX += 500
      k.rcvX += 500
      k.cmpX += 500
    proc feet(k: var TraceKeys; x: var seq[float32]) =
      inFeet(k, x)
      k.cmpX /= MetresPerFoot
      k.cmpY /= MetresPerFoot
    proc absent(k: var TraceKeys; x: var seq[float32]) =
      (k.srcX, k.srcY, k.rcvX, k.rcvY, k.cmpX, k.cmpY) = (NaN, NaN, NaN, NaN, NaN, NaN)
    proc midpointOnly(k: var TraceKeys; x: var seq[float32]) =
      let cmp = (k.cmpX, k.cmpY)
      absent(k, x)
      if k.record == 10 and k.channel == 1: (k.cmpX, k.cmpY) = cmp
    checkReport(reportOf(change = shifted), CleanReport, "header_positions shifted")
    checkReport(reportOf(change = feet, measurementSystem = 2), CleanReport,
      "header_positions feet")
    checkReport(reportOf(change = absent), CleanReport.replace(HeaderPositions,
      "Header positions: none"), "header_positions absent")
    checkReport(reportOf(change = midpointOnly), CleanReport.replace(HeaderPositions,
      HeaderPositions.replace("24 traces", "1 traces")), "header_positions midpoint only")
    checkReport(reportOf(survey = Survey(unit: "")), CleanReport.replace(") Metres\n",
      ") unit not stated\n"), "grid unit absent")
    checkReport(reportOf(survey = Survey(unit: "Feet")), CleanReport.replace(") Metres\n",
      ") Feet\n"), "grid unit stated")
    checkReport(reportOf(survey = Survey(unit: "", unitFactor: "0.5")),
      CleanReport.replace(") Metres\n", ") 0.5 m per survey unit\n"), "grid unit factor only")

  block unchanged:
    # 70baf0a's planted_faults fixture, but for the wrong point in every trace: in one alone it
    # makes two sources, and the file is refused.
    proc planted(k: var TraceKeys; x: var seq[float32]) =
      (k.srcLine, k.srcPoint) = (NaN, 77.0)
      if k.channel == 2: x = newSeq[float32](x.len)
      (k.srcX, k.srcY) = (k.srcX + 20, k.srcY - 10)
      (k.rcvX, k.rcvY) = (k.rcvX + 20, k.rcvY - 10)
      if k.channel == 3: k.rcvX += 12
      inFeet(k, x)
    let text = reportOf(Survey(numbers: @[10, 11]), One, planted, stations = true, auxRecord = 0,
      measurementSystem = 2)
    var kept = ""
    for line in text.splitLines:
      if line.len > 0 and not line.startsWith("warning ") and
          not line.startsWith("Missing records:") and not line.startsWith("  11") and
          not line.startsWith("Header positions:") and not line.startsWith("Bin ") and
          not line.startsWith("Fold "):
        kept.add line & "\n"
    checkReport(kept, PlantedReport, "unchanged")

  block usage_and_inputs:
    doAssert run(@paths & @["extra"]) == 2 and "Usage: lineqc" in readFile(errors),
      "usage was not reported"
    var incomplete = paths
    incomplete[3] = dir / "empty.xps"
    doAssert run(incomplete) == 1 and "empty.xps" in readFile(errors),
      "missing SPS input was not reported"
    writeFile(incomplete[3], "")
    doAssert run(incomplete) == 1 and "SPS survey is incomplete" in readFile(errors),
      "empty XPS input was accepted"
    incomplete = paths
    incomplete[0] = dir / "partial.sgy"
    writeFile(incomplete[0], readFile(paths[0])[0..^5])
    doAssert run(incomplete) == 1 and "incomplete or invalid" in readFile(errors),
      "partial SEG-Y input was accepted"

when isMainModule: main()
