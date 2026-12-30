## Exercises lineqc on synthetic SEG-Y and SPS files without a download.
## Removing the differing-bin filter, missing-record output or range grouping, or the
## sample-dead status update changes the corresponding report. So do removing the source
## point test, erasure, all-record summary, source fallback, join warning or auxiliary status.
## Removing grid recovery or its availability check breaks the one-shot report. Removing the
## header position count or its absence case, the stated grid unit, or the SNR ranking also fails.
## The planted-fault report preserves the pick and SNR lines from the original program.

import std/[assertions, os, parseutils, strutils, tempfiles]
import parseSEG, processSEG
import ../examples/lineqc
import utils/synth

const
  Channels = 6
  MetresPerFoot = 0.3048

type
  Survey = object
    ## Records 10, 11, ... shot at points `firstPoint`, `firstPoint + 1`, ...
    records = 4
    firstPoint = 100.0
    unit = "Metres"    ## H20, or "" when no name is stated.
    unitFactor: string ## H201, when only a conversion to metres is stated.

  Change = proc (k: var TraceKeys; x: var seq[float32]) ## Plants a fault in one trace.

proc writeSurvey(paths: openArray[string]; survey: Survey) =
  var sources, receivers, relations: SpsFile
  if survey.unit.len > 0:
    sources.headers.add SpsHeader(code: "20", description: "Map grid units", data: survey.unit)
  if survey.unitFactor.len > 0:
    sources.headers.add SpsHeader(code: "201", description: "Grid unit to metres",
        data: survey.unitFactor)
  for i in 0..<survey.records:
    var s = initSpsPoint(pkSource)
    (s.line, s.point) = (1.0, survey.firstPoint + i.float64)
    (s.easting, s.northing) = (1000.0 + 50.0 * i.float64, 1000.0)
    sources.points.add s
    var x = initSpsRelation()
    (x.fieldRecord, x.srcLine, x.srcPoint) = (10 + i.int64, s.line, s.point)
    (x.fromChannel, x.toChannel, x.channelIncrement) = (1'i64, Channels.int64, 1)
    (x.rcvLine, x.fromReceiver, x.toReceiver) = (1.0, 1.0, Channels.float64)
    relations.relations.add x
  for i in 0..<Channels:
    var r = initSpsPoint(pkReceiver)
    (r.line, r.point) = (1.0, 1.0 + i.float64)
    (r.easting, r.northing) = (1025.0 + 25.0 * i.float64, 1000.0)
    receivers.points.add r
  doAssert not sources.writeSps(paths[1]).hasErrors
  doAssert not receivers.writeSps(paths[2]).hasErrors
  doAssert not relations.writeSps(paths[3]).hasErrors

proc writeRecords(path: string; survey: Survey; measurementSystem: int16; stations: bool;
    change: Change; auxRecord = -1) =
  ## Writes the survey's records with right headers, in metres, but for what `change` does.
  ## `stations` writes line and point; without it a header has the source point alone.
  var writer = openSeismicWriter(path, SegyOutputOptions(measurementSystem: measurementSystem,
    stationHeader: stations))
  for record in 0..<survey.records:
    if record == auxRecord:
      var aux = initTraceKeys()
      (aux.record, aux.channel, aux.intervalUs) = (10.0 + record.float64, -1.0, 2000.0)
      writer.writeTrace(aux, newSeq[float32](200))
    for i in 0..<Channels:
      var k = stationKeys(1000.0 + 50.0 * record.float64, 1025.0 + 25.0 * i.float64, 0, 0, 2)
      (k.srcY, k.rcvY) = (1000.0, 1000.0)
      (k.record, k.channel) = (10.0 + record.float64, 1.0 + i.float64)
      (k.srcLine, k.srcPoint) = (1.0, survey.firstPoint + record.float64)
      (k.rcvLine, k.rcvPoint) = (1.0, 1.0 + i.float64)
      var x = newSeq[float32](200)
      for j in 0..<x.len: x[j] = if j mod 2 == 0: 0.01'f32 else: -0.01'f32
      x.addOnset(2, 80, 30)
      change(k, x)
      writer.writeTrace(k, x)
  doAssert not writer.close().hasErrors

const
  HeaderPositions = "Header positions: not checked: lineqc does not compare them (24 traces carry one; " &
    "docs/guide/qc.md, Comparing station positions)"
  CleanReport = """
warning unsupportedRevision [<input>/test.sps]: no SPS revision in H00; read as 2.1 from the column layout (set SpsOptions.revision to choose)
warning unsupportedRevision [<input>/test.rps]: no SPS revision in H00; read as 2.1 from the column layout (set SpsOptions.revision to choose)
warning unsupportedRevision [<input>/test.xps]: no SPS revision in H00; read as 2.1 from the column layout (set SpsOptions.revision to choose)
XPS 10 (by FFID 10, traces by channel): 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed
  first breaks confident=6 line-chosen=0 moved=0 verdict=lvNoDoubt SNR=31.72 dB rows=6
XPS 11 (by FFID 11, traces by channel): 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed
  first breaks confident=6 line-chosen=0 moved=0 verdict=lvNoDoubt SNR=31.72 dB rows=6
XPS 12 (by FFID 12, traces by channel): 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed
  first breaks confident=6 line-chosen=0 moved=0 verdict=lvNoDoubt SNR=31.72 dB rows=6
XPS 13 (by FFID 13, traces by channel): 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed
  first breaks confident=6 line-chosen=0 moved=0 verdict=lvNoDoubt SNR=31.72 dB rows=6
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
First breaks confident=24 line-chosen=0 moved=0
  Confidence is not accuracy: the default picker runs without a guide here. Check picks by eye; SNR and the worst records rest on them.
non-finite traces=0
dead traces=0
constant traces=0
clipped traces=0
spiky traces=0
dc offset traces=0
weak traces=0
noisy traces=0
""" & HeaderPositions & """

Fold planned=24 live=24 differing bins=0 outside=0/0 no position=0/0 grid=1x12 along/across=12.500000000000/25.000000000000 azimuth=90.000000000000 origin=(1012.500000000000, 1000.000000000000) Metres
Worst records by measurable SNR
  record 10 SNR=31.72 dB
  record 11 SNR=31.72 dB
  record 12 SNR=31.72 dB
  record 13 SNR=31.72 dB
"""
  PlantedReport = """
XPS 10 (by FFID 10, traces by station): 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 7: 6 live, 0 dead, 1 aux, 0 failed
  record 10 channel 2 {dead}
  first breaks confident=5 line-chosen=0 moved=0 verdict=lvNoDoubt SNR=31.72 dB rows=5
Records=1 matched=1 traces=7 present=6 expected-in-matched=6 unknown negative-channel auxiliary=1
Header source points unlike the survey's, joined by record and channel: 1 of 1 records
  WRONG SOURCE POINT record 10: header 77, survey 100
Station joins by stations=5
Station joins via the source=0
Station joins via the receiver=0
Station joins by record number=1
Station joins ambiguous=0
Station joins conflicting=0
Station joins unmatched=0
First breaks confident=5 line-chosen=0 moved=0
  Confidence is not accuracy: the default picker runs without a guide here. Check picks by eye; SNR and the worst records rest on them.
non-finite traces=0
dead traces=1
constant traces=0
clipped traces=0
spiky traces=0
dc offset traces=0
weak traces=0
noisy traces=0
Worst records by measurable SNR
  record 10 SNR=31.72 dB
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

  proc inFeet(k: var TraceKeys; x: var seq[float32]) =
    k.srcX /= MetresPerFoot
    k.srcY /= MetresPerFoot
    k.rcvX /= MetresPerFoot
    k.rcvY /= MetresPerFoot

  proc reportOf(survey = Survey(); recorded = Survey(); change: Change = noChange;
      stations = false; auxRecord = -1; measurementSystem = 1'i16;
      name = "clean_survey"): string =
    writeSurvey(paths, survey)
    writeRecords(paths[0], recorded, measurementSystem, stations, change, auxRecord)
    doAssert run(paths) == 0, name & ": " & readFile(errors)
    doAssert readFile(errors) == "", name & ": unexpected stderr"
    for line in readFile(report).splitLines:
      if line.len > 0 and not line.startsWith("Elapsed "):
        result.add line.replace(dir & $DirSep, "<input>/") & "\n"

  const
    RecordSummary = "Records=4 matched=4 traces=24 present=24 expected-in-matched=24"
    PointSummary = "Header source points unlike the survey's, joined by record and channel: "
    Pick = "  first breaks confident=6 line-chosen=0 moved=0 verdict=lvNoDoubt SNR=31.72 dB rows=6\n"
    RecordCounts = ": 6 expected, 6 present (6 live), 0 missing in 0 ranges, 0 unlisted, " &
      "0 duplicated; traces 6: 6 live, 0 dead, 0 aux, 0 failed\n"
    FoldCounts = "Fold planned=24 live=24 differing bins=0 outside=0/0 no position=0/0"
    UnchangedSnr = " SNR=31.72 dB\n"
    One = Survey(records: 1)

  block clean_survey:
    checkReport(reportOf(), CleanReport, "clean_survey")

  block each_fault_alone:
    block missing_record:
      let expected = CleanReport.multiReplace([
        ("XPS 13 (by FFID 13, traces by channel)" & RecordCounts & Pick, ""),
        (RecordSummary, "Records=3 matched=3 traces=18 present=18 expected-in-matched=18"),
        ("Missing records: 0 of 4\n", "Missing records: 1 of 4\n  13\n"),
        (PointSummary & "0 of 4", PointSummary & "0 of 3"),
        ("Station joins by record number=24", "Station joins by record number=18"),
        ("First breaks confident=24", "First breaks confident=18"),
        (HeaderPositions, HeaderPositions.replace("24 traces", "18 traces")),
        (FoldCounts, """Bin 1/7 planned=3 live=2 delta=1
Bin 1/8 planned=3 live=2 delta=1
Bin 1/9 planned=2 live=1 delta=1
Bin 1/10 planned=2 live=1 delta=1
Bin 1/11 planned=1 live=0 delta=1
Bin 1/12 planned=1 live=0 delta=1
Fold planned=24 live=18 differing bins=6 outside=0/0 no position=0/0"""),
        ("  record 13" & UnchangedSnr, "")])
      checkReport(reportOf(recorded = Survey(records: 3)), expected, "missing_record")

    block dead_trace:
      proc dead(k: var TraceKeys; x: var seq[float32]) =
        if k.record == 11 and k.channel == 2: x = newSeq[float32](x.len)
      let record = "XPS 11 (by FFID 11, traces by channel)" & RecordCounts
      let expected = CleanReport.multiReplace([
        (record & Pick, record & "  record 11 channel 2 {dead}\n" &
          Pick.multiReplace([("confident=6", "confident=5"), ("rows=6", "rows=5")])),
        ("First breaks confident=24", "First breaks confident=23"),
        ("dead traces=0", "dead traces=1"),
        (FoldCounts, "Bin 1/4 planned=2 live=1 delta=1\n" &
          "Fold planned=24 live=23 differing bins=1 outside=0/0 no position=0/0")])
      checkReport(reportOf(change = dead), expected, "dead_trace")
      proc deadRecord(k: var TraceKeys; x: var seq[float32]) =
        if k.record == 12: x = newSeq[float32](x.len)
      doAssert "no SNR (no live trace or no usable pick): records 12\n" in
        reportOf(change = deadRecord), "the dead record was left out of the worst records"

    block wrong_source_point:
      proc wrong(k: var TraceKeys; x: var seq[float32]) =
        if k.record == 11: k.srcPoint = 102
      let expected = CleanReport.replace(PointSummary & "0 of 4 records\n",
        PointSummary & "1 of 4 records\n  WRONG SOURCE POINT record 11: header 102, survey 101\n")
      checkReport(reportOf(change = wrong), expected, "wrong_source_point without line")
      let withLine = expected.replace("traces by channel", "traces by station").multiReplace([
        ("XPS 11 (by FFID 11, traces by station)",
          "XPS 11 (by FFID 11, traces by station); X source 1/101 differs from header 1/102"),
        ("Station joins by stations=0", "Station joins by stations=18"),
        ("Station joins by record number=24", "Station joins by record number=6")])
      checkReport(reportOf(change = wrong, stations = true), withLine,
        "wrong_source_point with line")
      proc wholePoint(k: var TraceKeys; x: var seq[float32]) = k.srcPoint += 0.5
      let halfPoints = Survey(firstPoint: 99.5)
      doAssert PointSummary & "0 of 4 records\n" in
        reportOf(halfPoints, halfPoints, wholePoint), "a rounded half point was called wrong"

    block every_source_point_differs:
      proc wrong(k: var TraceKeys; x: var seq[float32]) = k.srcPoint -= 60
      let expected = CleanReport.replace(PointSummary & "0 of 4 records", PointSummary &
        "4 of 4 records, all of them, as in record 10: header 40, survey 100")
      checkReport(reportOf(change = wrong), expected, "every_source_point_differs")

    block auxiliary_without_code:
      let record = "XPS 10 (by FFID 10, traces by channel)" & RecordCounts
      let expected = CleanReport.multiReplace([
        (record, record.replace("traces 6: 6 live, 0 dead, 0 aux",
            "traces 7: 6 live, 0 dead, 1 aux")),
        ("traces=24 present=24", "traces=25 present=24"),
        ("negative-channel auxiliary=0", "negative-channel auxiliary=1")])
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
        ("  record 11" & UnchangedSnr, ""),
        ("  record 13" & UnchangedSnr, "  record 13" & UnchangedSnr & "  record 21" &
            UnchangedSnr)])
      checkReport(reportOf(change = renumbered), expected, "unlisted_record without station")
      let byStation = reportOf(change = renumbered, stations = true)
      doAssert "XPS 11 (by source 1/101, traces by station); FFID 21 differs" in byStation and
        "Missing records: 0 of 4\n" in byStation, "unlisted_record: source fallback was lost"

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
    # Same inputs as 70baf0a's planted_faults fixture.
    proc planted(k: var TraceKeys; x: var seq[float32]) =
      if k.channel == 1: (k.srcLine, k.srcPoint) = (NaN, 77.0)
      if k.channel == 2: x = newSeq[float32](x.len)
      (k.srcX, k.srcY) = (k.srcX + 20, k.srcY - 10)
      (k.rcvX, k.rcvY) = (k.rcvX + 20, k.rcvY - 10)
      if k.channel == 3: k.rcvX += 12
      inFeet(k, x)
    let text = reportOf(Survey(records: 2), One, planted, stations = true, auxRecord = 0,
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
