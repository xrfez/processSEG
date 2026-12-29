## Exercises lineqc on synthetic SEG-Y and SPS files without a download.
## Each planted fault was seen to go unreported, or a good station to be accused, with its
## check in examples/lineqc.nim taken out: the missing-record and amplitude lines, the station
## residual, the auxiliary rule, `positionUnitMismatch`, the most-stations-disagree rule, the
## angle rule, the source-point comparison and its rounding, the all-records rule, the join by
## record number, and the records without an SNR.
## Removing input validation also fails the usage, empty-XPS and partial-SEG-Y assertions.

import std/[assertions, os, strutils, tempfiles]
import parseSEG, processSEG
import ../examples/lineqc
import utils/synth

const
  Channels = 6 # With the source, 6 of 7 stations agree when one is shifted: over the 80% needed.
  MetresPerFoot = 0.3048

type
  Survey = object
    ## Records 10, 11, ... shot at points `firstPoint`, `firstPoint + 1`, ...
    records = 2     # The grid needs two source points on a line.
    firstPoint = 100.0
    unit = "Metres" ## H20, or "" for a survey that states none.

  Change = proc (k: var TraceKeys; x: var seq[float32]) ## Plants a fault in one trace.

proc writeSurvey(paths: openArray[string]; survey: Survey) =
  var sources, receivers, relations: SpsFile
  if survey.unit.len > 0:
    sources.headers.add SpsHeader(code: "20", description: "Map grid units", data: survey.unit)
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
    change: Change) =
  ## Writes the survey's records with right headers, in metres, but for what `change` does.
  ## `stations` writes line and point; without it a header has the source point alone.
  var writer = openSeismicWriter(path, SegyOutputOptions(measurementSystem: measurementSystem,
    stationHeader: stations))
  for record in 0..<survey.records:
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

  proc reportOf(survey: Survey; measurementSystem: int16; change: Change;
      stations = false): string =
    writeSurvey(paths, survey)
    writeRecords(paths[0], survey, measurementSystem, stations, change)
    doAssert run(paths) == 0, readFile(errors)
    result = readFile(report)

  proc unchanged(k: var TraceKeys; x: var seq[float32]) = discard

  proc inFeet(k: var TraceKeys; x: var seq[float32]) =
    for v in [addr k.srcX, addr k.srcY, addr k.rcvX, addr k.rcvY]: v[] /= MetresPerFoot

  block planted_faults:
    # Only record 10 was recorded. Positions are in feet with a common datum shift.
    writeSurvey(paths, Survey())
    writeRecords(paths[0], Survey(records: 1), 2, true) do (k: var TraceKeys; x: var seq[float32]):
      if k.channel == 1: (k.srcLine, k.srcPoint) = (NaN, 77.0)
      if k.channel == 2: x = newSeq[float32](x.len)
      (k.srcX, k.srcY) = (k.srcX + 20, k.srcY - 10)
      (k.rcvX, k.rcvY) = (k.rcvX + 20, k.rcvY - 10)
      if k.channel == 3: k.rcvX += 12
      inFeet(k, x)
    doAssert run(paths) == 0, readFile(errors)
    let text = readFile(report)
    doAssert "Missing records: @[11]" in text, "XPS-only record 11 was not reported"
    doAssert "record 10 channel 2 {dead}" in text, "sample-dead channel 2 was not reported"
    doAssert "Header positions: feet; survey: metres" in text, "stated units were not reported"
    doAssert "shift=(20.00, -10.00) m stations=7" in text, "feet or common shift were mishandled"
    doAssert "record 10 channel 3 (receiver 1/3) shifted station residual=12.00 m" in text,
      "shifted channel 3 was not reported"
    doAssert text.count("shifted station residual=") == 1,
      "common shift was flagged as a station fault"
    doAssert "Fold planned=12 live=5" in text, "fold should omit the dead and missing traces"
    doAssert "unknown negative-channel auxiliary=1" in text,
      "unknown auxiliary was not counted"
    doAssert "traces 7: 6 live, 0 dead, 1 aux" in text, "unknown auxiliary was taken as seismic"
    doAssert "WRONG SOURCE POINT record 10: header 77, survey 100" in text,
      "point-only conflict was not reported"
    doAssert "Station joins conflicting=0" in text, "wrong source point stopped the join"
    doAssert "Confidence is not accuracy" in text, "the picks were given without their limit"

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

  block feet_under_a_metre_flag:
    let text = reportOf(Survey(), 1, inFeet)
    doAssert text.count("FEET/METRES MIX-UP") == 1, "feet under a metre flag were not named once"
    doAssert "3.2808 times the survey's at 8 of 8 stations" in text, "mix-up lacks its evidence"
    doAssert "shifted station" notin text, "a unit mix-up accused good stations"

  block unstated_units:
    proc shifted(k: var TraceKeys; x: var seq[float32]) =
      if k.channel == 3: k.rcvX += 12
    var text = reportOf(Survey(unit: ""), 1, shifted)
    doAssert "survey: unit not stated (metres assumed, as the other file states)" in text,
      "the survey's assumed unit was not named"
    doAssert text.count("(receiver 1/3) shifted station residual=12.00 m") == 1 and
      text.count("shifted station") == 1, "positions without a survey unit were not compared"
    text = reportOf(Survey(unit: "Feet"), 0, shifted)
    doAssert "Header positions: unit not stated (feet assumed, as the other file states)" in text,
      "the headers' assumed unit was not named"
    doAssert "origin=" in text and text.count(") feet\n") == 1, "the grid lacks the survey's unit"
    text = reportOf(Survey(unit: ""), 0, unchanged)
    doAssert "survey: unit not stated (metres assumed, neither file states one)" in text,
      "metres were assumed without a word"
    doAssert "shift=(0.00, 0.00) m stations=8" in text and "shifted station" notin text,
      "equal positions without units were not compared"

  block positions_that_fit_nowhere:
    let text = reportOf(Survey(), 1) do (k: var TraceKeys; x: var seq[float32]):
      k.rcvX += 40 * k.channel * k.channel
    doAssert "stations disagree: check the map projection" in text, "disagreement went unreported"
    doAssert "shifted station" notin text, "stations were accused without a common position"

  block positions_as_angles:
    discard reportOf(Survey(), 1, unchanged)
    var bytes = readFile(paths[0])
    let traces = Survey().records * (Channels + 1)
    let stride = 2 * 240 + 200 * 4 # Rev 2.1 trace header, its extension, 200 float32 samples.
    for i in 1..traces: bytes[bytes.len - i * stride + 89] = '\2' # Bytes 89-90: arc seconds.
    writeFile(paths[0], bytes)
    doAssert run(paths) == 0, readFile(errors)
    doAssert "Header positions: none to compare" in readFile(report), "angles were taken as lengths"

  block record_numbers_the_survey_lacks:
    proc renumbered(k: var TraceKeys; x: var seq[float32]) =
      k.record += 10
      (k.srcX, k.srcY, k.rcvX, k.rcvY) = (NaN, NaN, NaN, NaN)
    var text = reportOf(Survey(), 1, renumbered, stations = true)
    doAssert "XPS 10 (by source 1/100" in text and "Missing records: @[]" in text,
      "a renumbered record was not found by its source station"
    doAssert "Header positions: none to compare" in text, "absent positions were compared"
    text = reportOf(Survey(), 1, renumbered)
    doAssert "0 of 0 records\n" in text, "a source point was judged without an X record"

  block one_wrong_source_point_and_a_dead_record:
    proc faults(k: var TraceKeys; x: var seq[float32]) =
      if k.record == 11: k.srcPoint = 102
      if k.record == 12: x = newSeq[float32](x.len)
    for stations in [false, true]:
      let text = reportOf(Survey(records: 4), 1, faults, stations)
      doAssert "1 of 4 records\n" in text and text.count("WRONG SOURCE POINT") == 1 and
        "WRONG SOURCE POINT record 11: header 102, survey 101" in text,
        "the one wrong source point was not named with both numbers"
      doAssert "XPS 11 (by FFID 11" in text and "Missing records: @[]" in text,
        "a wrong source point took the record to another X record"
      doAssert "Station joins conflicting=0" in text and
        "Fold planned=24 live=18 differing" in text,
        "the wrong source point was not joined by record and channel"
      doAssert "no SNR (no live trace or no usable pick): records 12\n" in text,
        "the dead record was left out of the worst records"

  block every_source_point_differs:
    var text = reportOf(Survey(records: 3), 1) do (k: var TraceKeys; x: var seq[float32]):
      k.srcPoint -= 60
    doAssert "3 of 3 records, all of them, as in record 10: header 40, survey 100" in text and
      "WRONG SOURCE POINT" notin text, "another point numbering was not said in one line"
    # A whole-number header field cannot hold a half point.
    text = reportOf(Survey(records: 3, firstPoint: 99.5), 1) do (k: var TraceKeys;
        x: var seq[float32]):
      k.srcPoint = k.srcPoint + 0.5
    doAssert "0 of 3 records\n" in text, "a rounded half point was called wrong"

when isMainModule: main()
