## Exercises lineqc on synthetic SEG-Y and SPS files without a download.
## Suppress missing-record and amplitude output, or disable the station-residual,
## auxiliary and point-only checks, to see the corresponding assertions fail.
## Removing input validation also fails the usage, empty-XPS and partial-SEG-Y assertions.

import std/[assertions, os, strutils, tempfiles]
import parseSEG, processSEG
import ../examples/lineqc
import utils/synth

proc main*() =
  let scratch = currentSourcePath().parentDir.parentDir / ".scratch"
  createDir(scratch)
  let dir = createTempDir("lineqc input-", "", scratch)
  defer: removeDir(dir)
  let paths = [dir / "test.sgy", dir / "test.sps", dir / "test.rps", dir / "test.xps"]
  let units = SpsHeader(code: "20", description: "Map grid units", data: "Metres")
  var sources = SpsFile(headers: @[units])
  var receivers, relations: SpsFile
  for i in 0..1:
    var s = initSpsPoint(pkSource)
    (s.line, s.point, s.easting, s.northing) = (1.0, 100.0 + i.float64, 1000.0 + 50.0 * i.float64,
      1000.0)
    sources.points.add s
    var x = initSpsRelation()
    (x.fieldRecord, x.srcLine, x.srcPoint) = (10 + i.int64, s.line, s.point)
    (x.fromChannel, x.toChannel, x.channelIncrement) = (1'i64, 4'i64, 1)
    (x.rcvLine, x.fromReceiver, x.toReceiver) = (1.0, 1.0, 4.0)
    relations.relations.add x
  for i in 0..3:
    var r = initSpsPoint(pkReceiver)
    (r.line, r.point, r.easting, r.northing) = (1.0, 1.0 + i.float64,
      1025.0 + 25.0 * i.float64, 1000.0)
    receivers.points.add r
  doAssert not sources.writeSps(paths[1]).hasErrors
  doAssert not receivers.writeSps(paths[2]).hasErrors
  doAssert not relations.writeSps(paths[3]).hasErrors

  # Only record 10 was recorded. Positions are in feet with a common datum shift.
  var writer = openSeismicWriter(paths[0], SegyOutputOptions(measurementSystem: 2,
    stationHeader: true))
  let gather = shotGather[float32](1000, [25.0, 50, 75, 100], 200, 2, record = 10)
  var aux = initTraceKeys()
  (aux.record, aux.channel, aux.intervalUs) = (10.0, -1.0, 2000.0)
  writer.writeTrace(aux, newSeq[float32](200))
  for i, key in gather.keys:
    var k = key
    (k.srcLine, k.srcPoint, k.rcvLine, k.rcvPoint) = (1.0, 100.0, 1.0, 1.0 + i.float64)
    if i == 0: (k.srcLine, k.srcPoint) = (NaN, 77.0)
    (k.srcX, k.srcY) = ((key.srcX + 20) / 0.3048, 990 / 0.3048)
    (k.rcvX, k.rcvY) = ((key.rcvX + 20) / 0.3048, 990 / 0.3048)
    if i == 2: k.rcvX += 12 / 0.3048
    var x = newSeq[float32](200)
    if i != 1:
      for j in 0..<x.len: x[j] = if j mod 2 == 0: 0.01'f32 else: -0.01'f32
      x.addOnset(2, 80, 30)
    writer.writeTrace(k, x)
  doAssert not writer.close().hasErrors

  let report = dir / "stdout"
  let errors = dir / "stderr"
  proc run(args: openArray[string]): int =
    let output = open(report, fmWrite)
    defer: output.close()
    let err = open(errors, fmWrite)
    defer: err.close()
    result = lineqc.run(args, output, err)

  doAssert run(paths) == 0, readFile(errors)
  let text = readFile(report)
  doAssert "Missing records: @[11]" in text, "XPS-only record 11 was not reported"
  doAssert "record 10 channel 2 {dead}" in text, "sample-dead channel 2 was not reported"
  doAssert "shift=(20.00, -10.00) m pairs=8" in text, "feet or common shift were mishandled"
  doAssert "record 10 channel 3 shifted station residual=12.00 m (receiver 1/3)" in text,
    "shifted channel 3 was not reported"
  doAssert text.count("shifted station residual=") == 1,
    "common shift was flagged as a station fault"
  doAssert "Fold planned=8 live=3" in text, "fold should omit the dead and missing traces"
  doAssert "Unknown negative-channel auxiliary=1" in text,
    "unknown auxiliary was counted as seismic"
  doAssert "point-only header conflicts using FFID/channel=1" in text,
    "point-only conflict was not counted"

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
