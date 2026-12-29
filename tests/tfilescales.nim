## A file's own scale headers: `fileScalesInto` and `scaleReport`
## on synthetic SEG-D Rev 2 and Rev 3, SEG-Y and SEG-2 files written with
## parseSEG; a prefetch chunk calibrated from its file's factors; SEG-Y
## written with `segyUnitOverrides` read back as physical; the cost of a
## Rev 3 column.
## The SEG-Y conflict cases were seen to fail with the physical value unit
## winning unchecked, with every stated constant but 1 in the same unit taken
## as a contradiction, and with each condition of the check removed alone.
## The NaN transduction unit cases were seen to fail under UBSan with
## `-fsanitize=float-cast-overflow` once the NaN check was removed: `int` of a
## NaN is undefined, and a plain build gives the same answer by luck.
## The constant cases were seen to fail with the power of ten taken alone
## (`mantissa * pow(10, exponent)`): for exponents below -308 the power is
## subnormal and the constant loses digits (1.5e-9 relative at 2e-306).
## The header value cases with an exponent were seen to fail with the zeros
## before it kept (`1.000000e-05`, not `1e-05`).
## The outcome tests fail with each outcome arm replaced on its own. The
## absent/text test fails with the report's interpretation omitted from its key.
## A SEG-2 STACK without a stated DESCALING_FACTOR (none, 0, or only spaces)
## fails when that STACK is named in `unused`. A blank DESCALING_FACTOR or
## STACK fails when only spaces count as text. A SEG-Y value unit of V or mV
## fails when a V or mV constant of another size replaces it and the value
## unit is left out of `unused`. A SEG-2 factor -1 with STACK 4 fails when
## STACK is named in `unused` only for usable factors. A SEG-Y value unit mV
## beside a 2 mV constant fails when the disagreement check is skipped for
## mV beside mV.

import std/[assertions, importutils, math, monotimes, options, os, random, strutils, times]
import parseSEG, processSEG
import processSEG/filescales {.all.}
import utils/calibfiles

proc main*() =
  privateAccess(filescales.ScaleReading)

  func closeTo(a, b: float64, rel = 1e-6): bool = abs(a - b) <= rel * max(abs(a), abs(b))

  func sameScale(a, b: FileScale): bool =
    cast[uint64](a.descale) == cast[uint64](b.descale) and
      cast[uint64](a.sensitivity) == cast[uint64](b.sensitivity) and
      a.unit == b.unit and a.physical == b.physical

  proc scalesOf(f: SeismicFile): seq[FileScale] =
    result = newSeq[FileScale](f.len)
    f.fileScalesInto(0 ..< f.len, result)

  block segd_rev2:
    writeRev2()
    var f = openSeismic(rev2Path(), keys = true)
    doAssert f.len == 6
    let s = scalesOf(f)
    doAssert closeTo(s[0].descale, 1e-3) # MP 0: 1 mV
    for t in 1 .. 3: doAssert closeTo(s[t].descale, pow(2.0, -10) * 1e-3)
    for t in 4 .. 5: doAssert closeTo(s[t].descale, pow(2.0, 3.5) * 1e-3)
    for t in 0 .. 5: doAssert s[t].sensitivity.isNaN and s[t].unit == auRecorded and not s[t].physical
    # A view that reorders and repeats traces: each row gets its own trace's scale.
    let order = @[5, 1, 1, 0]
    var picked = newSeq[FileScale](order.len)
    f.fileScalesInto(f.rowsOf(order), picked)
    for i, t in order: doAssert picked[i].descale == s[t].descale, $i
    let rep = f.scaleReport()
    doAssert rep.len == 3, $rep.len
    doAssert rep[1].first == 1 and rep[1].count == 3 and rep[1].channelSet == 1
    doAssert ("cs.mpFactor", -10.0) in rep[1].fields and ("ext1.sensorType", 2.0) in rep[1].fields
    doAssert ("gh1.formatCode", 8058.0) in rep[1].fields
    let line = $rep[1]
    doAssert line.startsWith("3 traces from 1, channel set 1: gh1.formatCode = 8058"), line
    doAssert "cs.mpFactor = -10" in line and "→ 9.76563e-07 V/count, no sensitivity" in line, line
    f.close()

  block segd_rev1:
    let path = getTempDir() / "processseg_scale_rev1.sgd"
    writeRev2(path)
    # The Rev 1 and Rev 2 fixture share their MP and trace layouts.
    var bytes = readFile(path)
    bytes[SegdBlockSize + 10] = '\x01' # GH2 byte 11, major revision
    writeFile(path, bytes)
    var f = openSeismic(path, keys = true)
    doAssert f.index.segdRecords[0].revision.major == 1
    let g = f.scaleReport(0..0)[0]
    doAssert g.outcome == soVolts and g.unused.len == 0 and g.scale.descale == 1e-3
    f.close()
    removeFile(path)

  block segd_rev3:
    writeRev3()
    var f = openSeismic(rev3Path(), keys = true)
    doAssert f.len == 5
    let s = scalesOf(f)
    doAssert s[0].descale.isNaN # DSM 0: unknown, not 1
    for t in 1 .. 2:
      doAssert closeTo(s[t].descale, 1.5e-7) # 1.5e-4 mV
      doAssert closeTo(s[t].sensitivity, 20) and s[t].unit == auVelocity # 20 mV per mm/s
    doAssert closeTo(s[3].descale, 2e-7) and closeTo(s[3].sensitivity, 2e-4)
    doAssert s[3].unit == auPressure # the channel set's unit
    doAssert closeTo(s[4].descale, 2e-7) and s[4].sensitivity.isNaN # STY 0
    doAssert s[4].unit == auPressure and s[0].unit == auRecorded # the unit without a sensitivity
    doAssert $s[4] == "2e-07 V/count, no sensitivity (the headers name Pa)", $s[4]
    let rep = f.scaleReport()
    doAssert rep.len == 4, $rep.len
    doAssert rep[0].outcome == soNothing and rep[0].unused.len == 0
    doAssert rep[1].outcome == soSensitivity and rep[1].unused.len == 0
    doAssert rep[2].outcome == soSensitivity and rep[2].unused.len == 0
    doAssert rep[3].outcome == soVolts and rep[3].unused.len == 0
    doAssert rep[1].count == 2 and ("sensorInfo.sensorSensitivity", 20.0) in rep[1].fields
    doAssert ("ext1.physicalUnit", 3.0) in rep[1].fields
    doAssert ("cs.physicalUnit", 18.0) in rep[2].fields and rep[2].first == 3
    doAssert ("sensorInfo.sensorSensitivity", 0.0) in rep[3].fields
    # Calibrated from the file alone, through a prefetch chunk and its meta.
    var p = newPrefetcher[float64](f, 0 ..< f.len, chunkTraces = 8, uniform = false)
    var c: PrefetchChunk[float64]
    var scales: seq[FileScale]
    var seen = 0
    let plan = initCalibrationPlan(initCalibration())
    while p.next(c):
      scales.setLen(c.rows.len)
      f.fileScalesInto(c.rows, scales)
      let meta = chunkMeta(c, dtMs = 1, scales = scales)
      var rc = newSeq[RowCalibration](meta.len)
      let sum = plan.resolveInto(meta, rc)
      doAssert sum.converted == 3 and sum.unresolved == 1 and sum.kept == 1, $sum
      plan.calibrate(c.samples, meta)
      for r in 0 ..< meta.len:
        let t = c.rows.traceOf(r)
        let v = c.samples[r, 10]
        case t
        of 0: doAssert v == rowValue(0) # auxiliary, no descale: kept
        of 1, 2: doAssert closeTo(v, rowValue(t) * 1.5e-7 / 20)
        of 3: doAssert closeTo(v, rowValue(t) * 2e-7 / 2e-4)
        else: doAssert v.isNaN # no sensitivity anywhere
        inc seen
    p.close()
    doAssert seen == 5
    # A rule fills the hydrophone without one; where the file has one, a
    # different rule value is a conflict, and the rule wins (fallback order).
    let meta = chunkMeta(f, 0 ..< f.len, dtMs = 1, scales = s)
    let rules = initCalibrationPlan(initCalibration([CalibrationRule(match: RuleMatch(
        sensorType: 1),
      sensitivity: sensitivity(25, suVPerBar))]))
    var rc = newSeq[RowCalibration](f.len)
    let sum = rules.resolveInto(meta, rc)
    doAssert rc[4].status == csConverted and rc[4].sensitivityFrom == fsRule and not rc[4].conflict
    doAssert rc[3].sensitivityFrom == fsRule and rc[3].conflict and sum.conflicts == 1
    doAssert rc[1].sensitivityFrom == fsFile and rc[1].descaleFrom == fsFile
    f.close()

  block segd_rev3_outcomes:
    const
      dsmField = "cs.descaleMultiplier"
      csUnit = "cs.physicalUnit"
      extUnit = "ext1.physicalUnit"
      styField = "sensorInfo.sensorSensitivity"
    let path = getTempDir() / "processseg_scale_rev3.sgd"
    writeRev3(path)
    var f = openSeismic(path, keys = true)
    let ext = int(f.traceEntry(1).offset) + SegdTraceHeaderSize
    f.close()
    let original = readFile(path)
    # GH1–3, first CSD (three blocks), then this trace's CSD. DSM starts at byte 17.
    let cs = 6 * SegdBlockSize
    let sty = ext + SegdBlockSize + 8 # Sensor Info byte 9
    let cases = [
      ("\x00\x00\x00\x00", 3, 3, "\x41\xa0\x00\x00", soNoVolts, newSeq[string]()),
      ("\xbf\x80\x00\x00", 0, 0, "\x00\x00\x00\x00", soUnusable, @[dsmField]),
      ("\x7f\x80\x00\x00", 0, 0, "\x00\x00\x00\x00", soUnusable, @[dsmField]),
      ("\x7f\xc0\x00\x00", 0, 0, "\x00\x00\x00\x00", soNothing, @[]),
      ("\x3f\x80\x00\x00", 18, 3, "\x41\xa0\x00\x00", soSensitivity, @[csUnit]),
      ("\x3f\x80\x00\x00", 18, 0x99, "\x41\xa0\x00\x00", soVolts,
        @[csUnit, extUnit, styField]),
      ("\x3f\x80\x00\x00", 0x0f, 0, "\x41\xa0\x00\x00", soVolts, @[csUnit, styField]),
      ("\x3f\x80\x00\x00", 3, 3, "\xc1\xa0\x00\x00", soVolts, @[styField]),
      ("\x3f\x80\x00\x00", 3, 3, "\x7f\x80\x00\x00", soVolts, @[styField]),
      ("\x3f\x80\x00\x00", 3, 3, "\x7f\xc0\x00\x00", soVolts, @[])]
    for (dsm, channelUnit, traceUnit, sensitivity, outcome, unused) in cases:
      var bytes = original
      bytes[cs + 16 .. cs + 19] = dsm
      bytes[cs + 61] = char(channelUnit)
      bytes[ext + 30] = char(traceUnit)
      bytes[sty .. sty + 3] = sensitivity
      writeFile(path, bytes)
      f = openSeismic(path, keys = true)
      let g = f.scaleReport(1..1)[0]
      doAssert g.outcome == outcome and g.unused == unused, $outcome & ": " & $g
      doAssert sameScale(g.scale, scalesOf(f)[1])
      f.close()
    removeFile(path)

  block segd_rev3_newton:
    # SEG-D Rev 3 physical unit 0x07 is the newton: a ground-force channel set
    # so marked is force, its STY in mV/N (before: unknown, the STY dropped).
    let path = getTempDir() / "processseg_cal_rev3_newton.sgd"
    writeRev3(path, lastUnit = 0x07)
    var f = openSeismic(path, keys = true)
    let s = scalesOf(f)
    doAssert s[3].unit == auForce and closeTo(s[3].sensitivity, 2e-4), $s[3] # 0.2 mV/N
    doAssert s[4].unit == auForce and s[4].sensitivity.isNaN
    doAssert s[1].unit == auVelocity # the geophones are unchanged
    f.close()
    removeFile(path)

  block segy:
    writeSegy()
    var f = openSeismic(segyPath(), keys = true)
    doAssert f.len == segyCases.len
    let s = scalesOf(f)
    let unknown = initFileScale()
    let legacy = [
      unknown,
      FileScale(descale: pow(2.0, -20), sensitivity: NaN, unit: auRecorded),
      FileScale(descale: pow(2.0, -10) * 1e-3, sensitivity: NaN, unit: auRecorded),
      FileScale(descale: pow(2.0, -10), sensitivity: 1.0 / 50, unit: auVelocity),
      FileScale(descale: 0.125, sensitivity: NaN, unit: auPressure, physical: true),
      FileScale(descale: 1, sensitivity: 1.0 / 0.002, unit: auPressure),
      unknown,
      FileScale(descale: 0.5, sensitivity: NaN, unit: auVelocity, physical: true)]
    for i, expected in legacy:
      doAssert sameScale(s[i], expected), "SEG-Y legacy trace " & $i & ": " & $s[i]
    let rep = f.scaleReport()
    doAssert rep.len == segyCases.len
    doAssert ("trace.transductionMantissa", 5.0) in rep[3].fields
    doAssert ("trace.instrumentGainConstant", 0.0) in rep[3].fields
    doAssert $rep[4] == "1 trace from 4: trace.traceWeightingFactor = 3, trace.traceValueUnit = 1, " &
      "trace.transductionMantissa = 0, trace.transductionExponent = 0, " &
      "trace.transductionUnits = 0, trace.gainType = 0, trace.instrumentGainConstant = 0, " &
      "trace.instrumentInitialGain = 0 → 0.125 Pa/count (physical)", $rep[4]
    let part = f.scaleReport(2 .. 3)
    doAssert part.len == 2 and part[0].first == 2
    f.close()

  block segy_outcomes:
    const
      weighting = "trace.traceWeightingFactor"
      valueUnit = "trace.traceValueUnit"
      constant = "trace.transductionMantissa"
    let cases = [
      (SegyCase(), soNothing, newSeq[string]()),
      (SegyCase(valueUnit: 5), soUnusable, @[valueUnit]),
      (SegyCase(n: 2000, valueUnit: 2), soUnusable, @[weighting]),
      (SegyCase(n: -2000, valueUnit: 1), soUnusable, @[weighting]),
      (SegyCase(n: 10, valueUnit: 5), soUnusable, @[weighting, valueUnit]),
      (SegyCase(mantissa: 1024), soUnusable, @[constant]),
      (SegyCase(valueUnit: 6, mantissa: 2, units: 7), soContradiction, @[valueUnit, constant]),
      (SegyCase(valueUnit: 2), soVolts, @[]),
      (SegyCase(n: -3), soVolts, @[]),
      (SegyCase(valueUnit: 2, mantissa: -50, units: 6), soVolts, @[constant]),
      (SegyCase(valueUnit: 2, mantissa: 1, exponent: -320, units: 6), soVolts, @[constant]),
      (SegyCase(valueUnit: 2, mantissa: 50, units: 6), soSensitivity, @[]),
      (SegyCase(valueUnit: 1, n: 3), soPhysical, @[]),
      (SegyCase(valueUnit: 6, mantissa: 20, units: 2), soPhysical, @[constant]),
      (SegyCase(valueUnit: 6, mantissa: 1, units: 6), soPhysical, @[]),
      (SegyCase(valueUnit: 6, n: 3, mantissa: 2, units: 7), soContradiction,
        @[weighting, valueUnit, constant]),
      (SegyCase(mantissa: 5, exponent: -1, units: 6), soPhysical, @[]),
      (SegyCase(n: 2000, mantissa: 5, exponent: -1, units: 2), soUnusable, @[weighting, constant]),
      (SegyCase(valueUnit: 2, n: 1, mantissa: 4, units: 2), soVolts, @[valueUnit]),
      (SegyCase(valueUnit: 3, mantissa: 1, units: 2), soVolts, @[valueUnit]),
      (SegyCase(valueUnit: 3, mantissa: 1, exponent: -3, units: 2), soVolts, @[]),
      (SegyCase(valueUnit: 2, mantissa: 1, units: 3), soVolts, @[valueUnit]),
      (SegyCase(valueUnit: 2, mantissa: 1, units: 2), soVolts, @[]),
      (SegyCase(valueUnit: 3, mantissa: 2, units: 3), soVolts, @[valueUnit])]
    let path = getTempDir() / "processseg_scale_outcomes.sgy"
    for revision in [SegyRevision(major: 0), SegyRevision(major: 2)]:
      var w = openSeismicWriter(path, SegyOutputOptions(revision: revision))
      var k = initTraceKeys()
      k.intervalUs = 2000
      k.t0Ms = 0
      for (h, _, _) in cases:
        w.writeTrace(k, [1'f32, -1], [headerOverride(weighting, h.n),
          headerOverride(valueUnit, h.valueUnit), headerOverride(constant, h.mantissa),
          headerOverride("trace.transductionExponent", h.exponent),
          headerOverride("trace.transductionUnits", h.units)])
      doAssert w.close().len == 0
      var f = openSeismic(path, keys = true)
      let scales = scalesOf(f)
      let report = f.scaleReport()
      doAssert report.len == cases.len
      for i, (h, outcome, unused) in cases:
        let one = f.scaleReport(int(i) .. int(i))
        doAssert one.len == 1 and one[0].first == i
        doAssert report[i].outcome == outcome and one[0].outcome == outcome, $outcome & ": " & $h
        doAssert report[i].unused == unused and one[0].unused == unused,
          $h & ": unused " & $one[0].unused & ", expected " & $unused
        doAssert sameScale(one[0].scale, scales[i])
      doAssert report[7].scale.descale == 1
      doAssert report[18].scale.descale == 2 # N and the constant: 2^-1 * 4 V
      doAssert report[19].scale.descale == 1 # mV replaced by 1 V
      doAssert report[20].scale.descale == 1e-3 # mV beside 0.001 V
      doAssert report[21].scale.descale == 1e-3 # V replaced by 1 mV
      doAssert report[22].scale.descale == 1 # V beside 1 V
      f.close()
      removeFile(path)

  block segy_transduction:
    type ScaleCase = object
      header: SegyCase
      unit: AmplitudeUnit # auRecorded: the headers contradict each other

    let cases = [
      # Another physical quantity.
      ScaleCase(header: SegyCase(valueUnit: 6, mantissa: 2, units: 7), unit: auRecorded),
      ScaleCase(header: SegyCase(valueUnit: 1, mantissa: 1, units: 6), unit: auRecorded),
      ScaleCase(header: SegyCase(valueUnit: 7, mantissa: 1, units: 8), unit: auRecorded),
      ScaleCase(header: SegyCase(n: 4, valueUnit: 8, mantissa: -3, units: 1), unit: auRecorded),
      # The same unit: only a constant of 1 agrees.
      ScaleCase(header: SegyCase(valueUnit: 6, mantissa: 2, units: 6), unit: auRecorded),
      ScaleCase(header: SegyCase(valueUnit: 8, mantissa: -1, units: 8), unit: auRecorded),
      ScaleCase(header: SegyCase(n: 1, valueUnit: 6, mantissa: 10, exponent: -1, units: 6),
        unit: auVelocity),
      # Zero, or too large for a float64.
      ScaleCase(header: SegyCase(n: 3, valueUnit: 1, units: 7), unit: auPressure),
      ScaleCase(header: SegyCase(valueUnit: 8, mantissa: 1, exponent: 400, units: 7),
        unit: auForce),
      # To volts or millivolts: the sensor's sensitivity.
      ScaleCase(header: SegyCase(valueUnit: 7, mantissa: 20, units: 2), unit: auAcceleration),
      ScaleCase(header: SegyCase(n: 2, valueUnit: 6, mantissa: 20, units: 3), unit: auVelocity),
      # Unknown, "other", A, m, W, and codes outside the table.
      ScaleCase(header: SegyCase(valueUnit: 7, mantissa: 2), unit: auAcceleration),
      ScaleCase(header: SegyCase(valueUnit: 8, mantissa: 2, units: -1), unit: auForce),
      ScaleCase(header: SegyCase(valueUnit: 7, mantissa: 2, units: 4), unit: auAcceleration),
      ScaleCase(header: SegyCase(valueUnit: 6, mantissa: 2, units: 5), unit: auVelocity),
      ScaleCase(header: SegyCase(valueUnit: 1, mantissa: 2, units: 9), unit: auPressure),
      ScaleCase(header: SegyCase(valueUnit: 7, mantissa: 2, units: -2), unit: auAcceleration),
      ScaleCase(header: SegyCase(valueUnit: 7, mantissa: 2, units: 10), unit: auAcceleration),
      ScaleCase(header: SegyCase(valueUnit: 7, mantissa: 2, units: 300), unit: auAcceleration)]

    var expected: array[cases.len, FileScale]
    var failures: seq[string] = @[]
    for i, entry in cases:
      let h = entry.header
      expected[i] = if entry.unit == auRecorded: initFileScale()
        else: FileScale(descale: pow(2.0, -float64(h.n)), sensitivity: NaN,
          unit: entry.unit, physical: true)
      let scale = filescales.segyScale(float64(h.n), float64(h.valueUnit), float64(h.mantissa),
        float64(h.exponent), float64(h.units)).scale
      if not sameScale(scale, expected[i]):
        failures.add "segyScale " & $h & " gave " & $scale

    let velocity = FileScale(descale: 1, sensitivity: NaN, unit: auVelocity, physical: true)
    if not sameScale(filescales.segyScale(0, 6, NaN, 0, 7).scale, velocity):
      failures.add "segyScale treated a NaN constant as stated"
    if not sameScale(filescales.segyScale(0, 6, 2, 0, NaN).scale, velocity):
      failures.add "segyScale treated a missing transduction unit as stated"
    # A NaN transduction unit names no quantity: it is the unknown code -1, in every branch.
    for vu in [0, 2, 3, 6, 7, 8]:
      for mantissa in [2.0, -3.0]:
        let unknown = filescales.segyScale(0, float64(vu), mantissa, 0, -1).scale
        let missing = filescales.segyScale(0, float64(vu), mantissa, 0, NaN).scale
        if not sameScale(missing, unknown):
          failures.add "segyScale value unit " & $vu & ", constant " & $mantissa &
            ": a NaN transduction unit gave " & $missing & ", not " & $unknown

    let path = getTempDir() / "processseg_cal_transduction.sgy"
    for revision in [SegyRevision(major: 1), SegyRevision(major: 2, minor: 1)]:
      var w = openSeismicWriter(path, SegyOutputOptions(revision: revision))
      var k = initTraceKeys()
      k.intervalUs = 2000
      k.t0Ms = 0
      for entry in cases:
        let h = entry.header
        w.writeTrace(k, [1'f32, -1'f32], [headerOverride("trace.traceWeightingFactor", h.n),
          headerOverride("trace.traceValueUnit", h.valueUnit),
          headerOverride("trace.transductionMantissa", h.mantissa),
          headerOverride("trace.transductionExponent", h.exponent),
          headerOverride("trace.transductionUnits", h.units)])
      let log = w.close()
      doAssert log.len == 0, $log[0]
      var f = openSeismic(path, keys = true)
      let order = [6, 0, 9, 0]
      var picked: array[order.len, FileScale]
      f.fileScalesInto(order, picked)
      for i, trace in order:
        if not sameScale(picked[i], expected[trace]):
          failures.add "fileScalesInto list trace " & $trace & " gave " & $picked[i]
      f.fileScalesInto(f.rowsOf(order), picked)
      for i, trace in order:
        if not sameScale(picked[i], expected[trace]):
          failures.add "fileScalesInto rows trace " & $trace & " gave " & $picked[i]
      let scales = scalesOf(f)
      let report = f.scaleReport()
      doAssert scales.len == cases.len and report.len == cases.len
      for i, scale in scales:
        if not sameScale(scale, expected[i]):
          failures.add "fileScalesInto range trace " & $i & " gave " & $scale
        let g = report[i]
        if not sameScale(g.scale, expected[i]):
          failures.add "scaleReport trace " & $i & " gave " & $g.scale
        const reason = "trace value unit contradicts the transduction constant"
        let conflict = cases[i].unit == auRecorded
        if g.reason != (if conflict: reason else: ""):
          failures.add "scaleReport trace " & $i & " reason is \"" & g.reason & "\""
        if (reason in $g) != conflict:
          failures.add "scaleReport trace " & $i & " text is " & $g
      f.close()
      removeFile(path)
    doAssert failures.len == 0, failures.join("\n")

  block segy_constant:
    # mantissa · 10^exponent keeps today's bits for ordinary exponents, and is
    # within two ulps of the decimal value where the power of ten alone is
    # subnormal (today it loses digits there).
    var failures: seq[string] = @[]
    func descaleOf(mantissa, exponent: float64): float64 =
      # A volts trace with a transduction to volts: its descale is the constant.
      filescales.segyScale(0, 2, mantissa, exponent, 2).scale.descale

    for e in -30 .. 30:
      for m in [1.0, 3.0, 1000.0, 123456789.0, 2147483647.0]:
        let want = m * pow(10.0, float64(e))
        if cast[uint64](descaleOf(m, float64(e))) != cast[uint64](want):
          failures.add "constant " & $m & " e" & $e & " changed its bits"
    for e in [-308, -309, -310, -312, -315, -317]:
      for m in [1.0, 123456789.0, 2000000000.0]:
        let want = parseFloat($m & "e" & $e)
        if want.classify == fcNormal:
          let got = descaleOf(m, float64(e))
          # Positive floats order as their bit patterns: the difference is in ulps.
          if abs(cast[int64](got) - cast[int64](want)) > 2:
            failures.add "constant " & $m & "e" & $e & " gave " & $got & ", not " & $want
    if descaleOf(1, 400) != 1: failures.add "a constant past float64 is not usable"
    doAssert failures.len == 0, failures.join("\n")

  block segy_transduction_resolved:
    # Through a calibration: a constant to volts beside m/s² keeps 1 m/s² per
    # count, a conflict only against a rule; contradicting headers give no
    # factor, so the row is unresolved, or a rule's.
    let path = getTempDir() / "processseg_cal_resolved.sgy"
    var w = openSeismicWriter(path, SegyOutputOptions())
    var k = initTraceKeys()
    k.intervalUs = 2000
    k.t0Ms = 0
    k.status = tsLive
    for (constant, units) in [(20, 2), (20, 6)]:
      w.writeTrace(k, [1'f32, -1'f32], [headerOverride("trace.traceValueUnit", 7),
        headerOverride("trace.transductionMantissa", constant),
        headerOverride("trace.transductionUnits", units)])
    let log = w.close()
    doAssert log.len == 0, $log[0]
    var f = openSeismic(path, keys = true)
    let scales = scalesOf(f)
    let meta = chunkMeta(f, 0 ..< f.len, scales = scales)
    var rc = newSeq[RowCalibration](f.len)
    let bare = initCalibrationPlan(initCalibration()).resolveInto(meta, rc)
    doAssert rc[0].status == csConverted and rc[0].factor == 1 and rc[0].unit == auAcceleration
    doAssert rc[0].sensitivityFrom == fsFile and not rc[0].conflict
    doAssert rc[1].status == csUnresolved and rc[1].factor.isNaN
    doAssert bare.converted == 1 and bare.unresolved == 1 and bare.conflicts == 0, $bare
    let rule = CalibrationRule(descale: descale(1, duMicroVPerCount),
      sensitivity: sensitivity(20, suVPerMPerS))
    let ruled = initCalibrationPlan(initCalibration([rule])).resolveInto(meta, rc)
    doAssert rc[0].factor == 1 and rc[0].unit == auAcceleration and rc[0].conflict
    doAssert closeTo(rc[1].factor, 1e-6 / 20) and rc[1].unit == auVelocity
    doAssert rc[1].sensitivityFrom == fsRule and ruled.conflicts == 1, $ruled
    f.close()
    removeFile(path)

  block segy_random_headers:
    # Against the reading of 0.20.0, bit for bit: the two kinds of
    # contradiction are the only differences.
    func quantity(code: int): AmplitudeUnit =
      case code
      of 1: auPressure
      of 6: auVelocity
      of 7: auAcceleration
      of 8: auForce
      else: auRecorded

    func usable(x: float64): bool = x > 0 and x < Inf

    func scale0200(n, valueUnit, mantissa, exponent, units: float64): FileScale =
      # `segyScale` of 0.20.0.
      result = initFileScale()
      let base = pow(2.0, -n)
      let q = quantity(int(valueUnit))
      if q != auRecorded:
        result = FileScale(descale: base, sensitivity: NaN, unit: q, physical: true)
      else:
        let volts = case int(valueUnit)
          of 2: 1.0
          of 3: 1e-3
          of 0: (if n != 0: 1.0 else: NaN)
          else: NaN
        if not volts.isNaN: result.descale = base * volts
        let c = mantissa * pow(10.0, exponent)
        if c.usable:
          let tu = int(units)
          let tq = quantity(tu)
          if tq != auRecorded:
            if volts.isNaN:
              (result.descale, result.unit, result.physical) = (base * c, tq, true)
            else:
              (result.sensitivity, result.unit) = (volts / c, tq)
          elif tu in [2, 3]:
            result.descale = base * c * (if tu == 2: 1.0 else: 1e-3)

    var r = initRand(20)
    proc unitCode(r: var Rand): int =
      if r.rand(9) == 0: r.rand(-32768 .. 32767) else: r.rand(-2 .. 11)
    let path = getTempDir() / "processseg_random_scales.sgy"
    var w = openSeismicWriter(path, SegyOutputOptions())
    var k = initTraceKeys()
    k.intervalUs = 2000
    k.t0Ms = 0
    var expected: seq[tuple[header: SegyCase, scale: FileScale, reason: string]] = @[]
    const conflict = "trace value unit contradicts the transduction constant"
    var otherUnit, otherConstant, same = 0
    for i in 0 ..< 200_000:
      let n = (if r.rand(1) == 0: 0 else: r.rand(-40 .. 40))
      let valueUnit = r.unitCode
      let units = (if r.rand(3) == 0: valueUnit else: r.unitCode)
      var mantissa, exponent = 0
      case r.rand(4)
      of 0: discard
      of 1: # 1, written with any mantissa that can
        exponent = -r.rand(9)
        mantissa = 10 ^ (-exponent)
      of 2: # beyond a float64, either way
        mantissa = r.rand(-9 .. 9)
        exponent = r.sample([-32768, -400, 400, 32767])
      of 3:
        mantissa = r.rand(-3 .. 3)
        exponent = r.rand(-1 .. 1)
      else:
        mantissa = r.rand(int(int32.low) .. int(int32.high))
        exponent = r.rand(-12 .. 12)
      let stated = mantissa != 0 and abs(exponent) < 400 and
        quantity(valueUnit) != auRecorded and quantity(units) != auRecorded
      let isOne = exponent in -9 .. 0 and mantissa == 10 ^ (-exponent)
      let got = filescales.segyScale(float64(n), float64(valueUnit), float64(mantissa),
        float64(exponent), float64(units))
      let header = SegyCase(n: n, valueUnit: valueUnit, mantissa: mantissa,
        exponent: exponent, units: units)
      let contradicts = stated and (units != valueUnit or not isOne)
      var old = initFileScale()
      if contradicts:
        if units != valueUnit: inc otherUnit
        else: inc otherConstant
        doAssert sameScale(got.scale, old) and got.reason == conflict, $header
      else:
        inc same
        old = scale0200(float64(n), float64(valueUnit), float64(mantissa),
          float64(exponent), float64(units))
        doAssert sameScale(got.scale, old) and got.reason.len == 0, $header & ": " & $got
      if i < 512:
        expected.add (header, old, (if contradicts: conflict else: ""))
        w.writeTrace(k, [1'f32, -1], [headerOverride("trace.traceWeightingFactor", n),
          headerOverride("trace.traceValueUnit", valueUnit),
          headerOverride("trace.transductionMantissa", mantissa),
          headerOverride("trace.transductionExponent", exponent),
          headerOverride("trace.transductionUnits", units)])
    doAssert otherUnit > 1000 and otherConstant > 1000 and same > 100_000,
      $(otherUnit, otherConstant, same)

    doAssert w.close().len == 0
    var f = openSeismic(path, keys = true)
    let scales = scalesOf(f)
    for i, (h, old, reason) in expected:
      doAssert sameScale(scales[i], old), $h
      let g = f.scaleReport(i..i)[0]
      doAssert sameScale(g.scale, old) and g.reason == reason, $h
      let line = "1 trace from " & $i & ": trace.traceWeightingFactor = " & $h.n &
        ", trace.traceValueUnit = " & $h.valueUnit & ", trace.transductionMantissa = " &
        filescales.headerValueText(float64(h.mantissa), false) &
        ", trace.transductionExponent = " & $h.exponent & ", trace.transductionUnits = " &
        $h.units & ", trace.gainType = 0, trace.instrumentGainConstant = 0, " &
        "trace.instrumentInitialGain = 0 → " & $old &
        (if reason.len > 0: " (" & reason & ")" else: "")
      doAssert $g == line, $g
    f.close()
    removeFile(path)

  block seg2:
    writeSeg2()
    var f = openSeismic(seg2Path(), keys = true)
    let s = scalesOf(f)
    doAssert closeTo(s[0].descale, 0.25e-3) and s[1].descale.isNaN and closeTo(s[2].descale, 1e-6)
    let rep = f.scaleReport()
    doAssert rep.len == 3 and ("trace.STACK", 2.0) in rep[0].fields
    doAssert rep[1].fields[0][1].isNaN # no DESCALING_FACTOR
    f.close()

  block seg2_outcomes:
    let path = getTempDir() / "processseg_scale_outcomes.seg2"
    var fdb = initSeg2File(boLittle)
    let cases = [
      ("", "", soNothing, newSeq[string]()),
      ("0.5 mV", "", soUnusable, @["trace.DESCALING_FACTOR"]),
      ("0", "", soNothing, @[]),
      ("-1", "", soUnusable, @["trace.DESCALING_FACTOR"]),
      ("Inf", "", soUnusable, @["trace.DESCALING_FACTOR"]),
      ("0.5", "0", soVolts, @["trace.STACK"]),
      ("0.5", "-4", soVolts, @["trace.STACK"]),
      ("0.5", "4 shots", soVolts, @["trace.STACK"]),
      ("0.5", "4", soVolts, @[]),
      ("NaN", "NaN", soNothing, @[]),
      ("", "4", soNothing, @[]),
      ("0", "8", soNothing, @[]),
      ("", "1", soNothing, @[]),
      ("", "8", soNothing, @[]),
      ("", "4 shots", soNothing, @[]),
      ("   ", "", soNothing, @[]),
      ("0.5", "   ", soVolts, @[]),
      ("  ", "8", soNothing, @[]),
      ("-1", "4", soUnusable, @["trace.DESCALING_FACTOR", "trace.STACK"])]
    fdb.traceCount = uint16(cases.len)
    var w = openSeg2Writer(path, fdb)
    for (factor, stack, _, _) in cases:
      var t = Seg2Trace(formatCode: 4)
      t["SAMPLE_INTERVAL"] = "0.001"
      if factor.len > 0: t["DESCALING_FACTOR"] = factor
      if stack.len > 0: t["STACK"] = stack
      w.writeTrace(t, [1'f32, -1])
    w.close()
    doAssert w.log.len == 0
    var f = openSeismic(path, keys = true)
    let absentAndText = f.scaleReport(0..1)
    doAssert absentAndText.len == 2, "absent and text DESCALING_FACTOR form two groups"
    for g in absentAndText: doAssert g.fields[0][1].isNaN
    let scales = scalesOf(f)
    for i, (factor, stack, outcome, unused) in cases:
      let g = f.scaleReport(int(i)..int(i))[0]
      doAssert g.outcome == outcome and g.unused == unused,
        $(factor, stack) & " gave " & $g.outcome & " " & $g.unused &
        ", expected " & $outcome & " " & $unused
      doAssert sameScale(g.scale, scales[i])
    for i in 5..7: doAssert scales[i].descale == 0.5e-3
    doAssert scales[8].descale == 0.125e-3
    doAssert scales[16].descale == 0.5e-3 # blank STACK counts as 1
    let blankFactor = f.findTraceField(15, "trace.DESCALING_FACTOR")
    doAssert blankFactor.isSome and blankFactor.get.kind == fvText and
      blankFactor.get.text.strip.len == 0
    let blankStack = f.findTraceField(16, "trace.STACK")
    doAssert blankStack.isSome and blankStack.get.kind == fvText and
      blankStack.get.text.strip.len == 0
    f.close()
    removeFile(path)

  block write_physical_and_read_back:
    # m/s samples written with their unit: read back as physical, so the
    # calibration of the copy leaves them as they are, whatever a rule says.
    let path = segyPath().replace(".sgy", "_out.sgy")
    var w = openSeismicWriter(path, SegyOutputOptions())
    var k = initTraceKeys()
    k.intervalUs = 2000
    k.t0Ms = 0
    k.status = tsLive
    k.sensorType = 2
    let v = @[1.5e-6'f32, -2e-6, 3e-7, 0]
    for u in [auVelocity, auPressure, auVolt, auForce]:
      w.writeTrace(k, v, segyUnitOverrides(u))
    doAssert w.close().len == 0
    var f = openSeismic(path, keys = true)
    let s = scalesOf(f)
    doAssert s[0].physical and s[0].unit == auVelocity and s[0].descale == 1
    doAssert s[1].physical and s[1].unit == auPressure
    doAssert not s[2].physical and s[2].descale == 1 and s[2].sensitivity.isNaN # volts
    doAssert s[3].physical and s[3].unit == auForce and s[3].descale == 1 # newtons
    var x = f.readTraces(0 ..< f.len, float32)
    let meta = chunkMeta(f, 0 ..< f.len, scales = s)
    let plan = initCalibrationPlan(initCalibration([CalibrationRule(
      descale: descale(1, duMicroVPerCount), sensitivity: sensitivity(20, suVPerMPerS))]))
    var rc = newSeq[RowCalibration](f.len)
    discard plan.resolveInto(meta, rc)
    doAssert rc[0].factor == 1 and rc[0].unit == auVelocity and rc[0].conflict
    doAssert rc[3].factor == 1 and rc[3].unit == auForce
    # The volts row: the file's descale beats the catch-all rule (a conflict),
    # whose sensitivity then applies.
    doAssert rc[2].unit == auVelocity and rc[2].descaleFrom == fsFile and rc[2].conflict
    plan.calibrate(x, meta)
    doAssert x[0, 0] == 1.5e-6'f32 and x[1, 1] == -2e-6'f32
    doAssert segyUnitOverrides(auRecorded)[0].value.toFloat == 0
    f.close()

  block errors:
    var f = openSeismic(rev2Path(), keys = true)
    var s = newSeq[FileScale](2)
    doAssertRaises(ValueError): f.fileScalesInto(0 ..< 3, s)
    doAssertRaises(ValueError): f.fileScalesInto([0, 99], s)
    doAssertRaises(ValueError): discard f.scaleReport(0 .. 99)
    let empty = f.scaleReport(3 ..< 3)
    doAssert empty.len == 0
    var none: seq[FileScale]
    f.fileScalesInto(3 ..< 3, none)
    f.close()

  block example_files:
    # The SEG-D Rev 3.0 shot of the exampleFiles (skipped when absent): its
    # headers give 1000 mV per count (DSM) and name m/s, without Sensor Info.
    let shot = currentSourcePath().parentDir / ".." / "exampleFiles" / "00000151_12900_11300.sgd"
    if fileExists(shot):
      var f = openSeismic(shot, keys = true)
      let rep = f.scaleReport()
      doAssert rep.len == 4 and rep[3].count == 3954 and rep[3].channelSet == 3
      doAssert ("cs.descaleMultiplier", 1000.0) in rep[3].fields
      doAssert ("ext1.physicalUnit", 4.0) in rep[3].fields
      for (name, v) in rep[3].fields:
        if name == "sensorInfo.sensorSensitivity": doAssert v.isNaN # no Sensor Info block
      var s = newSeq[FileScale](f.len)
      let t0 = getMonoTime()
      f.fileScalesInto(0 ..< f.len, s)
      let ms = float64(inMicroseconds(getMonoTime() - t0)) / 1000
      doAssert s[3].descale == 1 and s[3].sensitivity.isNaN and s[3].unit == auVelocity
      let meta = chunkMeta(f, 0 ..< f.len, scales = s)
      var rc = newSeq[RowCalibration](f.len)
      let geo = initCalibrationPlan(initCalibration([CalibrationRule(
        sensitivity: sensitivity(22.5, suVPerMPerS))]))
      let sg = geo.resolveInto(meta, rc)
      doAssert sg.units[auVelocity] == 3954 and sg.units[auVolt] == 3 and sg.mismatches == 0, $sg
      let hyd = initCalibrationPlan(initCalibration([CalibrationRule(
        sensitivity: sensitivity(20, suVPerBar))]))
      let sh = hyd.resolveInto(meta, rc)
      doAssert sh.mismatches == 3954, $sh # the headers name m/s
      echo "  example shot: ", sg, "; fileScalesInto ", formatFloat(ms, ffDecimal, 1), " ms for ",
        f.len, " traces"
      f.close()
    let sweep = currentSourcePath().parentDir / ".." / "exampleFiles" / "Sweep0.sgy"
    if fileExists(sweep):
      # A transduction mantissa of 1024 with no units, no value unit, N = 0: unknown.
      var f = openSeismic(sweep, keys = true)
      var s = newSeq[FileScale](f.len)
      f.fileScalesInto(0 ..< f.len, s)
      doAssert s[0].descale.isNaN and s[0].sensitivity.isNaN
      f.close()

  block scale_group_text:
    # The header values of `$ ScaleGroup` read back as the same number: a
    # float32 field as its float32, every other value as its float64.
    func valueText(v: float64, name: string): string =
      let g = ScaleGroup(count: 1, channelSet: -1, fields: @[(name, v)], scale: initFileScale())
      let text = $g
      let first = text.find(" = ") + 3
      result = text[first ..< text.find(" → ", first)]

    var failures: seq[string] = @[]
    const float64Name = "trace.DESCALING_FACTOR"
    const float32Name = "cs.descaleMultiplier"
    for v in [1.2345678, 1.2345679, 12345678.0, 9.5367431640625e-07, 0.1, 10.0, -10.0,
        1e7, 1.0 / 3.0, pow(2.0, -30.0), Inf, -Inf]:
      let text = valueText(v, float64Name)
      if parseFloat(text) != v: failures.add "float64 " & $v & " printed as " & text
    for v in [1.2345678'f32, 1.2345679'f32, 12345678'f32, 0.1'f32, 10'f32, 1e-3'f32, 3e38'f32]:
      let text = valueText(float64(v), float32Name)
      if float32(parseFloat(text)) != v: failures.add "float32 " & $v & " printed as " & text
    if valueText(1.2345678, float64Name) != "1.2345678":
      failures.add "1.2345678 printed as " & valueText(1.2345678, float64Name)
    if valueText(float64(1.2345678'f32), float32Name) != "1.2345678":
      failures.add "a float32 1.2345678 printed as " &
        valueText(float64(1.2345678'f32), float32Name)
    if valueText(12345678.0, float64Name) != "12345678":
      failures.add "12345678 printed as " & valueText(12345678.0, float64Name)
    if valueText(10.0, float64Name) != "10" or valueText(-10.0, float64Name) != "-10":
      failures.add "whole numbers no longer print as before"
    # A whole number that seven digits tell apart prints as before, in either kind;
    # the zeros at the end of a fraction before an exponent go, in either kind.
    for name in [float64Name, float32Name]:
      for (v, want) in [(1e7, "1e+07"), (1e10, "1e+10"), (1e-5, "1e-05"), (2.5e-7, "2.5e-07")]:
        if valueText(v, name) != want:
          failures.add name & " " & $v & " printed as " & valueText(v, name)
    for (v, want) in [(1e-5'f32, "1e-05"), (2.5e-7'f32, "2.5e-07")]:
      if valueText(float64(v), float32Name) != want:
        failures.add "a float32 " & $v & " printed as " & valueText(float64(v), float32Name)
    if valueText(NaN, float64Name) != "none":
      failures.add "NaN printed as " & valueText(NaN, float64Name)
    doAssert failures.len == 0, failures.join("\n")

  block cost_of_a_rev3_column:
    # The Sensor Info block is read through parseSEG's header listing: measure
    # it on a record of 2000 geophones.
    let path = rev3Path().replace(".sgd", "_big.sgd")
    writeRev3(path, geophones = 2000)
    var f = openSeismic(path, keys = true)
    var s = newSeq[FileScale](f.len)
    let t0 = getMonoTime()
    f.fileScalesInto(0 ..< f.len, s)
    let us = float64(inMicroseconds(getMonoTime() - t0)) / float64(f.len)
    doAssert closeTo(s[1000].sensitivity, 20)
    echo "  fileScalesInto, SEG-D Rev 3 with Sensor Info: ", formatFloat(us, ffDecimal, 2),
      " µs per trace (", f.len, " traces)"
    f.close()

when isMainModule: main()
