## Brute stack (batch): a synthetic pre-stack SEG-Y line (split-spread
## shots over topography, signed offsets, header CDPs) stacked with NMO,
## statics and a flow; the fold per bin, the peaks of the reflectors, the
## same bits for 1 to 8 workers and as a stack by hand in file order (also
## onto a longer time axis), a trace subset, a 2D field, progress and
## cancel, errors, and parseSEG's demo files (post-stack SEG-Y reproduced
## exactly, SEG-D and SEG-2 runs). Memory bound arithmetic.
## Broke multi-file stacking by resetting between calls, ignoring polarity
## or shifts, dropping batch metadata on merge, and removing each axis,
## bin and correction check in turn.
## Recorded-axis tests fail with corrections after NMO, or after the flow
## or statics. Conflicting repeats fail the test with the duplicate check removed.
## Lifecycle tests failed without rolling back a first cancelled or refused batch
## and without resetting after finish. The write checks failed with public fields.
## A held stack took the interval of a file whose reader did not open when the
## interval was set before the open; not setting it at all lost it on success.
## Removing batch metadata from `=dup` or bypassing shifts fails their tests.
## The tests of a trace's static fail when it is not applied, has the other
## sign, goes before the whole-sample shift or is a shift apart from the datum
## static, and with each of these removed: the NaN skip, the refusal of an
## infinite static (in ms, in samples), the static or the two NaN in the check of
## repeats, the reset of the statics buffer, and the bound on that buffer's size.
## Reopening the joined record lost its bin. Bypassing the static shift for
## float64 lost the expected sample; a NaN-only check stacked infinite statics.
## The infinite correction checks failed without the position in the message.
## The listed-trace estimate fell below the occupied heap with the old formula.
## The two ways of weathering statics into the stack: with the move to the datum gone from
## `stationStaticMs`, or `weatheringStaticMs` dividing by the refractor's velocity instead
## of the replacement velocity, they miss the values by hand. For a source in a hole the
## first way gives the value by hand and the second is depth * 1000 / vReplacement early.
## `longer_dead_trace` failed when deconvolution held dead traces to the block's length.
## `longer_trace_without_interval` failed without the interval check before the flow.
## The line stack test failed with the mean midpoint request ignored, always on,
## or applied to grid bins. The old calls of `finishBruteStack` failed with
## `meanMidpoints` ahead of `norm`. It did not compile with a template `s` in the
## decode worker, because of the `var s` in utils/callervar.nim.
## Without keyless reads the stored-keys refusal replaced the stack and survey
## advice. The mixed-panel test saw the old regrouping cross a prefetch
## boundary, and failed when the worker stopped splitting mixed intervals.
## Removing the channel-set split merges two panels of the same interval.
## Translating a worker's truncated header read to ValueError loses the cut.
## Losing the failed-row indices when splitting a chunk changes panel gain.
## Synthetic rows without channel-set metadata failed SEG-D calibration parity.
## Renumbering rows at a chunk boundary selects the wrong geophone rule.
## Without the keyless scratch term the memory estimate was too low.
## `keyless_starts_at_once` read twice the bytes with a pass over all headers before the
## stack. It also failed without progress in the search for an interval, with that search
## taking a dead trace's interval, without the worker's interval check or the refusal of a
## selection outside the binning, and with an interval refusal that stops the caller at once.
## With the lowest failed chunk not kept, or any worker's error raised, eight workers name
## a trace other than the first. Sizing by the first trace narrowed `longer_dead_trace`.

# nimtest: separate: bruteStack must first be instantiated in utils/callervar.nim
import std/[assertions, math, options, os, random, sequtils, strutils]
import processSEG
import parseSEG/io/diskio
from parseSEG/model/traceindex import mindex, unsafeCache, unsafeGuard # counters, faults
from parseSEG/private/mapguard import lowerGuardCut
from parseSEG/private/readcache import bytesRead, setBudget
from parseSEG import TraceEntry, SurveyGeometry, addReceiver, addSource, applySurvey
import parseSEG/segy/[samples as segysamples, textheader, binheader,
  traceheader, writer as segywriter]
import utils/[allocs, callervar, demo, synth]

proc main*() =
  const
    dt = 2.0
    ns = 1001
    shots = 10
    t0s = [400.0, 900, 1500]

  let vel = gradientVelocity(1800, 500)

  type Line = object
    path: string
    traces: int
    foldOf: seq[int] # traces per CDP 1 ..
    firstCdp: float64

  proc writeLine(path: string, topo: bool): Line =
    ## Shots every 50 m along x into a split spread of 2 × 12 channels at
    ## 25 m (near offset 12.5 m): CDPs every 12.5 m, numbered from 1. With
    ## `topo`, the stations sit up to ±20 m about the datum of 100 m and the
    ## events carry the elevation static at 2000 m/s.
    var f = SegyFile(byteOrder: boBig, format: some(sfFloat32))
    f.text = initTextHeader(teEbcdic)
    f.binary = SegyBinaryHeader(sampleInterval: uint16(dt * 1000),
      samplesPerTrace: ns, formatCode: 5, measurementSystem: 1, segyMajor: 1,
      fixedLengthTraces: 1)
    let sink = openDiskSink(path)
    result.path = path
    var rng = initRand(17)
    var x = newSeq[float32](ns)
    let rel = splitSpread(12, 25, 12.5)
    var maxCdp = 0
    try:
      var w = openSegyWriter(sink, f, initSegyWriteOptions(f))
      for s in 0..<shots:
        let srcX = 10_000 + 50 * float64(s)
        let srcZ = if topo: 100 + float64(rng.rand(-20..20)) else: 100.0
        for i, r in rel:
          let rcvX = srcX + r
          let rcvZ = if topo: 100 + float64(rng.rand(-20..20)) else: 100.0
          let cdp = int((srcX + r / 2 - 10_006.25 + 300) / 12.5) + 1
          maxCdp = max(maxCdp, cdp)
          if result.foldOf.len < cdp + 1: result.foldOf.setLen(cdp + 1)
          inc result.foldOf[cdp]
          var k = initTraceKeys()
          k.offset = r
          k.srcZ = srcZ
          k.rcvZ = rcvZ
          let shift = elevationShiftMs(k, 100, 2000)
          for j in 0..<ns: x[j] = 0
          for t0 in t0s:
            x.addRicker(dt, hyperbolicMs(t0, vel.vrmsAt(t0), r) + shift, 20)
          var t = SegyTrace(index: result.traces, numSamples: ns,
            sampleInterval: dt * 1000)
          t.header = SegyTraceHeader(traceSeqLine: int32(result.traces + 1),
            traceSeqFile: int32(result.traces + 1), fieldRecord: int32(s + 1),
            traceNumberInField: int32(i + 1), ensembleNumber: int32(cdp),
            traceIdCode: 1, offset: int32(r), receiverElevation: int32(rcvZ),
            sourceSurfaceElevation: int32(srcZ), elevationScalar: 1,
            coordinateScalar: 1, sourceX: int32(srcX), groupX: int32(rcvX),
            coordinateUnits: 1, numSamples: ns, sampleInterval: uint16(dt * 1000))
          t.samples = newSeq[byte](ns * 4)
          encodeSamples(sfFloat32, x, t.samples, boBig)
          w.writeTrace(t)
          inc result.traces
      w.close()
      doAssert w.log.len == 0, $w.log[0]
    finally:
      sink.close()
    result.foldOf.setLen(maxCdp + 1)

  let dir = getTempDir() / "processseg_tbatch"
  createDir(dir)
  let flat = writeLine(dir / "flat.sgy", topo = false)
  let topo = writeLine(dir / "topo.sgy", topo = true)
  # CDP numbers start at 1; the shots cover CDPs 1 .. foldOf.high.
  let cdps = flat.foldOf.len - 1
  let binning = cdpBinning(firstCdp = 1, count = cdps)

  proc peakNear(res: StackResult[float32], bin: int, t0: float64): (float64, float32) =
    let c = int(t0 / dt)
    var best = c - 5
    for j in c - 5 .. c + 5:
      if res.data[bin, j] > res.data[bin, best]: best = j
    (float64(best) * dt, res.data[bin, best])

  block stack_of_a_synthetic_line:
    var f = openSeismic(flat.path, keys = true)
    doAssert f.len == flat.traces
    let opts = initBruteStackOptions(nmo = initNmoParams(siCubic,
        maxStretch = 0.5))
    let res = bruteStack(f, float32, binning, vel, opts)
    doAssert res.data.shape == [cdps, ns] and res.fold.shape == [cdps, ns]
    doAssert res.dtMs == dt and res.startMs == 0
    doAssert res.stacked == flat.traces and res.skipped == 0
    for b in 0..<cdps:
      let want = flat.foldOf[b + 1]
      # Deep, below any stretch mute, every trace of the CDP counts.
      doAssert res.fold[b, int(1500 / dt)] == want, $b
      if want >= 4:
        for t0 in t0s:
          let (t, a) = res.peakNear(b, t0)
          doAssert abs(t - t0) <= dt, $b & " " & $t0 & " " & $t
          doAssert abs(a - 1) <= 0.03, $b & " " & $t0 & " " & $a
    doAssert res.binning.location(0).cdp == 1

  proc impulses(name: string, amplitudes: openArray[float32], width = 16,
      us = 2000): SeismicFile =
    let path = dir / (name & ".sgy")
    var w = openSeismicWriter(path, SegyOutputOptions())
    var x = newSeq[float32](width)
    for a in amplitudes:
      var k = stationKeys(100, 100, 0, 0, float64(us) / 1000)
      k.ensemble = 1
      x[6] = a
      w.writeTrace(k, x)
    doAssert not w.close().isFatal
    result = openSeismic(path, keys = true)

  block recorded_axis_corrections:
    const
      farOffset = 1200.0
      t0 = 400.0
      speed = 2000.0
      lateBy = 11
    let farTime = hyperbolicMs(t0, speed, farOffset)

    proc gather(name: string, delay = 0, reversed = false): SeismicFile =
      let path = dir / (name & ".sgy")
      var w = openSeismicWriter(path, SegyOutputOptions())
      for offset in [0.0, 0.0, farOffset]:
        let eventTime = hyperbolicMs(t0, speed, offset)
        let center = int(eventTime / dt)
        var x = newSeq[float32](ns)
        let shift = if offset == farOffset: delay else: 0
        let sign = if offset == farOffset and reversed: -1.0 else: 1.0
        for j in center - 30 .. center + 30:
          x[j + shift] = float32(sign * ricker(float64(j) * dt - eventTime, 25))
        var k = stationKeys(100, 100 + offset, 100, 100, dt)
        k.ensemble = 1
        w.writeTrace(k, x)
      doAssert not w.close().isFatal
      result = openSeismic(path, keys = true)

    var onTime = gather("on-time")
    var late = gather("late", delay = lateBy)
    var reversed = gather("reversed", reversed = true)
    let bins = cdpBinning(1, 1)
    let velocity = constantVelocity(speed)
    let mute = muteTopOp(tableMute([0.0, farOffset], [0.0, farTime + 3 * dt]))
    let nmo = initNmoParams(maxStretch = 1.0)
    var mismatches: seq[string]
    for (label, f, flow, edit) in [
        ("far-offset NMO", addr late, initPipeline(), TraceCorrection(shiftSamples: lateBy)),
        ("flow mute", addr late, initPipeline([mute]), TraceCorrection(shiftSamples: lateBy)),
        ("static before mute and NMO", addr late, initPipeline([mute]),
          TraceCorrection(staticMs: -lateBy * dt)),
        ("polarity before clip", addr reversed, initPipeline([clipOp(-0.1, 0.6)]),
          TraceCorrection(polarity: -1))]:
      var opts = initBruteStackOptions(flow = flow, nmo = nmo)
      opts.samples = ns + 19
      opts.chunkTraces = 1
      for listed in [false, true]:
        let want = if listed: bruteStack(onTime, float32, [2, 1], bins, velocity, opts)
          else: bruteStack(onTime, float32, 1..2, bins, velocity, opts)
        doAssert want.stacked == 2
        for workers in [1, 8]:
          opts.workers = workers
          var acc: StackAccumulator[float32]
          if listed:
            acc.bruteStackInto(f[], [2, 1], bins, velocity, opts, [edit, TraceCorrection()])
          else:
            acc.bruteStackInto(f[], 1..2, bins, velocity, opts, [TraceCorrection(), edit])
          let got = acc.finishBruteStack(bins)
          var same = got.fold == want.fold and got.stacked == want.stacked
          for j in 0..<opts.samples:
            same = same and cast[uint32](got.data[0, j]) == cast[uint32](want.data[0, j])
          if not same:
            mismatches.add label & " listed=" & $listed & " workers=" & $workers
    doAssert mismatches.len == 0, mismatches.join(", ")
    onTime.close()
    late.close()
    reversed.close()

  block correction_clips_before_statics:
    var f = impulses("clip-shift", [2'f32])
    let bins = cdpBinning(1, 1)
    var opts = initBruteStackOptions()
    opts.samples = 36
    opts.statics = some(datumStatics(-4, 2000)) # 2 samples earlier
    var acc: StackAccumulator[float32]
    # Sample 6 moves to 16, outside the recording, even on a wider stack axis.
    acc.bruteStackInto(f, 0..0, bins, vel, opts, [TraceCorrection(shiftSamples: -10)])
    let res = acc.finishBruteStack(bins)
    doAssert res.stacked == 0 and res.skipped == 1, "shift clips at the recorded end before statics"
    f.close()

  block several_files:
    # Rounding each file separately would lose the small term after cancellation.
    var a = impulses("a", [1'f32, 1e8, 0])
    var b = impulses("b", [-1e8'f32, 3, 0])
    var both = impulses("both", [1'f32, 1e8, 0, -1e8, 3, 0])
    let bins = cdpBinning(1, 1)
    var opts = initBruteStackOptions()
    opts.chunkTraces = 1
    let want = bruteStack(both, float32, bins, vel, opts)
    doAssert want.stacked == 4 and want.skipped == 2 and want.data[0, 6] == 0.75
    for workers in [1, 8]:
      opts.workers = workers
      var acc = initStackAccumulator[float32](1, 16, dt)
      acc.bruteStackInto(a, [0, 1, 2], bins, vel, opts)
      acc.bruteStackInto(b, 0..<b.len, bins, vel, opts)
      let got = acc.finishBruteStack(bins)
      doAssert acc.bins == 0
      doAssert got.fold == want.fold and got.binTraces == want.binTraces, "file folds"
      doAssert got.cmpX == want.cmpX and got.cmpY == want.cmpY
      doAssert got.stacked == want.stacked and got.skipped == want.skipped
      for j in 0..<16:
        doAssert cast[uint32](got.data[0, j]) == cast[uint32](want.data[0, j]), "file sums"
    a.close()
    b.close()
    both.close()

  block batch_metadata:
    static:
      var acc: StackAccumulator[float32]
      doAssert not compiles(block: acc.intervalUs = 1.0), "the header interval must be read-only"
      doAssert not compiles(block: acc.skipped = 1), "the skip count must be read-only"
      doAssert not compiles(block: acc.failed = 1), "the decode failure count must be read-only"
    var f = impulses("metadata", [1'f32, 0, 2], us = 1001)
    f.mindex.entries[2].offset = int64(getFileSize(dir / "metadata.sgy"))
    let bins = cdpBinning(1, 1)
    var acc: StackAccumulator[float32]
    acc.bruteStackInto(f, 0..<f.len, bins, vel)
    proc consume(stack: sink StackAccumulator[float32]) =
      doAssert stack.intervalUs == 1001, "dup lost the header interval"
      doAssert stack.skipped == 1, "dup lost the skip count"
      doAssert stack.failed == 1, "dup lost the decode failure count"
    consume(acc)
    var copy = acc
    copy.merge(acc)
    acc.clear()
    doAssert acc.skipped == 0 and acc.failed == 0 and acc.intervalUs == 0
    acc.merge(copy)
    acc.merge(initStackAccumulator[float32](1, 16, 1.001))
    let res = acc.finishBruteStack(bins)
    doAssert res.intervalUs == 1001, "lost header interval"
    doAssert res.stacked == 2 and res.skipped == 2 and res.failed == 2, "lost batch counts"
    doAssert acc.failed == 0, "finish retained the decode failure count"
    f.close()

  block corrections:
    var f = impulses("twins", [2'f32, -2])
    let bins = cdpBinning(1, 1)
    var opts = initBruteStackOptions(workers = 8)
    opts.chunkTraces = 1
    for sign in [-1, 1]:
      var acc = initStackAccumulator[float32](1, 16, dt)
      acc.bruteStackInto(f, [0, 1], bins, vel, opts,
        [TraceCorrection(), TraceCorrection(polarity: sign)])
      let res = acc.finishBruteStack(bins, fnNone)
      doAssert res.fold[0, 6] == 2
      doAssert res.data[0, 6] == float32(2 - 2 * sign), "twin polarity " & $sign
    # Equal corrections on repeated traces work across chunk boundaries.
    # As in timeShift, +3 moves the impulse from 6 to 3 and -2 from 6 to 8.
    let field = initVelocityField([1.0, 2.0], [vel, vel], dtMs = dt, tMaxMs = 40)
    var acc = initStackAccumulator[float64](1, 16, dt)
    let earlier = TraceCorrection(shiftSamples: 3)
    acc.bruteStackInto(f, [1, 1, 0, 0], bins, field, opts,
      [earlier, earlier, TraceCorrection(shiftSamples: -2), TraceCorrection(shiftSamples: -2)])
    let res = acc.finishBruteStack(bins)
    doAssert res.data[0, 3] == -2 and res.data[0, 8] == 2, "shift by list position"
    doAssert res.fold[0, 3] == 2 and res.fold[0, 8] == 2 and res.fold[0, 6] == 0
    doAssert res.stacked == 4 and res.skipped == 0
    f.close()

  proc spikes(name: string, count: int, us = 2000): SeismicFile =
    ## Zero-offset traces of 100 samples, 1 at sample 50, one per CDP from 1.
    let path = dir / (name & ".sgy")
    var w = openSeismicWriter(path, SegyOutputOptions())
    var x = newSeq[float32](100)
    x[50] = 1
    for i in 0..<count:
      var k = stationKeys(100, 100, 0, 0, float64(us) / 1000)
      k.ensemble = float64(i + 1)
      w.writeTrace(k, x)
    doAssert not w.close().isFatal
    result = openSeismic(path, keys = true)

  block line_stack_positions:
    var f = spikes("line-positions", 3)
    defer: f.close()
    for i, (x, y) in [(102.0, 203.0), (106.0, 209.0), (109.0, 200.0)]:
      f.mindex.keys[i].cmpX = x
      f.mindex.keys[i].cmpY = y
    f.mindex.keys[2].status = tsDead
    let bins = lineBinning(100, 200, 90, 20, 2)
    var acc: StackAccumulator[float32]
    acc.bruteStackInto(f, 0..0, bins, vel)
    acc.bruteStackInto(f, [1, 2], bins, vel)
    var forMeans = acc
    block old_calls_still_compile:
      var a = acc
      var b = acc
      var c = acc
      var d = acc
      discard a.finishBruteStack(bins, fnNone)
      discard finishBruteStack(b, bins, norm = fnNone)
      discard finishBruteStack(acc = c, binning = bins)
      doAssert d.finishBruteStack(bins, fnNone, true).stackKeys(0).cmpX == 104
    let baseline = acc.finishBruteStack(bins)
    doAssert baseline.binTraces == @[2'i32, 0]
    doAssert stackBesideOwnS(f, bins, vel).binTraces == baseline.binTraces
    doAssert baseline.cmpX[0] == 104 and baseline.cmpY[0] == 206
    let stackPath = dir / "line-positions-stack.sgy"
    let legacyPath = dir / "line-positions-legacy.sgy"
    var writer = openSeismicWriter(legacyPath, SegyOutputOptions(traceSorting: 4))
    var samples: array[100, float32]
    for bin in 0..<2:
      var keys = initTraceKeys()
      keys.ensemble = float64(bin + 1)
      keys.cmpX = float64(100 + bin * 20)
      keys.cmpY = 200
      keys.offset = 0
      keys.t0Ms = 0
      keys.intervalUs = 2000
      keys.status = if bin == 0: tsLive else: tsDead
      samples[50] = if bin == 0: 1 else: 0
      writer.writeTrace(keys, samples,
        overrides = [headerOverride("trace.numHorzStacked", if bin == 0: 2'i32 else: 0'i32)])
    doAssert not writer.close().isFatal
    doAssert not writeStack(stackPath, baseline).isFatal
    doAssert readFile(stackPath) == readFile(legacyPath), "default line stack bytes differ"

    let observed = forMeans.finishBruteStack(bins, meanMidpoints = true)
    doAssert observed.data == baseline.data and observed.fold == baseline.fold
    let pos = observed.stackKeys(0)
    doAssert pos.cmpX == 104 and pos.cmpY == 206, "line trace must use its mean midpoint"
    let empty = observed.stackKeys(1)
    doAssert empty.status == tsDead and empty.cmpX.isNaN and empty.cmpY.isNaN
    doAssert not writeStack(stackPath, observed).isFatal
    var roundTrip = openSeismic(stackPath, keys = true)
    let written = roundTrip.traceKeys(0)
    doAssert written.cmpX == 104 and written.cmpY == 206, "SEG-Y must hold the mean midpoint"
    roundTrip.close()

    var opts = initBruteStackOptions()
    opts.meanMidpoints = true
    let field = initVelocityField([1.0, 2.0], [vel, vel], dtMs = dt, tMaxMs = 200)
    for combined in [bruteStack(f, float32, bins, vel, opts),
        bruteStack(f, float32, bins, field, opts), bruteStack(f, float32, [0, 1, 2], bins, vel,
        opts), bruteStack(f, float32, [0, 1, 2], bins, field, opts)]:
      let keys = combined.stackKeys(0)
      doAssert keys.cmpX == 104 and keys.cmpY == 206, "bruteStack lost the position option"
    let grid = gridBinning(100, 200, 90, 20, 20, 1, 2)
    let gridPos = bruteStack(f, float32, grid, vel, opts).stackKeys(0)
    doAssert gridPos.cmpX == 100 and gridPos.cmpY == 200, "grid trace must use its bin centre"

  proc stackWith(f: SeismicFile, bins: Binning, opts: BruteStackOptions, listed: bool,
      edits: openArray[TraceCorrection], T: typedesc[SampleType] = float32): StackResult[T] =
    ## The whole file, as a range or as a list.
    var acc: StackAccumulator[T]
    if listed:
      var list: seq[int]
      for t in 0..<f.len: list.add t
      acc.bruteStackInto(f, list, bins, vel, opts, edits)
    else:
      acc.bruteStackInto(f, 0..<f.len, bins, vel, opts, edits)
    result = acc.finishBruteStack(bins, opts.norm, opts.meanMidpoints)

  proc sameBits(a, b: StackResult[float32]): bool =
    result = a.data.shape == b.data.shape and a.fold == b.fold and
      a.stacked == b.stacked and a.skipped == b.skipped and a.failed == b.failed and
      a.binTraces == b.binTraces and a.intervalUs == b.intervalUs and a.startMs == b.startMs
    if result:
      for i in 0..<a.data.shape[0]:
        for j in 0..<a.data.shape[1]:
          result = result and cast[uint32](a.data[i, j]) == cast[uint32](b.data[i, j])

  proc atSamples[T](res: StackResult[T], bin: int): seq[(int, T)] =
    ## The non-zero samples of a bin.
    for j in 0..<res.data.shape[1]:
      if res.data[bin, j] != 0: result.add (j, res.data[bin, j])

  proc joinedSurvey(T: typedesc[SampleType]) =
    let path = demoDir() / "record.sgd"
    var f = openSeismic(path, keys = true)
    defer: f.close()
    let bins = lineBinning(1250, 2400, 90, 50, 3, maxOffLine = 1)
    let span = 0..<f.len
    let list = toSeq(span)
    proc checkStack(count: int) =
      for workers in [1, 4]:
        let opts = initBruteStackOptions(workers = workers)
        for res in [bruteStack(f, T, bins, vel, opts),
            bruteStack(f, T, span, bins, vel, opts), bruteStack(f, T, list, bins, vel, opts),
            stackWith(f, bins, opts, false, [], T), stackWith(f, bins, opts, true, [], T)]:
          doAssert res.stacked == count, "survey traces: " & $res.stacked & " expected " & $count
          doAssert res.binTraces == @[0'i32, int32(count), 0] and res.skipped == 1 - count
          if count == 1: doAssert res.cmpX[1] == 1300 and res.cmpY[1] == 2400
    checkStack(0)
    var plain = openSeismic(path)
    defer: plain.close()
    var refusal = ""
    try:
      discard bruteStack(plain, T, bins, vel)
    except ValueError as e:
      refusal = e.msg
    doAssert "keys = true" in refusal and "applySurvey" in refusal,
      "missing-header geometry advice: " & refusal
    var survey: SurveyGeometry
    survey.addReceiver(10, 104, 1, 1300, 2400, 50)
    survey.addSource(20, 99.5, 1, 1300, 2400, 40)
    doAssert f.applySurvey(survey) == 1
    checkStack(1)
    doAssertRaises ValueError: discard bruteStack(plain, T, bins, vel)

  joinedSurvey(float32)
  joinedSurvey(float64)

  proc traceStatics(T: typedesc[SampleType]) =
    var f = spikes("trace-statics", 11)
    f.mindex.keys[3].status = tsDead
    f.mindex.keys[8].srcZ = NaN
    f.mindex.keys[9].srcZ = Inf
    f.mindex.keys[10].srcZ = -1.6e305 # a finite datum static that overflows in the sum
    let bins = cdpBinning(1, f.len)
    var edits: seq[TraceCorrection]
    for ms in [3.5, -3.5, 4.0, NaN, NaN, 0.0, 250.0, -1e300, 3.5, 4.0, 1.7976931348623157e308]:
      edits.add TraceCorrection(staticMs: ms)
    let nothing: seq[(int, T)] = @[]
    # The impulse is at sample 50, 100 ms: at 103.5 ms, 0.25 of it at 102 ms
    # and 0.75 at 104 ms.
    let alone = [@[(51, T(0.25)), (52, T(0.75))], @[(48, T(0.75)), (49, T(0.25))],
      @[(52, T(1))], nothing, nothing, @[(50, T(1))], nothing, nothing,
      @[(51, T(0.25)), (52, T(0.75))], @[(52, T(1))], nothing]
    # With a datum static of -1.5 ms, in one shift: 3.5 is one whole sample
    # (two shifts would smear it). The last three traces have non-finite sums.
    let withDatum = [@[(51, T(1))], @[(47, T(0.5)), (48, T(0.5))],
      @[(51, T(0.75)), (52, T(0.25))], nothing, nothing,
      @[(49, T(0.75)), (50, T(0.25))], nothing, nothing, nothing, nothing, nothing]
    var opts = initBruteStackOptions()
    for datum in [false, true]:
      opts.statics = if datum: some(datumStatics(-0.75, 1000)) else: none(DatumStatics)
      let want = if datum: withDatum else: alone
      for listed in [false, true]:
        for workers in [1, 4]:
          for chunkTraces in [1, 2, 256, high(int)]:
            opts.workers = workers
            opts.chunkTraces = chunkTraces
            let label = "datum=" & $datum & " listed=" & $listed & " workers=" &
              $workers & " chunkTraces=" & $chunkTraces
            let res = stackWith(f, bins, opts, listed, edits, T)
            for bin in 0..<want.len:
              doAssert res.atSamples(bin) == want[bin], label & " bin " & $bin & ": " &
                $res.atSamples(bin)
            # The dead trace is not counted.
            doAssert res.skipped == (if datum: 6 else: 4), label & " " & $res.skipped
            doAssert res.stacked == (if datum: 4 else: 6), label & " " & $res.stacked
    # Every selection form skips a non-finite datum even without corrections.
    let span = 0..<f.len
    let list = toSeq(span)
    for workers in [1, 4]:
      opts.workers = workers
      for res in [bruteStack(f, T, bins, vel, opts), bruteStack(f, T, span, bins, vel, opts),
          bruteStack(f, T, list, bins, vel, opts), stackWith(f, bins, opts, false, [], T),
          stackWith(f, bins, opts, true, [], T)]:
        doAssert res.stacked == 7 and res.skipped == 3, "datum only: " & $res.stacked
        doAssert res.atSamples(9) == nothing
    # The interpolation is the one of the options.
    opts = initBruteStackOptions()
    opts.staticsInterp = siCubic
    var cubic = newSeq[T](100)
    cubic[50] = 1
    shiftSamples(cubic, -1.75, siCubic)
    let res = stackWith(f, bins, opts, false, edits, T)
    for j in 0..<100: doAssert res.data[0, j] == cubic[j], "cubic " & $j
    # The whole-sample shift clips at the recorded end first: 50 samples later
    # the impulse is lost, and the static does not bring it back.
    edits[0] = TraceCorrection(shiftSamples: -50, staticMs: -100)
    edits[1] = TraceCorrection(polarity: -1, shiftSamples: 2, staticMs: 3.5)
    let both = stackWith(f, bins, opts = initBruteStackOptions(), false, edits, T)
    doAssert both.atSamples(0) == nothing, "the static went before the shift"
    doAssert both.atSamples(1) == @[(49, T(-0.25)), (50, T(-0.75))]
    f.close()

  traceStatics(float32)
  traceStatics(float64)

  block weathering_two_ways:
    # Weathering of 800 m/s on 2400 m/s, datum 100 m, replacement 2000 m/s: 20 m of
    # weathering is -15 ms, 10 m above the datum -5 ms. The last source is in a 10 m hole
    # with 10 m of weathering below it: -7.5 ms, then -20 ms from 140 m.
    const
      v1 = 800.0
      v2 = 2400.0
      delayPerM = 1000 * sqrt(8.0) / v2
      stations = [ # source elevation, weathering below it and hole depth, the receiver's
        (110.0, 20.0, 0.0, 120.0, 40.0, -60.0), # elevation and weathering, the static in ms
        (100.0, 20.0, 0.0, 80.0, 20.0, -20.0),
        (90.0, 0.0, 0.0, 98.0, 40.0, -24.0),
        (150.0, 10.0, 10.0, 120.0, 20.0, -52.5)]
    let d = datumStatics(datumZ = 100, vReplacement = 2000)
    var f = spikes("weathering", stations.len)
    var withDatum, alone: seq[TraceCorrection]
    for t, (srcZ, srcThick, depth, rcvZ, rcvThick, _) in stations:
      f.mindex.keys[t].srcZ = srcZ
      f.mindex.keys[t].rcvZ = rcvZ
      let srcTerm = srcThick * delayPerM
      let rcvTerm = rcvThick * delayPerM
      withDatum.add TraceCorrection(
        staticMs: stationStaticMs(d, srcTerm, v1, v2, srcZ, depth) +
          stationStaticMs(d, rcvTerm, v1, v2, rcvZ))
      alone.add TraceCorrection(staticMs: weatheringStaticMs(d, srcTerm, v1, v2) +
        weatheringStaticMs(d, rcvTerm, v1, v2))
    proc eventMs(res: StackResult[float32], bin: int): float64 =
      ## The centroid of the bin's samples: the place of a spike shared by neighbours.
      var sum = 0.0
      for (j, x) in res.atSamples(bin):
        result += float64(j) * res.dtMs * float64(x)
        sum += float64(x)
      result /= sum
    let bins = cdpBinning(1, stations.len)
    var opts = initBruteStackOptions()
    for listed in [false, true]:
      opts.statics = none(DatumStatics)
      let one = stackWith(f, bins, opts, listed, withDatum)
      opts.statics = some(d)
      let two = stackWith(f, bins, opts, listed, alone)
      let mixed = stackWith(f, bins, opts, listed, withDatum)
      doAssert one.stacked == stations.len and two.stacked == stations.len
      for bin, (srcZ, _, depth, rcvZ, _, staticMs) in stations:
        let want = 100 + staticMs # the spike is at 100 ms
        doAssert abs(one.eventMs(bin) - want) < 1e-6, $bin & ": " & $one.eventMs(bin)
        # The datum static of the stack takes a source from the surface, not its depth.
        let early = depth * 1000 / d.vReplacement
        doAssert abs(two.eventMs(bin) - (want - early)) < 1e-6, $bin & ": " & $two.eventMs(bin)
        # Mixed, the datum counts twice.
        let datumMs = (200 - srcZ - rcvZ) / 2
        doAssert abs(mixed.eventMs(bin) - want - datumMs) < 1e-6, $bin
    f.close()

  block trace_statics_of_zero:
    # Zero statics leave every bit of the stack, with a flow and datum statics too.
    var f = openSeismic(topo.path, keys = true)
    let zeros = newSeqWith(f.len, TraceCorrection())
    var opts = initBruteStackOptions(nmo = initNmoParams(siCubic, maxStretch = 0.5),
      flow = initPipeline([bandPassOp(Corners(f1: 3, f2: 6, f3: 60, f4: 80))]))
    opts.chunkTraces = 16
    for datum in [none(DatumStatics), some(datumStatics(100, 2000))]:
      opts.statics = datum
      for workers in [1, 4]:
        opts.workers = workers
        let want = bruteStack(f, float32, binning, vel, opts)
        for listed in [false, true]:
          doAssert sameBits(stackWith(f, binning, opts, listed, zeros), want),
            "datum=" & $datum.isSome & " listed=" & $listed & " workers=" & $workers
    # The datum statics handed over trace by trace give the datum's stack, and
    # fractions of a sample the same bits for any number of workers.
    var own: seq[TraceCorrection]
    for t in 0..<f.len:
      own.add TraceCorrection(staticMs: datumStatics(100, 2000).staticMs(f.traceKeys(t)))
    opts.statics = some(datumStatics(100, 2000))
    let want = bruteStack(f, float32, binning, vel, opts)
    opts.statics = none(DatumStatics)
    for workers in [1, 4]:
      opts.workers = workers
      for listed in [false, true]:
        doAssert sameBits(stackWith(f, binning, opts, listed, own), want)
    f.close()

  block trace_statics_refused:
    var f = spikes("statics-refused", 2)
    var fine = spikes("statics-fine", 1, us = 500)
    let bins = cdpBinning(1, 2)
    let opts = initBruteStackOptions()
    var calls = 0
    let count: Progress = proc (done, total: int64): bool =
      inc calls
      true
    proc message(f: SeismicFile, traces: Slice[int] | seq[int],
        statics: openArray[float64]): string =
      ## The refusal, "" when the traces are stacked.
      var edits: seq[TraceCorrection]
      for ms in statics: edits.add TraceCorrection(staticMs: ms)
      var acc: StackAccumulator[float32]
      calls = 0
      try:
        acc.bruteStackInto(f, traces, bins, vel, opts, edits, count)
      except ValueError as e:
        result = e.msg
        doAssert acc.dtMs == 0 and calls == 0, "refused after reading"
    for ms in [Inf, -Inf]:
      let span = f.message(0..1, [0.0, ms])
      let list = f.message(@[1, 0], [ms, 0.0])
      doAssert "infinite" in span and "corrections[1]" in span, span
      doAssert "infinite" in list and "corrections[0]" in list, list
    # Finite in ms, not in samples of 0.5 ms.
    for ms in [1.7e308, -1.7e308]:
      doAssert "infinite" in fine.message(0..0, [ms]), $ms
    doAssert "conflicting" in f.message(@[1, 0, 1], [3.5, 0, 3.0])
    doAssert "conflicting" in f.message(@[1, 0, 1], [3.5, 0, NaN])
    doAssert "conflicting" in f.message(@[1, 0, 1], [NaN, 0, 3.5])
    doAssert f.message(@[1, 0, 1], [3.5, 0, 3.5]) == ""
    doAssert f.message(@[1, 0, 1], [NaN, 0, NaN]) == "", "two NaN statics agree"
    # A repeat counts once per occurrence, stacked or skipped. The list is
    # longer than the file.
    var acc: StackAccumulator[float32]
    let nan = TraceCorrection(staticMs: NaN)
    let late = TraceCorrection(staticMs: 3.5)
    acc.bruteStackInto(f, [1, 0, 1, 0, 0], bins, vel, opts, [nan, late, nan, late, late])
    let res = acc.finishBruteStack(bins, fnNone)
    doAssert res.stacked == 3 and res.skipped == 2
    doAssert res.atSamples(0) == @[(51, 0.75'f32), (52, 2.25'f32)] and res.fold[0, 52] == 3
    # A cancelled call keeps the chunk it has stacked, moved.
    var one = opts
    one.chunkTraces = 1
    doAssertRaises SegCancelledError:
      acc.bruteStackInto(f, 0..1, bins, vel, one, [late, nan],
        proc (done, total: int64): bool = false)
    doAssert acc.sumAt(0, 51) == 0.25 and acc.sumAt(0, 52) == 0.75 and acc.skipped == 0
    f.close()
    fine.close()

  block shifts_outside_the_recording:
    var f = impulses("shift-limits", [2'f32])
    let bins = cdpBinning(1, 1)
    for shift in [-17, -16, 16, 17, low(int), high(int)]:
      let edits = [TraceCorrection(shiftSamples: shift)]
      for listed in [false, true]:
        var acc: StackAccumulator[float32]
        if listed:
          acc.bruteStackInto(f, [0], bins, vel, corrections = edits)
        else:
          acc.bruteStackInto(f, 0..0, bins, vel, corrections = edits)
        let res = acc.finishBruteStack(bins)
        doAssert res.stacked == 0 and res.skipped == 1 and res.failed == 0, $shift
        for j in 0..<16:
          doAssert res.data[0, j] == 0 and res.fold[0, j] == 0, $shift
    f.close()

  proc accumulatorLifecycle() =
    var f = impulses("lifecycle", [0'f32, 2, 3])
    var longer = impulses("lifecycle-longer", [4'f32], width = 20, us = 1000)
    var closed = impulses("lifecycle-closed", [1'f32])
    closed.close()
    let bins = cdpBinning(1, 1)
    let stop: Progress = proc (done, total: int64): bool {.gcsafe.} = false
    var opts = initBruteStackOptions()
    opts.chunkTraces = 1
    for workers in [1, 8]:
      opts.workers = workers
      var acc: StackAccumulator[float32]
      doAssertRaises SegCancelledError:
        acc.bruteStackInto(f, 0..1, bins, vel, opts, progress = stop)
      doAssert acc.dtMs == 0 and acc.samples == 0 and acc.bins == 0 and acc.intervalUs == 0 and
        acc.skipped == 0 and acc.failed == 0, "first cancel left the accumulator shaped or counted"
      doAssertRaises ValueError:
        acc.bruteStackInto(closed, [0], bins, vel, opts)
      doAssert acc.dtMs == 0 and acc.samples == 0 and acc.bins == 0 and acc.intervalUs == 0,
        "closed first file left the accumulator shaped"
      acc.bruteStackInto(longer, 0..0, bins, vel, opts)
      let first = acc.finishBruteStack(bins)
      doAssert first.data.shape == [1, 20] and first.data[0, 6] == 4
      doAssert first.intervalUs == 1000 and first.stacked == 1 and first.skipped == 0
      acc.bruteStackInto(f, [0], bins, vel, opts)
      let res = acc.finishBruteStack(bins)
      doAssert res.stacked == 0 and res.skipped == 1, "successful empty stack lost its counts"
      doAssert acc.dtMs == 0 and acc.samples == 0 and acc.bins == 0 and acc.intervalUs == 0 and
        acc.skipped == 0 and acc.failed == 0, "finish left the accumulator shaped or counted"

      acc = initStackAccumulator[float32](1, 16, dt)
      doAssertRaises SegCancelledError:
        acc.bruteStackInto(f, [0, 1], bins, vel, opts, progress = stop)
      doAssert acc.dtMs == dt and acc.skipped == 1, "cancel discarded an initialized stack"
      acc = default(StackAccumulator[float32])
      doAssertRaises SegCancelledError:
        acc.bruteStackInto(f, [1, 2], bins, vel, opts,
          [TraceCorrection(shiftSamples: 1), TraceCorrection()], stop)
      doAssert acc.bins == 1 and acc.tracesAt(0) == 1, "cancel discarded a completed chunk"
      doAssert acc.sumAt(0, 5) == 2 and acc.sumAt(0, 6) == 0
    # A held stack with no header interval keeps none when the reader does
    # not open; a cancelled or successful call records the file's.
    var held = initStackAccumulator[float32](1, 16, dt)
    doAssert held.add(0, [0'f32, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0])
    doAssertRaises ValueError:
      held.bruteStackInto(closed, [0], bins, vel, opts)
    doAssert held.intervalUs == 0, "a failed open changed the held interval"
    doAssert held.tracesAt(0) == 1 and held.sumAt(0, 3) == 1 and held.skipped == 0
    var cancelled = held
    doAssertRaises SegCancelledError:
      cancelled.bruteStackInto(f, [1, 2], bins, vel, opts, progress = stop)
    doAssert cancelled.intervalUs == 2000, "a cancelled call lost the file's interval"
    held.bruteStackInto(f, [1], bins, vel, opts)
    doAssert held.intervalUs == 2000, "a successful call lost the file's interval"
    f.close()
    longer.close()

  accumulatorLifecycle()

  block refuses_before_adding:
    var f = impulses("seed", [2'f32, 1])
    var other = impulses("interval", [3'f32], us = 1000)
    var longer = impulses("longer", [1'f32], width = 20)
    let bins = cdpBinning(1, 1)
    let two = cdpBinning(1, 2)
    var acc = initStackAccumulator[float32](1, 16, dt)
    acc.bruteStackInto(f, [0], bins, vel)
    doAssertRaises ValueError: acc.bruteStackInto(other, [0], bins, vel)
    doAssertRaises ValueError: acc.bruteStackInto(longer, [0], bins, vel)
    doAssertRaises ValueError: acc.bruteStackInto(f, [0], two, vel)
    var opts = initBruteStackOptions()
    opts.startMs = dt
    doAssertRaises ValueError: acc.bruteStackInto(f, [0], bins, vel, opts)
    doAssertRaises ValueError:
      acc.bruteStackInto(f, [0], bins, vel, corrections = [TraceCorrection(), TraceCorrection()])
    doAssertRaises ValueError:
      acc.bruteStackInto(f, [0, 1], bins, vel, corrections = [TraceCorrection(),
        TraceCorrection(polarity: 0)])
    doAssertRaises ValueError:
      acc.bruteStackInto(f, [1, 0, 0], bins, vel,
        corrections = [TraceCorrection(), TraceCorrection(), TraceCorrection(shiftSamples: 1)])
    doAssertRaises ValueError: discard acc.finishBruteStack(two)
    let res = acc.finishBruteStack(bins)
    let want = bruteStack(f, float32, [0], bins, vel)
    doAssert res.data == want.data and res.fold == want.fold and res.binTraces == want.binTraces
    doAssert res.cmpX == want.cmpX and res.cmpY == want.cmpY and res.intervalUs == want.intervalUs
    doAssert res.stacked == 1 and res.skipped == 0 and res.failed == 0
    f.close()
    other.close()
    longer.close()

  block same_bits_for_any_worker_count:
    # The workers correct the traces; the calling thread stacks them in file
    # order: the sums, and so the stack, do not depend on how many workers
    # there are or on which took which chunk (15 chunks here). With an
    # accumulator per worker they agreed to rounding only.
    for (path, withFlow) in [(flat.path, false), (topo.path, true)]:
      var f = openSeismic(path, keys = true)
      var opts = initBruteStackOptions()
      opts.chunkTraces = 16
      if withFlow:
        opts.flow = initPipeline([bandPassOp(Corners(f1: 3, f2: 6, f3: 60,
            f4: 80)), agcOp(300)])
        opts.statics = some(datumStatics(100, 2000))
        opts.nmo = initNmoParams(siCubic, maxStretch = 0.5, taperMs = 20)
        opts.norm = fnSqrtFold
      let field = initVelocityField([1.0, float64(cdps) / 2, float64(cdps)], [vel,
          gradientVelocity(1900, 500), vel], dtMs = 4, tMaxMs = 2400)
      let one = bruteStack(f, float32, binning, vel, opts)
      let oneField = bruteStack(f, float32, binning, field, opts)
      doAssert one.stacked == flat.traces and one.data != oneField.data
      for workers in [2, 4, 8]:
        opts.workers = workers
        for run in 0 ..< 2:
          let res = bruteStack(f, float32, binning, vel, opts)
          doAssert res.data == one.data and res.fold == one.fold, $workers
          doAssert res.stacked == one.stacked and res.skipped == one.skipped
        let byField = bruteStack(f, float32, binning, field, opts)
        doAssert byField.data == oneField.data and byField.fold == oneField.fold

  block velocity_cache_never_shows:
    # Each worker caches the field's columns of the bins it met last. The
    # line is shot-sorted (a shot's 24 traces fall in 24 CDPs), so a cache of
    # one or three columns is overwritten all the time and the default one
    # holds every bin: the stack is the same bit for bit.
    var f = openSeismic(flat.path, keys = true)
    let field = initVelocityField([1.0, float64(cdps) / 2, float64(cdps)], [vel,
        gradientVelocity(1900, 500), vel], dtMs = 4, tMaxMs = 2400)
    var opts = initBruteStackOptions()
    opts.chunkTraces = 16
    doAssert opts.velocityCacheBytes == 8 shl 20
    let want = bruteStack(f, float32, binning, field, opts)
    for cacheBytes in [0, 3 * ns * 8, 7 * ns * 8 + 5]:
      for workers in [1, 3]:
        opts.workers = workers
        opts.velocityCacheBytes = cacheBytes
        let res = bruteStack(f, float32, binning, field, opts)
        doAssert res.data == want.data and res.fold == want.fold, $cacheBytes
    opts.velocityCacheBytes = -1
    doAssertRaises ValueError: discard bruteStack(f, float32, binning, field, opts)

  proc byHand(f: var SeismicFile, flow: Pipeline, chunkTraces, samples: int,
      startMs: float64, binning: Binning): Tensor[float32] =
    ## The stack of the whole file with the public kernels, trace by trace in
    ## file order: datum statics, the flow in blocks of `chunkTraces` rows,
    ## linear NMO onto the stack's axis, addLive.
    let n = f.len
    var raw = newTensor[float32](n, ns)
    discard f.readTracesInto(0 ..< n, raw)
    let meta = chunkMeta(f, 0 ..< n)
    raw.applyStatics(meta, datumStatics(100, 2000))
    let plan = flow.compile(float32, dt, ns)
    var ws = initWorkspace()
    ws.reserve(plan)
    let b = rowBlock(raw)
    var a = 0
    while a < n:
      let rows = a ..< min(n, a + chunkTraces)
      plan.apply(b.sub(rows), meta.sub(rows), ws)
      a += chunkTraces
    var velocities = newSeq[float64](samples)
    vel.vrmsInto(startMs, dt, velocities)
    var row = newSeq[float32](samples)
    var acc = initStackAccumulator[float32](binning.len, samples, dt, startMs)
    for r in 0 ..< n:
      discard nmoInto(b.row(r), meta.sampleTimeMs(r, 0), row, startMs, dt,
        meta.keys(r).offset, velocities, initNmoParams())
      doAssert acc.addLive(binning.binOf(meta.keys(r)), row)
    result = newTensor[float32](binning.len, samples)
    acc.stackInto(result)

  block equals_the_stack_by_hand:
    # bruteStack is the stack of the traces in file order, bit for bit: on
    # the input's time axis, and on a longer one that starts earlier (the
    # chunk rows are then wider than the traces the flow sees).
    var f = openSeismic(topo.path, keys = true)
    let flow = initPipeline([bandPassOp(Corners(f1: 3, f2: 6, f3: 60, f4: 80))])
    for (samples, startMs) in [(ns, 0.0), (ns + 300, -100.0), (ns div 2, 200.0)]:
      let want = byHand(f, flow, 16, samples, startMs, binning)
      for workers in [1, 3]:
        var opts = initBruteStackOptions(flow = flow, workers = workers)
        opts.chunkTraces = 16
        opts.statics = some(datumStatics(100, 2000))
        opts.samples = samples
        opts.startMs = startMs
        let res = bruteStack(f, float32, binning, vel, opts)
        doAssert res.data.shape == [cdps, samples] and res.startMs == startMs
        doAssert res.stacked == topo.traces
        doAssert res.data == want, $samples & " " & $workers

  block subset_and_field:
    var f = openSeismic(flat.path, keys = true)
    var opts = initBruteStackOptions(workers = 3)
    opts.chunkTraces = 32 # several chunks per worker
    let three = bruteStack(f, float32, binning, vel, opts)
    # The first three shots only.
    let part = bruteStack(f, float32, 0 ..< 72, binning, vel, opts)
    doAssert part.stacked == 72
    # A 2D field by CDP gives the same stack as its one function.
    let field = initVelocityField([1.0, float64(cdps)], [vel, vel], dtMs = 4,
      tMaxMs = 2400)
    let byField = bruteStack(f, float32, binning, field, opts)
    doAssert byField.fold == three.fold
    var worst = 0.0
    for b in 0..<cdps:
      for j in int(300 / dt)..<ns:
        worst = max(worst, abs(float64(byField.data[b, j] - three.data[b, j])))
    doAssert worst <= 5e-3, $worst

  block fold_map_and_midpoints:
    # The result holds, per bin, the traces stacked into it and the mean of
    # their midpoints: a fold map without the fold tensor, and a place on
    # the map for bins by header numbers, which have no geometry of their
    # own (stackKeys had no cmpX/cmpY for them).
    var f = openSeismic(flat.path, keys = true)
    var opts = initBruteStackOptions(workers = 3)
    opts.chunkTraces = 16
    let res = bruteStack(f, float32, binning, vel, opts)
    doAssert res.binTraces.len == cdps and res.cmpX.len == cdps and res.cmpY.len == cdps
    var count = newSeq[int](cdps)
    var sumX, sumY = newSeq[float64](cdps)
    for t in 0 ..< f.len:
      let k = f.traceKeys(t)
      let b = binning.binOf(k)
      inc count[b]
      sumX[b] += k.cmpX
      sumY[b] += k.cmpY
    var total = 0
    for b in 0 ..< cdps:
      doAssert res.binTraces[b] == flat.foldOf[b + 1] and count[b] == flat.foldOf[b + 1]
      total += res.binTraces[b]
      if count[b] > 0:
        doAssert abs(res.cmpX[b] - sumX[b] / float64(count[b])) <= 1e-9
        doAssert abs(res.cmpY[b] - sumY[b] / float64(count[b])) <= 1e-9
        # Midpoints 12.5 m apart along the line (headers hold whole metres).
        doAssert abs(res.cmpX[b] - (10_006.25 - 300 + 12.5 * float64(b))) <= 0.5
        let k = res.stackKeys(b)
        doAssert k.cmpX == res.cmpX[b] and k.cmpY == res.cmpY[b] and k.ensemble ==
          float64(b + 1)
      else:
        doAssert res.cmpX[b].isNaN and res.stackKeys(b).cmpX.isNaN
    doAssert total == res.stacked
    let one = bruteStack(f, float32, binning, vel) # the same for any workers
    doAssert one.binTraces == res.binTraces
    for b in 0 ..< cdps:
      doAssert one.cmpX[b] == res.cmpX[b] or (one.cmpX[b].isNaN and res.cmpX[b].isNaN)
    # A bin past the line's CDPs: no trace, no midpoint.
    let wider = bruteStack(f, float32, cdpBinning(1, cdps + 3), vel)
    doAssert wider.binTraces[cdps + 2] == 0 and wider.cmpX[cdps + 2].isNaN
    doAssert wider.stackKeys(cdps + 2).cmpX.isNaN
    # Written and read back: the stacked traces carry their midpoints.
    let path = dir / "midpoints.sgy"
    doAssert not writeStack(path, res).isFatal
    var st = openSeismic(path, keys = true)
    var checked = 0
    for b in 0 ..< cdps:
      if res.binTraces[b] > 0:
        doAssert abs(st.traceKeys(b).cmpX - res.cmpX[b]) <= 0.01, $st.traceKeys(b).cmpX
        doAssert abs(st.traceKeys(b).cmpY - res.cmpY[b]) <= 0.01
        inc checked
      else:
        doAssert st.traceKeys(b).status == tsDead
    doAssert checked > cdps div 2
    st.close()
    # Bins with a geometry keep their centre as the midpoint.
    let line = lineBinning(10_006.25 - 300, 0, 90, 12.5, cdps)
    let byLine = bruteStack(f, float32, line, vel)
    doAssert byLine.binTraces[4] == 0 and byLine.binTraces[20] > 0
    for b in [4, 20]:
      doAssert byLine.stackKeys(b).cmpX == line.location(b).x
    doAssert abs(byLine.cmpX[20] - line.location(20).x) <= 0.5
    # A result built by hand, without them: NaN, as before.
    let hand = StackResult[float32](binning: binning, dtMs: 2,
      data: newTensor[float32](cdps, 3), fold: newTensor[int32](cdps, 3))
    doAssert hand.stackKeys(0).cmpX.isNaN

  block trace_list:
    # A list of traces (a map selection, one side of the spread, one channel
    # set) is stacked in list order.
    var f = openSeismic(flat.path, keys = true)
    var opts = initBruteStackOptions(workers = 2)
    opts.chunkTraces = 16
    let whole = bruteStack(f, float32, binning, vel, opts)
    var all: seq[int]
    for t in 0 ..< f.len: all.add t
    let listed = bruteStack(f, float32, all, binning, vel, opts)
    doAssert listed.data == whole.data and listed.fold == whole.fold
    doAssert listed.stacked == whole.stacked
    # The first three shots, as a list and as a range; an array will do.
    let part = bruteStack(f, float32, all[0 ..< 72], binning, vel, opts)
    let span = bruteStack(f, float32, 0 ..< 72, binning, vel, opts)
    doAssert part.stacked == 72 and part.data == span.data and part.fold == span.fold
    doAssert bruteStack(f, float32, [3, 4, 5], binning, vel).stacked == 3
    # One side of the split spread, picked by key: half the fold everywhere.
    var positive: seq[int]
    for t in 0 ..< f.len:
      if f.traceKeys(t).offset > 0: positive.add t
    doAssert positive.len == flat.traces div 2
    let side = bruteStack(f, float32, positive, binning, vel, opts)
    doAssert side.stacked == positive.len
    let deep = int(1500 / dt) # below any stretch mute: every trace counts
    var foldSum = 0
    for b in 0 ..< cdps: foldSum += side.fold[b, deep]
    doAssert foldSum == positive.len
    # Any order (the sums then differ in their last bits only), and a trace
    # listed twice counts twice.
    var back = all
    for i in 0 ..< back.len div 2: swap(back[i], back[back.high - i])
    let reversed = bruteStack(f, float32, back, binning, vel, opts)
    doAssert reversed.fold == whole.fold
    for b in 0 ..< cdps:
      for j in 0 ..< ns:
        doAssert abs(reversed.data[b, j] - whole.data[b, j]) <= 1e-5
    let once = bruteStack(f, float32, [100], binning, vel)
    let twice = bruteStack(f, float32, [100, 100], binning, vel)
    doAssert twice.stacked == 2 and twice.data == once.data
    let bin = binning.binOf(f.traceKeys(100))
    doAssert once.fold[bin, deep] == 1 and twice.fold[bin, deep] == 2
    # Progress counts the list's traces.
    var last: (int64, int64)
    let rec: Progress = proc (done, total: int64): bool {.gcsafe.} =
      last = (done, total)
      true
    discard bruteStack(f, float32, positive, binning, vel, opts, rec)
    doAssert last == (int64(positive.len), int64(positive.len))
    doAssertRaises ValueError: discard bruteStack(f, float32, [0, f.len], binning, vel)
    doAssertRaises ValueError: discard bruteStack(f, float32, [-1], binning, vel)
    doAssertRaises ValueError:
      discard bruteStack(f, float32, newSeq[int](), binning, vel) # nothing to stack
    let field = initVelocityField([1.0, float64(cdps)], [vel, vel], dtMs = 4,
      tMaxMs = 2400)
    doAssert bruteStack(f, float32, positive, binning, field, opts).stacked ==
      positive.len

  block statics_and_flow:
    var f = openSeismic(topo.path, keys = true)
    var opts = initBruteStackOptions(flow = initPipeline([bandPassOp(Corners(
        f1: 3, f2: 6, f3: 60, f4: 80))]))
    let raw = bruteStack(f, float32, binning, vel, opts)
    opts.statics = some(datumStatics(100, 2000))
    opts.staticsInterp = siCubic
    let fixed = bruteStack(f, float32, binning, vel, opts)
    # With statics, every full-fold CDP's reflectors peak at t0; without,
    # the stack is smeared.
    var sumRaw, sumFixed = 0.0
    for b in 0..<cdps:
      if topo.foldOf[b + 1] < 4: continue
      for t0 in t0s:
        let (t, a) = fixed.peakNear(b, t0)
        doAssert abs(t - t0) <= dt and abs(a - 1) <= 0.1, $b & " " & $t0 & " " & $a
        sumFixed += a
        sumRaw += raw.peakNear(b, t0)[1]
    doAssert sumRaw < 0.75 * sumFixed, $sumRaw & " " & $sumFixed

  proc progressAndCancel() =
    # A proc, so the callbacks capture locals (gcsafe closures).
    var f = openSeismic(flat.path, keys = true)
    var opts = initBruteStackOptions(workers = 2)
    opts.chunkTraces = 40
    var calls: seq[(int64, int64)]
    let rec: Progress = proc (done, total: int64): bool {.gcsafe.} =
      calls.add (done, total)
      true
    discard bruteStack(f, float32, binning, vel, opts, rec)
    doAssert calls.len >= 2 and calls[^1] == (int64(flat.traces), int64(flat.traces))
    for i in 1..<calls.len: doAssert calls[i][0] > calls[i - 1][0]
    var n = 0
    let stop: Progress = proc (done, total: int64): bool {.gcsafe.} =
      inc n
      false
    doAssertRaises SegCancelledError:
      discard bruteStack(f, float32, binning, vel, opts, stop)
    doAssert n == 1
    # The file is still usable after a cancel.
    doAssert bruteStack(f, float32, binning, vel, opts).stacked == flat.traces

  progressAndCancel()

  type StackJob = object
    ## A brute stack for a background thread: what it reads, where it puts
    ## its result.
    f: ptr SeismicFile
    binning: ptr Binning
    velocity: ptr VelocityFunction
    res: ptr StackResult[float32]
    ok: ptr bool

  proc runStackJob(job: StackJob) {.thread.} =
    try:
      var opts = initBruteStackOptions(workers = 2)
      opts.chunkTraces = 8
      {.cast(gcsafe).}:
        job.res[] = bruteStack(job.f[], float32, job.binning[], job.velocity[], opts)
      job.ok[] = true
    except CatchableError:
      job.ok[] = false

  block other_threads_read_the_file:
    # The thread contract: the job runs on a background thread while this
    # one keeps reading the same file (samples, keys, views); the result is
    # the one a stack on this thread gives. (Creating prefetchers here
    # meanwhile needs the parseSEG release that locks the map's pin count.)
    var f = openSeismic(flat.path, keys = true)
    var opts = initBruteStackOptions(workers = 2)
    opts.chunkTraces = 8
    let want = bruteStack(f, float32, binning, vel, opts)
    var res: StackResult[float32]
    var ok = false
    var thread: Thread[StackJob]
    createThread(thread, runStackJob, StackJob(f: addr f, binning: addr binning,
      velocity: addr vel, res: addr res, ok: addr ok))
    var buf = newTensor[float32](24, ns)
    var first0 = newTensor[float32](24, ns)
    discard f.readTracesInto(0 ..< 24, first0)
    var live = 0
    for pass in 0 ..< 40:
      let first = (pass mod shots) * 24
      discard f.readTracesInto(first ..< first + 24, buf)
      if first == 0: doAssert buf == first0
      let rows = f.rowsOf(first ..< first + 24)
      for r in 0 ..< rows.len:
        if binning.binOf(rows.keysAt(r)) >= 0 and f.traceKeys(first + r).offset != 0:
          inc live
    joinThread(thread)
    doAssert ok and live == 40 * 24
    doAssert res.data == want.data and res.fold == want.fold
    doAssert res.stacked == want.stacked and res.binTraces == want.binTraces

  block without_stored_keys:
    var stored = openSeismic(topo.path, keys = true)
    var plain = openSeismic(topo.path, opts = OpenOptions(access: faUnmapped))
    var second = openSeismic(flat.path, keys = true)
    var secondPlain = openSeismic(flat.path)
    defer:
      stored.close()
      plain.close()
      second.close()
      secondPlain.close()
    let list = @[35, 27, 27, 128, 3, 5, 170, 91, 44]
    var edits = newSeq[TraceCorrection](list.len)
    edits[0] = TraceCorrection(polarity: -1, shiftSamples: 2, staticMs: 1.5)
    edits[3].staticMs = NaN
    let field = initVelocityField([1.0, float64(cdps)], [vel, vel], dtMs = 4, tMaxMs = 2000)
    for workers in [1, 3, 8]:
      for chunk in [1, 7, 32]:
        var opts = initBruteStackOptions(workers = workers)
        opts.chunkTraces = chunk
        opts.statics = some(datumStatics(100, 2000))
        opts.flow = initPipeline([normalizeOp(normRms, perPanel)])
        let expected = bruteStack(stored, float32, binning, field, opts)
        let actual = bruteStack(plain, float32, binning, field, opts)
        doAssert sameBits(actual, expected), "whole SEG-Y without stored keys"
        for b in 0..<binning.len:
          doAssert cast[uint64](actual.cmpX[b]) == cast[uint64](expected.cmpX[b])
          doAssert cast[uint64](actual.cmpY[b]) == cast[uint64](expected.cmpY[b])
        let span = 12..<37
        doAssert sameBits(bruteStack(plain, float32, span, binning, field, opts),
          bruteStack(stored, float32, span, binning, field, opts)), "range without stored keys"
        doAssert sameBits(bruteStack(plain, float32, list, binning, field, opts),
          bruteStack(stored, float32, list, binning, field, opts)), "list without stored keys"
        var a, b: StackAccumulator[float32]
        a.bruteStackInto(plain, list, binning, vel, opts, edits)
        a.bruteStackInto(second, span, binning, vel, opts)
        b.bruteStackInto(stored, list, binning, vel, opts, edits)
        b.bruteStackInto(secondPlain, span, binning, vel, opts)
        doAssert sameBits(a.finishBruteStack(binning), b.finishBruteStack(binning)),
          "mixed files with list corrections and datum statics"
    doAssert not plain.hasKeys
    block geophone_trace_numbers:
      let sensors = [initGeophone(15, 0.7)]
      var rules = newSeq[uint8](plain.len)
      rules[128] = 1
      rules[170] = 1
      var opts = initBruteStackOptions(workers = 3)
      opts.chunkTraces = 3
      opts.flow = initPipeline([geophoneOp(sensors, rules, 5)])
      let expected = bruteStack(stored, float32, list, binning, vel, opts)
      doAssert not sameBits(expected, bruteStack(stored, float32, list, binning, vel))
      doAssert sameBits(bruteStack(plain, float32, list, binning, vel, opts), expected),
        "geophone rules use source trace numbers in a keyless list"
      let span = 125..<175
      doAssert sameBits(bruteStack(plain, float32, span, binning, vel, opts),
        bruteStack(stored, float32, span, binning, vel, opts)), "geophone rules with a keyless range"
      opts.workers = 1
      opts.flow = initPipeline([geophoneOp(sensors, [0'u8], 5)])
      var refusals: array[2, string]
      for i, f in [addr stored, addr plain]:
        try:
          discard bruteStack(f[], float32, list, binning, vel, opts)
        except ValueError as e:
          refusals[i] = e.msg
      doAssert "trace 35, past the end" in refusals[0] and refusals[0] == refusals[1]
      opts.workers = 8
      opts.chunkTraces = 1
      for run in 1 .. 20:
        try:
          discard bruteStack(plain, float32, list, binning, vel, opts)
        except ValueError as e:
          doAssert e.msg == refusals[0], "the first failed chunk is named: " & e.msg
    # One unreadable sample payload with a readable trace header.
    var broken = openSeismic(topo.path)
    defer: broken.close()
    for f in [addr stored, addr broken]:
      f[].mindex.entries[plain.len - 1].headerBytes += 4
    let withFailure = bruteStack(broken, float32, binning, vel)
    doAssert withFailure.failed == 1
    doAssert sameBits(withFailure, bruteStack(stored, float32, binning, vel)),
      "sample failure counts with headers available"

    var opts = initBruteStackOptions(workers = 3)
    opts.chunkTraces = 7
    var acc: StackAccumulator[float32]
    var stopped = 0'i64
    let cancel: Progress = proc (done, total: int64): bool =
      doAssert total == plain.len
      stopped = done
      done < 21
    doAssertRaises SegCancelledError:
      acc.bruteStackInto(plain, 0..<plain.len, binning, vel, opts, progress = cancel)
    doAssert stopped == 21, "cancel at a completed chunk"
    let prefix = bruteStack(stored, float32, 0..<int(stopped), binning, vel, opts)
    doAssert sameBits(acc.finishBruteStack(binning), prefix), "cancel keeps completed rows"
    var early, late: AllocStats
    var mapped = openSeismic(topo.path)
    defer: mapped.close()
    opts.chunkTraces = 8
    let measure: Progress = proc (done, total: int64): bool =
      if done == 64: early = getAllocStats()
      if done == 224: late = getAllocStats()
      true
    discard bruteStack(mapped, float32, binning, vel, opts, progress = measure)
    doAssert allocCount(late - early) == 0, "keyless steady-state chunks allocated"
    doAssertRaises ValueError: discard bruteStack(plain, float32, [0, plain.len], binning, vel)
    doAssertRaises ValueError: discard bruteStack(plain, float32, 0..plain.len, binning, vel)
    # Report a cut after preflight without faulting the map or editing the file.
    let guard = mapped.unsafeGuard
    let cutAt = mapped.index.entries[224].offset
    var cutProgress = 0'i64
    let cut: Progress = proc (done, total: int64): bool =
      cutProgress = done
      if done == 64: guard.lowerGuardCut(cutAt)
      true
    var cutOffset = -1'i64
    try:
      discard bruteStack(mapped, float32, binning, vel, opts, progress = cut)
    except SegTruncatedError as e:
      cutOffset = e.offset
    doAssert cutOffset == cutAt, "worker header read reports the cut offset"
    doAssert cutProgress < 224, "worker header failure stops the consumer"

  block keyless_interval_boundaries:
    let path = dir / "keyless-intervals.sgy"
    block:
      var w = openSeismicWriter(path, SegyOutputOptions())
      for i in 0..<7:
        var k = stationKeys(100, 100, 0, 0, dt)
        k.ensemble = if i == 3: 9 else: 1
        if i in [1, 5]: k.intervalUs = 4000
        if i == 1: k.status = tsDead
        var trace: array[16, float32]
        trace[6] = float32(i + 1)
        w.writeTrace(k, trace)
      doAssert not w.close().isFatal
    var stored = openSeismic(path, keys = true)
    var plain = openSeismic(path)
    defer:
      stored.close()
      plain.close()
    doAssert stored.traceKeys(1).status == tsDead and stored.traceKeys(1).intervalUs == 4000
    let bins = cdpBinning(1, 1)
    var opts = initBruteStackOptions(flow = initPipeline([normalizeOp(normRms, perPanel)]),
      workers = 3)
    opts.chunkTraces = 3
    var panels: StackAccumulator[float32]
    panels.bruteStackInto(stored, 0..<3, bins, vel, opts)
    panels.bruteStackInto(stored, 3..<5, bins, vel, opts)
    let expected = panels.finishBruteStack(bins)
    let actual = bruteStack(plain, float32, 0..<5, bins, vel, opts)
    doAssert actual.stacked == 3 and actual.skipped == 1
    doAssert sameBits(actual, expected), "mixed intervals split within each prefetch chunk"
    doAssert not sameBits(actual, bruteStack(stored, float32, 0..<5, bins, vel, opts)),
      "panel boundaries can differ from stored keys"
    opts.flow = initPipeline([normalizeOp(normRms, perTrace)])
    opts.samples = 24
    doAssert sameBits(bruteStack(plain, float32, 0..<5, bins, vel, opts),
      bruteStack(stored, float32, 0..<5, bins, vel, opts)), "mixed intervals with per-trace flow"
    var refusals: array[2, string]
    for i, f in [addr stored, addr plain]:
      try:
        discard bruteStack(f[], float32, bins, vel, opts)
      except ValueError as e:
        refusals[i] = e.msg
    doAssert "different sample intervals" in refusals[0] and refusals[0] == refusals[1]
    for f in [addr stored, addr plain]:
      f[].mindex.entries[6].headerBytes += 4
    let subset = [0, 1, 2, 6]
    opts.chunkTraces = subset.len
    opts.flow = initPipeline([normalizeOp(normRms, perPanel)])
    let failed = bruteStack(plain, float32, subset, bins, vel, opts)
    doAssert failed.failed == 1 and failed.skipped == 0
    doAssert sameBits(failed, bruteStack(stored, float32, subset, bins, vel, opts)),
      "failed rows within a run stay out of its panel gain"
    for f in [addr stored, addr plain]:
      f[].mindex.entries[0].numSamples = 0
    let empty = bruteStack(plain, float32, 0..0, bins, vel)
    doAssert empty.data.shape == [1, 0] and empty.stacked == 0 and empty.skipped == 1
    doAssert sameBits(empty, bruteStack(stored, float32, 0..0, bins, vel))

  block errors:
    var f = openSeismic(flat.path, keys = true)
    var opts = initBruteStackOptions(workers = 0)
    doAssertRaises ValueError: discard bruteStack(f, float32, binning, vel, opts)
    opts = initBruteStackOptions()
    doAssert opts.statics.isNone # no statics unless asked
    opts.statics = some(DatumStatics()) # not from datumStatics
    try:
      discard bruteStack(f, float32, binning, vel, opts)
      doAssert false, "a default DatumStatics must be refused"
    except ValueError as e:
      doAssert "opts.statics" in e.msg, e.msg
    opts = initBruteStackOptions()
    opts.nmo = NmoParams()
    doAssertRaises ValueError: discard bruteStack(f, float32, binning, vel, opts)
    # A flow that does not compile (corners beyond Nyquist at 2 ms).
    opts = initBruteStackOptions(flow = initPipeline([filterOp(lowCut(300, 400))]))
    doAssertRaises ValueError: discard bruteStack(f, float32, binning, vel, opts)
    let field3 = initVelocityField([1.0, 2], [1.0, 2], [vel, vel, vel, vel],
      dtMs = 4, tMaxMs = 1000)
    doAssertRaises ValueError: discard bruteStack(f, float32, binning, field3)
    let field2 = initVelocityField([1.0], [vel], dtMs = 4, tMaxMs = 1000)
    doAssertRaises ValueError:
      discard bruteStack(f, float32, inlineCrosslineBinning(1, 2, 1, 2), field2)
    doAssertRaises ValueError:
      discard bruteStack(f, float32, binning, VelocityFunction())
    # A field must reach the stack's last sample (2000 ms here): past its end
    # its velocities stay constant, which is not what a short field means.
    proc fieldTo(tMaxMs: float64): VelocityField =
      initVelocityField([1.0, float64(cdps)], [vel, vel], dtMs = 4, tMaxMs = tMaxMs)
    doAssert fieldTo(1996).tMaxMs == 1996
    try:
      discard bruteStack(f, float32, binning, fieldTo(1996))
      doAssert false, "a field that ends before the stack must be refused"
    except ValueError as e:
      doAssert "1996" in e.msg and "2000" in e.msg and "tMaxMs" in e.msg, e.msg
    doAssert bruteStack(f, float32, binning, fieldTo(2000)).stacked == flat.traces
    opts = initBruteStackOptions()
    opts.samples = 500 # the stack ends at 998 ms
    doAssert bruteStack(f, float32, binning, fieldTo(1000), opts).stacked > 0
    opts.startMs = 4 # ... at 1002 ms
    doAssertRaises ValueError: discard bruteStack(f, float32, binning, fieldTo(1000), opts)
    doAssertRaises ValueError:
      discard bruteStack(f, float32, [0, 1, 2], binning, fieldTo(1000))
    doAssertRaises ValueError: discard bruteStack(f, float32, 0 .. f.len, binning, vel)

  block demo_files:
    let d = demoDir()
    # survey.sgy is post-stack (offset 0, fold 1): the stack is the input.
    var s = openSeismic(d / "survey.sgy", keys = true)
    let bins = inlineCrosslineBinning(1001, 1, 1, 200)
    let res = bruteStack(s, float32, bins, constantVelocity(2000))
    doAssert res.stacked == 200 and res.skipped == 0
    var raw = newTensor[float32](200, 2001)
    discard s.readTracesInto(0 ..< 200, raw)
    doAssert res.data == raw
    doAssert res.binning.location(5).crossline == 6
    # shot.sgd: SEG-D with auxiliary traces of other intervals and two
    # seismic ones with coordinates (one bin per midpoint, along x).
    var shot = openSeismic(d / "shot.sgd", keys = true)
    var live = 0
    var cmp: seq[float64]
    for t in 0..<shot.len:
      let k = shot.traceKeys(t)
      if k.status in {tsLive, tsUnknown}:
        inc live
        cmp.add k.cmpX
    doAssert live == 2
    let line = lineBinning(cmp[0], shot.traceKeys(3).cmpY, 90, cmp[1] - cmp[0], 2,
      maxOffLine = 1)
    let shotVelocity = constantVelocity(3000)
    let sres = bruteStack(shot, float32, line, shotVelocity,
      initBruteStackOptions(nmo = initNmoParams(maxStretch = Inf)))
    doAssert sres.stacked + sres.skipped == live and sres.stacked == 2
    doAssert sres.dtMs == 1
    var rawShot = openSeismic(d / "shot.sgd")
    defer: rawShot.close()
    var shotOpts = initBruteStackOptions(nmo = initNmoParams(maxStretch = Inf))
    shotOpts.flow = initPipeline([normalizeOp(normRms, perTrace)])
    # Keep selection order across chunks with auxiliary rows and repeats.
    var seismic, auxiliary: seq[int]
    for t in 0..<shot.len:
      if shot.traceKeys(t).status in {tsLive, tsUnknown}: seismic.add t
      else: auxiliary.add t
    let panel = [seismic[0], auxiliary[0], seismic[1]]
    let mixed = @panel & @[seismic[0], seismic[1], seismic[0]]
    for workers in [1, 3, 8]:
      shotOpts.workers = workers
      for chunk in [1, 2, 3, 8]:
        shotOpts.chunkTraces = chunk
        doAssert sameBits(bruteStack(rawShot, float32, line, shotVelocity, shotOpts),
          bruteStack(shot, float32, line, shotVelocity, shotOpts)), "SEG-D auxiliary range"
        let expected = bruteStack(shot, float32, mixed, line, shotVelocity, shotOpts)
        doAssert expected.stacked == 5 and
          sameBits(bruteStack(rawShot, float32, mixed, line, shotVelocity, shotOpts), expected),
          "SEG-D mixed channel sets in a list"
    shotOpts.chunkTraces = panel.len
    shotOpts.flow = initPipeline([normalizeOp(normRms, perPanel)])
    doAssert sameBits(bruteStack(rawShot, float32, panel, line, shotVelocity, shotOpts),
      bruteStack(shot, float32, panel, line, shotVelocity, shotOpts)),
      "same-interval SEG-D channel sets need separate panels"
    let liveSet = shot.rowsOf(0..<shot.len).channelSetIndex(seismic[0])
    doAssert liveSet >= 0
    let cal = initCalibration([
      CalibrationRule(match: RuleMatch(channelSet: liveSet), descale: descale(2, duVPerCount)),
      CalibrationRule(descale: descale(1, duVPerCount))],
      target = ctVolts)
    shotOpts.flow = initPipeline([calibrateOp(cal)])
    let calibrated = bruteStack(shot, float32, line, shotVelocity, shotOpts)
    doAssert calibrated.stacked == sres.stacked and calibrated.data != sres.data
    doAssert sameBits(bruteStack(rawShot, float32, line, shotVelocity, shotOpts), calibrated),
      "SEG-D channel-set calibration"
    # The SEG-D stack round-trips through openSeismic as SEG-Y (parseSEG F3:
    # traces from keys, no SEG-Y template), with its keys and samples.
    let stackPath = getTempDir() / "processseg_tbatch_shot_stack.sgy"
    discard writeStack(stackPath, sres)
    var st = openSeismic(stackPath, keys = true)
    doAssert st.kind == skSegy and st.len == 2
    doAssert st.index.segy.binary.traceSorting == 4
    let back = st.readTraces(0 ..< 2)
    doAssert back == sres.data
    for bin in 0 ..< 2:
      let k = st.traceKeys(bin)
      let loc = line.location(bin)
      doAssert k.ensemble == loc.cdp and k.cmpX == loc.x and k.cmpY == loc.y
      doAssert k.offset == 0 and k.t0Ms == 0 and k.intervalUs == 1000
      doAssert k.status == tsLive
      var most = 0'i32
      for j in 0 ..< sres.fold.shape[1]: most = max(most, sres.fold[bin, j])
      doAssert most == 1
      doAssert st.traceField(bin, "trace.numHorzStacked").toFloat == 1
    st.close()
    # A bin with no fold is written as a dead trace; Rev 1 and a time origin.
    var empty = sres
    empty.fold = sres.fold.clone()
    empty.fold[1, _] = 0'i32
    empty.startMs = -4
    discard writeStack(stackPath, empty, SegyOutputOptions(revision: SegyRevision(major: 1)))
    var st1 = openSeismic(stackPath, keys = true)
    doAssert st1.traceKeys(0).status == tsLive and st1.traceKeys(1).status == tsDead
    doAssert st1.traceKeys(0).t0Ms == -4 and st1.index.segy.revision.major == 1
    doAssert st1.index.segy.binary.traceSorting == 4 # 0 in the options: a stack
    st1.close()
    var bad = sres
    bad.fold = newTensor[int32](1, 1)
    doAssertRaises(ValueError): discard writeStack(stackPath, bad)
    # D14: the same file written by hand from stackKeys and stackOverrides.
    let handPath = getTempDir() / "processseg_tbatch_hand_stack.sgy"
    block:
      var w = openSeismicWriter(handPath, SegyOutputOptions(traceSorting: 4))
      for bin in 0 ..< empty.data.shape[0]:
        w.writeTrace(empty.stackKeys(bin), empty.data[bin, _].toFlatSeq,
          overrides = empty.stackOverrides(bin))
      doAssert not w.close().isFatal
    discard writeStack(stackPath, empty)
    doAssert readFile(handPath) == readFile(stackPath)
    removeFile(handPath)
    doAssert empty.maxFold(1) == 0 and empty.maxFold(0) == 1
    doAssertRaises(ValueError): discard empty.stackKeys(2)
    doAssertRaises(ValueError): discard bad.stackOverrides(0)
    # line.sg2: SEG-2 has no CDP numbers, so header-CDP bins take none.
    var sg2 = openSeismic(d / "line.sg2", keys = true)
    let gres = bruteStack(sg2, float32, cdpBinning(1, 10), constantVelocity(1500))
    doAssert gres.stacked == 0 and gres.skipped == sg2.len
    var rawSeg2 = openSeismic(d / "line.sg2")
    defer: rawSeg2.close()
    let first = sg2.traceKeys(0)
    let seg2Bins = lineBinning(first.cmpX, first.cmpY, 90, 1, 100)
    for workers in [1, 3, 8]:
      var opts = initBruteStackOptions(workers = workers)
      opts.chunkTraces = 3
      let expected = bruteStack(sg2, float32, seg2Bins, constantVelocity(1500), opts)
      doAssert expected.stacked > 0, "SEG-2 must exercise an actual stack"
      doAssert sameBits(bruteStack(rawSeg2, float32, seg2Bins, constantVelocity(1500), opts),
        expected), "SEG-2 without stored keys"

  block keyless_unknown_intervals:
    let path = dir / "keyless-unknown-intervals.sg2"
    block:
      var fdb = initSeg2File(boLittle)
      fdb.traceCount = 4
      var w = openSeg2Writer(path, fdb)
      for i in 0..<4:
        var t = Seg2Trace(formatCode: 4)
        t["RECEIVER_LOCATION"] = "2"
        if i in [0, 3]: t["SAMPLE_INTERVAL"] = "0.002"
        t["SOURCE_LOCATION"] = "0"
        var trace: array[16, float32]
        trace[4] = float32(i + 1)
        w.writeTrace(t, trace)
      w.close()
    var stored = openSeismic(path, keys = true)
    var plain = openSeismic(path)
    defer:
      stored.close()
      plain.close()
    doAssert stored.traceKeys(1).intervalUs.isNaN and stored.traceKeys(2).intervalUs.isNaN
    let bins = lineBinning(1, 0, 90, 1, 1)
    let res = bruteStack(plain, float32, bins, vel)
    doAssert res.stacked == 2 and res.skipped == 2
    doAssert sameBits(res, bruteStack(stored, float32, bins, vel))
    var opts = initBruteStackOptions()
    opts.chunkTraces = 1
    doAssert sameBits(bruteStack(plain, float32, [1, 2, 3, 0], bins, vel, opts),
      bruteStack(stored, float32, [1, 2, 3, 0], bins, vel, opts)), "traces without an interval first"

  block keyless_starts_at_once:
    const count = 3000
    let bins = cdpBinning(1, 1)
    var opts = initBruteStackOptions(workers = 3)
    opts.chunkTraces = 64
    var all = newSeq[int](count)
    for i in 0 ..< count: all[i] = i

    proc writeTraces(name: string, samples: int,
        edit: proc (i: int, k: var TraceKeys)): string =
      ## `count` live traces of CDP 1 at 2 ms, each changed by `edit`.
      result = dir / name
      var w = openSeismicWriter(result, SegyOutputOptions())
      var x = newSeq[float32](samples)
      for i in 0 ..< count:
        var k = stationKeys(100, 100, 0, 0, dt)
        k.ensemble = 1
        edit(i, k)
        x[6] = float32(i mod 97 + 1)
        w.writeTrace(k, x)
      doAssert not w.close().isFatal

    proc add(acc: var StackAccumulator[float32], f: SeismicFile, span: Slice[int],
        listed: bool, progress: Progress = nil) =
      if listed: acc.bruteStackInto(f, all[span], bins, vel, opts, progress = progress)
      else: acc.bruteStackInto(f, span, bins, vel, opts, progress = progress)

    proc refusal(acc: var StackAccumulator[float32], f: SeismicFile, span: Slice[int],
        listed: bool, progress: Progress = nil): string =
      try: acc.add(f, span, listed, progress)
      except ValueError as e: result = e.msg

    block headers_read_once:
      let path = writeTraces("keyless-plain.sgy", 250) do (i: int, k: var TraceKeys): discard
      proc bytesOf(keys: bool): int64 =
        var f = openSeismic(path, keys = keys, opts = OpenOptions(access: faUnmapped))
        defer: f.close()
        # Under a quarter of the file stays loaded: a second pass reads it again.
        f.unsafeCache.setBudget(12)
        let before = f.unsafeCache.bytesRead
        doAssert bruteStack(f, float32, bins, vel, opts).stacked == count
        result = f.unsafeCache.bytesRead - before
      let keyless = bytesOf(keys = false)
      let held = bytesOf(keys = true)
      doAssert keyless < held + held div 4, "headers read again: " & $keyless &
        " bytes, " & $held & " with stored keys"

    block unusable_traces_first:
      const firstLive = 2000
      let path = writeTraces("keyless-late-live.sgy", 16) do (i: int, k: var TraceKeys):
        if i < firstLive:
          k.status = if i mod 2 == 0: tsDead else: tsAuxiliary
          if i mod 2 == 1: k.traceCode = 4
          k.intervalUs = 4000
      var stored = openSeismic(path, keys = true)
      var plain = openSeismic(path)
      defer:
        stored.close()
        plain.close()
      doAssert stored.traceKeys(0).status == tsDead and
        stored.traceKeys(1).status == tsAuxiliary and stored.traceKeys(1).intervalUs == 4000
      for listed in [false, true]:
        var acc, want: StackAccumulator[float32]
        var asked = 0
        let cancel: Progress = proc (done, total: int64): bool =
          inc asked
          doAssert done == 0 and total == count
          false
        doAssertRaises SegCancelledError: acc.add(plain, 0 ..< count, listed, cancel)
        doAssert asked == 1 and acc.dtMs == 0, "cancelled within the first portion"
        asked = 0
        let progress: Progress = proc (done, total: int64): bool =
          if done == 0: inc asked
          true
        acc.add(plain, 0 ..< count, listed, progress)
        doAssert asked == firstLive div opts.chunkTraces, "progress is asked after each portion"
        want.add(stored, 0 ..< count, listed)
        let res = acc.finishBruteStack(bins)
        doAssert res.stacked == count - firstLive and sameBits(res, want.finishBruteStack(bins))
        for f in [addr stored, addr plain]:
          doAssert acc.refusal(f[], 0 ..< firstLive, listed) ==
            "no live traces with a sample interval to stack"

    block second_interval_in_the_middle:
      const other = 1500
      let path = writeTraces("keyless-two-intervals.sgy", 16) do (i: int, k: var TraceKeys):
        if i >= other: k.intervalUs = 4000
      var stored = openSeismic(path, keys = true)
      var plain = openSeismic(path)
      defer:
        stored.close()
        plain.close()
      let kept = other div opts.chunkTraces * opts.chunkTraces
      let prefix = bruteStack(stored, float32, 0 ..< kept, bins, vel, opts)
      var both: StackAccumulator[float32]
      for file in 1 .. 2: both.add(stored, 0 ..< kept, listed = false)
      let twice = both.finishBruteStack(bins)
      for workers in [1, 3, 8]:
        opts.workers = workers
        for listed in [false, true]:
          var acc: StackAccumulator[float32]
          let words = acc.refusal(stored, 0 ..< count, listed)
          doAssert "(2000.0 and 4000.0 µs, trace 1500)" in words and acc.dtMs == 0
          var last = 0'i64
          let progress: Progress = proc (done, total: int64): bool =
            last = done
            true
          doAssert acc.refusal(plain, 0 ..< count, listed, progress) == words
          doAssert last == kept, "refused at the chunk that holds it, not at " & $last
          doAssert sameBits(acc.finishBruteStack(bins), prefix), "a late refusal keeps " &
            "the chunks before it"
          acc.add(plain, 0 ..< kept, listed)
          doAssert acc.refusal(plain, 0 ..< count, listed) == words
          doAssert sameBits(acc.finishBruteStack(bins), twice), "a second file, refused in " &
            "its middle"
          doAssert acc.refusal(plain, other - 1 ..< count, listed) == words
          doAssert acc.dtMs == 0, "no trace stacked: the accumulator has no shape"
      opts.workers = 3

    block geometry_missing:
      const firstBinned = 1500
      const words = "bruteStack: no selected trace falls in the binning using its headers. " &
        "If geometry is missing, open with keys = true and join the survey with applySurvey"
      let path = writeTraces("keyless-half-geometry.sgy", 16) do (i: int, k: var TraceKeys):
        if i < firstBinned: k.ensemble = 0
      var stored = openSeismic(path, keys = true)
      var plain = openSeismic(path)
      defer:
        stored.close()
        plain.close()
      for listed in [false, true]:
        var acc, want: StackAccumulator[float32]
        acc.add(plain, 0 ..< count, listed)
        want.add(stored, 0 ..< count, listed)
        let res = acc.finishBruteStack(bins)
        doAssert res.stacked == count - firstBinned and res.skipped == firstBinned
        doAssert sameBits(res, want.finishBruteStack(bins)), "geometry in the second half"
        var last = 0'i64
        let progress: Progress = proc (done, total: int64): bool =
          last = done
          true
        doAssert acc.refusal(plain, 0 ..< firstBinned, listed, progress) == words
        doAssert last > 0 and last < firstBinned, "said at the end, never reported complete"
        doAssert acc.dtMs == 0, "no trace stacked: the accumulator has no shape"
        # In a held stack the sums stay and the file's live traces count as skipped.
        acc.add(plain, firstBinned ..< count, listed)
        doAssert acc.refusal(plain, 0 ..< firstBinned, listed) == words
        doAssert sameBits(acc.finishBruteStack(bins), res)

  block max_fold_of_any_layout:
    # maxFold reads the fold's buffer; a fold that is a strided view still
    # gives its own values.
    var res = StackResult[float32](binning: cdpBinning(1, 2), dtMs: 2,
      data: newTensor[float32](2, 3))
    var wide = newTensor[int32](2, 6)
    for b in 0 ..< 2:
      for j in 0 ..< 6: wide[b, j] = int32(10 * b + (if j mod 2 == 0: j else: 50))
    res.fold = wide[_, 0..4|2] # columns 0, 2, 4
    doAssert not res.fold.is_C_contiguous and res.fold.shape == [2, 3]
    doAssert res.maxFold(0) == 4 and res.maxFold(1) == 14
    res.fold = res.fold.clone()
    doAssert res.fold.is_C_contiguous
    doAssert res.maxFold(0) == 4 and res.maxFold(1) == 14
    doAssert res.stackKeys(1).status == tsLive and res.stackKeys(1).ensemble == 2
    res.fold[0, _] = 0'i32
    doAssert res.maxFold(0) == 0 and res.stackKeys(0).status == tsDead

  block decode_failures_counted:
    # Traces whose samples lie past the end of the file fail to decode: they
    # are counted, not stacked.
    var f = openSeismic(flat.path, keys = true)
    for t in [5, 6, 100]: f.mindex.entries[t].offset = int64(getFileSize(flat.path))
    let res = bruteStack(f, float32, binning, vel)
    doAssert res.failed == 3 and res.stacked == flat.traces - 3 and res.skipped == 0

  block skipped_traces:
    # A NaN static (unknown elevation) with statics on, and a trace with no
    # interval, are skipped; a trace fully stretch-muted is skipped too.
    var f = openSeismic(flat.path, keys = true)
    f.mindex.keys[7].rcvZ = NaN
    f.mindex.keys[8].intervalUs = NaN
    var opts = initBruteStackOptions()
    opts.statics = some(datumStatics(100, 2000))
    let res = bruteStack(f, float32, binning, vel, opts)
    doAssert res.skipped == 2 and res.stacked == flat.traces - 2
    opts = initBruteStackOptions(nmo = initNmoParams(maxStretch = 1e-6))
    opts.samples = 50 # 100 ms: every trace (none at zero offset) is muted
    let muted = bruteStack(f, float32, binning, vel, opts)
    doAssert muted.stacked == 0 and muted.skipped == flat.traces

  type LongTrace = enum
    ltLive, ltDead, ltAuxiliary, ltDecodeFailure, ltOutsideBin, ltNanOffset, ltNanT0,
    ltNanStatic, ltNanDatum, ltNanSample, ltZero, ltUnknown

  proc openLongTrace(kind: LongTrace): SeismicFile =
    let path = dir / ($kind & ".sgy")
    block:
      var w = openSeismicWriter(path, SegyOutputOptions())
      for i in 0 ..< 6:
        var x = newSeq[float32](if i == 2: 1500 else: 1000)
        if i != 2 or kind != ltZero: x.addNoise(1, seed = 40 + i)
        if i == 2 and kind == ltNanSample: x[300] = NaN
        var k = initTraceKeys()
        k.ensemble = 1
        k.offset = 10 * float64(i)
        k.t0Ms = 0
        k.intervalUs = 2000
        k.status = if i == 2 and kind == ltDead: tsDead else: tsLive
        k.srcZ = 90 + float64(i)
        k.rcvZ = 105 - float64(i)
        w.writeTrace(k, x)
      doAssert not w.close().isFatal
    result = openSeismic(path, keys = true)
    doAssert result.rowsOf(0 ..< result.len).numSamples(2) == 1500
    case kind
    of ltAuxiliary: result.mindex.keys[2].status = tsAuxiliary
    of ltDecodeFailure: result.mindex.entries[2].offset = int64(getFileSize(path))
    of ltOutsideBin: result.mindex.keys[2].ensemble = 99
    of ltNanOffset: result.mindex.keys[2].offset = NaN
    of ltNanT0: result.mindex.keys[2].t0Ms = NaN
    of ltNanDatum: result.mindex.keys[2].rcvZ = NaN
    of ltUnknown: result.mindex.keys[2].status = tsUnknown
    else: discard

  let decon = initPipeline([deconOp(predictiveSpec(wpMinimum, 2, 14, timeMute(0)))])

  block longer_dead_trace:
    # Rows are as wide as the longest live trace. A longer dead one is not
    # stacked, and does not stop a flow that needs whole traces.
    var f = openLongTrace(ltDead)
    doAssert f.traceKeys(2).status == tsDead
    let bins = cdpBinning(1, 1)
    var opts = initBruteStackOptions()
    let plain = bruteStack(f, float32, [0, 1, 3, 4, 5], bins, constantVelocity(2000), opts)
    opts.flow = decon
    for workers in [1, 4]:
      opts.workers = workers
      let want = bruteStack(f, float32, [0, 1, 3, 4, 5], bins, constantVelocity(2000), opts)
      let res = bruteStack(f, float32, bins, constantVelocity(2000), opts)
      doAssert want.stacked == 5 and res.stacked == 5 and res.data.shape == [1, 1000]
      doAssert res.data != plain.data, "the flow deconvolves"
      doAssert res.fold == want.fold
      for j in 0 ..< 1000:
        doAssert cast[uint32](res.data[0, j]) == cast[uint32](want.data[0, j])
    # Without stored keys the index gives the length, and it knows no status.
    var keyless = openSeismic(dir / "ltDead.sgy")
    opts.samples = 1500
    let want = bruteStack(f, float32, bins, constantVelocity(2000), opts)
    opts.samples = 0
    let res = bruteStack(keyless, float32, bins, constantVelocity(2000), opts)
    doAssert res.data.shape == [1, 1500] and sameBits(res, want)
    keyless.close()
    f.close()

  block longer_trace_without_interval:
    var f = openLongTrace(ltLive)
    defer: f.close()
    let bins = cdpBinning(1, 1)
    var edits: array[6, TraceCorrection]
    var keptEdits: seq[TraceCorrection] = @[]
    for i in 0..<edits.len:
      edits[i] = TraceCorrection(polarity: (if i == 4: -1 else: 1),
        shiftSamples: i - 2, staticMs: 1.5 * float64(i))
      if i != 2: keptEdits.add edits[i]
    for (status, us) in [(tsLive, 0.0), (tsLive, NaN), (tsUnknown, 0.0)]:
      f.mindex.keys[2].status = status
      f.mindex.keys[2].intervalUs = us
      for workers in [1, 4]:
        var opts = initBruteStackOptions(flow = decon, workers = workers)
        opts.statics = some(datumStatics(100, 2000))
        var kept: StackAccumulator[float32]
        kept.bruteStackInto(f, [0, 1, 3, 4, 5], bins, vel, opts, keptEdits)
        var want = kept.finishBruteStack(bins)
        doAssert want.stacked == 5 and want.skipped == 0 and want.failed == 0
        doAssert want.data.shape == [1, 1000]
        want.skipped = 1
        for listed in [false, true]:
          let res = stackWith(f, bins, opts, listed, edits)
          doAssert res.sameBits(want) and res.failed == 0, $status & " at " & $us

  block panel_with_interval_split:
    var f = openLongTrace(ltLive)
    defer: f.close()
    f.mindex.keys[2].intervalUs = 0
    let bins = cdpBinning(1, 1)
    let opts = initBruteStackOptions(flow = initPipeline([normalizeOp(normRms, perPanel)]))
    var kept: StackAccumulator[float32]
    kept.bruteStackInto(f, [0, 1], bins, vel, opts)
    kept.bruteStackInto(f, [3, 4, 5], bins, vel, opts)
    var want = kept.finishBruteStack(bins)
    doAssert want.stacked == 5 and want.skipped == 0 and want.failed == 0
    want.skipped = 1
    for listed in [false, true]:
      let res = stackWith(f, bins, opts, listed, [])
      doAssert res.sameBits(want) and res.failed == 0

  block longer_trace_counts_and_width:
    let bins = cdpBinning(1, 1)
    var opts = initBruteStackOptions(flow = decon)
    opts.statics = some(datumStatics(100, 2000))
    var dead = openLongTrace(ltDead)
    let narrow = bruteStack(dead, float32, bins, vel, opts)
    var wideOpts = opts
    wideOpts.samples = 1500
    let wide = bruteStack(dead, float32, bins, vel, wideOpts)
    dead.close()
    for (kind, stacked, skipped, failed, width) in [
        (ltDead, 5, 0, 0, 1000), (ltAuxiliary, 5, 0, 0, 1000),
        (ltDecodeFailure, 5, 0, 1, 1500), (ltOutsideBin, 5, 1, 0, 1500),
        (ltNanOffset, 5, 1, 0, 1500), (ltNanT0, 5, 1, 0, 1500),
        (ltNanStatic, 5, 1, 0, 1500), (ltNanDatum, 5, 1, 0, 1500),
        (ltNanSample, 5, 1, 0, 1500), (ltZero, 5, 1, 0, 1500),
        (ltUnknown, 6, 0, 0, 1500)]:
      var f = openLongTrace(kind)
      defer: f.close()
      var edits: array[6, TraceCorrection]
      for i in 0..<edits.len:
        edits[i] = TraceCorrection(staticMs: (if i == 2 and kind == ltNanStatic: NaN else: 0.0))
      let res = stackWith(f, bins, opts, listed = false, edits)
      doAssert (res.stacked, res.skipped, res.failed) == (stacked, skipped, failed), $kind
      doAssert res.data.shape == [1, width], $kind
      if kind != ltUnknown:
        var want = if width == 1000: narrow else: wide
        want.skipped = skipped
        want.failed = failed
        doAssert res.sameBits(want), $kind

  block interval_kept_exact:
    # A whole-microsecond interval whose value in ms is not a binary fraction
    # (1001 µs: 1.001 ms · 1000 is 1000.9999999999999, and 1472 of the 65535
    # SEG-Y intervals are like it): the stack keeps the input's µs and
    # stackKeys hands those to the writer.
    let path = dir / "odd.sgy"
    block:
      var w = openSeismicWriter(path, SegyOutputOptions())
      var x = newSeq[float32](200)
      x[50] = 1
      for cdp in 1 .. 2:
        for i in 0 ..< 3:
          var k = initTraceKeys()
          k.ensemble = float64(cdp)
          k.offset = 10 * float64(i)
          k.t0Ms = 0
          k.intervalUs = 1001
          k.status = tsLive
          w.writeTrace(k, x)
      doAssert not w.close().isFatal
    var f = openSeismic(path, keys = true)
    doAssert f.traceKeys(0).intervalUs == 1001
    let res = bruteStack(f, float32, cdpBinning(1, 2), constantVelocity(2000))
    doAssert res.stacked == 6 and res.dtMs == 1.001 and res.dtMs * 1000 != 1001
    doAssert res.intervalUs == 1001
    doAssert res.stackKeys(0).intervalUs == 1001
    let stackPath = dir / "odd_stack.sgy"
    doAssert not writeStack(stackPath, res).isFatal
    var st = openSeismic(stackPath, keys = true)
    doAssert st.len == 2 and st.traceKeys(1).intervalUs == 1001
    st.close()
    f.close()
    # A result built by hand, with no intervalUs: from its dtMs.
    let hand = StackResult[float32](binning: cdpBinning(1, 2), dtMs: 2,
      data: newTensor[float32](2, 3), fold: newTensor[int32](2, 3))
    doAssert hand.intervalUs == 0 and hand.stackKeys(0).intervalUs == 2000

  when not defined(useMalloc): # C malloc does not implement getOccupiedMem.
    block listed_memory:
      const
        count = 200_000
        width = 32
      let path = dir / "listed-memory.sgy"
      var w = openSeismicWriter(path, SegyOutputOptions())
      var k = stationKeys(100, 100, 0, 0, dt)
      k.ensemble = 1
      var trace: array[width, float32]
      trace.addSpike(6)
      for i in 0..<count: w.writeTrace(k, trace)
      doAssert not w.close().isFatal
      var f = openSeismic(path, keys = true)
      defer: f.close()
      let bins = cdpBinning(1, 8192)
      let list = toSeq(0..<count)
      var opts = initBruteStackOptions()
      opts.chunkTraces = 4096
      opts.maxRingBytes = 1 # the minimum ring of workers + 1 chunks
      opts.velocityCacheBytes = 0 # a velocity function needs one column
      for n in [count, 150_000, 100_000]:
        for corrected in [false, true]:
          let edits = if corrected: newSeqWith(n, TraceCorrection()) else: @[]
          var acc: StackAccumulator[float32]
          var held = 0
          let before = getOccupiedMem()
          let measure: Progress = proc (done, total: int64): bool =
            held = max(held, getOccupiedMem() - before)
            true
          acc.bruteStackInto(f, list.toOpenArray(0, n - 1), bins, vel, opts, edits, measure)
          doAssert acc.tracesAt(0) == n
          let estimate = bruteStackMemory(float32, bins.len, width, width, opts.workers,
            opts.chunkTraces, opts.maxRingBytes, opts.velocityCacheBytes,
            listedTraces = n, withCorrections = corrected)
          let label = $n & " listed, corrections=" & $corrected & ": estimate " & $estimate &
            ", heap " & $held
          echo label
          # The estimate reserves keyless scratch even for this stored-key job.
          let keyScratch = (opts.workers + 3) * opts.chunkTraces * sizeof(TraceKeys)
          doAssert estimate - keyScratch >= held and
            estimate - keyScratch - held <= held div 3, label

  block memory_bound:
    # One stack, whatever the number of workers (there were workers + 1).
    let m = bruteStackMemory(float32, bins = 1000, samples = 2001,
      inSamples = 2001, workers = 4)
    let chunk = 256 * 2001 * 4
    let ring = max(4 shl 20, 5 * chunk) + chunk
    # Per worker: the flow's scratch, an output trace, and the velocity
    # columns of the bins it met last (8 MiB of them: 524 of 2001 samples),
    # and the statics buffer.
    let cache = ((8 shl 20) div (2001 * 8)) * 2001 * 8
    doAssert cache <= 8 shl 20 and cache > (8 shl 20) - 2001 * 8
    let scratch = 4 * (16 * 4 * 2001 * 8 + (1 shl 20) + 2001 * 8 + cache + 256 * 8)
    let keyScratch = 7 * 256 * sizeof(TraceKeys)
    doAssert m == stackMemory(float32, 1000, 2001) + ring + scratch + keyScratch,
      "estimate must include the keyless chunk scratch"
    # ... of every bin when there are few, and of one bin at least.
    let small = stackMemory(float32, 3, 2001) + max(4 shl 20, 2 * chunk) + chunk +
      16 * 4 * 2001 * 8 + (1 shl 20) + 2001 * 8 + 256 * 8 + 4 * 256 * sizeof(TraceKeys)
    doAssert bruteStackMemory(float32, 3, 2001, 2001, 1) == small + 3 * 2001 * 8
    doAssert bruteStackMemory(float32, 3, 2001, 2001, 1,
      velocityCacheBytes = 0) == small + 2001 * 8
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, 3, 2001, 2001, 1, velocityCacheBytes = -1)
    let base = bruteStackMemory(float32, 1, 16, 16, 1)
    doAssert bruteStackMemory(float32, 1, 16, 16, 1, withCorrections = true) == base,
      "range corrections need no list or table"
    doAssert bruteStackMemory(float32, 1, 16, 16, 1, listedTraces = 41) ==
      base + 41 * sizeof(int), "the list without corrections needs no table"
    for (n, slots) in [(40, 64), (41, 128)]:
      doAssert bruteStackMemory(float32, 1, 16, 16, 1,
        listedTraces = n, withCorrections = true) == base + (n + 3 * slots) * sizeof(int)
    var sizeError = ""
    try:
      discard bruteStackMemory(float32, 1, 16, 16, 1, listedTraces = -1)
    except ValueError as e: sizeError = e.msg
    doAssert "listedTraces" in sizeError, sizeError
    let big = stackMemory(float32, 100_000, 2001)
    doAssert bruteStackMemory(float32, 100_000, 2001, 2001, workers = 8) -
      bruteStackMemory(float32, 100_000, 2001, 2001, workers = 1) < big div 4
    # Sizes beyond int are a ValueError in every build mode, as bad
    # arguments are (they were an OverflowDefect, or wrapped in danger).
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, high(int) div 16, 2001, 2001, 4)
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, 10, 10, high(int) div 8, 4)
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, 10, high(int) div 4, 10, 1)
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, 10, 10, 10, high(int) div 2)
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, 10, 10, 10, 1, chunkTraces = high(int) div 3)
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, 1, 1, 1, 1, chunkTraces = high(int) div 256)
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, 10, 10, 10, 1, maxRingBytes = high(int))
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, 1, 16, 16, 1, listedTraces = high(int))
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, 1, 16, 16, 1,
        listedTraces = high(int) div 32, withCorrections = true)
    doAssertRaises ValueError: discard bruteStackMemory(float32, -1, 10, 10, 1)
    doAssertRaises ValueError: discard bruteStackMemory(float32, 10, 10, 10, 0)
    doAssertRaises ValueError:
      discard bruteStackMemory(float32, 10, 10, 10, 1, chunkTraces = 0)
    # A stack longer than the input widens the chunks.
    doAssert bruteStackMemory(float32, 10, 4000, 2001, 1) -
      bruteStackMemory(float32, 10, 2001, 2001, 1) >= 2 * 256 * 1999 * 4
    # The scratch term bounds what a typical flow reserves.
    let plan = initPipeline([bandPassOp(Corners(f1: 4, f2: 8, f3: 60, f4: 80)),
      agcOp(500), normalizeOp(normPercentile, perPanel)]).compile(float32, 2, 2001)
    let w = plan.workspaceSize
    doAssert w.f32 * 4 + w.f64 * 8 + w.u32 * 4 <= 16 * 4 * 2001 * 8 + (1 shl 20)

  removeDir(dir)

when isMainModule: main()
