## Stacks a SEG-Y four times larger than the memory of the whole process.
## The budget test failed with the file's samples held once beside the stack, the
## index test with stored keys in both opens, the sample comparison with reversed
## accumulation, and the cancellation test with a callback that never asked.
## With the heap-accounting guard removed, `-d:useMalloc` reports zero index bytes.

# nimtest: separate: tbigfile.nims compiles it with the C optimizer in debug builds too

import std/[assertions, monotimes, os, strutils, tempfiles, times]
import processSEG
import utils/synth

when defined(windows): import std/winlean

const
  surveyBins* = 8       ## Number of CDP bins in the synthetic survey.
  surveyDtMs* = 2.0     ## Synthetic trace sample interval in milliseconds.
  surveySpeed* = 2000.0 ## Synthetic moveout velocity in metres per second.

proc writeSurvey*(path: string, first, count, samples: int, format = st5) =
  ## Writes a range of the synthetic survey, one trace at a time.
  # Repeat a fixed set of waveforms so generation stays cheap at any file size.
  var signals: array[127, seq[float32]]
  for i, signal in signals.mpairs:
    signal = newSeq[float32](samples)
    let offset = float64(160 + 20 * (i mod 23))
    signal.addRicker(surveyDtMs, hyperbolicMs(360, surveySpeed, offset) +
      float64(i mod 13), 22 + float64(i mod 9))
    signal.addRicker(surveyDtMs, hyperbolicMs(970, surveySpeed, offset),
      30, float64(i mod 17 - 8) / 16)
  var writer = openSeismicWriter(path, SegyOutputOptions(format: format,
    traceSorting: 1, measurementSystem: 1))
  for i in first ..< first + count:
    let pattern = i mod signals.len
    let x = 10_000.0 + 25.0 * float64(i mod surveyBins)
    let offset = float64(160 + 20 * (pattern mod 23))
    var keys = stationKeys(x - offset / 2, x + offset / 2,
      90.0 + float64(pattern mod 17), 98.0 + float64(pattern mod 11), surveyDtMs)
    keys.ensemble = float64(i mod surveyBins + 1)
    keys.record = float64(i div surveyBins + 1)
    keys.channel = keys.ensemble
    writer.writeTrace(keys, signals[pattern])
  # A failed write has closed the writer itself.
  doAssert not writer.close().isFatal, "could not finish " & path

proc surveyOptions*(workers: int): BruteStackOptions =
  ## Datum statics precede the Butterworth band-pass, RMS AGC and stretch mute.
  result = initBruteStackOptions(workers = workers,
    flow = initPipeline([iirOp(butterBandPass(8, 80)), agcOp(160)]),
    nmo = initNmoParams(siCubic, maxStretch = 0.35))
  result.statics = some(datumStatics(100, surveySpeed))
  result.chunkTraces = 16
  result.maxRingBytes = 1 # Use the prefetcher's minimum of workers + 1 chunks.
  result.velocityCacheBytes = 0

proc statusValue*(field: string): int =
  ## Reads a numeric field from Linux's process status. Memory is in KiB.
  for line in lines("/proc/self/status"):
    if line.startsWith(field & ":"):
      return parseInt(line.splitWhitespace()[1])
  raise newException(IOError, "missing " & field & " in /proc/self/status")

proc stackInMemory(f: SeismicFile, bins: Binning, velocity: VelocityFunction,
    opts: BruteStackOptions, samples: int): StackResult[float32] =
  var raw = newTensor[float32](f.len, samples)
  discard f.readTracesInto(0..<f.len, raw)
  let meta = chunkMeta(f, 0..<f.len)
  raw.applyStatics(meta, opts.statics.get, opts.staticsInterp)
  let plan = opts.flow.compile(float32, surveyDtMs, samples)
  var ws = initWorkspace()
  ws.reserve(plan)
  plan.apply(raw, meta, ws)
  let traces = rowBlock(raw)
  var velocities = newSeq[float64](samples)
  velocity.vrmsInto(0, surveyDtMs, velocities)
  var row = newSeq[float32](samples)
  var acc = initStackAccumulator[float32](bins.len, samples, surveyDtMs, 0)
  for i in 0..<f.len:
    let keys = meta.keys(i)
    let bin = bins.binOf(keys)
    discard nmoInto(traces.row(i), meta.sampleTimeMs(i, 0), row, 0, surveyDtMs,
      keys.offset, velocities, opts.nmo)
    doAssert acc.addLive(bin, row)
    acc.addMidpoint(bin, keys.cmpX, keys.cmpY)
  result = acc.finishBruteStack(bins)

proc checkBits(got, expected: StackResult[float32], label: string) =
  doAssert got.data.shape == expected.data.shape and got.fold == expected.fold and
    got.stacked == expected.stacked and got.skipped == 0 and got.failed == 0 and
    got.cmpX == expected.cmpX and got.cmpY == expected.cmpY and got.dtMs == expected.dtMs and
    got.startMs == expected.startMs, "stack metadata differs for " & label
  for bin in 0..<got.data.shape[0]:
    for sample in 0..<got.data.shape[1]:
      doAssert cast[uint32](got.data[bin, sample]) == cast[uint32](expected.data[bin, sample]),
        "stack sample bits differ for " & label & ", bin " & $bin & ", sample " & $sample

proc checkCancel(path: string, bins: Binning, velocity: VelocityFunction, workers: int) =
  when defined(linux):
    let before = statusValue("Threads")
  doAssertRaises(SegCancelledError):
    discard openSeismic(path, opts = OpenOptions(access: faUnmapped),
      progress = proc (done, total: int64): bool = false)
  block:
    var f = openSeismic(path, opts = OpenOptions(access: faUnmapped))
    defer: f.close()
    # At the first report, and halfway.
    for part in [f.len, 2]:
      let stopAt = int64(f.len div part)
      var asked: MonoTime
      var stoppedAt = 0'i64
      var cancelled = false
      let stop: Progress = proc (done, total: int64): bool =
        result = done < stopAt
        if not result:
          stoppedAt = done
          asked = getMonoTime()
      try:
        discard bruteStack(f, float32, bins, velocity, surveyOptions(workers), stop)
      except SegCancelledError:
        cancelled = true
      let elapsed = getMonoTime() - asked
      doAssert cancelled and elapsed.inMilliseconds < 2000,
        "cancel did not return SegCancelledError within 2000 ms, workers=" & $workers
      doAssert stoppedAt < f.len, "cancel was not before the last chunk"
      echo "cancel workers=", workers, " stoppedAt=", stoppedAt, " latencyUs=",
        elapsed.inMicroseconds
      when defined(linux):
        # A joined pthread can still be visible to /proc while the kernel reaps its task.
        while statusValue("Threads") > before and (getMonoTime() - asked).inMilliseconds < 2000:
          sleep(1)
        doAssert statusValue("Threads") <= before, "worker threads remain after cancel"
  when defined(windows):
    # parseSEG shares delete access. An exclusive open checks the reader is gone.
    let handle = createFileW(newWideCString(path), GENERIC_READ, 0, nil, OPEN_EXISTING,
      FILE_ATTRIBUTE_NORMAL, 0)
    doAssert handle != INVALID_HANDLE_VALUE, "reader remains open after cancel"
    discard closeHandle(handle)
  removeFile(path)

proc main*() =
  ## Checks stack memory, sample identity and cancellation on a synthetic SEG-Y.
  const
    # AddressSanitizer keeps freed blocks, and Windows counts memory another way.
    measured = defined(linux) and not defined(addressSanitizer)
    measureIndex = measured and not defined(useMalloc) # C malloc does not implement getOccupiedMem.
    samples = 2048
    count = if measured: 25_920 else: 3072
    # The whole process: parseSEG's reader and index, the stack and its workers, and
    # the program itself. See docs/proof.md#larger-than-memory-stack for the reader figures.
    # (`-d:parseSegReadCacheStress` is no shortcut: it overwrites dropped blocks and
    # keeps their pages, so the whole file stays resident.)
    budgetKiB = 104 * 1024
    keyBytes = 184 # What stored keys add to the index for each trace.
    partTraces = 1536
  let start = getMonoTime()
  let scratch = currentSourcePath().parentDir.parentDir / ".scratch"
  createDir(scratch)
  let dir = createTempDir("tbigfile-", "", scratch)
  defer: removeDir(dir)
  let path = dir / "whole.sgy"
  # Samples of 8 bytes: a file as large with half the samples to stack.
  writeSurvey(path, 0, count, samples, st6)
  let bins = cdpBinning(1, surveyBins)
  let velocity = constantVelocity(surveySpeed)
  when measured:
    doAssert getFileSize(path) >= 4'i64 * budgetKiB * 1024
  when measureIndex:
    var indexBytes: array[bool, int]
  var stacks: seq[StackResult[float32]] = @[]
  const runs = [(false, 1), (false, 3), (false, 8), (true, 3)]
  for (keys, workers) in runs:
    when measured:
      # Reset the lifetime high-water mark to the current RSS before each open.
      writeFile("/proc/self/clear_refs", "5")
    when measureIndex:
      let before = getOccupiedMem()
    var f = openSeismic(path, keys, opts = OpenOptions(access: faUnmapped))
    defer: f.close()
    when measureIndex:
      indexBytes[keys] = getOccupiedMem() - before
    stacks.add bruteStack(f, float32, bins, velocity, surveyOptions(workers))
    when measured:
      let total = statusValue("VmHWM") + statusValue("VmSwap")
      let budget = budgetKiB + (if keys: keyBytes * count div 1024 else: 0)
      echo "stack keys=", keys, " workers=", workers, " fileKiB=", getFileSize(path) div 1024,
        " totalKiB=", total, " budgetKiB=", budget
      doAssert total < budget, "the process exceeded its memory budget"
  when measureIndex:
    let added = (indexBytes[true] - indexBytes[false]) / count
    echo "index bytes a trace=", indexBytes[false] / count, " keys add=", added
    # 24 bytes, and the read cache's list of blocks shared out over the traces.
    doAssert indexBytes[false] div count in 24..36, "the index is not about 24 bytes a trace"
    doAssert abs(added - keyBytes) < 8, "stored keys do not add 184 bytes a trace"

  var f = openSeismic(path, keys = true, opts = OpenOptions(access: faUnmapped))
  defer: f.close()
  let expected = stackInMemory(f, bins, velocity, surveyOptions(1), samples)
  for i, (keys, workers) in runs:
    checkBits(stacks[i], expected, $workers & " workers, keys=" & $keys)
  doAssert expected.stacked == count and expected.fold[0, 0] == 0 and
    expected.fold[0, 400] == count div surveyBins, "survey must exercise stretch mute and fold"

  let parts = [dir / "first.sgy", dir / "second.sgy"]
  var acc: StackAccumulator[float32]
  for i, part in parts:
    writeSurvey(part, i * partTraces, partTraces, samples)
    var f = openSeismic(part, opts = OpenOptions(access: faUnmapped))
    defer: f.close()
    acc.bruteStackInto(f, 0..<f.len, bins, velocity, surveyOptions(1 + i * 7))
  checkBits(acc.finishBruteStack(bins),
    bruteStack(f, float32, 0 ..< 2 * partTraces, bins, velocity, surveyOptions(1)), "two files")

  for i, workers in [1, 8]:
    checkCancel(parts[i], bins, velocity, workers)
  echo "tbigfile elapsedMs=", (getMonoTime() - start).inMilliseconds

when isMainModule: main()
