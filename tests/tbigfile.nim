## Stack a chunk-written SEG-Y within a process RSS budget.
## The RSS test failed with a chunk the size of the file, the sample comparison
## failed with reversed accumulation, and the cancellation test failed when
## the progress callback always returned true.

import std/[assertions, monotimes, os, strutils, tempfiles, times]
import processSEG
import utils/synth

when defined(windows): import std/winlean

const
  surveyBins* = 8
  surveyDtMs* = 2.0
  surveySpeed* = 2000.0

proc writeSurvey*(path: string, first, count, samples: int) =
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
  var writer = openSeismicWriter(path, SegyOutputOptions(traceSorting: 1, measurementSystem: 1))
  defer: doAssert not writer.close().isFatal, "could not finish " & path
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
  var asked: MonoTime
  var stoppedAt = 0'i64
  var cancelled = false
  block:
    var f = openSeismic(path, keys = true, opts = OpenOptions(access: faUnmapped))
    defer: f.close()
    let stop: Progress = proc (done, total: int64): bool =
      result = done < total div 2
      if not result:
        stoppedAt = done
        asked = getMonoTime()
    try:
      discard bruteStack(f, float32, bins, velocity, surveyOptions(workers), stop)
    except SegCancelledError:
      cancelled = true
    let elapsed = getMonoTime() - asked
    doAssert cancelled and elapsed.inMilliseconds < 2000,
      "mid-stack cancel did not return SegCancelledError within 2000 ms, workers=" & $workers
    doAssert stoppedAt >= f.len div 2 and stoppedAt < f.len, "cancel was not mid-stack"
    echo "cancel workers=", workers, " stoppedAt=", stoppedAt, " latencyUs=",
      elapsed.inMicroseconds
    when defined(linux):
      let atReturn = statusValue("Threads")
      # A joined pthread can still be visible to /proc while the kernel reaps its task.
      while statusValue("Threads") > before and (getMonoTime() - asked).inMilliseconds < 2000:
        sleep(1)
      doAssert statusValue("Threads") <= before, "worker threads remain after cancel"
      echo "threads before=", before, " atReturn=", atReturn, " after=", statusValue("Threads")
  when defined(windows):
    # parseSEG shares delete access. An exclusive open checks the reader is gone.
    let handle = createFileW(newWideCString(path), GENERIC_READ, 0, nil, OPEN_EXISTING,
      FILE_ATTRIBUTE_NORMAL, 0)
    doAssert handle != INVALID_HANDLE_VALUE, "reader remains open after cancel"
    discard closeHandle(handle)
  removeFile(path)

proc main*() =
  const
    samples = 2048
    count = 3072
    budgetKiB = 6 * 1024
    allowanceKiB = 2 * 1024
  let start = getMonoTime()
  let scratch = currentSourcePath().parentDir.parentDir / ".scratch"
  createDir(scratch)
  let dir = createTempDir("tbigfile-", "", scratch)
  defer: removeDir(dir)
  let path = dir / "whole.sgy"
  writeSurvey(path, 0, count, samples)
  let bytes = getFileSize(path)
  doAssert bytes >= 4'i64 * budgetKiB * 1024
  let bins = cdpBinning(1, surveyBins)
  let velocity = constantVelocity(surveySpeed)
  var stacks: array[3, StackResult[float32]]
  var expected: StackResult[float32]
  block:
    var f = openSeismic(path, keys = true, opts = OpenOptions(access: faUnmapped))
    defer: f.close()
    for i, workers in [1, 3, 8]:
      let opts = surveyOptions(workers)
      when defined(linux) and not defined(addressSanitizer):
        # Reset the lifetime high-water mark to the current RSS before each call.
        writeFile("/proc/self/clear_refs", "5")
        let before = statusValue("VmRSS")
      stacks[i] = bruteStack(f, float32, bins, velocity, opts)
      when defined(linux) and not defined(addressSanitizer):
        let added = statusValue("VmHWM") - before
        let estimate = (bruteStackMemory(float32, bins.len, samples, samples, workers,
          opts.chunkTraces, opts.maxRingBytes, opts.velocityCacheBytes) + 1023) div 1024
        echo "stack workers=", workers, " fileBytes=", bytes, " beforeKiB=", before,
          " addedKiB=", added, " estimateKiB=", estimate
        doAssert added < budgetKiB, "stack exceeded the 6 MiB RSS budget"
        doAssert added < estimate + allowanceKiB, "stack exceeded estimate plus 2 MiB"
    expected = stackInMemory(f, bins, velocity, surveyOptions(1), samples)
  for i, workers in [1, 3, 8]:
    checkBits(stacks[i], expected, $workers & " workers")
  doAssert expected.stacked == count and expected.fold[0, 0] == 0 and
    expected.fold[0, 400] == count div surveyBins, "survey must exercise stretch mute and fold"

  let parts = [dir / "first.sgy", dir / "second.sgy"]
  var acc: StackAccumulator[float32]
  for i, part in parts:
    writeSurvey(part, i * count div 2, count div 2, samples)
    var f = openSeismic(part, keys = true, opts = OpenOptions(access: faUnmapped))
    defer: f.close()
    acc.bruteStackInto(f, 0..<f.len, bins, velocity, surveyOptions(1 + i * 7))
  checkBits(acc.finishBruteStack(bins), expected, "two files")

  for i, workers in [1, 8]:
    checkCancel(parts[i], bins, velocity, workers)
  echo "tbigfile elapsedMs=", (getMonoTime() - start).inMilliseconds

when isMainModule: main()
