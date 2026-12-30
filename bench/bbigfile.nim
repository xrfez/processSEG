## Measures time and process memory for a stack of a SEG-Y with as many traces as a survey.
## See bench/README.md for the commands, the limit set from outside and the cleanup.

import std/[assertions, cmdline, monotimes, os, strutils, times]
from parseSEG import openSeismic, OpenOptions, faUnmapped, Progress, len, close
import processSEG
import ../tests/tbigfile

when defined(windows): import std/winlean
else: import std/posix

const
  surveyTraces {.intdefine.} = 20_000_000
  # With fewer samples the stretch mute leaves nothing of the far offsets.
  samples = 256
  traceBytes = 480 + samples * sizeof(float32) # Rev 2.1 trace header and extension.
  keepFree = 40'i64 shl 30

when defined(windows):
  proc getDiskFreeSpaceEx(dir: WideCString, available, total, free: ptr int64): WINBOOL {.
    stdcall, dynlib: "kernel32", importc: "GetDiskFreeSpaceExW", sideEffect.}

proc freeSpace(dir: string): int64 =
  when defined(windows):
    if getDiskFreeSpaceEx(newWideCString(dir), addr result, nil, nil) == 0:
      raiseOSError(osLastError(), dir)
  else:
    var disk: Statvfs
    if statvfs(dir.cstring, disk) != 0:
      raiseOSError(osLastError(), dir)
    result = int64(disk.f_bavail) * int64(disk.f_frsize)

proc make(path: string) =
  if fileExists(path):
    quit "Input already exists at " & path
  # `keepFree` stays free beside the survey.
  let needed = int64(surveyTraces) * traceBytes + keepFree
  let available = freeSpace(path.absolutePath.parentDir)
  if available < needed:
    quit "Needs " & $needed & " bytes free, 40 GiB of them to spare, but the disk has " & $available
  # A failed write leaves nothing: the file gets its name when it is whole.
  writeSurvey(path, 0, surveyTraces, samples)
  echo "fileBytes=", getFileSize(path), " traces=", surveyTraces

proc stack(path: string, workers: int) =
  let bins = cdpBinning(1, surveyBins)
  var opts = surveyOptions(workers)
  # The library's own defaults, not the small buffers of the test.
  let usual = initBruteStackOptions()
  opts.chunkTraces = usual.chunkTraces
  opts.maxRingBytes = usual.maxRingBytes
  opts.velocityCacheBytes = usual.velocityCacheBytes
  when defined(linux):
    echo "load=", readFile("/proc/loadavg").strip, " startKiB=", statusValue("VmRSS")
  let start = getMonoTime()
  var first = start
  let progress: Progress = proc (done, total: int64): bool =
    if first == start: first = getMonoTime()
    result = true
  var f = openSeismic(path, opts = OpenOptions(access: faUnmapped))
  defer: f.close()
  let opened = getMonoTime()
  let res = bruteStack(f, float32, bins, constantVelocity(surveySpeed), opts, progress)
  let finish = getMonoTime()
  doAssert f.len > 0 and res.stacked == f.len and res.skipped == 0 and res.failed == 0
  echo "workers=", workers, " fileBytes=", getFileSize(path), " traces=", f.len,
    " openMs=", (opened - start).inMilliseconds,
    " firstProgressMs=", (first - start).inMilliseconds,
    " totalMs=", (finish - start).inMilliseconds,
    " stackEstimateKiB=", (bruteStackMemory(float32, bins.len, samples, samples, workers,
      opts.chunkTraces, opts.maxRingBytes, opts.velocityCacheBytes) + 1023) div 1024
  when defined(linux):
    # Page tables are not part of the resident size, but a cgroup counts them.
    echo "peakKiB=", statusValue("VmHWM"), " swapKiB=", statusValue("VmSwap"),
      " pageTablesKiB=", statusValue("VmPTE"), " addressPeakKiB=", statusValue("VmPeak")

proc main() =
  if paramCount() == 0:
    echo "Run bbigfile by hand. See bench/README.md."
  elif paramCount() == 2 and paramStr(1) == "make":
    make(paramStr(2))
  elif paramCount() == 3 and paramStr(1) == "stack":
    let workers = parseInt(paramStr(3))
    if workers < 1 or workers > 32:
      quit "Choose between 1 and 32 workers"
    stack(paramStr(2), workers)
  else:
    quit "Usage: bbigfile make PATH | bbigfile stack PATH WORKERS"

when isMainModule: main()
