## Measures stacking and address-space limits for a SEG-Y over 4 GiB.
## See bench/README.md for the external limit and input cleanup.

import std/[assertions, cmdline, monotimes, os, strutils, times]
from parseSEG import openSeismic, OpenOptions, faUnmapped, len, close
import processSEG
import ../tests/tbigfile

const
  samples = 16_384
  traceBytes = 480 + samples * sizeof(float32) # Rev 2.1 trace header and extension.
  surveyTraces = int(((4'i64 shl 30) + traceBytes - 1) div traceBytes)

proc stack(path: string, workers: int) =
  let bytes = getFileSize(path)
  let bins = cdpBinning(1, surveyBins)
  let opts = surveyOptions(workers)
  when defined(linux):
    let load = readFile("/proc/loadavg").splitWhitespace()
    echo "load1=", load[0], " load5=", load[1], " load15=", load[2]
  let start = getMonoTime()
  var f = openSeismic(path, keys = true, opts = OpenOptions(access: faUnmapped))
  defer: f.close()
  let opened = getMonoTime()
  when defined(linux):
    let openPeak = statusValue("VmHWM")
    writeFile("/proc/self/clear_refs", "5")
    let before = statusValue("VmRSS")
  let res = bruteStack(f, float32, bins, constantVelocity(surveySpeed), opts)
  let elapsed = getMonoTime() - start
  doAssert f.len > 0 and res.stacked == f.len and res.skipped == 0 and res.failed == 0
  echo "workers=", workers, " fileBytes=", bytes, " traces=", f.len,
    " openMs=", (opened - start).inMilliseconds, " totalMs=", elapsed.inMilliseconds,
    " MB/s=", formatFloat(float64(bytes) / float64(elapsed.inMicroseconds), ffDecimal, 2)
  when defined(linux):
    let stackPeak = statusValue("VmHWM")
    echo "peakKiB=", max(openPeak, stackPeak), " stackAddedKiB=", stackPeak - before,
      " addressPeakKiB=", statusValue("VmPeak"),
      " stackEstimateKiB=", (bruteStackMemory(float32, bins.len, samples, samples, workers,
        opts.chunkTraces, opts.maxRingBytes, opts.velocityCacheBytes) + 1023) div 1024

proc main() =
  if paramCount() == 0:
    echo "Run bbigfile by hand. See bench/README.md."
  elif paramCount() == 2 and paramStr(1) == "make":
    let path = paramStr(2)
    if fileExists(path):
      quit "Input already exists at " & path
    writeSurvey(path, 0, surveyTraces, samples)
    echo "fileBytes=", getFileSize(path), " traces=", surveyTraces
  elif paramCount() == 3 and paramStr(1) == "stack":
    let workers = parseInt(paramStr(3))
    if workers < 1 or workers > 32:
      quit "Choose between 1 and 32 workers"
    stack(paramStr(2), workers)
  else:
    quit "Usage: bbigfile make PATH | bbigfile stack PATH WORKERS"

when isMainModule: main()
