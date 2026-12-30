## FFT throughput: forward + inverse real FFTs of a viewer panel,
## 2000 traces, batched across traces (`forwardLanes`) and one trace at a time.
##
## Target: a forward + inverse pass over a 2000-trace float32
## panel at n = 2048 in ≤ 20 ms on one thread (≤ 5 µs per trace and transform),
## so that a band-pass of the panel (bfilter) fits a viewer frame with 4 workers.
## Long records: 200 traces at n = 65536 (a 60 s record at 1 ms, padded) and
## n = 60000 (2⁵·3·5⁴, unpadded), reported per trace.

import std/[math, os, strutils, times]
from parseSEG import initTraceKeys, rowsOf, TraceKeys
import processSEG/fft/dipfilter
import benchutil
import processSEG

const traces = 2000

proc run(T: typedesc, n: int, traces: int = traces) =
  let p = initFftPlan(T, n)
  var ws = initWorkspace()
  ws.reserve(p.workspaceSize)
  var x = newSeq[T](n * fftLanes)
  for i in 0..<x.len: x[i] = T(sin(float64(i) * 0.01))
  var re, im = newSeq[T](p.bins * fftLanes)
  let batches = (traces + fftLanes - 1) div fftLanes
  # One "iteration" is the whole panel: every batch forward then inverse.
  let flops = 2.5 * float64(n) * log2(float64(n)) * 2 * float64(traces)
  let r = bench($T & " lanes  n=" & $n & " fwd+inv " & $traces & " traces", bytesPerIter = 0):
    for _ in 0..<batches:
      p.forwardLanes(x, re, im, ws)
      p.inverseLanes(re, im, x, ws)
  r.report
  echo "    ", formatFloat(r.medianNs / 1e6, ffDecimal, 2), " ms per panel, ",
    formatFloat(r.medianNs / float64(2 * traces), ffDecimal, 0),
        " ns per trace and transform, ",
    formatFloat(flops / r.medianNs, ffDecimal, 1), " GFlop/s (2.5·n·log2 n per transform)"
  var y = newSeq[T](n)
  for i in 0..<n: y[i] = T(cos(float64(i) * 0.02))
  var r1, i1 = newSeq[T](p.bins)
  let s = bench($T & " single n=" & $n & " fwd+inv 1 trace", bytesPerIter = 0):
    p.forward(y, r1, i1, ws)
    p.inverse(r1, i1, y, ws)
  s.report
  echo "    ", formatFloat(s.medianNs / 2, ffDecimal, 0), " ns per transform"
  echo "# checksum ", x[7], " ", y[3]

proc dipRun(traces, samples: int) =
  const
    spacing = 5.0
    dtMs = 2.0
  let p = initDipPlan(float32, fanCut(1500, 2250), dtMs, spacing, samples, traces)
  var ws = initWorkspace()
  ws.reserve(p)
  var keys = newSeq[TraceKeys](traces)
  var lengths = newSeq[int](traces)
  var positions = newSeq[float64](traces)
  var raw, data = newSeq[float32](traces * samples)
  for r in 0..<traces:
    keys[r] = initTraceKeys()
    keys[r].record = 1
    positions[r] = float64(r) * spacing
    lengths[r] = samples
    let lag = float64(r mod 120) * 7.5
    let amp = pow(10.0, -2.2 * float64(r) / float64(traces - 1))
    for j in 0..<samples:
      let ms = float64(j) * dtMs
      raw[r * samples + j] = float32(amp *
        (10 * ricker(ms - 100 - lag, 12) + ricker(ms - 900 - lag / 8, 40)))
  let meta = initChunkMeta(rowsOf(keys, lengths), dtMs)
  let b = rowBlock(data, traces, samples)
  var perCall: seq[float64]
  for i in 0..<18:
    copyMem(addr data[0], addr raw[0], data.len * sizeof(float32))
    let start = cpuTime()
    let ev = p.filterDips(b, meta, positions, traces, ws)
    let ns = (cpuTime() - start) * 1e9
    clobberMemory()
    doAssert ev.filtered == traces
    if i >= 3: perCall.add ns
  let size = p.workspaceSize
  let name = "float32 dip fan " & $traces & " × " & $samples
  benchResult(name, perCall, 0, perCall.len).report
  echo "    workspace bytes: ", 4 * (size.f32 + size.u32) + 8 * size.f64

proc main() =
  if commandLineParams() == @["--dip"]:
    printHeader "serial dip fan, CPU time per gather"
    dipRun(282, 1501)
    dipRun(4000, 3001)
    return
  printHeader "real FFT, " & $traces & " traces, forward + inverse"
  for n in [2048, 2025, 4096, 1000]:
    run(float32, n)
  run(float64, 2048)
  # A 60 s record at 1 ms (60001 samples) pads to 65536; 200 such traces.
  run(float32, 65536, traces = 200)
  run(float32, 60000, traces = 200)

main()
