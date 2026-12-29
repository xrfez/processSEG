## Time deconvolution and spectral whitening, serial and pooled.
## Reset in-place input outside the timed apply and panel runs.

import std/[monotimes, random, strutils, times]
import benchutil
from parseSEG import TraceKeys, rowsOf, tsLive
from ../src/processSEG/decon/predictive as decon import nil
from ../src/processSEG/filter/design import Corners
from ../src/processSEG/pipeline import initPipeline, deconOp, whitenOp, compile, workspaceSize,
    apply
from ../src/processSEG/core/pool import newProcessPool, apply
include ../src/processSEG/decon/predictive

const
  columns = 3000
  windowSamples = 1500
  traces = 2000
  trials = 7

proc fill(x: var openArray[float32]; rng: var Rand) =
  for i in 3..<x.len:
    x[i] = rand(rng, -1.0..1.0).float32 + 0.8'f32 * x[i - 1] - 0.3'f32 * x[i - 3]

proc keysAndCounts(n: int; samples = columns): tuple[keys: seq[TraceKeys]; counts: seq[int]] =
  result = (newSeq[TraceKeys](n), newSeq[int](n))
  for row in 0..<n:
    result.keys[row].status = tsLive
    result.keys[row].t0Ms = 0
    result.counts[row] = samples

template timed(reps: int; prepare, body: untyped): float64 =
  block:
    var best = Inf
    for _ in 0..<trials:
      var elapsed = 0'i64
      for _ in 0..<reps:
        prepare
        let start = getMonoTime()
        body
        clobberMemory()
        elapsed += inNanoseconds(getMonoTime() - start)
      best = min(best, float64(elapsed) / float64(reps) / 1000)
    best

proc single(order, gap: int; rng: var Rand) =
  const reps = 1000
  var x = newSeq[float32](columns)
  var output = newSeq[float32](columns)
  fill(x, rng)
  var r = newSeq[float64](gap + order + 1)
  var f = newSeq[float64](order)
  var a = newSeq[float64](order)
  let acf = timed(reps, (discard)):
    autocorrelationInto(x.toOpenArray(0, windowSamples - 1), r)
  let loading = r[0] * 0.001
  var error = 0.0
  let solver = timed(reps, (discard)):
    error = solve(r, gap, loading, f, a)
  doAssert classify(error) notin {fcNaN, fcInf, fcNegInf}
  var coefficients = newSeq[float32](order)
  var original = newSeq[float32](columns)
  for i in 0..<order:
    coefficients[i] = float32(f[i])
  let applyUs = timed(reps, (for j in 0..<columns: output[j] = x[j])):
    applyRow(output, coefficients, gap, original)
  doAssert output[^1] != x[^1]
  echo order, " coefficients, gap ", gap, ": ", formatFloat(acf, ffDecimal, 2),
    " us autocorrelation, ", formatFloat(solver, ffDecimal, 2), " us solve, ",
    formatFloat(applyUs, ffDecimal, 2), " us apply"

proc panel(rng: var Rand) =
  var x = newSeq[float32](traces * columns)
  var output = newSeq[float32](x.len)
  for row in 0..<traces:
    fill(x.toOpenArray(row * columns, (row + 1) * columns - 1), rng)
  let headers = keysAndCounts(traces)
  let meta = initChunkMeta(rowsOf(headers.keys, headers.counts), 2)
  let b = rowBlock(output, traces, columns)
  let spec = decon.predictiveSpec(decon.wpMinimum, 0, 80, timeMute(0), windowSamples * 2)
  let plan = decon.initDeconPlan(float32, spec, 2, columns)
  let flow = initPipeline([deconOp(spec)]).compile(float32, 2, columns)
  var ws = initWorkspace()
  ws.reserve(flow.workspaceSize)
  template reset() =
    for j in 0..<x.len:
      output[j] = x[j]
  reset()
  decon.deconvolve(plan, b, meta, ws)
  let standalone = timed(1, reset()):
    decon.deconvolve(plan, b, meta, ws)
  doAssert output[^1] != x[^1]
  let last = output[^1]
  reset()
  flow.apply(b, meta, ws)
  let serial = timed(1, reset()):
    flow.apply(b, meta, ws)
  doAssert output[^1] == last
  let pool = newProcessPool(4)
  reset()
  pool.apply(flow, b, meta)
  let parallel = timed(1, reset()):
    pool.apply(flow, b, meta)
  doAssert output[^1] == last
  echo traces, " x ", columns, ", 40 coefficients"
  for (name, total) in [("deconvolve", standalone), ("pipeline, 1 thread", serial),
      ("pipeline, 4 workers", parallel)]:
    echo name, ": ", formatFloat(total / 1000, ffDecimal, 2), " ms panel, ",
      formatFloat(total / traces, ffDecimal, 2), " us per trace"

proc whitening(rng: var Rand) =
  const band = Corners(f1: 6, f2: 12, f3: 68, f4: 76)
  let pool = newProcessPool(4)
  var ws = initWorkspace()
  for (rows, samples) in [(1, 2001), (traces, columns)]:
    var x = newSeq[float32](rows * samples)
    var output = newSeq[float32](x.len)
    for row in 0..<rows:
      fill(x.toOpenArray(row * samples, (row + 1) * samples - 1), rng)
    let headers = keysAndCounts(rows, samples)
    let meta = initChunkMeta(rowsOf(headers.keys, headers.counts), 2)
    let b = rowBlock(output, rows, samples)
    template reset() =
      for j in 0..<x.len:
        output[j] = x[j]
    let counts = if rows == 1: @[1, 3, 6, 12] else: @[6]
    for count in counts:
      let plan = initPipeline([whitenOp(band, bands = count)]).compile(float32, 2, samples)
      ws.reserve(plan.workspaceSize)
      reset()
      plan.apply(b, meta, ws)
      let serial = timed((if rows == 1: 250 else: 1), reset()):
        plan.apply(b, meta, ws)
      doAssert output[^1] != x[^1]
      if rows == 1:
        echo count, " bands: ", formatFloat(serial, ffDecimal, 2), " us per trace"
      else:
        let last = output[^1]
        reset()
        pool.apply(plan, b, meta)
        let parallel = timed(1, reset()):
          pool.apply(plan, b, meta)
        doAssert output[^1] == last
        echo rows, " x ", samples, ", ", count, " bands"
        for (name, total) in [("1 thread", serial), ("4 workers", parallel)]:
          echo name, ": ", formatFloat(total / 1000, ffDecimal, 2), " ms panel, ",
            formatFloat(total / float64(rows), ffDecimal, 2), " us per trace"

when isMainModule:
  printHeader("Predictive deconvolution, float32, best of seven")
  var rng = initRand(512)
  single(40, 1, rng)
  single(100, 12, rng)
  single(250, 1, rng)
  panel(rng)
  printHeader("Spectral whitening, float32, best of seven")
  whitening(rng)
