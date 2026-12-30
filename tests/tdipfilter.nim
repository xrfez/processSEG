## Velocity fans on whole gathers.
##
## Fail-first: bypassing RMS balance raised reflection error to 2.23%.
## Zero fill changed a flat event beside gaps. Skipping the grid permutation
## changed shuffled rows. Running an empty fan reported rows filtered.
## Each refusal lost its message when its check was bypassed. Disabling time,
## space or writeback cancellation separately made that stop test fail.

import std/[assertions, math, random]
import processSEG
import processSEG/fft/dipfilter
import utils/[allocs, synth]

func positions(n: int, spacing: float64): seq[float64] =
  result = newSeq[float64](n)
  for r in 0..<n: result[r] = float64(r) * spacing

proc filter[T](p: DipPlan[T], g: SynthGather[T], pos: openArray[float64],
    ws: var Workspace, stop: StopCheck = nil): DipEvidence =
  p.filterDips(rowBlock(g.data), initChunkMeta(g.rows, g.dtMs, g.firstSample), pos,
    g.len, ws, stop)

proc sameRow[T](a, b: SynthGather[T], r, s: int): bool =
  equalMem(rowBlock(a.data).rowPtr(r), rowBlock(b.data).rowPtr(s), a.cols * sizeof(T))

proc sameBits[T](a, b: SynthGather[T]): bool =
  result = true
  for r in 0..<a.len:
    if not sameRow(a, b, r, r): return false

proc field[T: SampleType](pos: openArray[float64], cols: int, dtMs: float64):
    SynthGather[T] =
  result = shotGather[T](0, pos, cols, dtMs)
  let b = rowBlock(result.data)
  for r, x in pos:
    for j in 0..<cols:
      b.row(r)[j] = T(ricker(float64(j) * dtMs - 40 - x * 0.5, 12))

proc quality() =
  const
    nr = 120
    nc = 1001
    dt = 2.0
    dx = 5.0
  let pos = positions(nr, dx)
  var roll = shotGather[float64](0, pos, nc, dt)
  var reflections = roll.clone
  # Narrow-band dispersive roll: carriers move at different speeds inside
  # a packet whose envelope travels at 800 m/s. Four equal-energy bands
  # have a combined amplitude of 10 in quadrature.
  for r, x in pos:
    for j in 0..<nc:
      let t = float64(j) * dt / 1000 - 0.28
      let envelope = exp(-0.5 * ((t - x / 800) / 0.075) ^ 2)
      for (hz, mps) in [(7.0, 330.0), (10.0, 430.0), (13.0, 570.0), (17.0, 770.0)]:
        roll.data[r, j] += 5 * envelope * cos(2 * PI * hz * (t - x / mps))
  for t in [1430.0, 1540.0, 1650.0, 1760.0, 1870.0]:
    reflections.addHyperbola(t, 3200, 40)
  for r in 0..<nr:
    let spread = pow(10.0, -2.2 * float64(r) / float64(nr - 1))
    for j in 0..<nc:
      roll.data[r, j] *= spread
      reflections.data[r, j] *= spread
  let p = initDipPlan(float64, fanCut(1500, 2250, 22), dt, dx, nc, nr)
  var ws = initWorkspace()
  ws.reserve(p)
  var mixed = roll.clone
  for r in 0..<nr:
    for j in 0..<nc: mixed.data[r, j] += reflections.data[r, j]
  let src = mixed.clone
  let quiet = allocsIn:
    doAssert p.filter(mixed, pos, ws).filtered == nr
  doAssert quiet == 0, "dip filter allocated " & $quiet & " times"
  var before, after, signal, err = 0.0
  for r in 6..<nr - 6:
    let spread = pow(10.0, -2.2 * float64(r) / float64(nr - 1))
    for j in 0..<nc:
      if j < 685:
        before += (roll.data[r, j] / spread) ^ 2
        after += ((mixed.data[r, j] - reflections.data[r, j]) / spread) ^ 2
      elif j >= 710:
        signal += reflections.data[r, j] ^ 2
        err += (mixed.data[r, j] - src.data[r, j]) ^ 2
  let rollDb = 10 * log10(after / before)
  let reflectionError = 100 * sqrt(err / signal)
  echo "  120 × 1001: roll ", rollDb, " dB; reflection error ", reflectionError, "%"
  doAssert rollDb <= -17, "balanced roll " & $rollDb & " dB exceeds -17 dB"
  doAssert reflectionError <= 1.5, "reflection error " & $reflectionError & "% exceeds 1.5%"

  for missing in [1, 3, 10]:
    var gapped = src.clone
    for r in 60..<60 + missing: gapped.keys[r].status = tsDead
    let ev = p.filter(gapped, pos, ws)
    doAssert ev.empty == missing and ev.left == missing and ev.filtered == nr - missing
    for r in 60..<60 + missing:
      doAssert sameRow(gapped, src, r, r), "dead row changed"
    var energy, difference = 0.0
    for r in 55..65 + missing:
      if gapped.keys[r].status != tsDead:
        for j in 710..<nc:
          difference += (gapped.data[r, j] - mixed.data[r, j]) ^ 2
          energy += reflections.data[r, j] ^ 2
    let nearby = 100 * sqrt(difference / energy)
    echo "  gap ", missing, ": nearby reflection difference ", nearby, "%"
    if missing == 1:
      doAssert nearby <= 1.5, "single gap error " & $nearby & "% exceeds 1.5%"
    # Omitting positions entirely gives the same answer on the retained rows.
    var kept: seq[float64]
    for r, x in pos:
      if gapped.keys[r].status != tsDead: kept.add x
    var sparse = shotGather[float64](0, kept, nc, dt)
    var i = 0
    for r in 0..<nr:
      if gapped.keys[r].status != tsDead:
        for j in 0..<nc: sparse.data[i, j] = src.data[r, j]
        inc i
    doAssert p.filter(sparse, kept, ws).empty == missing
    i = 0
    for r in 0..<nr:
      if gapped.keys[r].status != tsDead:
        doAssert sameRow(gapped, sparse, r, i), "absent and dead rows filter differently"
        inc i

proc gapFill() =
  const
    n = 24
    cols = 257
  let pos = positions(n, 5)
  let p = initDipPlan(float64, fanCut(1000, 1500), 2, 5, cols, n)
  var ws = initWorkspace()
  ws.reserve(p)
  var flat = shotGather[float64](0, pos, cols, 2)
  for r in 0..<n:
    for j in 0..<cols:
      flat.data[r, j] = ricker(2.0 * float64(j) - 230, 10)
  let full = flat.clone
  discard p.filter(full, pos, ws)
  for gap in [2..2, 9..11, 14..23, 0..2]:
    var gapped = flat.clone
    for r in gap: gapped.keys[r].status = tsDead
    discard p.filter(gapped, pos, ws)
    for r in 0..<n:
      if r notin gap:
        doAssert sameRow(full, gapped, r, r), "a gap in a flat event changed its neighbours"

proc aliasing() =
  const n = 120
  const cols = 1001
  for dx in [5.0, 25.0]:
    let pos = positions(n, dx)
    var g = shotGather[float64](0, pos, cols, 2)
    var before, after = 0.0
    for r, x in pos:
      for j in 0..<cols:
        let t = float64(j) * 0.002 - 1
        let y = exp(-0.5 * (t / 0.14) ^ 2) * cos(2 * PI * 12 * (t - x / 300))
        g.data[r, j] = y
        before += y * y
    let p = initDipPlan(float64, fanCut(1500, 2250, 22), 2, dx, cols, n)
    var ws = initWorkspace()
    ws.reserve(p)
    discard p.filter(g, pos, ws)
    for r in 0..<n:
      for j in 0..<cols: after += g.data[r, j] ^ 2
    let db = 10 * log10(after / before)
    echo "  300 m/s at 12 Hz, ", dx, " m: ", db, " dB"
    if dx == 5: doAssert db < -15, "unaliased roll passed the fan"
    else: doAssert db > -4, "folded roll was removed"

proc refusals() =
  const
    n = 24
    cols = 64
    dt = 2.0
  let pos = positions(n, 25)
  let p = initDipPlan(float32, fanCut(500, 900), dt, 25, cols, n)
  var ws = initWorkspace()
  ws.reserve(p)
  var g = field[float32](pos, cols, dt)
  # Make every row usable independently of whether the wavelet falls in this short trace.
  for r in 0..<n:
    g.data[r, 0] = 1
  let src = g.clone
  let b = rowBlock(g.data)
  template refuses(label, message, call: untyped) =
    block:
      var got = ""
      try:
        discard call
      except ValueError as e:
        got = e.msg
      doAssert got == message, label & " expected " & message & ", got " & got
      doAssert sameBits(g, src), label & " changed samples"
  template apply(pos, traces, interval, first: untyped): untyped =
    p.filterDips(b, initChunkMeta(g.rows, interval, first), pos, traces, ws)

  refuses("partial gather", "the block holds 24 of the gather's 25 traces: read the whole gather",
    apply(pos, 25, dt, 0))
  refuses("first sample", "the rows are a window of their traces: filter whole traces, then cut the window",
    apply(pos, n, dt, 1))
  g.numSamples[4] = cols + 1
  refuses("trace length", "the rows are a window of their traces: filter whole traces, then cut the window",
    apply(pos, n, dt, 0))
  g.numSamples[4] = cols
  g.keys[4].record = 2
  refuses("two records", "the rows hold 2 records", apply(pos, n, dt, 0))
  g.keys[4].record = 1
  var moved = pos
  moved[14] = moved[13]
  refuses("duplicate", "traces 14 and 15 stand at one place: pass one receiver line and one component",
    apply(moved, n, dt, 0))
  moved = pos
  moved[4] += 10
  refuses("skid", "trace 5 is 0.4 of the spacing off its place: nothing is resampled",
    apply(moved, n, dt, 0))
  for r in 0..<13: g.keys[r].status = tsDead
  refuses("empty", "more than half the places are empty: is the spacing 25 m?",
    apply(pos, n, dt, 0))
  for r in 0..<13: g.keys[r].status = tsLive
  let pos11 = pos[0..<11]
  let eleven = initDipPlan(float32, fanCut(500, 900), dt, 25, cols, 22)
  refuses("11 live", "a dip filter needs 12 live traces, got 11",
    eleven.filterDips(b.sub(0..10), initChunkMeta(g.rows, dt).sub(0..10), pos11, 11, ws))
  refuses("interval", "the rows' interval 4.0 ms is not the plan's 2.0 ms",
    apply(pos, n, 4.0, 0))
  refuses("metadata rows", "the block has 24 rows, the meta 23",
    p.filterDips(b, initChunkMeta(g.rows, dt).sub(0..22), pos, n, ws))
  refuses("position count", "a dip filter needs one position per row",
    apply(pos11, n, dt, 0))
  moved = pos
  moved[4] = NaN
  refuses("position finite", "trace 5 has no finite position", apply(moved, n, dt, 0))
  moved = pos
  moved[^1] += 25
  refuses("beyond grid", "trace 24 lies beyond the dip plan's 24 places",
    apply(moved, n, dt, 0))
  refuses("plan samples", "the block has 64 samples, the dip plan needs 65",
    initDipPlan(float32, fanCut(500, 900), dt, 25, 65, n).filterDips(
      b, initChunkMeta(g.rows, dt), pos, n, ws))
  let pos12 = pos[0..<12]
  doAssert p.filterDips(b.sub(0..11), initChunkMeta(g.rows, dt).sub(0..11), pos12, 12,
    ws).filtered == 12, "exactly 12 usable traces are allowed"

proc rowsAndStops[T: SampleType]() =
  const n = 24
  const cols = 257
  for (dx, dt) in [(1.0, 1.0), (5.0, 2.0), (10.0, 4.0), (25.0, 2.0)]:
    let pos = positions(n, dx)
    var clean = field[T](pos, cols, dt)
    let p = initDipPlan(T, fanCut(1000, 1500), dt, dx, cols, n)
    var ws = initWorkspace()
    ws.reserve(p)
    var marked = clean.clone
    marked.keys[1].status = tsDead
    marked.keys[2].status = tsAuxiliary
    for j in 0..<cols: marked.data[3, j] = T(-0.0)
    marked.data[4, 0] = T(NaN)
    marked.data[5, 0] = T(Inf)
    marked.numSamples[8] = cols - 1
    marked.data[8, cols - 1] = T(NaN) # Padding past the trace is not read or written.
    let failed = [6]
    let old = marked.clone
    var skid = pos
    skid[7] += 0.2 * dx
    let ev = p.filterDips(rowBlock(marked.data), initChunkMeta(marked.rows, dt, failed = failed),
      skid, n, ws)
    doAssert abs(ev.maxOffset - 0.2) < 1e-12 and ev.filtered == n - 6
    doAssert ev.empty == 6 and ev.left == 6
    for r in 1..6: doAssert sameRow(marked, old, r, r), "unusable row " & $r & " changed"
    doAssert marked.data[8, cols - 1].isNaN
    var onGrid = old.clone
    discard p.filterDips(rowBlock(onGrid.data), initChunkMeta(onGrid.rows, dt, failed = failed),
      pos, n, ws)
    doAssert sameBits(marked, onGrid), "sub-quarter skid changed the snapped grid"

    var order = newSeq[int](n)
    for r in 0..<n: order[r] = r
    var rng = initRand(6742)
    rng.shuffle(order)
    var shuffledPos = pos
    for r, i in order: shuffledPos[r] = pos[i]
    var shuffled = field[T](shuffledPos, cols, dt)
    let original = clean.clone
    doAssert p.filter(clean, pos, ws).filtered == n
    doAssert not sameBits(clean, original), "active fan left all samples unchanged"
    doAssert p.filter(shuffled, shuffledPos, ws).filtered == n
    for r, i in order: doAssert sameRow(shuffled, clean, r, i), "row order changed the answer"

    let noop = initDipPlan(T, fanCut(1000, 1500, 0.01), dt, dx, cols, n)
    var untouched = original.clone
    let none = noop.filter(untouched, pos, ws)
    doAssert none.filtered == 0 and none.left == n, "empty fan sent samples through the FFT"
    doAssert sameBits(untouched, original), "empty fan changed samples"

    var checks = 0
    let run: StopCheck = proc (): bool =
      inc checks
      false
    discard p.filter(untouched, pos, ws, run)
    doAssert sameBits(untouched, clean)
    let last = checks
    for (label, k) in [("time", 1), ("space", 4), ("writeback", last)]:
      checks = 0
      untouched = original.clone
      let target = int(k)
      let stop: StopCheck = proc (): bool =
        inc checks
        checks == target
      let e = p.filter(untouched, pos, ws, stop)
      doAssert e.filtered == Stopped and e.left == n, label & " stop ignored"
      doAssert sameBits(untouched, original), label & " stop changed samples"
    doAssert p.filter(untouched, pos, ws).filtered == n
    doAssert sameBits(untouched, clean), "cancelled call poisoned workspace"

proc wideRange() =
  let pos = positions(24, 5)
  let p = initDipPlan(float64, fanCut(1000, 1500), 2, 5, 257, pos.len)
  let input = field[float64](pos, 257, 2)
  let reference = input.clone
  var ws = initWorkspace()
  ws.reserve(p)
  discard p.filter(reference, pos, ws)
  for scale in [1e-170, 1e170]:
    var scaled = input.clone
    for r in 0..<input.len:
      for j in 0..<input.cols: scaled.data[r, j] *= scale
    doAssert p.filter(scaled, pos, ws).filtered == input.len
    for r in 0..<input.len:
      for j in 0..<input.cols:
        doAssert abs(scaled.data[r, j] / scale - reference.data[r, j]) < 1e-12,
          "RMS unsafe for scale " & $scale

type ThreadCall = object
  plan: ptr DipPlan[float32]
  blockView: RowBlock[float32]
  meta: ChunkMeta
  pos: ptr UncheckedArray[float64]

proc doFilter(c: ThreadCall) {.thread.} =
  var ws = initWorkspace()
  ws.reserve(c.plan[])
  doAssert c.plan[].filterDips(c.blockView, c.meta, toOpenArray(c.pos, 0, c.meta.len - 1),
    c.meta.len, ws).filtered == c.meta.len

proc sharedPlan() =
  let pos = positions(24, 5)
  let p = initDipPlan(float32, fanCut(1000, 1500), 2, 5, 257, pos.len)
  var a = field[float32](pos, 257, 2)
  var b = a.clone
  var serial = a.clone
  var ws = initWorkspace()
  ws.reserve(p)
  discard p.filter(serial, pos, ws)
  var threads: array[2, Thread[ThreadCall]]
  let x = cast[ptr UncheckedArray[float64]](addr pos[0])
  createThread(threads[0], doFilter, ThreadCall(plan: addr p, blockView: rowBlock(a.data),
    meta: initChunkMeta(a.rows, 2), pos: x))
  createThread(threads[1], doFilter, ThreadCall(plan: addr p, blockView: rowBlock(b.data),
    meta: initChunkMeta(b.rows, 2), pos: x))
  joinThreads(threads)
  doAssert sameBits(a, serial) and sameBits(b, serial), "shared plan differs from serial"

proc main*() =
  doAssert aliasHz(300, 25) == 6 and aliasHz(800, 25) == 16
  doAssertRaises ValueError: discard fanCut(0, 2250)
  doAssertRaises ValueError: discard fanCut(1500, 1500)
  doAssertRaises ValueError: discard fanCut(1500, Inf)
  doAssertRaises ValueError: discard fanCut(1500, 2250, NaN)
  doAssertRaises ValueError: discard initDipPlan(float64, DipCut(), 2, 5, 1001, 120)
  doAssertRaises ValueError: discard initDipPlan(float64, fanCut(1500, 2250), 0, 5, 1001, 120)
  doAssertRaises ValueError: discard initDipPlan(float64, fanCut(1500, 2250), 2, Inf, 1001, 120)
  doAssertRaises ValueError: discard initDipPlan(float64, fanCut(1500, 2250), 2, 5, 0, 120)
  doAssertRaises ValueError: discard initDipPlan(float64, fanCut(1500, 2250), 2, 5, 1001, int.high)
  refusals()
  gapFill()
  rowsAndStops[float32]()
  rowsAndStops[float64]()
  quality()
  aliasing()
  wideRange()
  sharedPlan()

when isMainModule: main()
