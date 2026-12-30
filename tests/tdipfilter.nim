## Velocity fans on whole gathers.
##
## Fail-first: bypassing RMS balance raised reflection error to 2.23%.
## Zero fill changed a flat event beside gaps. Skipping the grid permutation
## changed shuffled rows. Running an empty fan reported rows filtered.
## Each refusal lost its message when its check was bypassed. Disabling time,
## space or writeback cancellation separately made that stop test fail.
##
## Rows and their places: with every row asked for its position, an auxiliary
## trace at 0 stood at the place of another. With the smallest position as the
## grid, trace 2 was blamed for a first trace 0.3 off, and 1000 projected
## stations were refused at trace 627. A mean of two middle distances let two
## equal groups 0.4 apart pass; distances not taken from their mean direction
## blamed trace 2 for trace 1; that direction summed as the rows come moved the
## grid by a bit. With NaN rows ending the gap search, flat events beside them
## changed. Without the limit on the listed rows, 72 rows on 24 places wrote
## past the scratch.
##
## The balance, the time padding and the `maxHz` fade each have a test that
## fails without that part alone; the numbers are at the tests.

import std/[algorithm, assertions, math, random, strutils]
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
  type Unusable = enum dead, notANumber, infinite, mixed
  for (gap, kind) in [(2..2, dead), (9..11, dead), (14..23, dead), (0..2, dead),
      (9..10, notANumber), (9..14, notANumber), (0..2, notANumber), (14..23, infinite),
      (9..11, mixed)]:
    var gapped = flat.clone
    for r in gap:
      case kind
      of dead: gapped.keys[r].status = tsDead
      of notANumber: gapped.data[r, 100] = NaN
      of infinite: gapped.data[r, 100] = Inf
      of mixed:
        if r mod 2 == 0: gapped.keys[r].status = tsDead
        else: gapped.data[r, 100] = NaN
    discard p.filter(gapped, pos, ws)
    # Dead rows do not hold the grid: the first used row always has the first place.
    let shift = if gap.a == 0: gap.len else: 0
    for r in 0..<n:
      if r notin gap:
        doAssert sameRow(full, gapped, r - shift, r), "a gap of " & $kind & " rows " & $gap &
          " in a flat event changed its neighbours"

template refusal(call: untyped): string =
  var got = ""
  try: discard call
  except ValueError: got = getCurrentExceptionMsg() # `e.msg` is borrowed here and dies with `e`
  got

proc unusedPlaces() =
  ## Rows that are not filtered may stand anywhere: the others get the same
  ## samples as without them, bit for bit.
  const n = 24
  const cols = 129
  type Unused = enum auxiliary, dead, failed, zero, notANumber, infinite
  for origin in [0.0, 1000.0, 6e6]:
    var line = positions(n, 5)
    for x in line.mitems: x += origin
    let p = initDipPlan(float32, fanCut(1000, 1500), 2, 5, cols, n)
    var ws = initWorkspace()
    ws.reserve(p)
    var alone = field[float32](positions(n, 5), cols, 2)
    var usable = alone.clone
    doAssert p.filter(alone, line, ws).filtered == n
    for kind in Unused:
      for place in [0.0, NaN, Inf, line[7], origin + 2, origin - 5, 9e9]:
        # Unused rows first, in the middle and last; those at one `place` stand together.
        var all: seq[float64]
        var source: seq[int]
        for r in 0..<n:
          if r in [0, 1, 12]:
            all.add place
            source.add -1
          all.add line[r]
          source.add r
        all.add place
        source.add -1
        var g = shotGather[float32](0, positions(all.len, 5), cols, 2)
        var failures: seq[int]
        for r, i in source:
          for j in 0..<cols: g.data[r, j] = if i < 0: float32(j + 1) else: usable.data[i, j]
          if i < 0:
            case kind
            of auxiliary: g.keys[r].status = tsAuxiliary
            of dead: g.keys[r].status = tsDead
            of failed: failures.add r
            of zero:
              for j in 0..<cols: g.data[r, j] = 0
            of notANumber: g.data[r, 5] = NaN
            of infinite: g.data[r, 5] = Inf
        let src = g.clone
        let label = $kind & " rows at " & $place & " beside a line at " & $origin
        var ev: DipEvidence
        let meta = initChunkMeta(g.rows, 2, failed = failures)
        let quiet = allocsIn:
          ev = p.filterDips(rowBlock(g.data), meta, all, all.len, ws)
        doAssert quiet == 0, label & ": allocated " & $quiet & " times"
        doAssert ev == DipEvidence(filtered: n, left: 4), label & ": " & $ev
        for r, i in source:
          if i < 0: doAssert sameRow(g, src, r, r), label & ": an unused row changed"
          else: doAssert sameRow(g, alone, r, i), label & ": trace " & $(r + 1) & " differs"

proc gridPlace() =
  ## The grid lies where most used rows lie, so the row off its place is the one named.
  const n = 24
  const cols = 129
  let line = positions(n, 1)
  let p = initDipPlan(float64, fanCut(1000, 1500), 2, 1, cols, n)
  var ws = initWorkspace()
  ws.reserve(p)
  let input = field[float64](line, cols, 2)
  var exact = input.clone
  discard p.filter(exact, line, ws)
  var scatter = line
  for r in 1..<n: scatter[r] += 0.06 * sin(float64(r * r)) # centimetres at 1 m
  var order = newSeq[int](n)
  for r in 0..<n: order[r] = r
  var rng = initRand(91)
  for off in [0.2, -0.2]:
    for row in [0, 11, n - 1]:
      var pos = scatter
      pos[row] = line[row] + off
      var seen = NaN
      for turn in 0..40:
        var g = input.clone
        var shuffled = newSeq[float64](n)
        for r, i in order:
          shuffled[r] = pos[i]
          for j in 0..<cols: g.data[r, j] = input.data[i, j]
        let ev = p.filter(g, shuffled, ws)
        doAssert ev.filtered == n and abs(ev.maxOffset - 0.2) < 0.06, $ev
        if turn > 0: doAssert ev.maxOffset == seen, "the row order moved the grid"
        seen = ev.maxOffset
        for r, i in order: doAssert sameRow(g, exact, r, i), "a skid changed the places"
        rng.shuffle(order)
      order.sort()
  for off in [0.35, -0.35, 0.45]:
    for row in [0, 11, n - 1]:
      var pos = scatter
      pos[row] = line[row] + off
      var g = input.clone
      let message = refusal(p.filter(g, pos, ws))
      doAssert message.startsWith("trace " & $(row + 1) & " is 0.") and
        message.endsWith("of the spacing off its place: nothing is resampled"), message
      doAssert sameBits(g, input)
  var first = line
  first[0] += 0.3
  var g = input.clone
  doAssert refusal(p.filter(g, first, ws)) ==
    "trace 1 is 0.3 of the spacing off its place: nothing is resampled"
  # Half a spacing off, the good traces lie on both sides of the middle between
  # two places of the first one: 11 above, 12 below.
  for r in 1..<n: first[r] = line[r] + (if r < 12: 0.03 else: -0.03)
  first[0] = 0.5
  let halfway = refusal(p.filter(g, first, ws))
  doAssert halfway.startsWith("trace 1 is 0.") and "off its place" in halfway, halfway

proc twoGroups() =
  ## Two groups 0.4 of the spacing apart have no common grid, also when they
  ## are equally large; 0.2 apart they have.
  const n = 24
  let line = positions(n, 1)
  let p = initDipPlan(float64, fanCut(1000, 1500), 2, 1, 65, n)
  var ws = initWorkspace()
  ws.reserve(p)
  let input = field[float64](line, 65, 2)
  for (count, first) in [(10, 1), (14, 11), (12, 0)]: # count moved, first trace named (0: either)
    for apart in [0.4, 0.5]:
      var pos = line
      for r in 0..<count: pos[r] += apart
      var g = input.clone
      let message = refusal(p.filter(g, pos, ws))
      doAssert message.endsWith(" is " & $apart &
        " of the spacing off its place: nothing is resampled"), $count & ": " & message
      if first == 1: doAssert message.startsWith("trace 1 "), message
      elif first == 11: doAssert message.startsWith("trace 15 "), message
      doAssert sameBits(g, input)
    var pos = line
    for r in 0..<count: pos[r] += 0.2
    var g = input.clone
    let ev = p.filter(g, pos, ws)
    doAssert ev.filtered == n and abs(ev.maxOffset - 0.2) < 1e-12, $ev
  # The order of the rows must not move the grid by a bit. Summed as they come,
  # it moves in about 1 gather of 100; a fan without a band skips the transforms.
  let still = initDipPlan(float64, fanCut(1000, 1500, 0.01), 2, 1, 4, n)
  var few = shotGather[float64](0, line, 4, 2)
  for r in 0..<n: few.data[r, 0] = 1
  var rng = initRand(17)
  for gather in 0..<2000:
    var pos = line
    for x in pos.mitems: x += rng.rand(-0.12..0.12)
    let sorted = still.filter(few, pos, ws).maxOffset
    for turn in 0..<8:
      rng.shuffle(pos)
      let off = still.filter(few, pos, ws).maxOffset
      doAssert off == sorted, "gather " & $gather & ": the row order moved the grid by " &
        $(off - sorted)

proc projectedLine() =
  ## Stations 25 m apart on the ground are 24.99 m apart at a map scale of 0.9996.
  const cols = 65
  proc run(n: int, spacing: float64): tuple[ev: DipEvidence, message: string] =
    var pos = newSeq[float64](n)
    for r in 0..<n: pos[r] = 6e6 + float64(r) * 25 * 0.9996
    var g = shotGather[float32](0, positions(n, 25), cols, 2)
    for r in 0..<n: g.data[r, 4] = 1
    let p = initDipPlan(float32, fanCut(1500, 2250), 2, spacing, cols, n)
    var ws = initWorkspace()
    ws.reserve(p)
    result.message = refusal((result.ev = p.filter(g, pos, ws); 0))
  let line = run(1000, 25)
  doAssert line.message == "" and line.ev.filtered == 1000 and line.ev.maxOffset < 0.21, $line
  let long = run(1400, 25) # 0.56 of a spacing over the line
  doAssert "of the spacing off its place" in long.message, long.message
  # The spacing taken from the positions, as `initDipPlan` says.
  let own = run(1400, (1399 * 25 * 0.9996) / 1399)
  doAssert own.message == "" and own.ev.filtered == 1400 and own.ev.maxOffset < 1e-6, $own

proc traceCountAsPlaces() =
  const cols = 65
  let p = initDipPlan(float32, fanCut(1000, 1500), 2, 5, cols, 24)
  var ws = initWorkspace()
  ws.reserve(p)
  proc refused(pos: openArray[float64]): string =
    var g = shotGather[float32](0, positions(pos.len, 5), cols, 2)
    for r in 0..<g.len: g.data[r, 9] = 1
    let src = g.clone
    result = refusal(p.filter(g, pos, ws))
    doAssert sameBits(g, src)
  # 24 traces, but two stations between them are missing.
  var holes: seq[float64]
  for r in 0..<26:
    if r notin [15, 18]: holes.add 5 * float64(r)
  doAssert refused(holes) == "trace 24 lies beyond the dip plan's 24 places"
  let places = int(round((max(holes) - min(holes)) / 5)) + 1
  let right = initDipPlan(float32, fanCut(1000, 1500), 2, 5, cols, places)
  var wider = initWorkspace()
  wider.reserve(right)
  var g = field[float32](holes, cols, 2)
  for r in 0..<g.len: g.data[r, 9] += 1
  doAssert right.filter(g, holes, wider) == DipEvidence(filtered: 24, left: 0, empty: 2)
  # One stray trace is named, not the line it strays from.
  var pos = positions(24, 5)
  for x in pos.mitems: x += 6e6
  pos[0] = 0
  doAssert refused(pos) == "trace 1 lies beyond the dip plan's 24 places"
  pos[0] = 6e6
  pos[8] = 7e6
  doAssert refused(pos) == "trace 9 lies beyond the dip plan's 24 places"
  pos[8] = -1.7e308
  pos[9] = 1.7e308 # the span overflows
  doAssert "lies beyond the dip plan's 24 places" in refused(pos)
  # 25 stations whose ends lean inward span less than 24 spacings.
  var inward = positions(25, 5)
  inward[0] += 1
  inward[^1] -= 1
  doAssert "lies beyond the dip plan's 24 places" in refused(inward)
  # Many more traces than places: three components on one line.
  var three: seq[float64]
  for c in 0..<3: three.add positions(24, 5)
  # They must not run past the scratch of the plan either: guard elements behind it stay.
  let size = p.workspaceSize
  ws.reserve(WorkspaceSize(f32: size.f32, f64: size.f64 + 72, u32: size.u32 + 72))
  for i in 0..<72:
    ws.scratch(float64, 72, size.f64)[i] = -7
    ws.scratch(uint32, 72, size.u32)[i] = 7
  doAssert refused(three) ==
    "traces 1 and 25 stand at one place: pass one receiver line and one component"
  for i in 0..<72:
    doAssert ws.scratch(float64, 72, size.f64)[i] == -7 and
      ws.scratch(uint32, 72, size.u32)[i] == 7, "72 rows on 24 places ran past the scratch"

proc studyRoll() =
  ## Roll at 300 to 800 m/s from 6 to 20 Hz under five reflections, all falling
  ## 44 dB both ways from the shot: -17.2 dB, and +1.0 dB without the balance.
  ## Beside one dead trace -25.6 dB.
  const
    n = 120
    cols = 1001
    dx = 5.0
    far = 0.5 * float64(n - 1) * dx
  func rise(u: float64): float64 = 0.5 - 0.5 * cos(PI * clamp(u, 0.0, 1.0))
  let fft = initFftPlan(float64, nextFastLen(6 * cols)) # long, so the roll does not wrap
  var ws = initWorkspace()
  ws.reserve(fft)
  var re, im = newSeq[float64](fft.bins)
  var long = newSeq[float64](fft.len)
  let pos = positions(n, dx)
  var roll = shotGather[float64](0, pos, cols, 2)
  var peak = 0.0
  for r in 0..<n:
    let x = abs(pos[r] - far)
    for k in 0..<fft.bins:
      let hz = float64(k) / (float64(fft.len) * 0.002)
      let mps = 800 - 500 * clamp((hz - 6) / 14, 0.0, 1.0)
      let amp = rise((hz - 4.5) / 3) * (1 - rise((hz - 15) / 10))
      let phase = -2 * PI * hz * (0.05 + x / mps)
      re[k] = amp * cos(phase)
      im[k] = amp * sin(phase)
    fft.inverse(re, im, long, ws)
    let decay = 1 / sqrt(max(x, 4 * dx) / (4 * dx))
    for j in 0..<cols:
      roll.data[r, j] = decay * long[j]
      peak = max(peak, abs(roll.data[r, j]))
  var reflections = shotGather[float64](0, pos, cols, 2)
  func fall(r: int): float64 = pow(10.0, -2.2 * abs(pos[r] - far) / far)
  for r in 0..<n:
    for (t0, mps, amp) in [(400.0, 2000.0, 1.0), (800.0, 2300.0, 0.8), (1200.0, 2600.0, 1.0),
        (1700.0, 3000.0, 0.7)]:
      let at = hyperbolicMs(t0, pos[r] - far, mps)
      for j in 0..<cols: reflections.data[r, j] += amp * ricker(2 * float64(j) - at, 30)
    for j in 0..<cols:
      roll.data[r, j] *= 10 / peak * fall(r)
      reflections.data[r, j] *= fall(r)
  let p = initDipPlan(float64, fanCut(1500, 2250, 22), 2, dx, cols, n)
  ws.reserve(p)
  proc rollDb(dead: int, rows: Slice[int]): float64 =
    var g = roll.clone
    for r in 0..<n:
      for j in 0..<cols: g.data[r, j] += reflections.data[r, j]
    if dead >= 0: g.keys[dead].status = tsDead
    discard p.filter(g, pos, ws)
    var before, after = 0.0
    for r in rows:
      if r != dead:
        for j in 0..<cols:
          before += (roll.data[r, j] / fall(r)) ^ 2
          after += ((g.data[r, j] - reflections.data[r, j]) / fall(r)) ^ 2
    10 * log10(after / before)
  let whole = rollDb(-1, 0..<n)
  let beside = rollDb(30, 25..35)
  echo "  study roll: ", whole, " dB; beside a dead trace ", beside, " dB"
  doAssert whole <= -16, "the study's roll fell by " & $whole & " dB only: is it balanced?"
  doAssert beside <= -22, "beside a dead trace the roll fell by " & $beside & " dB only"

proc timePaddingAndFade() =
  ## Neighbours of opposite sign are the slowest dip there is, so the fan cuts
  ## all below `maxHz` and the time axis alone shows in the answer.
  const n = 24
  const cols = 1001
  let pos = positions(n, 5)
  let p = initDipPlan(float64, fanCut(1500, 2250, 22), 2, 5, cols, n)
  var ws = initWorkspace()
  ws.reserve(p)
  template alternating(value: untyped): SynthGather[float64] =
    var g = shotGather[float64](0, pos, cols, 2)
    for r in 0..<n:
      for j {.inject.} in 0..<cols:
        g.data[r, j] = (if r mod 2 == 0: 1.0 else: -1.0) * value
    g
  # Halfway from maxHz to 1.25 maxHz a steady tone keeps half; without the fade all or nothing.
  for (hz, keeps) in [(22.0, 0.0), (24.75, 0.5), (27.5, 1.0)]:
    var tone = alternating(sin(2 * PI * hz * 0.002 * float64(j)))
    let src = tone.clone
    discard p.filter(tone, pos, ws)
    var before, after = 0.0
    for r in 8..15:
      for j in 300..700:
        before += src.data[r, j] ^ 2
        after += tone.data[r, j] ^ 2
    let kept = sqrt(after / before)
    doAssert abs(kept - keeps) < 0.02, $hz & " Hz keeps " & $kept & ", not " & $keeps
  # An event at 1960 of 2000 ms rings past the end: -45.7 dB come back at the
  # start of the trace, and -32.3 dB without padding.
  var late = alternating(ricker(2 * float64(j) - 1960, 12))
  var all, early = 0.0
  for r in 0..<n:
    for j in 0..<cols: all += late.data[r, j] ^ 2
  discard p.filter(late, pos, ws)
  for r in 0..<n:
    for j in 0..150: early += late.data[r, j] ^ 2
  let wrapped = 10 * log10(early / all)
  doAssert wrapped < -40, "an event at the trace end wraps to its start at " & $wrapped & " dB"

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
  unusedPlaces()
  gridPlace()
  twoGroups()
  projectedLine()
  traceCountAsPlaces()
  studyRoll()
  timePaddingAndFade()
  rowsAndStops[float32]()
  rowsAndStops[float64]()
  quality()
  aliasing()
  wideRange()
  sharedPlan()

when isMainModule: main()
