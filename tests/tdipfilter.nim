## Velocity fans on whole gathers.
##
## Fail-first: bypassing RMS balance raised reflection error to 2.23%.
## Zero fill changed a flat event beside gaps. Skipping the grid permutation
## changed shuffled rows. Running an empty fan reported rows filtered.
## Each refusal lost its message when its check was bypassed. Removing time,
## space or writeback checks left 42, 4 or 44 calls to stop instead of 45.
##
## Passing station numbers as metres put neighbours together. Ignoring the
## origin or the permutation changed the answer. Asking every row for a place
## rejected unused rows. Accepting NaN levels broke the flat event beside a gap.
## Without the list bound, 72 rows on 24 places ran past the scratch.
## Swapping velocity and offset left the four reflections silent. Using the
## wrong station numbers for scattered traces lost the roll attenuation.
##
## `stepAdvice` lost its words when the step refusal said "divide them by 2", named
## the first row's or an unused row's number as the lowest, counted the span as places,
## subtracted a negative lowest number, printed 2^53 as an integer, came before the span
## check, or was left out. A refused step of one stopped 101, 102. `everySecondStation`
## was refused again with the old words. With three times the distance the roll fell by
## 3.8 dB only. Restoring the wording about two traces failed the step message check.
##
## `oneLine` and `unusedPlaces`: without the refusal of two codes, or of two receiver lines,
## its gathers were filtered as one line. Looking at every row refused the unused rows, and
## taking a zero row's code as stated refused the zero, NaN and Inf rows. Letting code 0 or
## an unknown line replace the stated one let the far trace through. Without the mask of
## Rev 2's interpolated flag, codes 12 and 16396 were refused.
##
## The balance, the time padding and the `maxHz` fade each have a test that
## fails without that part alone; the numbers are at the tests.

import std/[assertions, math, random, strscans]
import processSEG
import processSEG/fft/dipfilter
import utils/[allocs, synth]

func positions(n: int, spacing = 1.0): seq[float64] =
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
  let stations = positions(nr)
  var mixed = roll.clone
  for r in 0..<nr:
    for j in 0..<nc: mixed.data[r, j] += reflections.data[r, j]
  let src = mixed.clone
  let quiet = allocsIn:
    doAssert p.filter(mixed, stations, ws).filtered == nr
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
    let ev = p.filter(gapped, stations, ws)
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
    # Omitting dead rows entirely gives the same answer on the retained rows.
    var kept: seq[float64]
    for r, x in stations:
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
  let stations = positions(n)
  discard p.filter(full, stations, ws)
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
    discard p.filter(gapped, stations, ws)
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

func stepWords(step: int, lowest, shift: string, places: int): string =
  "the places step by " & $step & " from " & lowest & ": give (place " & shift & ") / " & $step &
    ", and plan with " & $places & " places and the distance covered by " & $step &
    " original station or channel intervals"

type Advice = object
  ## What the step refusal tells the caller to do, read from its words.
  shift, divisor: float64
  places, apart: int

proc advice(words: string): Advice =
  var step: int
  var lowest: float64
  var sign: char
  doAssert words.scanf("the places step by $i from $f: give (place $c $f) / $f, and plan with $i " &
    "places and the distance covered by $i original station or channel intervals$.", step, lowest,
    sign, result.shift, result.divisor, result.places, result.apart), words
  if sign == '-': result.shift = -result.shift

func renumbered(a: Advice, places: openArray[float64]): seq[float64] =
  for place in places: result.add (place + a.shift) / a.divisor

proc stepAdvice() =
  ## Each line with a common step is refused, then renumbered and planned as the words
  ## say, from the words alone, and passes.
  const cols = 65
  const cut = fanCut(1000, 1500)
  var ws = initWorkspace()
  proc gather(numbers, unused: seq[float64]): SynthGather[float32] =
    ## Usable rows at `numbers`, then dead ones at `unused`.
    result = field[float32](positions(numbers.len + unused.len, 5), cols, 2)
    for r in 0..<result.len:
      result.data[r, 9] += 1
      if r >= numbers.len: result.keys[r].status = tsDead
  proc follow(numbers: seq[float64], spacing: float64, places: int, words: string,
      unused: seq[float64] = @[]) =
    var g = gather(numbers, unused)
    let src = g.clone
    let all = numbers & unused
    let p = initDipPlan(float32, cut, 2, spacing, cols, places)
    ws.reserve(p)
    let got = refusal(p.filter(g, all, ws))
    doAssert got == words, "expected " & words & ", got " & got
    doAssert sameBits(g, src), "changed samples: " & words
    let a = advice(got)
    let right = initDipPlan(float32, cut, 2, float64(a.apart) * spacing, cols, a.places)
    ws.reserve(right)
    let ev = right.filter(g, a.renumbered(all), ws)
    doAssert ev == DipEvidence(filtered: numbers.len, left: unused.len,
      empty: a.places - numbers.len), $ev & " after: " & words
  func line(n: int, first, step: float64): seq[float64] =
    for i in 0..<n: result.add first + float64(i) * step

  for (first, lowest, shift) in [(0.0, "0", "- 0"), (-0.0, "0", "- 0"), (1.0, "1", "- 1"),
      (101.0, "101", "- 101"), (-7.0, "-7", "+ 7"), (1000.0, "1000", "- 1000"),
      (9007199254740700.0, "9007199254740700", "- 9007199254740700"),
      (9007199254740992.0, "9007199254740992.0", "- 9007199254740992.0"),
      (-9007199254740992.0, "-9007199254740992.0", "+ 9007199254740992.0")]:
    for step in [2, 10]:
      follow(line(24, first, float64(step)), 5, 24 * step, stepWords(step, lowest, shift, 24))
  for (first, lowest, shift) in [(101.0, "101", "- 101"), (-7.0, "-7", "+ 7")]:
    follow(line(24, first, 5), 5, 116, stepWords(5, lowest, shift, 24))
  # float64 holds every 2048th number here, and int64 none. 2048 of them make 5 m.
  follow(line(12, 9223372036854775808.0, 2048), 5 / 2048, 22529,
    stepWords(2048, "9.223372036854776e+18", "- 9.223372036854776e+18", 12))

  let odd = line(48, 1, 2)
  let words = stepWords(2, "1", "- 1", 48)
  follow(odd, 5, 95, words)
  follow(odd, 5, 95, words, unused = line(47, 2, 2)) # every second trace dead
  follow(odd, 5, 95, words, unused = @[NaN, -50.0, 0.0, 1e300])
  var shuffled = odd
  var rng = initRand(7)
  rng.shuffle(shuffled)
  doAssert shuffled[0] != 1
  follow(shuffled, 5, 95, words, unused = @[NaN, -50.0])
  follow(odd[0..19] & odd[21..^1], 5, 95, words) # one receiver missing
  follow(line(24, 0, 2), 5, 47, stepWords(2, "0", "- 0", 24))
  # The common step is two, even though no two receivers are two stations apart.
  follow(line(6, 0, 4) & line(6, 26, 4), 5, 47, stepWords(2, "0", "- 0", 24))

  proc direct(numbers: seq[float64], places: int): string =
    var g = gather(numbers, @[])
    let src = g.clone
    let p = initDipPlan(float32, cut, 2, 10, cols, places)
    ws.reserve(p)
    result = refusal(p.filter(g, numbers, ws))
    doAssert sameBits(g, src) == (result.len > 0), "samples after: " & result
  # The plan counts receivers: the span comes first, and a plan of 95 gets the words above.
  doAssert direct(odd, 48) == "the traces span 95 places, the dip plan has 48"
  doAssert direct(line(24, 101, 1), 24) == "", "a step of one passes"
  for huge in [1e300, -1e300]:
    var far = line(24, huge, 0)
    doAssert direct(far, 24) ==
      "traces 1 and 2 stand at one place: pass one receiver line and one component"
    far[3] = 101
    doAssert direct(far, 24) ==
      "the traces span more than 9007199254740992 places, the dip plan has 24"

proc unusedPlaces() =
  ## Rows that are not filtered may stand anywhere: the others get the same
  ## samples as without them, bit for bit.
  const n = 24
  const cols = 129
  type Unused = enum auxiliary, dead, failed, zero, notANumber, infinite
  for origin in [0.0, 1000.0, 6e6]:
    var line = positions(n)
    for x in line.mitems: x += origin
    let p = initDipPlan(float32, fanCut(1000, 1500), 2, 5, cols, n)
    var ws = initWorkspace()
    ws.reserve(p)
    var alone = field[float32](positions(n, 5), cols, 2)
    var usable = alone.clone
    doAssert p.filter(alone, line, ws).filtered == n
    for kind in Unused:
      for place in [0.0, NaN, Inf, line[7], origin + 2, origin - 1, 9e9]:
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
          g.keys[r].rcvLine = if i < 0: 2 else: 1
          if i < 0:
            g.keys[r].traceCode = 14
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

proc oneLine() =
  ## The usable rows may state one trace code and one receiver line. A refusal changes
  ## no sample, and an unknown value changes no answer.
  const n = 24
  const cols = 129
  const advice = ": filter one component and one receiver line at a time"
  let stations = positions(n)
  let p = initDipPlan(float32, fanCut(1000, 1500), 2, 5, cols, n)
  var ws = initWorkspace()
  ws.reserve(p)
  let input = field[float32](positions(n, 5), cols, 2)
  var plain = input.clone
  doAssert p.filter(plain, stations, ws).filtered == n
  proc run(codes: openArray[int16], lines: openArray[float64], rev = tcrRev1): string =
    # Row r states codes[r mod codes.len] and lines[r mod lines.len].
    var g = input.clone
    for r in 0..<n:
      g.keys[r].traceCode = codes[r mod codes.len]
      g.keys[r].traceCodeRev = rev
      g.keys[r].rcvLine = lines[r mod lines.len]
    result = refusal(p.filter(g, stations, ws))
    doAssert sameBits(g, if result.len > 0: input else: plain), "samples after: " & result

  const codesOf = "the traces state trace identification codes "
  const linesOf = "the traces state receiver lines "
  doAssert run([12'i16, 14], [NaN]) == codesOf & "12 and 14" & advice
  doAssert run([12'i16, 13, 14], [1.0]) == codesOf & "12 and 13" & advice
  doAssert run([1'i16], [1.0, 2]) == linesOf & "1.0 and 2.0" & advice
  # The second value stands on the last trace, behind traces that state none.
  var codes: array[n, int16]
  (codes[0], codes[^1]) = (12'i16, 14'i16)
  doAssert run(codes, [NaN]) == codesOf & "12 and 14" & advice
  var lines: array[n, float64]
  for x in lines.mitems: x = NaN
  (lines[0], lines[^1]) = (101.0, 102.0)
  doAssert run([0'i16], lines) == linesOf & "101.0 and 102.0" & advice

  doAssert run([0'i16, 12], [NaN]) == ""
  doAssert run([1'i16, 0], [7.0]) == ""
  doAssert run([12'i16], [NaN, 7, Inf]) == ""
  # Rev 2 adds 16384 to the code of an interpolated trace. Rev 1 has no such flag.
  doAssert run([12'i16, 12 + 16384], [7.0], tcrRev2) == ""
  doAssert run([12'i16, 12 + 16384], [7.0]) == codesOf & "12 and 16396" & advice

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
    if r notin [15, 18]: holes.add float64(r)
  doAssert refused(holes) == "the traces span 26 places, the dip plan has 24"
  let places = int(max(holes) - min(holes)) + 1
  let right = initDipPlan(float32, fanCut(1000, 1500), 2, 5, cols, places)
  var wider = initWorkspace()
  wider.reserve(right)
  var g = field[float32](holes, cols, 2)
  for r in 0..<g.len: g.data[r, 9] += 1
  doAssert right.filter(g, holes, wider) == DipEvidence(filtered: 24, left: 0, empty: 2)
  holes[0] = -9007199254740992.0
  doAssert refused(holes) == "the traces span more than 9007199254740992 places, the dip plan has 24"
  holes[0] = -1.7e308
  holes[1] = 1.7e308
  doAssert refused(holes) == "the traces span more than 9007199254740992 places, the dip plan has 24"
  # Many more traces than places: three components on one line.
  var three: seq[float64]
  for c in 0..<3: three.add positions(24)
  # They must not run past the scratch of the plan either: guard elements behind it stay.
  let size = p.workspaceSize
  ws.reserve(WorkspaceSize(f32: size.f32, f64: size.f64 + 72, u32: size.u32 + 72))
  for i in 0..<72:
    ws.scratch(float64, 72, size.f64)[i] = -7
    ws.scratch(uint32, 72, size.u32)[i] = 7
  doAssert refused(three) ==
    "traces 1 and 25 stand at one place: pass one receiver line and one component"
  three[^1] = NaN
  doAssert refused(three) == "trace 72 has no place: give its station or channel number"
  for i in 0..<72:
    doAssert ws.scratch(float64, 72, size.f64)[i] == -7 and
      ws.scratch(uint32, 72, size.u32)[i] == 7, "72 rows on 24 places ran past the scratch"

type StudyLine = object
  roll, reflections: SynthGather[float64]
  fall: seq[float64] ## The amplitude left at each receiver.

proc studyLine(pos: openArray[float64], far: float64): StudyLine =
  ## Roll at 300 to 800 m/s from 6 to 20 Hz under four reflections, all falling
  ## 44 dB both ways from the shot at `far` metres.
  const cols = 1001
  func rise(u: float64): float64 = 0.5 - 0.5 * cos(PI * clamp(u, 0.0, 1.0))
  let n = pos.len
  let fft = initFftPlan(float64, nextFastLen(6 * cols)) # long, so the roll does not wrap
  var ws = initWorkspace()
  ws.reserve(fft)
  var re, im = newSeq[float64](fft.bins)
  var long = newSeq[float64](fft.len)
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
    let decay = 1 / sqrt(max(x, 20) / 20)
    for j in 0..<cols:
      roll.data[r, j] = decay * long[j]
      peak = max(peak, abs(roll.data[r, j]))
  var reflections = shotGather[float64](0, pos, cols, 2)
  var fall = newSeq[float64](n)
  for r in 0..<n:
    fall[r] = pow(10.0, -2.2 * abs(pos[r] - far) / far)
    for (t0, mps, amp) in [(400.0, 2000.0, 1.0), (800.0, 2300.0, 0.8), (1200.0, 2600.0, 1.0),
        (1700.0, 3000.0, 0.7)]:
      let at = hyperbolicMs(t0, mps, pos[r] - far)
      for j in 0..<cols: reflections.data[r, j] += amp * ricker(2 * float64(j) - at, 30)
    for j in 0..<cols:
      roll.data[r, j] *= 10 / peak * fall[r]
      reflections.data[r, j] *= fall[r]
  doAssert reflections.data[n div 2, 200] > 0.9 * fall[n div 2], "missing reflection at 400 ms"
  StudyLine(roll: roll, reflections: reflections, fall: fall)

proc mixed(line: StudyLine): SynthGather[float64] =
  result = line.roll.clone
  for r in 0..<result.len:
    for j in 0..<result.data.shape[1]: result.data[r, j] += line.reflections.data[r, j]

proc rollDb(p: DipPlan[float64], line: StudyLine, places: openArray[float64], rows: Slice[int],
    dead = -1): float64 =
  var ws = initWorkspace()
  ws.reserve(p)
  var g = line.mixed
  if dead >= 0: g.keys[dead].status = tsDead
  discard p.filter(g, places, ws)
  var before, after = 0.0
  for r in rows:
    if r != dead:
      for j in 0..<g.data.shape[1]:
        before += (line.roll.data[r, j] / line.fall[r]) ^ 2
        after += ((g.data[r, j] - line.reflections.data[r, j]) / line.fall[r]) ^ 2
  10 * log10(after / before)

proc studyRoll(scatter: float64): float64 =
  ## At exact places the roll fell 17.19 dB over the line and 25.61 dB beside a dead trace.
  const
    n = 120
    dx = 5.0
  var pos = positions(n, dx)
  var rng = initRand(31415)
  for x in pos.mitems: x += (rng.rand(2.0) - 1) * scatter * dx
  let line = studyLine(pos, 0.5 * float64(n - 1) * dx)
  let stations = positions(n)
  let p = initDipPlan(float64, fanCut(1500, 2250, 22), 2, dx, 1001, n)
  result = p.rollDb(line, stations, 0..<n)
  if scatter == 0:
    let beside = p.rollDb(line, stations, 25..35, dead = 30)
    echo "  study roll: ", result, " dB; beside a dead trace ", beside, " dB"
    doAssert result <= -16, "the study's roll fell by " & $result & " dB only: is it balanced?"
    doAssert beside <= -22, "beside a dead trace the roll fell by " & $beside & " dB only"

proc everySecondStation() =
  ## Receivers on every second of the stations 1 to 95, which stand 5 m apart. After the
  ## advice the roll fell 16.15 dB.
  const cut = fanCut(1500, 2250, 22)
  let line = studyLine(positions(48, 10), 235)
  var stations = positions(48, 2)
  for x in stations.mitems: x += 1
  let grid = initDipPlan(float64, cut, 2, 5, 1001, 95)
  var ws = initWorkspace()
  ws.reserve(grid)
  var g = line.mixed
  let a = advice(refusal(grid.filter(g, stations, ws)))
  let p = initDipPlan(float64, cut, 2, float64(a.apart) * 5, 1001, a.places)
  let db = p.rollDb(line, a.renumbered(stations), 0..<48)
  echo "  every second station, renumbered: ", db, " dB"
  doAssert db <= -15, "after the advice the roll fell by " & $db & " dB only"

proc scatteredRoll() =
  # The fixed draw costs 0.81 and 1.73 dB at 20% and 40% scatter.
  let exact = studyRoll(0)
  for (scatter, limit) in [(0.2, 1.0), (0.4, 2.0)]:
    let loss = studyRoll(scatter) - exact
    echo "  scatter ", scatter, " of spacing costs ", loss, " dB"
    doAssert loss <= limit, "scatter " & $scatter & " cost " & $loss & " dB"

proc timePaddingAndFade() =
  ## Neighbours of opposite sign are the slowest dip there is, so the fan cuts
  ## all below `maxHz` and the time axis alone shows in the answer.
  const n = 24
  const cols = 1001
  let pos = positions(n, 5)
  let p = initDipPlan(float64, fanCut(1500, 2250, 22), 2, 5, cols, n)
  var ws = initWorkspace()
  ws.reserve(p)
  let stations = positions(n)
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
    discard p.filter(tone, stations, ws)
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
  discard p.filter(late, stations, ws)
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
    discard p.filter(g, positions(n), ws)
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
  let pos = positions(n)
  let p = initDipPlan(float32, fanCut(500, 900), dt, 25, cols, n)
  var ws = initWorkspace()
  ws.reserve(p)
  var g = field[float32](positions(n, 25), cols, dt)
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
  for unknown in [g.keys[6].rcvPoint, Inf, -Inf]:
    moved[6] = unknown
    moved[2] = 101.5
    refuses("missing", "trace 7 has no place: give its station or channel number",
      apply(moved, n, dt, 0))
  moved = pos
  moved[6] = 101.5
  refuses("fraction", "trace 7 stands at 101.5: a place is a whole number", apply(moved, n, dt, 0))
  moved = pos
  moved[14] = moved[13]
  refuses("duplicate", "traces 14 and 15 stand at one place: pass one receiver line and one component",
    apply(moved, n, dt, 0))
  let wide = initDipPlan(float32, fanCut(500, 900), dt, 25, cols, 48)
  ws.reserve(wide)
  template wideCall(): untyped =
    wide.filterDips(b, initChunkMeta(g.rows, dt), moved, n, ws)
  for step in [2, 5, 10]:
    for r in 0..<n: moved[r] = float64((r mod 5 - 3) * step + 1)
    let below = $(3 * step - 1)
    refuses("step", stepWords(step, "-" & below, "+ " & below, 5), wideCall())
  moved = positions(n, 2)
  refuses("step", stepWords(2, "0", "- 0", 24), wideCall())
  moved[^1] = 48
  refuses("span", "the traces span 49 places, the dip plan has 48", wideCall())
  moved[^1] = 59
  refuses("span", "the traces span 60 places, the dip plan has 48", wideCall())
  moved[^1] = 47
  g.keys[1].status = tsDead
  refuses("empty", "more than half the 48 places are empty", wideCall())
  g.keys[1].status = tsLive
  let pos11 = pos[0..<11]
  let eleven = initDipPlan(float32, fanCut(500, 900), dt, 25, cols, 22)
  refuses("11 live", "a dip filter needs 12 live traces, got 11",
    eleven.filterDips(b.sub(0..10), initChunkMeta(g.rows, dt).sub(0..10), pos11, 11, ws))
  refuses("interval", "the rows' interval 4.0 ms is not the plan's 2.0 ms",
    apply(pos, n, 4.0, 0))
  refuses("metadata rows", "the block has 24 rows, the meta 23",
    p.filterDips(b, initChunkMeta(g.rows, dt).sub(0..22), pos, n, ws))
  for wrong in [positions(n + 1), pos11]:
    refuses("place count", "a dip filter needs one place per row", apply(wrong, n, dt, 0))
  refuses("plan samples", "the block has 64 samples, the dip plan needs 65",
    initDipPlan(float32, fanCut(500, 900), dt, 25, 65, n).filterDips(
      b, initChunkMeta(g.rows, dt), pos, n, ws))
  doAssert wideCall() == DipEvidence(filtered: 24, empty: 24), "48 places and half empty pass"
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
    var stations = positions(n)
    let ev = p.filterDips(rowBlock(marked.data), initChunkMeta(marked.rows, dt, failed = failed),
      stations, n, ws)
    doAssert ev.filtered == n - 6 and ev.empty == 6 and ev.left == 6
    for r in 1..6: doAssert sameRow(marked, old, r, r), "unusable row " & $r & " changed"
    doAssert marked.data[8, cols - 1].isNaN
    var channels = newSeq[float64](n)
    for r in 0..<n:
      clean.keys[r].rcvPoint = float64(r - 17)
      stations[r] = clean.keys[r].rcvPoint
      channels[r] = clean.keys[r].channel

    var order = newSeq[int](n)
    for r in 0..<n: order[r] = r
    var rng = initRand(6742)
    rng.shuffle(order)
    var shuffledPos = pos
    var shuffledStations = stations
    for r, i in order:
      shuffledPos[r] = pos[i]
      shuffledStations[r] = stations[i]
    var shuffled = field[T](shuffledPos, cols, dt)
    let original = clean.clone
    doAssert p.filter(clean, stations, ws).filtered == n
    doAssert not sameBits(clean, original), "active fan left all samples unchanged"
    for origin in [1000.0, 4503599627370496.0]:
      var shifted = original.clone
      var numbers = stations
      for x in numbers.mitems: x += origin
      discard p.filter(shifted, numbers, ws)
      doAssert sameBits(shifted, clean), "origin changed the answer"
    var byChannel = original.clone
    discard p.filter(byChannel, channels, ws)
    doAssert sameBits(byChannel, clean), "channel numbers changed the answer"
    doAssert p.filter(shuffled, shuffledStations, ws).filtered == n
    for r, i in order: doAssert sameRow(shuffled, clean, r, i), "row order changed the answer"

    let noop = initDipPlan(T, fanCut(1000, 1500, 0.01), dt, dx, cols, n)
    var untouched = original.clone
    let none = noop.filter(untouched, stations, ws)
    doAssert none.filtered == 0 and none.left == n, "empty fan sent samples through the FFT"
    doAssert sameBits(untouched, original), "empty fan changed samples"

    var checks = 0
    let run: StopCheck = proc (): bool =
      inc checks
      false
    discard p.filter(untouched, stations, ws, run)
    doAssert sameBits(untouched, clean)
    # At 1 ms and 1 m the fan covers all 161 positive bins below Nyquist
    # (324 padded samples). Three batches of eight traces, 41 bands, one writeback.
    if dx == 1: doAssert checks == 45, "missing stop check, got " & $checks
    let last = checks
    for (label, k) in [("time", 1), ("space", 4), ("writeback", last)]:
      checks = 0
      untouched = original.clone
      let target = int(k)
      let stop: StopCheck = proc (): bool =
        inc checks
        checks == target
      let e = p.filter(untouched, stations, ws, stop)
      doAssert e.filtered == Stopped and e.left == n, label & " stop ignored"
      doAssert sameBits(untouched, original), label & " stop changed samples"
    doAssert p.filter(untouched, stations, ws).filtered == n
    doAssert sameBits(untouched, clean), "cancelled call poisoned workspace"

proc wideRange() =
  let pos = positions(24)
  let p = initDipPlan(float64, fanCut(1000, 1500), 2, 5, 257, pos.len)
  let input = field[float64](positions(24, 5), 257, 2)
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
  let pos = positions(24)
  let p = initDipPlan(float32, fanCut(1000, 1500), 2, 5, 257, pos.len)
  var a = field[float32](positions(24, 5), 257, 2)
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
  oneLine()
  stepAdvice()
  traceCountAsPlaces()
  scatteredRoll()
  everySecondStation()
  timePaddingAndFade()
  rowsAndStops[float32]()
  rowsAndStops[float64]()
  quality()
  aliasing()
  wideRange()
  sharedPlan()

when isMainModule: main()
