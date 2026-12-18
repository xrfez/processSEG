## A reference's sweep read from its samples matches the original arithmetic
## bit for bit (every number as its 64 bits, `cast[uint64]`: a NaN's payload
## and a zero's sign count; the reason with the original sentence) on
## synthetic sweeps: tapers of three lengths, a
## dB-per-octave law, a down sweep, noise, a hole, listen time, a sweep cut
## short, one from the first sample, a sweep shorter than the fitted span, and
## each `ShapeReason` (no sweep, too few points, no half peak by both of its
## ways, a NaN that hides the phase). The readings lie where the sweeps were
## made; float64 reads as float32 does; sizing the workspace off the plan and
## three calls with a fitting plan and workspace allocate nothing; a plan and
## a workspace used here, then moved to a worker thread, measure the same
## bits there and are freed there; refusals; an empty row is no sweep.
## `compareShapes` matches the original `offs` and
## `sweepFails` on random pairs, at each tolerance's edge, with ends read
## outside the traces, and is all false for a shape not read.
##
## Broke one line and saw this fail, then restored: levelAtMs's interpolation
## between crests (the crest's own time); sweepEnds's taper share 0.5 into
## 0.4; phaseLine's rate factor 2 into 1; measureShape's `tracked < 3` into
## `< 2`; `srNone` set before the NaN check dropped (every shape srNoSweep);
## compareShapes's length floor; its `startRead` tolerance sign. Removed each
## guard alone and saw this fail: the dtMs, plan-length and workspace refusals,
## the all-false diff of a shape not read, the empty row's `x.len == 0`
## (srNoHalfPeak under a track with a sweep). A Hilbert plan made inside
## measureShape for the call: 5 allocations a call where 0 are asserted. A
## reference-counted object kept by measureShape and dropped on the worker:
## the thread block fails under `-d:addressSanitizer`.

import std/[assertions, math, random]
import processSEG
import utils/allocs

# The original arithmetic, under other names.
const
  srcTimeSteps = 1.0
  srcLengthShare = 0.01
  srcLengthFloorMs = 50.0
  srcHzSteps = 1.0
  srcHzFloor = 0.5
  srcBandShare = 0.01
  srcEndDb = -20.0
  srcFitMs = 500.0

type SrcShape = object
  startHz, endHz, lengthMs: float64
  firstMs, lastMs: float64
  startStepHz, endStepHz: float64
  stepMs: float64
  lastCut: bool
  why: string

func srcLevelAtMs(x: openArray[float32]; dtMs, level: float64;
    fromEnd: bool): tuple[ms: float64; rose: bool] =
  result = (NaN, false)
  var (prevAt, prevV) = (-1, 0.0)
  for k in 1 ..< x.len - 1:
    let i = if fromEnd: x.len - 1 - k else: k
    let v = abs(float64(x[i]))
    if v > 0 and v >= abs(float64(x[i - 1])) and v >= abs(float64(x[i + 1])):
      if v >= level:
        if prevAt < 0:
          for q in 0 ..< x.len:
            let j = if fromEnd: x.len - 1 - q else: q
            if x[j] != 0: return (float64(j) * dtMs, true)
        let f = (level - prevV) / (v - prevV)
        return ((float64(prevAt) + f * float64(i - prevAt)) * dtMs, false)
      (prevAt, prevV) = (i, v)

func srcSweepEnds(x: openArray[float32]; dtMs: float64): tuple[firstMs, lastMs, halfFromMs,
    halfToMs: float64; lastCut: bool] =
  result = (NaN, NaN, NaN, NaN, false)
  var peak = 0.0
  for v in x: peak = max(peak, abs(float64(v)))
  if not (peak > 0): return
  let low = pow(10.0, -abs(srcEndDb) / 20)
  let share = 2 / PI * arcsin(sqrt(low))
  for fromEnd in [false, true]:
    let a = srcLevelAtMs(x, dtMs, low * peak, fromEnd)
    let b = srcLevelAtMs(x, dtMs, 0.5 * peak, fromEnd)
    if not (a.ms.isNaN or b.ms.isNaN):
      let taper = if a.rose: 0.0 else: abs(b.ms - a.ms) / (0.5 - share)
      if fromEnd:
        (result.lastMs, result.halfToMs, result.lastCut) = (a.ms + share * taper, b.ms, a.rose)
      else: (result.firstMs, result.halfFromMs) = (a.ms - share * taper, b.ms)

func srcPhaseLine(x, h: openArray[float32]; lo, hi: int;
    dtMs: float64): tuple[hz, rate: float64] =
  var (s0, s1, s2, s3, s4, t0, t1, t2) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
  let mid = 0.5 * float64(lo + hi)
  var psi = 0.0
  for j in lo .. hi:
    if j > lo:
      let (a, b) = (float64(x[j]), float64(h[j]))
      let (c, d) = (float64(x[j - 1]), float64(h[j - 1]))
      psi += arctan2(b * c - a * d, a * c + b * d)
    let tau = (float64(j) - mid) * dtMs / 1000
    s0 += 1
    s1 += tau
    s2 += tau * tau
    s3 += tau * tau * tau
    s4 += tau * tau * tau * tau
    t0 += psi
    t1 += psi * tau
    t2 += psi * tau * tau
  func det(a, b, c, d, e, f, g, k, l: float64): float64 =
    a * (e * l - f * k) - b * (d * l - f * g) + c * (d * k - e * g)
  let dd = det(s0, s1, s2, s1, s2, s3, s2, s3, s4)
  if dd == 0 or dd.isNaN: return (NaN, NaN)
  let c1 = det(s0, t0, s2, s1, t1, s3, s2, t2, s4) / dd
  let c2 = det(s0, s1, t0, s1, s2, t1, s2, s3, t2) / dd
  let tauLo = (float64(lo) - mid) * dtMs / 1000
  ((c1 + 2 * c2 * tauLo) / (2 * PI), 2 * c2 / (2 * PI) / 1000)

proc srcSweepShape(t: SweepTrack; x: openArray[float32]; dtMs: float64): SrcShape =
  result = SrcShape(startHz: NaN, endHz: NaN, lengthMs: NaN, startStepHz: NaN,
    endStepHz: NaN, stepMs: NaN, firstMs: NaN, lastMs: NaN)
  let e = t.extent
  if e.startMs.isNaN or e.endMs.isNaN:
    result.why = "its envelope is nowhere within " & $TrackParams().minReferenceDb &
      " dB of its peak"
    return
  var tracked = 0
  for f in t.referenceHz:
    if not f.isNaN and f > 0: inc tracked
  if tracked < 3:
    result.why = "too few points of it could be tracked"
    return
  let ends = srcSweepEnds(x, dtMs)
  if ends.firstMs.isNaN or ends.lastMs.isNaN:
    result.why = "its envelope does not rise to half its peak"
    return
  var h = newSeq[float32](x.len)
  try:
    let hp = initHilbertPlan(float32, x.len)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    hp.hilbertInto(x, h, ws)
  except ValueError as err:
    result.why = err.msg
    return
  let (a, b) = (int(round(ends.halfFromMs / dtMs)), int(round(ends.halfToMs / dtMs)))
  let span = int(round(srcFitMs / dtMs))
  if b - a < 2:
    result.why = "its envelope does not rise to half its peak"
    return
  let head = srcPhaseLine(x, h, a, min(b, a + span), dtMs)
  let tailLo = max(a, b - span)
  let tail = srcPhaseLine(x, h, tailLo, b, dtMs)
  result.stepMs = if t.len > 1: t.timeMs[1] - t.timeMs[0] else: TrackParams().stepMs
  result.startHz = head.hz - head.rate * (float64(a) * dtMs - ends.firstMs)
  result.endHz = tail.hz + tail.rate * (ends.lastMs - float64(tailLo) * dtMs)
  result.lengthMs = ends.lastMs - ends.firstMs
  (result.firstMs, result.lastMs, result.lastCut) = (ends.firstMs, ends.lastMs, ends.lastCut)
  result.startStepHz = abs(head.rate) * result.stepMs
  result.endStepHz = abs(tail.rate) * result.stepMs
  if result.startHz.isNaN or result.endHz.isNaN or result.lengthMs.isNaN:
    result.why = "its frequency could not be read off its phase"

func srcOffs(plan, pilot: SweepShape): tuple[length, start, stop: bool] =
  let step = max(plan.stepMs, pilot.stepMs)
  let hzFloor = max(srcHzFloor, srcBandShare * abs(plan.endHz - plan.startHz))
  (abs(plan.lengthMs - pilot.lengthMs) > max([srcTimeSteps * step,
    srcLengthShare * plan.lengthMs, srcLengthFloorMs]),
    abs(plan.startHz - pilot.startHz) >
      max(srcHzSteps * max(plan.startStepHz, pilot.startStepHz), hzFloor),
    abs(plan.endHz - pilot.endHz) >
      max(srcHzSteps * max(plan.endStepHz, pilot.endStepHz), hzFloor))

func srcSweepFails(plan, pilot: SweepShape; traceEndMs: float64): bool =
  if plan.why != srNone or pilot.why != srNone: return false
  let tol = srcTimeSteps * max(plan.stepMs, pilot.stepMs)
  let startRead = pilot.firstMs >= -tol
  let endRead = not (pilot.lastCut and pilot.lastMs >= traceEndMs - tol)
  let (lengthOff, startOff, endOff) = srcOffs(plan, pilot)
  (startOff and startRead) or (endOff and endRead) or (lengthOff and startRead and endRead)

proc sentence(w: ShapeReason): string =
  case w
  of srNone: ""
  of srNoSweep: "its envelope is nowhere within " & $TrackParams().minReferenceDb &
    " dB of its peak"
  of srFewPoints: "too few points of it could be tracked"
  of srNoHalfPeak: "its envelope does not rise to half its peak"
  of srNoPhase: "its frequency could not be read off its phase"

func sameBits(a, b: float64): bool =
  # the same 64 bits: -0.0 is not 0.0, and a NaN is only the NaN of the same payload
  cast[uint64](a) == cast[uint64](b)

func sameNumbers(a: SweepShape; b: SweepShape | SrcShape): bool =
  sameBits(a.startHz, b.startHz) and sameBits(a.endHz, b.endHz) and
    sameBits(a.lengthMs, b.lengthMs) and sameBits(a.firstMs, b.firstMs) and
    sameBits(a.lastMs, b.lastMs) and sameBits(a.startStepHz, b.startStepHz) and
    sameBits(a.endStepHz, b.endStepHz) and sameBits(a.stepMs, b.stepMs) and
    a.lastCut == b.lastCut

proc sameShape(a: SweepShape; b: SrcShape): bool =
  sameNumbers(a, b) and sentence(a.why) == b.why

func sameShape(a, b: SweepShape): bool =
  sameNumbers(a, b) and a.why == b.why

proc gauss(rng: var Rand): float64 =
  sqrt(-2.0 * ln(max(1e-12, rng.rand(1.0)))) * cos(2.0 * PI * rng.rand(1.0))

proc tracked(x: seq[float32]; dtMs: float64): SweepTrack =
  let tp = initSweepTrackPlan(float32, TrackParams(), dtMs, x.len)
  var ws = initWorkspace()
  ws.reserve(tp.workspaceSize)
  var reference = initSweepReference(tp)
  result = initSweepTrack(tp)
  tp.referenceInto(x, reference, ws)
  tp.trackInto(x, reference, result, ws)

proc bareTrack(n: int; f: float64): SweepTrack =
  # a track with a sweep and `n` points at `f` Hz, every 10 ms
  result.extent = SweepExtent(startMs: 0, endMs: 400, flatStartMs: 50, flatEndMs: 350)
  result.timeMs = newSeq[float64](n)
  result.referenceHz = newSeq[float64](n)
  for i in 0 ..< n:
    result.timeMs[i] = float64(i) * 10
    result.referenceHz[i] = f

proc shapeOf(x: seq[float32]; track: SweepTrack; dtMs: float64): SweepShape =
  let hp = initHilbertPlan(float32, max(x.len, 1))
  var ws = initWorkspace()
  ws.reserve(hp.shapeWorkspace)
  result = measureShape(x, track, dtMs, hp, ws)

type ShapeJob = object
  # What a worker thread takes over (the plan and the workspace: moved out of the job
  # there) and what it only reads while its maker waits, with the shapes it measures.
  hp: HilbertPlan[float32]
  ws: Workspace
  x: ptr seq[float32]
  track: ptr SweepTrack
  dtMs: float64
  shapes: array[2, SweepShape]

proc measureInWorker(job: ptr ShapeJob) {.thread.} =
  # the plan and the workspace are this thread's from here, and freed when it ends
  let hp = move job.hp
  var ws = move job.ws
  for s in job.shapes.mitems:
    s = measureShape(job.x[], job.track[], job.dtMs, hp, ws)

proc main*() =
  block sentences:
    doAssert sentence(srNone) == ""
    doAssert sentence(srNoSweep) == "its envelope is nowhere within -40.0 dB of its peak"
    doAssert SweepShape().why == srNoSweep
    doAssert SweepShape().startHz.isNaN and SweepShape().lengthMs.isNaN

  var seen: set[ShapeReason]
  proc check(label: string; x: seq[float32]; track: SweepTrack; dtMs: float64): SweepShape =
    result = shapeOf(x, track, dtMs)
    let b = srcSweepShape(track, x, dtMs)
    doAssert sameShape(result, b), label & ": start " & $result.startHz & " / " & $b.startHz &
      ", end " & $result.endHz & " / " & $b.endHz & ", why " & $result.why & " / " & b.why
    seen.incl result.why

  block parity_and_facts:
    var rng = initRand(20261218)
    for te in [80.0, 250.0, 500.0]:
      let tap = initSweepTaper(te, te, tpCos2)
      for (law, spec) in [("lin", linearSweep(8, 80, 4000, 2, tap)),
          ("oct", dbPerOctaveSweep(8, 80, 4000, 2, 6, tap)),
          ("down", linearSweep(80, 8, 4000, 2, tap))]:
        let name = law & " " & $te
        let x = spec.sweepSamples(float32)
        let track = tracked(x, spec.dtMs)
        let s = check(name, x, track, spec.dtMs)
        doAssert s.why == srNone, name
        # where the sweep was made: its ends, the frequencies there, its length (with a
        # flat envelope: a boosted one is 20 dB down well inside its low end)
        if law != "oct":
          doAssert abs(s.startHz - spec.f1Hz) < 0.5, name & " start " & $s.startHz
          doAssert abs(s.endHz - spec.f2Hz) < 0.5, name & " end " & $s.endHz
          doAssert abs(s.firstMs) < 20 and abs(s.lastMs - 4000) < 20, name & " ends " &
            $s.firstMs & " " & $s.lastMs
          doAssert abs(s.lengthMs - 4000) < 30, name & " length " & $s.lengthMs
          # 72 Hz in 4 s: 0.18 Hz a step; the 8 Hz end in 80 ms rises within a half period
          doAssert abs(s.startStepHz - 0.18) < 0.01 and abs(s.endStepHz - 0.18) < 0.01, name
          doAssert sameBits(s.stepMs, 10) and s.lastCut == (law == "down" and te < 100), name
        var noisy = x
        for v in noisy.mitems: v += float32(0.05 * gauss(rng))
        let n = check(name & " noise", noisy, tracked(noisy, spec.dtMs), spec.dtMs)
        # (noise moves the ends by tens of ms, the frequencies there by up to a hertz or two)
        doAssert n.why == srNone and abs(n.endHz - spec.f2Hz) < 2.0, name & " noise " & $n.endHz
        # listen time after the sweep: the same sweep
        var listened = x
        listened.setLen(x.len + 1000)
        let l = check(name & " listen", listened, tracked(listened, spec.dtMs), spec.dtMs)
        doAssert abs(l.lengthMs - s.lengthMs) < 1, name & " listen " & $l.lengthMs

    let spec = linearSweep(8, 80, 4000, 2, initSweepTaper(250, 250, tpCos2))
    let x = spec.sweepSamples(float32)
    let track = tracked(x, spec.dtMs)
    # a hole of 200 ms in the middle: the ends and their frequencies are still read
    var holed = x
    for j in 900 ..< 1000: holed[j] = 0
    let h = check("hole", holed, tracked(holed, spec.dtMs), spec.dtMs)
    doAssert h.why == srNone and abs(h.lengthMs - 4000) < 30 and abs(h.startHz - 8) < 0.5
    # cut while it runs: the envelope is still up at the last sample
    let cut = x[0 ..< 1400]
    let c = check("cut", cut, tracked(cut, spec.dtMs), spec.dtMs)
    doAssert c.why == srNone and c.lastCut, "cut " & $c.why
    doAssert abs(c.lastMs - 2798) < 1, "cut at " & $c.lastMs
    # from the first sample, no start taper: it starts at its first sample that is not zero
    # (the second: the sweep starts at sin 0)
    let bare = linearSweep(8, 80, 4000, 2, initSweepTaper(0, 250, tpCos2))
    let bx = bare.sweepSamples(float32)
    let b = check("bare start", bx, tracked(bx, bare.dtMs), bare.dtMs)
    doAssert b.why == srNone and sameBits(b.firstMs, 2), "bare start " & $b.firstMs
    # shorter than the fitted span: head and tail share the sweep
    let short = linearSweep(20, 60, 400, 1, initSweepTaper(50, 50, tpCos2))
    let sx = short.sweepSamples(float32)
    let s = check("short", sx, tracked(sx, short.dtMs), short.dtMs)
    doAssert s.why == srNone and abs(s.lengthMs - 400) < 20, "short " & $s.lengthMs
    doAssert abs(s.startHz - 20) < 2 and abs(s.endHz - 60) < 2, "short " & $s.startHz &
      " " & $s.endHz

    # each reason
    let zeros = newSeq[float32](2000)
    doAssert check("zeros", zeros, tracked(zeros, 2), 2).why == srNoSweep
    doAssert check("few points", x, bareTrack(2, 40), 2).why == srFewPoints
    var holes = bareTrack(30, 40)
    for i in 2 ..< 30: holes.referenceHz[i] = if i mod 2 == 0: NaN else: 0
    doAssert check("holes in the track", x, holes, 2).why == srFewPoints
    doAssert check("three points", x, bareTrack(3, 40), 2).why == srNone
    doAssert check("no envelope", zeros, bareTrack(30, 40), 2).why == srNoHalfPeak
    var spike = newSeq[float32](400)
    spike[200] = 1
    doAssert check("one crest", spike, bareTrack(30, 40), 2).why == srNoHalfPeak
    var nanned = x
    nanned[1000] = NaN
    let nn = check("a NaN", nanned, track, 2)
    doAssert nn.why == srNoPhase and nn.startHz.isNaN and not nn.lengthMs.isNaN
    doAssert seen == {srNone .. srNoPhase}, $seen

    # the seeded random sweeps of other lengths, bands and intervals
    for k in 0 ..< 12:
      let dt = [1.0, 2.0, 4.0][k mod 3]
      let f1 = 4 + rng.rand(10.0)
      let f2 = f1 + 20 + rng.rand(40.0)
      let len = dt * round((1000 + rng.rand(5000.0)) / dt)
      let te = 20 + rng.rand(400.0)
      let sp = linearSweep(f1, f2, len, dt, initSweepTaper(te, te, tpCos2))
      var rx = sp.sweepSamples(float32)
      for v in rx.mitems: v += float32(0.02 * gauss(rng))
      discard check("random " & $k, rx, tracked(rx, dt), dt)

  block float64_reads_as_float32:
    let spec = dbPerOctaveSweep(8, 80, 4000, 2, 6, initSweepTaper(250, 250, tpCos2))
    let x = spec.sweepSamples(float32)
    let track = tracked(x, spec.dtMs)
    var x64 = newSeq[float64](x.len)
    for j in 0 ..< x.len: x64[j] = float64(x[j])
    let hp = initHilbertPlan(float64, x.len)
    doAssert hp.shapeWorkspace == hp.workspaceSize + WorkspaceSize(f64: x.len)
    var ws = initWorkspace()
    ws.reserve(hp.shapeWorkspace)
    let a = measureShape(x64, track, spec.dtMs, hp, ws)
    let b = shapeOf(x, track, spec.dtMs)
    doAssert a.why == srNone and a.lastCut == b.lastCut
    doAssert abs(a.startHz - b.startHz) < 1e-3 and abs(a.endHz - b.endHz) < 1e-3
    doAssert abs(a.lengthMs - b.lengthMs) < 1e-6 and sameBits(a.stepMs, b.stepMs)

  block no_allocation:
    let spec = linearSweep(8, 80, 4000, 2, initSweepTaper(250, 250, tpCos2))
    let x = spec.sweepSamples(float32)
    let track = tracked(x, spec.dtMs)
    let hp = initHilbertPlan(float32, x.len)
    # the workspace is sized off the plan, with no plan made for it
    var size = WorkspaceSize()
    let sizing = allocsIn:
      size = hp.shapeWorkspace
    doAssert sizing == 0, $sizing
    doAssert size == hp.workspaceSize + WorkspaceSize(f32: x.len), $size
    var ws = initWorkspace()
    ws.reserve(size)
    var shapes: array[3, SweepShape]
    var counts: array[3, int]
    for k in 0 ..< 3:
      counts[k] = allocsIn:
        shapes[k] = measureShape(x, track, spec.dtMs, hp, ws)
    doAssert counts == [0, 0, 0], $counts
    let s = shapes[0]
    doAssert s.why == srNone and sameShape(shapes[1], s) and sameShape(shapes[2], s)
    doAssert sameShape(s, shapeOf(x, track, spec.dtMs))
    # a plan made for more samples reads the same sweep (not to the last bit)
    let wide = initHilbertPlan(float32, x.len + 500)
    var ws2 = initWorkspace()
    ws2.reserve(wide.shapeWorkspace)
    let w = measureShape(x, track, spec.dtMs, wide, ws2)
    doAssert w.why == srNone and abs(w.endHz - s.endHz) < 0.05
    doAssert sameBits(w.lengthMs, s.lengthMs)

  block moved_to_a_worker_thread:
    # A plan and a workspace that have measured here are moved into a worker, which
    # measures with them and frees them: nothing in them belongs to this thread (ASan,
    # `-d:addressSanitizer`, sees a part that does).
    let spec = linearSweep(8, 80, 4000, 2, initSweepTaper(250, 250, tpCos2))
    var x = spec.sweepSamples(float32)
    var track = tracked(x, spec.dtMs)
    var hp = initHilbertPlan(float32, x.len)
    var ws = initWorkspace()
    ws.reserve(hp.shapeWorkspace)
    let here = measureShape(x, track, spec.dtMs, hp, ws)
    doAssert here.why == srNone
    var job = ShapeJob(hp: move hp, ws: move ws, x: addr x, track: addr track,
      dtMs: spec.dtMs)
    var th: Thread[ptr ShapeJob]
    createThread(th, measureInWorker, addr job)
    joinThread(th)
    for s in job.shapes: doAssert sameShape(s, here), $s
    # moved, not shared: the job holds neither any more
    doAssert job.ws.capacity == WorkspaceSize() and job.hp.samples == 0

  block refusals:
    let spec = linearSweep(8, 80, 1000, 2, initSweepTaper(100, 100, tpCos2))
    let x = spec.sweepSamples(float32)
    let track = tracked(x, spec.dtMs)
    let hp = initHilbertPlan(float32, x.len)
    var ws = initWorkspace()
    ws.reserve(hp.shapeWorkspace)
    for dt in [0.0, -2.0, NaN, Inf]:
      doAssertRaises(ValueError): discard measureShape(x, track, dt, hp, ws)
    let longer = x & @[0'f32, 0]
    doAssertRaises(ValueError): discard measureShape(longer, track, 2, hp, ws)
    var unreserved = initWorkspace()
    doAssertRaises(ValueError): discard measureShape(x, track, 2, hp, unreserved)
    var small = initWorkspace()
    small.reserve(hp.shapeWorkspace + WorkspaceSize(f32: -1))
    doAssertRaises(ValueError): discard measureShape(x, track, 2, hp, small)
    # the plan's own scratch (`reserve(hp)`) is not the shape's
    var planOnly = initWorkspace()
    planOnly.reserve(hp)
    doAssertRaises(ValueError): discard measureShape(x, track, 2, hp, planOnly)
    # the refusals come before the data is looked at: an unread track is refused too
    doAssertRaises(ValueError): discard measureShape(x, SweepTrack(), 0, hp, ws)

  block empty_row:
    # An empty row is no sweep, not a refusal, whatever the track says and whatever the
    # plan's length. There is no plan of 0 samples: its own is `max(x.len, 1)`.
    let none = newSeq[float32](0)
    doAssertRaises(ValueError): discard initHilbertPlan(float32, none.len)
    for samples in [max(none.len, 1), 500]:
      let hp = initHilbertPlan(float32, samples)
      var ws = initWorkspace()
      ws.reserve(hp.shapeWorkspace)
      for track in [SweepTrack(), bareTrack(30, 40)]:
        let s = measureShape(none, track, 2, hp, ws)
        doAssert s.why == srNoSweep and sameNumbers(s, SweepShape()), $s

  block compare_shapes:
    proc read(startHz, endHz, lengthMs: float64; firstMs = 0.0; lastCut = false;
        stepHz = 0.01): SweepShape =
      SweepShape(startHz: startHz, endHz: endHz, lengthMs: lengthMs, firstMs: firstMs,
        lastMs: firstMs + lengthMs, startStepHz: stepHz, endStepHz: stepHz, stepMs: 10,
        lastCut: lastCut, why: srNone)
    proc agree(plan, pilot: SweepShape; traceEndMs: float64) =
      let d = compareShapes(plan, pilot, traceEndMs)
      let o = srcOffs(plan, pilot)
      if plan.why == srNone and pilot.why == srNone:
        doAssert d.lengthOff == o.length and d.startOff == o.start and d.endOff == o.stop
      doAssert d.fails == srcSweepFails(plan, pilot, traceEndMs)

    let plan = read(10, 20, 10000) # floors: 100 ms (1 %), 0.5 Hz
    doAssert compareShapes(plan, plan, 20000) == ShapeDiff()
    # the length: within 1 % of the plan's
    doAssert not compareShapes(plan, read(10, 20, 10100), 20000).lengthOff
    let long = compareShapes(plan, read(10, 20, 10100.5), 20000)
    doAssert long.lengthOff and long.fails and not (long.startOff or long.endOff)
    # ... and never closer than SweepLengthFloorMs: a 2 s sweep within 50 ms
    let two = read(10, 20, 2000)
    doAssert not compareShapes(two, read(10, 20, 2050), 20000).lengthOff
    doAssert compareShapes(two, read(10, 20, 2050.5), 20000).lengthOff
    # ... nor than one tracked step
    var coarse = read(10, 20, 2000)
    coarse.stepMs = 80
    doAssert compareShapes(two, read(10, 20, 2080), 20000).lengthOff
    doAssert not compareShapes(coarse, read(10, 20, 2080), 20000).lengthOff
    # the frequencies: within SweepHzFloor, SweepBandShare of the band or one step's change
    doAssert not compareShapes(plan, read(10.5, 20, 10000), 20000).startOff
    let low = compareShapes(plan, read(10.5625, 20, 10000), 20000)
    doAssert low.startOff and low.fails and not low.endOff
    let wide = read(10, 110, 10000) # 1 % of 100 Hz: 1 Hz
    doAssert not compareShapes(wide, read(10, 111, 10000), 20000).endOff
    doAssert compareShapes(wide, read(10, 111.0625, 10000), 20000).endOff
    doAssert not compareShapes(plan, read(10, 22, 10000, stepHz = 2), 20000).endOff
    doAssert compareShapes(plan, read(10, 22.0625, 10000, stepHz = 2), 20000).endOff
    # an end read outside the traces is no reading: the end and the length fail nothing
    let atEnd = read(10, 25, 9000, lastCut = true)
    let d = compareShapes(plan, atEnd, 9005)
    doAssert d.endOff and d.lengthOff and not d.fails
    doAssert compareShapes(plan, atEnd, 9011).fails # stops 11 ms before: read
    doAssert compareShapes(plan, read(10, 25, 9000), 9005).fails # a sweep with no cut
    # a start taken on to before the row's first sample: the start and the length neither
    let early = read(13, 20, 9000, firstMs = -10.5)
    let e = compareShapes(plan, early, 20000)
    doAssert e.startOff and e.lengthOff and not e.fails
    doAssert compareShapes(plan, read(13, 20, 9000, firstMs = -10), 20000).fails
    # not read: nothing differs, nothing fails, whatever the numbers
    for why in srNoSweep .. srNoPhase:
      var unread = read(30, 90, 3000)
      unread.why = why
      doAssert compareShapes(plan, unread, 20000) == ShapeDiff()
      doAssert compareShapes(unread, plan, 20000) == ShapeDiff()
      agree(plan, unread, 20000)
    # the original arithmetic on random pairs
    var rng = initRand(20261218)
    for _ in 0 ..< 2000:
      let p = read(5 + rng.rand(10.0), 60 + rng.rand(40.0), 2000 + rng.rand(10000.0),
        stepHz = rng.rand(0.3))
      var q = read(p.startHz + rng.rand(2.0) - 1, p.endHz + rng.rand(2.0) - 1,
        p.lengthMs + rng.rand(300.0) - 150, firstMs = rng.rand(40.0) - 20,
        lastCut = rng.rand(1.0) < 0.5, stepHz = rng.rand(0.3))
      q.stepMs = [10.0, 20.0][int(rng.rand(1.0) < 0.3)]
      agree(p, q, q.lastMs + rng.rand(40.0) - 20)

when isMainModule: main()
