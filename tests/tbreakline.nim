## A record's trimmed first-break line, compared bit for bit with the fit rule.
## Seen fail: `fitBreakLine` gave default results instead of fitting the picks.
## Bypassing the fit cache (`if key notin fitted` always true) made a rejected
## restart cost as much as a record that repeats no mask. Removing the bend
## support checks changed the choice between one and two segments.
## Allowing an invalid fit to replace the last successful fit lost its model.
## An empty `fillGaps` result lost unbracketed positions. Dropping either
## distance check filled positions beyond the corresponding neighbour limit.
## Removing the fit's effect guarantees broke the GC-safe and ValueError-only
## callers. Removing the negative maxGap check let a negative limit through.
## Dropping `gcsafe` from the forward header of shotfit's `sortByKey` failed the build.
##
## `chooseByLine`: without the choice the far-half record's line is trusted 61 ms
## late and the bend's 551 ms. Seen fail, each check removed alone: the row counts,
## the mask, the confidence of 0, the two different times, the order by time, the
## copy and the return without a doubtful trace, each line's limit on its sigma,
## the floor of that limit, the competing lines' cut and its smaller sigma, the
## preference, the trust in the later line, the trim's cut and the confidence
## above 0 of the time taken. With the competing verdict
## removed, noise lined up on a part of the traces is chosen.
##
## Seen fail: dropping the near picks while publishing the extrapolated line
## made `three_velocities_near_the_shot` miss the first break, and a second start
## that never won left its near rows without a time. Near picks that weigh
## less than far ones, or no restart after a second start that lost, left
## `short_spread_with_wild_picks` without a line. Times before the first pick kept
## were a guess up to 125 m long in `no_time_without_a_near_pick`. An untrusted fit
## without a time per row raised in `untrusted_fit_goes_to_noise_qc`. A cutoff that
## follows sigma, or samples, failed `automatic_choice_has_one_cutoff`.
## Seen fail: a second fit from 0.25 that nobody asked for gave the clean correlated
## sweep a line. One made again at 0.5 by default doubled the cost of a record
## without a line. Without a second fit, asking for 0.25 left the sweep without a line.
## Dropping either bound of `retryFrom`, or writing them so that NaN passes, let a
## value through. A fixed 0.25 in place of `retryFrom` gave a call for 0.31 a line
## from picks at 0.30 (`retry_from_the_named_value`). A default of 0.25 gave a call
## without the argument a line (`no_argument_is_no_retry`; `retry_only_when_asked_costs_nothing`
## fails first).
## Forcing the retry replaces the trusted line. Ignoring the retry's trust loses
## the first fit's diagnostics. Ignoring coverage takes a line without a majority
## at 15% noise, and a wrong line with a reflection four times as strong as the
## first arrival.
## Accepting half the mask or including masked or subthreshold picks changes the trim.
## Routing either choice through the retry changes the line it sees.
import std/[assertions, math, random, sequtils]
import parseSEG, processSEG
import utils/[allocs, synth]

type
  Reference = object
    trimmed: Trimmed
    fit: ShotFit
    masks: seq[seq[bool]]     # each mask the trim asked a fit for, in order
    models: seq[seq[float64]] # and the model it got

  FitWork = object
    calls, repeats: int # fits the trim asked for, and those on an earlier mask
    allocs: int         # allocations of `fitBreakLine` outside the trim itself
    oneFit: int         # allocations of one `fitShot` on the last mask

proc reference(meta: ChunkMeta; picks: seq[FirstBreakPick]; mask: seq[bool]): Reference =
  # Fit every mask directly so the expected result does not depend on memoization.
  let n = picks.len
  var offs, pm, cf = newSeq[float64](n)
  for i in 0..<n:
    offs[i] = abs(meta.keys(i).offset)
    pm[i] = picks[i].timeMs
    cf[i] = if mask[i]: picks[i].confidence else: 0.0
  var last: ShotFit
  var masks: seq[seq[bool]] = @[]
  var models: seq[seq[float64]] = @[]
  let fn = proc (use: openArray[bool]): seq[float64] =
    masks.add @use
    models.add @[]
    var fp = picks
    for i in 0..<n:
      if not use[i]: fp[i].confidence = 0
    var fit: ShotFit
    try:
      fitShot(meta, fp, ShotFitParams(), fit)
    except ValueError:
      return @[]
    if fit.used < 3 or not (fit.v1 > 0 and fit.v1 < Inf): return @[]
    let one = lineFit(offs, pm, use)
    if one.ok:
      let two = fit.v2 > 0 and fit.v2 < Inf and fit.crossover > 0 and fit.crossover < Inf
      var keep = false
      if two:
        var r1, r2: seq[float64]
        var beyond = 0
        for i in 0..<n:
          if use[i] and not offs[i].isNaN and not fit.modelMs[i].isNaN:
            r1.add pm[i] - (one.interceptMs + one.msPerUnit * offs[i])
            r2.add pm[i] - fit.modelMs[i]
            if offs[i] > fit.crossover: inc beyond
        let (s1, s2) = (robustSigma(r1), robustSigma(r2))
        keep = keepSecond(beyond, s1, s2)
        if not keep and beyond >= MinSecondPicks and not (s1.isNaN or s2.isNaN):
          let (cut1, cut2) = (max(TrimFloorMs, TrimSigmas * s1), max(TrimFloorMs, TrimSigmas * s2))
          var sup1, sup2 = 0
          for i in 0..<n:
            if cf[i] >= ConfidentPick and not pm[i].isNaN and not offs[i].isNaN and
                not fit.modelMs[i].isNaN:
              if abs(pm[i] - (one.interceptMs + one.msPerUnit * offs[i])) <= cut1: inc sup1
              if abs(pm[i] - fit.modelMs[i]) <= cut2: inc sup2
          keep = sup2 >= sup1 + MinSecondPicks and s2 <= 1.1 * s1
      if not keep:
        fit.interceptMs = one.interceptMs
        fit.v1 = 1000 / one.msPerUnit
        fit.v2 = NaN
        fit.crossover = Inf
        for i in 0..<n:
          if not fit.modelMs[i].isNaN:
            fit.modelMs[i] = one.interceptMs + one.msPerUnit * offs[i]
    last = fit
    models[^1] = fit.modelMs
    fit.modelMs
  result.trimmed = trimmedModel(offs, pm, cf, fn)
  result.fit = last
  result.fit.modelMs = result.trimmed.model
  if not result.trimmed.trusted:
    result.fit.modelMs = @[]
    for i in 0..<n: result.fit.modelMs.add NaN
  result.masks = masks
  result.models = models

proc fitWork(meta: ChunkMeta; picks: seq[FirstBreakPick]; mask: seq[bool]): FitWork =
  # What the trim itself allocates is measured by replaying the models, and taken off.
  let want = reference(meta, picks, mask)
  result = FitWork(calls: want.masks.len)
  for i, m in want.masks:
    if want.masks.find(m) < i: inc result.repeats
  var offs, pm, cf = newSeq[float64](picks.len)
  var fp = picks
  for i in 0..<picks.len:
    offs[i] = abs(meta.keys(i).offset)
    pm[i] = picks[i].timeMs
    cf[i] = if mask[i]: picks[i].confidence else: 0.0
    if not want.masks[^1][i]: fp[i].confidence = 0
  var call = 0
  let replay = proc (use: openArray[bool]): seq[float64] =
    result = want.models[call]
    inc call
  let trim = allocsIn:
    discard trimmedModel(offs, pm, cf, replay)
  let whole = allocsIn:
    discard fitBreakLine(meta, picks, mask)
  result.allocs = whole - trim
  result.oneFit = allocsIn:
    var fit: ShotFit
    fitShot(meta, fp, ShotFitParams(), fit)

func sameBits(a, b: float64): bool = cast[uint64](a) == cast[uint64](b)

func sameBits(a, b: seq[float64]): bool =
  result = a.len == b.len
  if result:
    for i in 0..<a.len:
      result = result and sameBits(a[i], b[i])

func allNan(xs: seq[float64]; count: int): bool =
  result = xs.len == count
  for x in xs: result = result and x.isNaN

proc fitFromWorker(meta: ChunkMeta; picks: openArray[FirstBreakPick];
    mask: openArray[bool]): Trimmed {.gcsafe.} =
  result = fitBreakLine(meta, picks, mask).trimmed

proc fitWithValueError(meta: ChunkMeta; picks: openArray[FirstBreakPick];
    mask: openArray[bool]): ShotFit {.raises: [ValueError].} =
  result = fitBreakLine(meta, picks, mask).fit

proc checkTrim(a, b: Trimmed; label: string) =
  doAssert a.trusted == b.trusted and a.used == b.used and a.rounds == b.rounds and a.kept == b.kept,
    label & ": trim selection differs"
  doAssert sameBits(a.model, b.model) and sameBits(a.sigmaMs, b.sigmaMs),
    label & ": trimmed model differs"

proc checkShot(f, g: ShotFit; label: string) =
  doAssert f.model == g.model and f.used == g.used and f.suspect == g.suspect,
    label & ": fit selection differs"
  doAssert sameBits(f.interceptMs, g.interceptMs) and sameBits(f.v1, g.v1) and
    sameBits(f.v2, g.v2) and sameBits(f.crossover, g.crossover), label & ": fit line differs"
  doAssert sameBits(f.asymmetryMs, g.asymmetryMs) and sameBits(f.threshold, g.threshold) and
    sameBits(f.position, g.position) and sameBits(f.modelMs, g.modelMs) and
    sameBits(f.residualMs, g.residualMs) and sameBits(f.localMs, g.localMs) and
    sameBits(f.lagMs, g.lagMs) and sameBits(f.coherence, g.coherence),
    label & ": fit diagnostics differ"

proc check(meta: ChunkMeta; picks: seq[FirstBreakPick]; mask: seq[bool]; label: string;
    retryFrom = ConfidentPick): tuple[trimmed: Trimmed; fit: ShotFit] =
  # The result is that of the fit from 0.5, whatever `retryFrom` is.
  result = fitBreakLine(meta, picks, mask, retryFrom)
  let want = reference(meta, picks, mask)
  checkTrim(result.trimmed, want.trimmed, label)
  checkShot(result.fit, want.fit, label)
  if want.trimmed.trusted:
    doAssert result.trimmed.minConfidence == 0.5, label & ": the trusted first fit was replaced"
  else:
    doAssert result.trimmed.minConfidence.isNaN, label & ": an absent line has a cutoff"

proc firstBreakRecord(n: int; step = 10.0; crossover = Inf): tuple[keys: seq[TraceKeys];
    counts: seq[int]; picks: seq[FirstBreakPick]; mask: seq[bool]] =
  result.keys = newSeq[TraceKeys](n)
  result.counts = newSeq[int](n)
  result.picks = newSeq[FirstBreakPick](n)
  result.mask = newSeq[bool](n)
  for i in 0..<n:
    let offset = step * float64(i + 1)
    let time = 30.0 + min(offset, crossover) / 1.5 + max(0.0, offset - crossover) / 3.0
    result.keys[i] = stationKeys(0, offset, 0, 0, 2)
    result.counts[i] = 2000
    result.picks[i] = FirstBreakPick(timeMs: time, confidence: 1.0)
    result.mask[i] = true

type
  Doubts = object # one record's picks and onsets, on offsets of 16 m and more
    keys: seq[TraceKeys]
    counts: seq[int]
    picks, earlier: seq[FirstBreakPick]
    mask: seq[bool]

  Bursts = enum                                 # what stands beside a record's breaks
    laterOn60, laterFarHalf, laterOnAll, laterBend, earlierOn30, earlierOn60, earlierOnAll,
    linedOn20, linedOn30, linedOn50, linedOn70, # noise on one line, the other traces clean
    amid20, amid30, amid50,                     # noise everywhere, this share on one line
    linedSlope60                                # on a line of another velocity

func pickAt(timeMs, snrDb: float64; confidence = 1.0): FirstBreakPick =
  FirstBreakPick(timeMs: timeMs, col: int(timeMs / 2), snrDb: snrDb, confidence: confidence)

func lineMs(i: int): float64 = 200.0 + 8.0 * float64(i + 1)

proc soundPicks(n: int): Doubts =
  # Every pick on one line, no onset before any.
  result = Doubts(keys: newSeq[TraceKeys](n), counts: newSeq[int](n),
    picks: newSeq[FirstBreakPick](n), earlier: newSeq[FirstBreakPick](n),
    mask: newSeq[bool](n))
  for i in 0..<n:
    result.keys[i] = stationKeys(0, 16.0 * float64(i + 1), 0, 0, 2)
    result.counts[i] = 2000
    result.picks[i] = pickAt(lineMs(i), 40)
    result.earlier[i] = noPick()
    result.mask[i] = true

proc doubt(d: var Doubts; i: int; earlierMs, laterMs: float64; earlierDb = 20.0; laterDb = 40.0) =
  # As `pickInto` leaves a pick behind an earlier onset.
  let params = FirstBreakParams()
  d.picks[i] = pickAt(laterMs, laterDb, 0)
  d.earlier[i] = pickAt(earlierMs, earlierDb, params.confidence(earlierDb))

proc choose(d: var Doubts; params = FirstBreakParams(); failed: seq[int] = @[];
    prefer = plNone): LineChoice =
  let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2, failed = failed)
  result = chooseByLine(meta, d.picks, d.earlier, d.mask, params, prefer)

func sameBits(a, b: FirstBreakPick): bool =
  a.col == b.col and sameBits(a.timeMs, b.timeMs) and sameBits(a.snrDb, b.snrDb) and
    sameBits(a.confidence, b.confidence)

func sameBits(a, b: Doubts; row: int): bool =
  sameBits(a.picks[row], b.picks[row]) and sameBits(a.earlier[row], b.earlier[row])

func sameBits(a, b: Doubts): bool =
  result = a.picks.len == b.picks.len
  if result:
    for row in 0..<a.picks.len: result = result and sameBits(a, b, row)

const RecordMs = 2000.0

proc burstRecord(kind: Bursts; seed: int; dtMs = 2.0): tuple[d: Doubts;
    samples: Tensor[float32]; truth: seq[float64]] =
  # 120 breaks of amplitude 1 in a noise of 0.05: a burst of 20 comes 60 ms after
  # some, or a noise burst of 1 comes 60 to 160 ms before. In the bend's record
  # the strong arrival is the direct wave, behind a weak refraction from 800 m on.
  # The lined-up noise stands 80 ms before the break, or on a line of its own.
  const n = 120
  let samples = int(RecordMs / dtMs)
  var rng = initRand(seed)
  result = (soundPicks(n), zeros[float32](n, samples), newSeq[float64](n))
  for i in 0..<n:
    let offset = 25.0 * float64(i + 1)
    result.d.keys[i] = stationKeys(0, offset, 0, 0, 2)
    result.d.counts[i] = samples
    var x = zeroSignal[float32](samples)
    let (share, delay) = (rng.rand(1.0), 60 + rng.rand(100.0))
    if kind == laterBend:
      let (direct, refracted) = (100 + offset / 2, 300 + offset / 4)
      result.truth[i] = min(direct, refracted)
      x.addOnset(dtMs, direct, 30, amp = 20)
      x.addOnset(dtMs, refracted, 30)
    else:
      result.truth[i] = 250 + offset / 3
      x.addOnset(dtMs, result.truth[i], 30)
      let hit = case kind
        of linedOn20, amid20: share < 0.2
        of earlierOn30, linedOn30, amid30: share < 0.3
        of linedOn50, amid50: share < 0.5
        of laterOn60, earlierOn60, linedSlope60: share < 0.6
        of linedOn70: share < 0.7
        of laterFarHalf: i >= n div 2
        else: true
      if kind >= linedOn20:
        let lined = if kind == linedSlope60: 150 + offset / 6 else: result.truth[i] - 80
        if hit: x.addOnset(dtMs, lined, 40, decayMs = 10)
        elif kind in {amid20, amid30, amid50}:
          x.addOnset(dtMs, result.truth[i] - delay, 40, decayMs = 10)
      elif hit and kind >= earlierOn30:
        x.addOnset(dtMs, result.truth[i] - delay, 40, decayMs = 10)
      elif hit:
        x.addOnset(dtMs, result.truth[i] + 60, 30, amp = 20)
    x.addNoise(0.05, seed * 1000 + i)
    for j in 0..<samples: result.samples[i, j] = x[j]

func shares(picks: seq[FirstBreakPick]; truth: seq[float64]): tuple[wrong, right: int] =
  # The confident picks on another arrival, and those on the first.
  result = (0, 0)
  for i, p in picks:
    if p.confidence >= ConfidentPick:
      if abs(p.timeMs - truth[i]) <= 14: inc result.right
      else: inc result.wrong

proc correlatedSweep(noise, later, amplitude: float64; n: int; dtMs: float64; seed: int):
    tuple[gather: SynthGather[float32]; truth: seq[float64]] =
  const
    half = 800
    tableStepMs = 0.25
  # Cosine sum over the 6–60 Hz band with 10% cosine tapers at both ends.
  var wavelet: array[half + 1, float64]
  for bin in 24..240:
    let hz = float64(bin) / 4
    let edge = min(hz - 6, 60 - hz)
    let weight = 0.5 - 0.5 * cos(PI * min(1.0, edge / 5.4))
    for j in 0..half:
      wavelet[j] += weight * cos(2 * PI * hz * float64(j) * tableStepMs / 1000)
  let peak = wavelet[0]
  for v in wavelet.mitems: v /= peak
  func wave(timeMs: float64): float64 =
    let q = abs(timeMs) / tableStepMs
    let j = int(q)
    if j < half: result = wavelet[j] + (q - float64(j)) * (wavelet[j + 1] - wavelet[j])
    elif q == float64(half): result = wavelet[half]
  let offsets = endOn(n, 25, 25)
  result.gather = shotGather[float32](0, offsets, int(2000 / dtMs), dtMs)
  result.truth = newSeq[float64](offsets.len)
  var rng = initRand(seed)
  for i, offset in offsets:
    let onset = 20 + offset / 2.5
    let reflection = sqrt(400.0^2 + (offset / 3.5)^2)
    result.truth[i] = onset
    for j in 0..<result.gather.cols:
      let t = float64(j) * dtMs
      result.gather.data[i, j] = float32(amplitude * wave(t - onset - 20) +
        later * wave(t - reflection - 20) + rng.gauss(0, noise))

func nearOnset(model, truth: openArray[float64]; toleranceMs: float64): int =
  for i, t in model:
    if abs(t - truth[i]) <= toleranceMs: inc result

func lateRows(model, truth: openArray[float64]): int =
  # Rows whose time lies on a later arrival, beyond any lag of the picker.
  for i, t in model:
    if t - truth[i] > 40: inc result

proc main*() =
  block fit_effects:
    let d = firstBreakRecord(16)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    doAssert fitFromWorker(meta, d.picks, d.mask).trusted
    doAssert fitWithValueError(meta, d.picks, d.mask).used == d.picks.len

  block sizes:
    for n in [0, 2, 3, 9, 10, 15, 16, 5000]:
      let d = firstBreakRecord(n)
      let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
      let (tr, fit) = check(meta, d.picks, d.mask, "trace count " & $n)
      doAssert tr.kept.len == n and tr.used == n
      if n < MinTrimmedPicks:
        doAssert not tr.trusted and allNan(fit.modelMs, n)
      else:
        doAssert tr.trusted and fit.v2.isNaN and fit.crossover == Inf
        doAssert abs(fit.v1 - 1500) < 1e-5

  block correlated_sweep_lines:
    let params = FirstBreakParams(pickMethod: pmStaLta, windowMs: 14, ltaMs: 46)
    var ws = initWorkspace()
    for (noise, later, amplitude, n, dtMs, seed) in [(0.02, 0.0, 1.0, 24, 4.0, 3),
        (0.02, 4.0, 1.0, 40, 2.0, 5), (0.15, 0.0, 1.0, 24, 4.0, 3),
        (0.15, 0.0, 0.0, 24, 4.0, 3), (0.15, 2.0, 1.0, 24, 4.0, 2)]:
      let (gather, truth) = correlatedSweep(noise, later, amplitude, n, dtMs, seed)
      let meta = initChunkMeta(gather.rows, gather.dtMs)
      let plan = initFirstBreakPlan(float32, params, gather.dtMs, gather.cols)
      ws.reserve(plan)
      var picks = newSeq[FirstBreakPick](gather.len)
      plan.pickInto(gather.data, meta, picks, ws)
      let before = picks
      let mask = newSeqWith(gather.len, true)
      let plain = check(meta, picks, mask, "sweep without the argument")
      doAssert not plain.trimmed.trusted, "the fixture has a line at 0.5"
      let (trim, fit) = fitBreakLine(meta, picks, mask, retryFrom = 0.25)
      for i, p in picks: doAssert sameBits(p, before[i]), "line fitting changed a pick"
      if amplitude == 0:
        doAssert not trim.trusted, "noise alone got a line"
      elif noise == 0.02 and later == 0:
        doAssert trim.trusted and 10 * nearOnset(trim.model, truth, 18) >= 9 * n and
          sameBits(fit.modelMs, trim.model), "the second fit did not follow the clean sweep"
        doAssert trim.minConfidence == 0.25, "the clean line has the wrong cutoff"
      elif later == 2:
        # A limit, not a wish: asked for on such a record, the line is wrong.
        doAssert trim.trusted and 2 * lateRows(trim.model, truth) > n and
          trim.minConfidence == 0.25, "the second fit no longer follows the later arrival"
      else:
        var eligible = picks
        for p in eligible.mitems:
          if p.confidence >= 0.25: p.confidence = 1
        let retry = reference(meta, eligible, mask).trimmed
        doAssert retry.trusted and 2 * retry.used <= n,
          "fixture must offer a line without a majority"
        if later > 0:
          # Its far rows have no time.
          doAssert lateRows(retry.model, truth) >= MinTrimmedPicks and
            nearOnset(retry.model, truth, 40) == 0, "fixture must offer a wrong line"
        let label = if later > 0: "sweep with a strong later arrival" else: "noisy sweep"
        doAssert not trim.trusted, "the second fit accepted the " & label & " without a majority"
        checkTrim(trim, plain.trimmed, label & " kept first trim")
        checkShot(fit, plain.fit, label & " kept first fit")
        doAssert trim.minConfidence.isNaN

  block retry_only_when_asked_costs_nothing:
    # No pick counts at either cutoff, so a second fit costs what the first does.
    var d = firstBreakRecord(30)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for p in d.picks.mitems: p.confidence = 0
    let plain = allocsIn:
      discard fitBreakLine(meta, d.picks, d.mask)
    let asked = allocsIn:
      discard fitBreakLine(meta, d.picks, d.mask, retryFrom = 0.25)
    doAssert plain < asked, "a second fit was made without being asked for: " & $plain &
      " allocations, " & $asked & " with 0.25"

  block retry_confidence_range:
    let d = firstBreakRecord(30) # has a line at 0.5, so no second fit would be made
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for bad in [NaN, 0.0, -0.25, 0.6, Inf]:
      var refused = false
      try: discard fitBreakLine(meta, d.picks, d.mask, retryFrom = bad)
      except ValueError: refused = true
      doAssert refused, "fitBreakLine took retryFrom " & $bad
    for good in [0.01, 0.25, 0.5]:
      discard check(meta, d.picks, d.mask, "retryFrom " & $good, good)

  block retry_from_the_named_value:
    # 25 picks at 0.30 and none at 0.5: a second fit from 0.30 gives the line, from 0.31 none.
    var d = firstBreakRecord(25)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for p in d.picks.mitems: p.confidence = 0.30
    let (trim, _) = fitBreakLine(meta, d.picks, d.mask, retryFrom = 0.30)
    doAssert trim.trusted and trim.minConfidence == 0.30 and trim.used == 25,
      "a second fit from 0.30 should give the line"
    let (none, _) = fitBreakLine(meta, d.picks, d.mask, retryFrom = 0.31)
    doAssert not none.trusted and none.minConfidence.isNaN,
      "a second fit from 0.31 took picks at 0.30"

  block no_argument_is_no_retry:
    # The same picks: without the argument the result is that of 0.5, field by field.
    var d = firstBreakRecord(25)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for p in d.picks.mitems: p.confidence = 0.30
    let want = reference(meta, d.picks, d.mask)
    let plain = fitBreakLine(meta, d.picks, d.mask)
    let named = fitBreakLine(meta, d.picks, d.mask, retryFrom = ConfidentPick)
    doAssert not plain.trimmed.trusted, "the default made a second fit from below 0.5"
    checkTrim(plain.trimmed, want.trimmed, "no argument")
    checkShot(plain.fit, want.fit, "no argument")
    checkTrim(plain.trimmed, named.trimmed, "no argument, named default")
    checkShot(plain.fit, named.fit, "no argument, named default")
    doAssert sameBits(plain.trimmed.minConfidence, named.trimmed.minConfidence),
      "no argument, named default: the cutoff differs"

  block trusted_fit_has_precedence:
    var d = firstBreakRecord(30)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for i in 14..<d.picks.len: d.picks[i].confidence = 0.25
    let (trim, _) = check(meta, d.picks, d.mask, "first fit with eligible lower-confidence picks",
      retryFrom = 0.25)
    doAssert trim.trusted and trim.used == 14

  block majority_of_masked_traces:
    var d = firstBreakRecord(28)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for i, p in d.picks.mpairs:
      p.confidence = if i < 10 or i >= 20: 0.25 else: 0.24
      d.mask[i] = i < 20
    let (half, _) = check(meta, d.picks, d.mask, "exactly half of the mask", retryFrom = 0.25)
    doAssert not half.trusted
    d.mask[19] = false
    let (majority, fit) = fitBreakLine(meta, d.picks, d.mask, retryFrom = 0.25)
    doAssert majority.trusted and majority.used == 10 and fit.used == 10,
      "ten picks at 0.25 should cover a mask of nineteen"
    for i in 3..<19: d.mask[i] = false
    let (few, _) = check(meta, d.picks, d.mask, "three available traces", retryFrom = 0.25)
    doAssert not few.trusted

  block a_failed_second_fit_keeps_first_diagnostics:
    var d = firstBreakRecord(40)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for p in d.picks.mitems:
      p.confidence = 0.25
      p.timeMs = 400 - p.timeMs
    let (trim, _) = check(meta, d.picks, d.mask, "second fit has no rising line", retryFrom = 0.25)
    doAssert not trim.trusted and trim.used == 0

  block choose_uses_only_confident_lines:
    var d = soundPicks(28)
    for p in d.picks.mitems: p.confidence = 0.25
    d.doubt(0, lineMs(0) - 40, lineMs(0), earlierDb = 10, laterDb = 10)
    let before = d
    for prefer in PreferredLine:
      let choice = d.choose(prefer = prefer)
      doAssert not choice.laterLine.trusted, "choice used the second fit for the later line"
      doAssert not choice.earlierLine.trusted, "choice used the second fit for the earlier line"
      doAssert choice.laterLine.minConfidence.isNaN and choice.earlierLine.minConfidence.isNaN
      doAssert choice.verdict == lvNoLine and choice.chosen == 0 and sameBits(d, before)

  block segments:
    for beyond in [14, 15, 16]:
      let d = firstBreakRecord(16 + beyond, step = 5.0, crossover = 82.5)
      let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
      let (tr, fit) = check(meta, d.picks, d.mask, "beyond " & $beyond)
      doAssert tr.trusted
      if beyond < MinSecondPicks:
        doAssert fit.v2.isNaN and fit.crossover == Inf
      else:
        doAssert abs(fit.v2 - 3000) < 1e-2 and abs(fit.crossover - 82.5) < 1e-2, "bend beyond " & $beyond

  block most_picks_beyond_the_bend:
    let d = firstBreakRecord(80, step = 25, crossover = 500.0)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    let (tr, fit) = check(meta, d.picks, d.mask, "most picks beyond the crossover")
    doAssert tr.trusted and tr.used == 80 and abs(fit.crossover - 500) < 1e-2

  block bend_support_limits:
    for seed in [6856, 3976]:
      let shortOfMinimum = seed == 6856
      let step = if shortOfMinimum: 12.0 else: 5.0
      let crossover = 30.5 * step
      var rng = initRand(seed)
      var d = firstBreakRecord(if shortOfMinimum: 60 else: 86, step, crossover)
      for i in 0..<d.picks.len:
        var x = d.keys[i].offset
        if not shortOfMinimum and i >= 30: x = crossover + (x - crossover) * 4.0
        d.keys[i].offset = x
        let jitter = if i < 30: 12.0 elif shortOfMinimum: 3.0 else: 8.0
        d.picks[i].timeMs = 30 + min(x, crossover) * 0.75 + max(0.0, x - crossover) * 0.25 +
          (rand(rng, 2 * jitter) - jitter)
        if shortOfMinimum and i mod 7 == 1: d.picks[i].timeMs += 18
      let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
      let label = if shortOfMinimum: "bend support short of crossover pick minimum"
                  else: "bend support sigma over the allowed share"
      let (tr, fit) = check(meta, d.picks, d.mask, label)
      doAssert tr.trusted and fit.crossover == Inf and fit.v2.isNaN, label

  block rejected_restart:
    var d = firstBreakRecord(80)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for i in 60..<80: d.picks[i].timeMs += 300
    let (tr, fit) = check(meta, d.picks, d.mask, "rejected restart")
    doAssert tr.trusted and tr.used == 60 and fit.used == 60
    # Times that curve upwards make the trim widen step by step: as many fits
    # asked for, each on a mask of its own. A fit that is reused saves at least
    # its `fitShot`; one made again would cost what the other record's costs.
    var curved = firstBreakRecord(60)
    for i, p in curved.picks.mpairs: p.timeMs += 2e-4 * curved.keys[i].offset ^ 2
    let curvedMeta = initChunkMeta(rowsOf(curved.keys, curved.counts), 2)
    let repeating = fitWork(meta, d.picks, d.mask)
    let distinctMasks = fitWork(curvedMeta, curved.picks, curved.mask)
    doAssert repeating.repeats > 0 and distinctMasks.repeats == 0 and
      repeating.calls == distinctMasks.calls, "the two records must differ in repeated masks only"
    doAssert repeating.allocs + repeating.repeats * repeating.oneFit <= distinctMasks.allocs,
      "repeated masks must reuse the fit: " & $repeating & " against " & $distinctMasks

  block missing_and_unusable_picks:
    var d = firstBreakRecord(40)
    let failed = [5]
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2, failed = failed)
    for p in d.picks.mitems: p.confidence = 0.24
    let (tr, fit) = check(meta, d.picks, d.mask, "no confident pick")
    doAssert not tr.trusted and tr.used == 0 and allNan(fit.modelMs, 40)
    for p in d.picks.mitems: p.confidence = 1.0
    d.keys[0].offset = NaN
    d.picks[1].timeMs = NaN
    d.mask[2] = false
    d.picks[3].confidence = ConfidentPick
    d.picks[4].confidence = ConfidentPick - 0.01
    let (holes, line) = check(meta, d.picks, d.mask, "missing data and mask")
    doAssert holes.trusted and holes.used == 35
    doAssert line.modelMs[0].isNaN and line.modelMs[5].isNaN and not line.modelMs[4].isNaN
    doAssert line.modelMs[1].isNaN, "a time was given before the first pick the line kept"
    doAssert holes.kept[3] and not holes.kept[4]
    doAssert not holes.kept[0] and not holes.kept[1] and not holes.kept[2]
    doAssert d.picks[2].confidence == 1.0

  block no_rising_line:
    var d = firstBreakRecord(40)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for p in d.picks.mitems: p.timeMs = 400 - p.timeMs
    let (down, downFit) = check(meta, d.picks, d.mask, "falling line")
    doAssert not down.trusted and allNan(downFit.modelMs, 40)
    for k in d.keys.mitems: k.offset = 10
    let (equal, equalFit) = check(meta, d.picks, d.mask, "equal offsets")
    doAssert not equal.trusted and allNan(equalFit.modelMs, 40)

  block unsuccessful_fits:
    for seed in [7, 12]:
      var rng = initRand(seed)
      var d = firstBreakRecord(28, step = 2)
      for i in 0..<d.picks.len:
        d.picks[i].timeMs = 40 - d.keys[i].offset * 0.02 + rand(rng, 3.0)
        if seed == 12 and i mod 3 != 0: d.keys[i].status = tsDead
      let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
      if seed == 7:
        let (tr, fit) = check(meta, d.picks, d.mask, "later fit is invalid")
        doAssert not tr.trusted and tr.used == 28 and fit.used == 14
      else:
        let (tr, fit) = check(meta, d.picks, d.mask, "only live picks give a rising line")
        doAssert not tr.trusted and tr.used == 10 and fit.used == 4

  block unequal_lengths:
    let d = firstBreakRecord(16)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    doAssertRaises ValueError:
      discard fitWithValueError(meta, d.picks[0..<15], d.mask)
    doAssertRaises ValueError:
      discard fitBreakLine(meta, d.picks, d.mask[0..<15])

  block noise_shares:
    for noise in [0, 20, 45]:
      var d = firstBreakRecord(100)
      let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
      for i in 0..<100:
        if i * 37 mod 100 < noise: d.picks[i].timeMs += 300
      let (tr, fit) = check(meta, d.picks, d.mask, "fixed noise share " & $noise)
      doAssert tr.trusted and tr.used == 100 - noise
      doAssert fit.v2.isNaN and fit.crossover == Inf and abs(fit.v1 - 1500) < 1e-5

  block seeded_records:
    var rng = initRand(0x12da65)
    for noise in [0, 20, 45]:
      for trial in 0..<8:
        let n = 48 + rand(rng, 52)
        let step = 8.0 + rand(rng, 6.0)
        var d = firstBreakRecord(n, step, if trial mod 2 == 0: Inf else: step * float64(n) / 2)
        let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
        var rows = newSeq[int](n)
        for i in 0..<n: rows[i] = i
        rng.shuffle(rows)
        for j, i in rows:
          if i mod 2 == 0: d.keys[i].offset = -d.keys[i].offset
          d.picks[i].timeMs += rand(rng, 4.0) - 2.0
          if j < n * noise div 100: d.picks[i].timeMs += 300 + rand(rng, 200.0)
          d.mask[i] = rand(rng, 10) > 0
        discard check(meta, d.picks, d.mask, "seeded noise " & $noise & " trial " & $trial)

  block three_velocities_near_the_shot:
    # The straight-line start alone misses the short branch. The start from all
    # picks finds it where the slowest branch ends at 250 m, and on one of the
    # longer spreads. The other seven records have no time near the shot.
    for n in [48, 282, 1000]:
      let (first, second) = if n == 48: (250.0, 475.0) else: (475.0, 1475.0)
      for split in [true, false]:
        for wild in [false, true]:
          var d = firstBreakRecord(n, 25)
          var truth = newSeq[float64](n)
          for i in 0..<n:
            let x = 25.0 * float64(if split: i - n div 2 else: i + 1)
            let off = abs(x)
            d.keys[i] = stationKeys(0, x, 0, 0, 2)
            d.counts[i] = 6000
            truth[i] = 35 + min(off, first) / 0.8 + clamp(off - first, 0.0, second - first) / 1.8 +
              max(0.0, off - second) / 2.6
            d.picks[i].timeMs = truth[i] + float64(i * 11 mod 13 - 6) / 2
            if wild and i mod 10 == 3: d.picks[i].timeMs += 700 + 30 * float64(i mod 7)
          let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
          let (trim, _) = fitBreakLine(meta, d.picks, d.mask)
          doAssert trim.trusted, "the usable part of the line was refused"
          var near = 0
          var errors: seq[float64] = @[]
          for i, k in d.keys:
            if abs(k.offset) < 500:
              inc near
              if not trim.model[i].isNaN: errors.add abs(trim.model[i] - truth[i])
          let label = $n & "/" & $split & "/" & $wild
          if n == 48 or (n == 282 and split and wild):
            doAssert 2 * errors.len >= near, "the near branch was not found: " & label
          doAssert errors.len == 0 or median(errors) <= 25,
            "a usable line missed the first break near the shot: " & label
          if wild:
            for i in 0..<n:
              if i mod 10 == 3:
                doAssert not trim.kept[i], "a wild pick was kept: " & $n & "/" & $split & "/" & $i

  block short_spread_with_wild_picks:
    # All picks lie within 500 m: near picks that weigh nothing, or no restart
    # after a second start that lost, leave records without a line.
    for seed in 0..<20:
      var rng = initRand(1000 + seed)
      var d = firstBreakRecord(96, step = 5)
      var truth = newSeq[float64](96)
      for i in 0..<96:
        let off = d.keys[i].offset
        truth[i] = 35 + min(off, 240) / 0.5 + max(0.0, off - 240) / 2
        d.picks[i].timeMs = truth[i] + rng.gauss(0, 3)
        if rng.rand(1.0) < 0.1: d.picks[i].timeMs = truth[i] + 40 + rng.rand(800.0)
      let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
      let (trim, _) = fitBreakLine(meta, d.picks, d.mask)
      doAssert trim.trusted, "a short spread lost its line: seed " & $seed
      var errors: seq[float64] = @[]
      for i in 0..<96:
        if not trim.model[i].isNaN: errors.add abs(trim.model[i] - truth[i])
      doAssert errors.len >= 45 and median(errors) <= 5,
        "seed " & $seed & ": " & $errors.len & " rows with a time, " & $median(errors) & " ms off"

  block no_time_without_a_near_pick:
    # A slow branch near the shot that the line does not hold: its picks are
    # doubtful (`doubtful` m), or too few to keep. Every row before the first pick
    # kept has no time, every later one has a right time.
    for (n, step, bend, doubtful, refractor) in [(141, 25.0, 250.0, 250.0, 2.6),
        (240, 10.0, 100.0, 0.0, 2.0), (120, 5.0, 60.0, 0.0, 2.0)]:
      var d = firstBreakRecord(n, step)
      let label = $n & " traces"
      var truth = newSeq[float64](n)
      for i in 0..<n:
        let off = d.keys[i].offset
        truth[i] = 35 + min(off, bend) / 0.5 + max(0.0, off - bend) / refractor
        d.picks[i].timeMs = truth[i] + float64(i * 11 mod 13 - 6) / 2
        d.counts[i] = 6000
        if off <= doubtful: d.picks[i].confidence = 0
      let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
      let (trim, _) = check(meta, d.picks, d.mask, label)
      doAssert trim.trusted, label
      let first = trim.kept.find(true)
      doAssert first > 3 and d.keys[first].offset <= bend + step, label & ": first kept " & $first
      for i in 0..<n:
        doAssert trim.model[i].isNaN == (i < first), label & ", row " & $i & ": " & $trim.model[i]
        if i >= first: doAssert abs(trim.model[i] - truth[i]) <= 25, label & ", row " & $i
      # A doubtful trace there whose later time lies where the line would reach.
      var (picks, earlier) = (d.picks, newSeq[FirstBreakPick](n))
      for e in earlier.mitems: e = noPick()
      let lost = truth[first + 5] - (d.keys[first + 5].offset - step) / refractor
      picks[0] = pickAt(lost, 10, 0)
      earlier[0] = pickAt(lost - 60, 10, 0.4)
      let before = picks[0]
      let got = chooseByLine(meta, picks, earlier, d.mask, FirstBreakParams())
      doAssert got.laterLine.trusted and got.laterLine.model[0].isNaN and got.chosen == 0 and
        sameBits(picks[0], before), label & ": a choice was made where the line has no time"

  block untrusted_fit_goes_to_noise_qc:
    # The last fit succeeded, but the record has no line: `noiseQc` takes the fit
    # as one without a model.
    var rng = initRand(7)
    var d = firstBreakRecord(28, step = 2)
    for i in 0..<28: d.picks[i].timeMs = 40 - d.keys[i].offset * 0.02 + rand(rng, 3.0)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    let (trim, fit) = fitBreakLine(meta, d.picks, d.mask)
    doAssert not trim.trusted and fit.used > 0 and fit.v1 > 0 and allNan(fit.modelMs, 28)
    var amps = newSeq[TraceAmplitude](28)
    var roles = newSeq[TraceRole](28)
    meta.traceRolesInto(gdCommonSource, [], roles)
    var ws = initWorkspace()
    ws.reserve(noiseWorkspace(28))
    var res: NoiseResult
    noiseQc(meta, amps, d.picks, fit, roles, AmplitudeParams(), ExclusionParams(), gdCommonSource,
      res, ws)
    doAssert res.rule notin {arModel, arFixedTime}, $res.rule

  block coherent_slow_event:
    # Bypassing the support mask exposes the extrapolated line to both consumers.
    for split in [true, false]:
      let n = 282
      var d = firstBreakRecord(n, 25)
      var wild = newSeq[bool](n)
      for i in 0..<n:
        let x = 25.0 * float64(if split: i - n div 2 else: i + 1)
        d.keys[i] = stationKeys(0, x, 0, 0, 2)
        wild[i] = abs(x) <= (if split: 200.0 else: 400.0)
        d.picks[i].timeMs = if wild[i]: 250 + abs(x) / 0.4 else: 35 + abs(x) / 2.6
      let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
      let (trim, fit) = fitBreakLine(meta, d.picks, d.mask)
      doAssert fit.v2.isNaN and abs(fit.v1 - 2600) < 1e-5, "a slow event bent the line"
      doAssert trim.trusted, "slow picks took trust away from the rest of the record"
      var clean, confidence = newSeq[float64](n)
      var waveformPicks = d.picks
      var order = newSeq[int](n)
      var samples = zeros[float32](n, d.counts[0])
      for i, k in d.keys:
        clean[i] = 35 + abs(k.offset) / 2.6
        confidence[i] = 1
        waveformPicks[i].timeMs = clean[i]
        waveformPicks[i].col = int(clean[i] / 2)
        order[i] = i
        var wave = zeroSignal[float32](d.counts[i])
        wave.addOnset(2, clean[i], 27, decayMs = 65)
        for j, x in wave: samples[i, j] = x
      let verdict = applyRule(clean, confidence, trim.model, RuleGeometry())
      var waveOnly, withModel: CycleCheck
      checkCycles(samples, meta, waveformPicks, [], order, d.mask, CycleParams(), waveOnly)
      checkCycles(samples, meta, waveformPicks, trim.model, order, d.mask, CycleParams(), withModel)
      doAssert cvSame in waveOnly.verdict
      for i, isWild in wild:
        doAssert trim.kept[i] != isWild, "a slow event entered the fitted mask"
        if isWild:
          doAssert trim.model[i].isNaN and fit.modelMs[i].isNaN,
            "a model time was given where most near picks were dropped"
          doAssert not verdict.comparable[i] and not verdict.flagged[i]
          doAssert withModel.verdict[i] == waveOnly.verdict[i]
        elif withModel.verdict[i] == cvLate:
          doAssert waveOnly.verdict[i] == cvSame
        else:
          doAssert withModel.verdict[i] == waveOnly.verdict[i]

  block one_velocity_keeps_model_bits:
    let d = firstBreakRecord(282, 25)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    let (trim, fit) = fitBreakLine(meta, d.picks, d.mask)
    var off, times = newSeq[float64](d.picks.len)
    for i, pick in d.picks:
      off[i] = d.keys[i].offset
      times[i] = pick.timeMs
    let one = lineFit(off, times, d.mask)
    doAssert trim.trusted and trim.kept == d.mask and fit.v2.isNaN
    doAssert sameBits(fit.v1, 1000 / one.msPerUnit)
    for i, x in off:
      doAssert sameBits(trim.model[i], one.interceptMs + one.msPerUnit * x)

  block nothing_to_choose:
    var d = soundPicks(40)
    d.picks[3] = pickAt(lineMs(3) + 90, 3, 0) # no confidence and no onset
    d.picks[4] = noPick()
    d.earlier[5] = pickAt(lineMs(5) - 60, 20) # an onset before a confident pick
    d.picks[6] = FirstBreakPick(col: 90, snrDb: 30) # no trace start time: columns only
    d.earlier[6] = FirstBreakPick(col: 60, snrDb: 30, confidence: 1)
    d.doubt(7, lineMs(7), lineMs(7)) # one time twice is no choice
    let before = d
    var got: LineChoice
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    let spent = allocsIn:
      got = chooseByLine(meta, d.picks, d.earlier, d.mask, FirstBreakParams())
    doAssert got.chosen == 0 and sameBits(d, before), "only doubtful traces may change"
    doAssert got.verdict == lvNoDoubt and got.laterLine.sigmaMs.isNaN and
      got.earlierLine.sigmaMs.isNaN
    doAssert spent == 0, "no copy and no line without a doubtful trace: " & $spent &
      " allocations"
    var none = soundPicks(0)
    doAssert none.choose().verdict == lvNoDoubt

  block each_gets_the_time_on_the_line:
    var d = soundPicks(60)
    for i in 0..<60:
      if i mod 4 == 1: d.doubt(i, lineMs(i), lineMs(i) + 60, earlierDb = 18)
      elif i mod 4 == 2: d.doubt(i, lineMs(i) - 70, lineMs(i), laterDb = 16)
    d.doubt(20, lineMs(20) - 60, lineMs(20) + 60) # neither is near the line
    let before = d
    let params = FirstBreakParams(lowDb: 4, highDb: 24)
    let got = d.choose(params)
    doAssert got.chosen == 30 and got.verdict == lvEarlier, "the lines agree: nothing competes"
    for i in 0..<60:
      if i mod 4 == 1:
        doAssert d.picks[i].timeMs == lineMs(i) and d.earlier[i].timeMs == lineMs(i) + 60
        doAssert d.picks[i].confidence == params.confidence(18) and d.earlier[i].confidence == 1
        doAssert d.picks[i].col == before.earlier[i].col and d.picks[i].snrDb == 18
      elif i mod 4 == 2:
        doAssert d.picks[i].timeMs == lineMs(i) and d.earlier[i].timeMs == lineMs(i) - 70
        doAssert d.picks[i].confidence == params.confidence(16)
      else:
        doAssert sameBits(d, before, i), "row " & $i & " must stay as it was"
    let once = d
    doAssert d.choose(params).chosen == 0 and sameBits(d, once), "a chosen trace is not doubtful"

  block the_order_of_the_two_times_does_not_matter:
    # Onsets of 10 dB have too little confidence for the fit, so the line is
    # exactly that of the sound picks and rows 5 and 9 are 10 ms from it on
    # both sides: the later time wins.
    var d = soundPicks(60)
    for i in [5, 9]: d.doubt(i, lineMs(i) - 10, lineMs(i) + 10, earlierDb = 10, laterDb = 10)
    for i in 30..<60: d.doubt(i, lineMs(i), lineMs(i) + 60)
    var swapped = d
    for i in 0..<60:
      if d.picks[i].confidence == 0:
        swap(swapped.picks[i], swapped.earlier[i])
        swapped.picks[i].confidence = 0
    doAssert d.choose(prefer = plEarlier).chosen == 32
    doAssert swapped.choose(prefer = plEarlier).chosen == 32
    doAssert d.picks[5].timeMs == lineMs(5) + 10 and d.picks[9].timeMs == lineMs(9) + 10
    doAssert sameBits(d, swapped), "the two times' places changed the choice"

  block a_line_must_be_tight:
    # Scatter in ms (every second trace early, every second late) of the onsets
    # and of the picks, 60 ms apart. Sigma is about 1.5 times the scatter; a line
    # is tight to 1.5 times the other's sigma, at least 3 ms. Two tight lines compete.
    for (early, late, laterDb, want) in [
        (0.0, 0.0, 40.0, lvCompeting), (1.7, 0.0, 40.0, lvCompeting), (2.4, 0.0, 40.0, lvLater),
        (6.0, 0.0, 40.0, lvLater), (4.0, 3.0, 40.0, lvCompeting), (6.0, 3.0, 40.0, lvLater),
        (0.0, 1.7, 40.0, lvCompeting), (0.0, 2.4, 40.0, lvEarlier), (3.0, 6.0, 40.0, lvEarlier),
        # Picks near the noise make no line: the floor is the limit left.
        (1.7, 0.0, 10.0, lvEarlier), (6.0, 0.0, 10.0, lvNoLine)]:
      var d = soundPicks(60)
      for i in 0..<60:
        let side = if i mod 2 == 0: 1.0 else: -1.0
        d.doubt(i, lineMs(i) - 60 + side * early, lineMs(i) + side * late, laterDb = laterDb)
      let before = d
      let label = "scatter " & $early & " against " & $late & " ms at " & $laterDb & " dB"
      let got = d.choose()
      doAssert got.verdict == want, label & ": " & $got.verdict
      if want in {lvCompeting, lvNoLine}:
        doAssert got.chosen == 0 and sameBits(d, before), label & ": nothing may change"
      else:
        doAssert got.chosen == 60, label
        for i in 0..<60:
          let time = if want == lvEarlier: before.earlier[i] else: before.picks[i]
          doAssert d.picks[i].timeMs == time.timeMs, label & ", row " & $i

  block only_doubtful_rows_can_compete:
    var d = soundPicks(60)
    for i in 10..<60: d.mask[i] = false
    for i in 0..<10:
      let onset = lineMs(i) - 100
      d.doubt(i, onset, onset + 6 + 0.03 * 16 * float64(i + 1))
    let before = d
    let got = d.choose()
    doAssert got.verdict == lvEarlier and got.chosen == 10, $got.verdict
    doAssert abs(got.laterLine.model[59] - got.earlierLine.model[59]) > 12,
      "the fitted lines separate beyond the doubtful rows"
    for i in 0..<10:
      doAssert abs(got.laterLine.model[i] - got.earlierLine.model[i]) <= 12,
        "the doubtful rows stay within the cut"
    for i in 10..<60: doAssert sameBits(d, before, i)

  block lines_compete_beyond_the_cut:
    # Onsets `gap` ms before the picks, each with its own gaussian scatter. The cut
    # is max(12 ms, 3 sigma) of the line with the smaller sigma.
    for (gap, early, late, want) in [(11.0, 0.0, 0.0, lvEarlier), (13.0, 0.0, 0.0, lvCompeting),
        (15.0, 5.0, 9.0, lvEarlier), (20.0, 5.0, 9.0, lvCompeting)]:
      var rng = initRand(1)
      var d = soundPicks(60)
      for i in 0..<60:
        d.doubt(i, lineMs(i) - gap + rng.gauss(0, early), lineMs(i) + rng.gauss(0, late))
      let got = d.choose()
      let (a, b) = (got.earlierLine.sigmaMs, got.laterLine.sigmaMs)
      doAssert got.verdict == want, $gap & " ms apart: " & $got.verdict & ", sigma " & $a &
        " and " & $b
      if gap == 20:
        for i in 0..<60:
          doAssert abs(got.laterLine.model[i] - got.earlierLine.model[i]) <= 3 * max(a, b),
            "within the looser line's cut"

  block the_callers_word:
    var d = soundPicks(60)
    for i in 0..<60: d.doubt(i, lineMs(i) - 60, lineMs(i))
    let before = d
    let none = d.choose()
    doAssert none.verdict == lvCompeting and none.chosen == 0 and sameBits(d, before)
    doAssert none.laterLine.used == 60 and none.earlierLine.used == 60 and
      none.laterLine.sigmaMs < 1e-9 and none.earlierLine.sigmaMs < 1e-9 and
      none.earlierLine.model[3] < none.laterLine.model[3] - 59
    for prefer in [plLater, plEarlier]:
      var e = before
      let got = e.choose(prefer = prefer)
      doAssert got.verdict == lvCompeting and got.chosen == 60, $prefer
      for i in 0..<60:
        let (took, left) = if prefer == plEarlier: (before.earlier[i], before.picks[i])
                           else: (before.picks[i], before.earlier[i])
        doAssert e.picks[i].timeMs == took.timeMs and e.earlier[i].timeMs == left.timeMs, $prefer
        doAssert e.picks[i].confidence == 1, $prefer
    # Where the lines do not compete the word changes nothing.
    for (early, late, laterDb) in [(6.0, 0.0, 40.0), (0.0, 2.4, 40.0), (6.0, 0.0, 10.0)]:
      var plain = soundPicks(60)
      for i in 0..<60:
        let side = if i mod 2 == 0: 1.0 else: -1.0
        plain.doubt(i, lineMs(i) - 60 + side * early, lineMs(i) + side * late, laterDb = laterDb)
      let asGiven = plain
      let want = plain.choose()
      for prefer in [plLater, plEarlier]:
        var e = asGiven
        let got = e.choose(prefer = prefer)
        doAssert got.verdict == want.verdict and got.chosen == want.chosen and
          sameBits(e, plain), $prefer & " under " & $want.verdict

  block a_time_without_confidence:
    var d = soundPicks(60)
    for i in 0..<10: d.doubt(i * 6, lineMs(i * 6), lineMs(i * 6) + 60, earlierDb = 5)
    let before = d
    for call in 1..2:
      doAssert d.choose().chosen == 0 and sameBits(d, before),
        "call " & $call & ": a time under lowDb is neither swapped nor counted"

  block no_line_no_choice:
    for n in [1, 9, 10]:
      var d = soundPicks(n)
      for i in 0..<n: d.doubt(i, lineMs(i), lineMs(i) + 60)
      let before = d
      let got = d.choose()
      doAssert got.chosen == 0 and sameBits(d, before), $n & " traces"
      doAssert got.verdict == (if n < MinTrimmedPicks: lvNoLine else: lvCompeting)
      doAssert d.choose(prefer = plEarlier).chosen == (if n < MinTrimmedPicks: 0 else: n)
    var d = soundPicks(40)
    for i in 0..<40: d.doubt(i, lineMs(i), lineMs(i) + 60, earlierDb = 10, laterDb = 10)
    let before = d
    doAssert d.choose().verdict == lvNoLine and sameBits(d, before), "no confident time, no line"

  block rows_left_alone:
    var d = soundPicks(60)
    for i in 0..<60:
      if i mod 2 == 0: d.doubt(i, lineMs(i), lineMs(i) + 60)
      if i mod 3 == 0: d.keys[i].offset = -d.keys[i].offset
    d.mask[10] = false
    d.keys[20].status = tsDead
    d.keys[40].offset = NaN
    let before = d
    doAssert d.choose(failed = @[30]).chosen == 26
    for i in 0..<60:
      if i in [10, 20, 30, 40] or i mod 2 == 1:
        doAssert sameBits(d, before, i), "row " & $i & " must stay as it was"
      else: doAssert d.picks[i].timeMs == lineMs(i), "row " & $i

  block automatic_choice_has_one_cutoff:
    # `TrimFloorMs` on an exact line and on a loose one, whatever the sample
    # interval: 10 ms off is chosen, 14 ms off is not. Under `lvCompeting` with a
    # preference the cut grows with the line's sigma.
    func scattered(i: int): float64 = 2.5 * float64(i * 11 mod 13 - 6)
    for loose in [false, true]:
      for (off, taken) in [(10.0, true), (14.0, false)]:
        var d = soundPicks(60)
        if loose:
          for i in 0..<60: d.picks[i].timeMs += scattered(i)
        d.doubt(29, lineMs(29) - 80, lineMs(29) + off, earlierDb = 10, laterDb = 10)
        let before = d
        let got = d.choose()
        let label = "loose " & $loose & ", " & $off & " ms off"
        doAssert got.verdict == lvEarlier and (got.earlierLine.sigmaMs > 8) == loose,
          label & ": " & $got.verdict & ", sigma " & $got.earlierLine.sigmaMs
        doAssert got.chosen == int(taken), label & ": " & $got.chosen
        if not taken: doAssert sameBits(d, before), label
    var d = soundPicks(60)
    for i in 0..<60:
      if i != 29: d.doubt(i, lineMs(i) - 150 + scattered(i), lineMs(i) + scattered(i))
    d.doubt(29, lineMs(29) - 80, lineMs(29) + 20, laterDb = 10)
    let got = d.choose(prefer = plLater)
    doAssert got.verdict == lvCompeting and got.chosen == 60, $got.verdict & " " & $got.chosen

  block choice_of_unequal_lengths:
    let d = soundPicks(16)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for short in 0..2:
      var (picks, earlier, mask) = (d.picks, d.earlier, d.mask)
      case short
      of 0: picks.setLen(15)
      of 1: earlier.setLen(15)
      else: mask.setLen(15)
      doAssertRaises ValueError:
        discard chooseByLine(meta, picks, earlier, mask, FirstBreakParams())

  block picked_records:
    # Per kind and band-pass: the confident picks and the line at the far trace
    # with the confidence the SNR alone gives, and after the choice.
    const records = 3
    var ws = initWorkspace()
    var pool = newProcessPool(3)
    for kind in laterOn60..earlierOnAll:
      for bandPass in [false, true]:
        if not bandPass or kind in {laterFarHalf, laterBend, earlierOn60}:
          # Use the amplitude-weighted energy ratio to reproduce the later bursts
          # whose picks the line-choice rules are meant to recover.
          let params = if bandPass:
            FirstBreakParams(pickMethod: pmEnergyRatio, lowCutHz: 8, highCutHz: 60)
          else:
            FirstBreakParams(pickMethod: pmEnergyRatio)
          let plan = initFirstBreakPlan(float32, params, 2, int(RecordMs / 2))
          ws.reserve(plan.workspaceSize)
          # The band-pass delays every pick by about 5 ms (qc/firstbreak).
          let near = if bandPass: 9.0 else: 3.0
          var (wrongBefore, wrong, right) = (0, 0, 0)
          for seed in 1..(if bandPass: 1 else: records):
            var (d, samples, truth) = burstRecord(kind, seed)
            let label = $kind & " band-pass " & $bandPass & " record " & $seed
            let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
            plan.pickInto(samples, meta, d.picks, d.earlier, ws)
            var certain = d.picks
            for p in certain.mitems: p.confidence = params.confidence(p.snrDb)
            wrongBefore += shares(certain, truth).wrong
            let old = fitBreakLine(meta, certain, d.mask).trimmed
            let oldError = abs(old.model[^1] - truth[^1])
            if kind < earlierOn30: doAssert old.trusted and oldError > 50, label
            var pooled = d
            if seed == 1:
              pool.pickInto(plan, samples, meta, pooled.picks, pooled.earlier)
            var doubtful = 0
            for i, p in d.picks:
              if p.confidence == 0 and d.earlier[i].col >= 0: inc doubtful
            let before = d
            var got = chooseByLine(meta, d.picks, d.earlier, d.mask, plan.params)
            let competes = kind <= laterBend
            doAssert (got.verdict == lvCompeting) == competes, label & ": " & $got.verdict
            if competes:
              doAssert got.chosen == 0 and sameBits(d, before), label & ": nothing may change"
            let prefer = if competes: plEarlier else: plNone
            if competes:
              got = chooseByLine(meta, d.picks, d.earlier, d.mask, plan.params, prefer)
            let chosen = got.chosen
            doAssert chosen > 0 and chosen <= doubtful, label
            doAssert chooseByLine(meta, pooled.picks, pooled.earlier, d.mask, params,
              prefer).chosen == chosen
            doAssert sameBits(d, pooled), label & ": the pool's picks are chosen alike"
            for i, p in before.picks:
              if p.confidence > 0: doAssert sameBits(d, before, i), label & ": sound row " & $i
            let (trimmed, _) = fitBreakLine(meta, d.picks, d.mask)
            doAssert trimmed.trusted, label
            doAssert abs(trimmed.model[^1] - truth[^1]) < near, label & ": line " &
              $(trimmed.model[^1] - truth[^1]) & " ms off"
            let count = shares(d.picks, truth)
            wrong += count.wrong
            right += count.right
            if kind == laterFarHalf:
              # What reads the picks afterwards has the far half back.
              var (unchosenFit, fit) = (ShotFit(), ShotFit())
              fitShot(meta, before.picks, ShotFitParams(), unchosenFit)
              fitShot(meta, d.picks, ShotFitParams(), fit)
              doAssert unchosenFit.used <= 62 and fit.used >= 118, label
              var times, confidence = newSeq[float64](d.picks.len)
              for i, p in d.picks: (times[i], confidence[i]) = (p.timeMs, p.confidence)
              let verdict = applyRule(times, confidence, trimmed.model, RuleGeometry())
              doAssert verdict.nComparable >= 118 and verdict.nFlagged == 0, label & ": " &
                $verdict.nComparable & " comparable, " & $verdict.nFlagged & " flagged"
          if not bandPass:
            let point = 120 * records div 100 # 1 % of the picks
            let label = $kind & ": " & $wrongBefore & " wrong before, " & $wrong & " after, " &
              $right & " right"
            case kind
            of laterOn60, laterFarHalf, laterOnAll:
              doAssert wrong == 0 and right == 120 * records, label
            of laterBend: doAssert wrong <= 5 * point and right >= 94 * point, label
            of earlierOn30, earlierOn60, earlierOnAll: doAssert wrong <= wrongBefore + point, label
            else: discard

  block lined_up_noise:
    # Noise on one line before the breaks: never more confident wrong picks than
    # the SNR alone gives, without band-pass, at 1, 2 and 4 ms.
    var ws = initWorkspace()
    for dtMs in [1.0, 2.0, 4.0]:
      let plan = initFirstBreakPlan(float32, FirstBreakParams(), dtMs, int(RecordMs / dtMs))
      ws.reserve(plan.workspaceSize)
      for kind in linedOn20..linedSlope60:
        var (wrongBefore, wrong) = (0, 0)
        for seed in 1..3:
          var (d, samples, truth) = burstRecord(kind, seed, dtMs)
          let meta = initChunkMeta(rowsOf(d.keys, d.counts), dtMs)
          plan.pickInto(samples, meta, d.picks, d.earlier, ws)
          var certain = d.picks
          for p in certain.mitems: p.confidence = plan.params.confidence(p.snrDb)
          wrongBefore += shares(certain, truth).wrong
          discard chooseByLine(meta, d.picks, d.earlier, d.mask, plan.params)
          wrong += shares(d.picks, truth).wrong
        doAssert wrong <= wrongBefore, $kind & " at " & $dtMs & " ms: " & $wrongBefore &
          " wrong before, " & $wrong & " after"

  block loose_lines_band_passed_at_1ms:
    # Both lines are loose (38 and 91 ms) and the tighter one is taken. A cutoff
    # that grows with its sigma makes 120 of 120 rows confidently wrong.
    var ws = initWorkspace()
    let plan = initFirstBreakPlan(float32,
      FirstBreakParams(pickMethod: pmEnergyRatio, lowCutHz: 8, highCutHz: 60), 1, int(RecordMs))
    ws.reserve(plan.workspaceSize)
    var (d, samples, truth) = burstRecord(earlierOnAll, 3, 1)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 1)
    plan.pickInto(samples, meta, d.picks, d.earlier, ws)
    var certain = d.picks
    for p in certain.mitems: p.confidence = plan.params.confidence(p.snrDb)
    let got = chooseByLine(meta, d.picks, d.earlier, d.mask, plan.params)
    let (before, after) = (shares(certain, truth).wrong, shares(d.picks, truth).wrong)
    doAssert got.verdict == lvEarlier and got.earlierLine.sigmaMs > 30 and
      got.laterLine.sigmaMs > 60,
      $got.verdict & " " & $got.earlierLine.sigmaMs & " " & $got.laterLine.sigmaMs
    doAssert before < 80 and after < 95, $before & " wrong before, " & $after & " after"

  block no_brackets:
    let empty = fillGaps(times = [])
    doAssert empty.times.len == 0 and empty.filled == 0
    let ends = fillGaps([NaN, Inf, -0.0, -Inf, NaN])
    doAssert ends.filled == 0 and ends.times.len == 5,
      "unbracketed positions still need one output each"
    doAssert sameBits(ends.times[2], -0.0)
    for i in [0, 1, 3, 4]:
      doAssert ends.times[i].isNaN, "unbracketed position " & $i

  block default_distance_limit:
    var times = newSeq[float64](11)
    for t in times.mitems: t = NaN
    times[0] = 10.0
    times[10] = 30.0
    let atLimit = fillGaps(times)
    doAssert atLimit.filled == 1 and atLimit.times[5] == 20.0,
      "both neighbours at the distance limit must count"
    for i in [1, 2, 3, 4, 6, 7, 8, 9]:
      doAssert atLimit.times[i].isNaN
    times[10] = NaN
    times.add 32.0
    let tooFar = fillGaps(times)
    doAssert tooFar.filled == 0, "one neighbour beyond the distance limit must block filling"
    doAssert tooFar.times[5].isNaN and tooFar.times[6].isNaN

  block nearest_positions:
    let times = [10.0, NaN, Inf, 22.0, NaN, 16.0]
    let (values, count) = fillGaps(times, maxGap = 2)
    doAssert count == 3 and values == @[10.0, 14.0, 18.0, 22.0, 19.0, 16.0],
      "only the nearest finite position on each side supplies a value"
    let disabled = fillGaps(times, maxGap = 0)
    doAssert disabled.filled == 0 and disabled.times[1].isNaN

  block negative_gap_limit:
    let maxGap: int = -1
    try:
      discard fillGaps([10.0, NaN, 20.0], maxGap = maxGap)
      doAssert false, "negative maxGap must raise ValueError"
    except ValueError as error:
      doAssert error.msg == "fillGaps maxGap must be at least zero, got -1"

when isMainModule: main()
