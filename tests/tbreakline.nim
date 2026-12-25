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

import std/[assertions, math, random]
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

proc fitFromWorker(meta: ChunkMeta; picks: openArray[FirstBreakPick];
    mask: openArray[bool]): Trimmed {.gcsafe.} =
  result = fitBreakLine(meta, picks, mask).trimmed

proc fitWithValueError(meta: ChunkMeta; picks: openArray[FirstBreakPick];
    mask: openArray[bool]): ShotFit {.raises: [ValueError].} =
  result = fitBreakLine(meta, picks, mask).fit

proc check(meta: ChunkMeta; picks: seq[FirstBreakPick]; mask: seq[bool]; label: string):
    tuple[trimmed: Trimmed; fit: ShotFit] =
  result = fitBreakLine(meta, picks, mask)
  let want = reference(meta, picks, mask)
  let (a, b) = (result.trimmed, want.trimmed)
  doAssert a.trusted == b.trusted and a.used == b.used and a.rounds == b.rounds and a.kept == b.kept,
    label & ": trim selection differs"
  doAssert sameBits(a.model, b.model) and sameBits(a.sigmaMs, b.sigmaMs),
    label & ": trimmed model differs"
  let (f, g) = (result.fit, want.fit)
  doAssert f.model == g.model and f.used == g.used and f.suspect == g.suspect,
    label & ": fit selection differs"
  doAssert sameBits(f.interceptMs, g.interceptMs) and sameBits(f.v1, g.v1) and
    sameBits(f.v2, g.v2) and sameBits(f.crossover, g.crossover), label & ": fit line differs"
  doAssert sameBits(f.asymmetryMs, g.asymmetryMs) and sameBits(f.threshold, g.threshold) and
    sameBits(f.position, g.position) and sameBits(f.modelMs, g.modelMs) and
    sameBits(f.residualMs, g.residualMs) and sameBits(f.localMs, g.localMs) and
    sameBits(f.lagMs, g.lagMs) and sameBits(f.coherence, g.coherence),
    label & ": fit diagnostics differ"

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
        doAssert not tr.trusted and fit.modelMs.len == 0
      else:
        doAssert tr.trusted and fit.v2.isNaN and fit.crossover == Inf
        doAssert abs(fit.v1 - 1500) < 1e-5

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
    for p in d.picks.mitems: p.confidence = 0.25
    let (tr, fit) = check(meta, d.picks, d.mask, "no confident pick")
    doAssert not tr.trusted and tr.used == 0 and fit.modelMs.len == 0
    for p in d.picks.mitems: p.confidence = 1.0
    d.keys[0].offset = NaN
    d.picks[1].timeMs = NaN
    d.mask[2] = false
    d.picks[3].confidence = ConfidentPick
    d.picks[4].confidence = ConfidentPick - 0.01
    let (holes, line) = check(meta, d.picks, d.mask, "missing data and mask")
    doAssert holes.trusted and holes.used == 35
    doAssert line.modelMs[0].isNaN and not line.modelMs[1].isNaN and line.modelMs[5].isNaN
    doAssert holes.kept[3] and not holes.kept[4]
    doAssert not holes.kept[0] and not holes.kept[1] and not holes.kept[2]
    doAssert d.picks[2].confidence == 1.0

  block no_rising_line:
    var d = firstBreakRecord(40)
    let meta = initChunkMeta(rowsOf(d.keys, d.counts), 2)
    for p in d.picks.mitems: p.timeMs = 400 - p.timeMs
    let (down, downFit) = check(meta, d.picks, d.mask, "falling line")
    doAssert not down.trusted and downFit.modelMs.len == 0
    for k in d.keys.mitems: k.offset = 10
    let (equal, equalFit) = check(meta, d.picks, d.mask, "equal offsets")
    doAssert not equal.trusted and equalFit.modelMs.len == 0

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
