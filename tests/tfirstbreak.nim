## First-break picking (qc/firstbreak): STA/LTA, energy ratio and modified
## Coppens on noisy synthetic shots, picks within a tolerance, confidence
## against SNR, the LMO-guided and fixed search windows, the band-pass, a
## window block, no-pick cases and errors; the example SEG-D record
## (skipped when absent); the earlier onset that takes a pick's confidence.
##
## Fail-first (earlier onset), each broken alone, then restored:
## the confidence not set to 0: `a_pick_behind_an_earlier_onset_is_doubtful`
## (confidence 1.0 on the burst), as on the library before the search.
## Searched from the trace's start: `no_earlier_onset_from_outside_the_window`.
## The noise or the signal window of any length: `a_lone_arrival_keeps_its_confidence`
## and `no_earlier_onset_from_outside_the_window`. No energy taken as a noise
## level, or only the noise just before the onset measured:
## `a_lull_and_a_dropout_are_no_noise_level`. Any SNR taken for an onset:
## `a_lone_arrival_keeps_its_confidence`. Coppens' cumulative energy read from the
## trace's start: `a_pick_behind_an_earlier_onset_is_doubtful`. NaN and -Inf
## accepted, or a NaN SNR mapped: `earlier_level_and_confidence`. The length of
## `earlier` not checked, or a row without a pick given the last row's onset:
## `every_form_returns_the_same_earlier_onsets`. Half a noise window enough
## with a band-pass, or a whole one asked without:
## `a_band_passed_onset_needs_a_whole_noise_window`.
## The noise ending at the search window's start (none before it):
## `a_guide_that_is_off_still_offers_the_arrival`. The noise not clamped to
## `min(0, noiseStart)`: `an_onset_on_the_windows_first_columns_is_offered`.
## `c >= 0` not asked: `no_onset_without_a_positive_attribute`. The noise cut
## at the stretch's start instead of refused:
## `no_onset_needs_samples_before_the_first_non_zero_one`. No
## `noiseStart >= -s.lo`: `batched_filter_matches_single_trace`. No `n >= half`:
## an AddressSanitizer error. Only the least noise measured:
## `the_search_changes_nothing_but_the_confidence` (the onsets' sums). Half a
## band-passed noise window: `a_lone_band_passed_arrival_with_an_early_guide_keeps_its_confidence`.
## Searched from 40 samples before the window:
## `a_strong_event_before_the_window_is_no_onset`. An onset's column counted
## without the stretch's first: the zoom-window block.
## Fail-first (method selection): restoring the energy-ratio default loses the
## first arrivals in `the_default_follows_the_guide`. Forcing either method or
## overwriting an explicit method fails the window or named-method checks.

import std/[algorithm, assertions, math, os, random]
import processSEG
import parseSEG
import utils/[allocs, synth]

proc main*() =
  const
    dt = 2.0
    cols = 600
    vel = 2000.0
    t0 = 20.0

  proc onsetMs(offset: float64): float64 = t0 + 1000 * abs(offset) / vel

  proc shot(sigma: float64, seed: int64, offsets = splitSpread(24, 25, 25)): SynthGather[float32] =
    ## A shot whose first break is linear in |offset|, with a later, stronger
    ## reflection-like event, plus white noise.
    result = shotGather[float32](1000, offsets, cols, dt)
    for r in 0 ..< result.len:
      var row = newSeq[float32](cols)
      row.addOnset(dt, onsetMs(result.keys[r].offset), 30)
      row.addRicker(dt, onsetMs(result.keys[r].offset) + 250, 25, amp = 2)
      row.addNoise(sigma, seed + r)
      for j in 0 ..< cols: result.data[r, j] = row[j]

  proc picks(g: SynthGather[float32], params: FirstBreakParams): seq[FirstBreakPick] =
    let meta = initChunkMeta(g.rows, dt)
    let plan = initFirstBreakPlan(float32, params, dt, cols)
    var ws = initWorkspace()
    ws.reserve(plan.workspaceSize)
    result = newSeq[FirstBreakPick](g.len)
    plan.pickInto(g.data, meta, result, ws)

  proc errorsMs(g: SynthGather[float32], p: openArray[FirstBreakPick]): seq[float64] =
    for r in 0 ..< g.len: result.add abs(p[r].timeMs - onsetMs(g.keys[r].offset))

  proc meanOf(x: openArray[float64]): float64 =
    for v in x: result += v
    result /= float64(x.len)

  let guided = FirstBreakParams(guideVelocity: vel, guideT0Ms: t0, beforeMs: 60,
    afterMs: 80)

  func sameBits(a, b: FirstBreakPick): bool =
    # Equal bit for bit, NaNs included.
    template eq(x, y: float64): bool = cast[uint64](x) == cast[uint64](y)
    eq(a.timeMs, b.timeMs) and a.col == b.col and eq(a.snrDb, b.snrDb) and
      eq(a.confidence, b.confidence)

  block the_default_follows_the_guide:
    # A symmetric first arrival with six equally strong later events, separated by lulls.
    const traces = 96
    const samples = 750
    var g = shotGather[float32](0, endOn(traces, 25, 25), samples, dt)
    var truth: array[traces, float64]
    var rng = initRand(5)
    for r, k in g.keys:
      truth[r] = min(k.offset / 1.8, 250 + k.offset / 3.2)
      for j in 0..<samples:
        let tau = dt * float64(j) - truth[r]
        var signal = ricker(tau, 35)
        for event in 1..6:
          signal += ricker(tau - 70 * float64(event) - 3 * float64(r mod 5), 35)
        g.data[r, j] = float32(signal + rng.gauss(0, 0.01))
    let meta = initChunkMeta(g.rows, dt)
    let mer = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: pmEnergyRatio), dt, samples)
    let blind = initFirstBreakPlan(float32, FirstBreakParams(), dt, samples)
    var ws = initWorkspace()
    ws.reserve(max(mer.workspaceSize, blind.workspaceSize))
    var picked, earlier, other = newSeq[FirstBreakPick](traces)
    mer.pickInto(g.data, meta, other, ws)
    blind.pickInto(g.data, meta, picked, earlier, ws)
    var merRight, blindRight = 0
    for r, timeMs in truth:
      if abs(other[r].timeMs - timeMs) <= 20: inc merRight
      if abs(picked[r].timeMs - timeMs) <= 20: inc blindRight
    doAssert 100 * merRight div traces == 9, "energy ratio: " & $merRight & " / 96 right"
    doAssert 100 * blindRight >= 90 * traces, "unguided default: " & $blindRight & " / 96 right"

    var pool = newProcessPool(2)
    var expected, expectedEarlier, pooledEarlier = newSeq[FirstBreakPick](traces)
    for (options, methodUsed) in [(FirstBreakParams(), pmStaLta),
        (FirstBreakParams(searchStartMs: 50, searchEndMs: 1450), pmStaLta),
        (guided, pmEnergyRatio)]:
      let plan = initFirstBreakPlan(float32, options, dt, samples)
      doAssert plan.params.pickMethod == methodUsed, "resolved method: " & $options
      var named = options
      named.pickMethod = methodUsed
      let explicitPlan = initFirstBreakPlan(float32, named, dt, samples)
      ws.reserve(plan.workspaceSize)
      plan.pickInto(g.data, meta, picked, earlier, ws)
      explicitPlan.pickInto(g.data, meta, expected, expectedEarlier, ws)
      pool.pickInto(plan, g.data, meta, other, pooledEarlier)
      for r in 0..<traces:
        doAssert sameBits(picked[r], expected[r]) and sameBits(earlier[r], expectedEarlier[r])
        doAssert sameBits(picked[r], other[r]) and sameBits(earlier[r], pooledEarlier[r])
      plan.pickInto(g.data, meta, other, ws)
      for r in 0..<traces: doAssert sameBits(picked[r], other[r])
      for m in pmStaLta..pmCoppens:
        named.pickMethod = m
        let explicitMethod = initFirstBreakPlan(float32, named, dt, samples)
        doAssert explicitMethod.params.pickMethod == m, "named method overridden: " & $named

  block picks_within_a_tolerance:
    # High SNR: every method picks every trace within 2 samples, confidently.
    var g = shot(0.02, 1)
    # STA/LTA and the energy ratio pick the energy arrival, a consistent
    # fraction of a period after the onset: the bias is bounded and the
    # spread small.
    for m in pmStaLta..pmCoppens:
      var p = guided
      p.pickMethod = m
      let ps = picks(g, p)
      var lag: seq[float64]
      for r in 0 ..< g.len: lag.add ps[r].timeMs - onsetMs(g.keys[r].offset)
      let bias = meanOf(lag)
      var spread = 0.0
      for x in lag: spread = max(spread, abs(x - bias))
      let tol = if m == pmCoppens: 2 * dt else: 5 * dt
      doAssert abs(bias) + spread <= tol, $m & ": " & $lag
      doAssert spread <= 1.5 * dt, $m & ": " & $lag
      for q in ps: doAssert q.confidence > 0.9 and q.snrDb > 20, $m & ": " & $q
    # Unguided (the whole trace): Coppens' cumulative energy favours the
    # first arrival, though the later event is twice as strong (the energy
    # ratio, weighted by |x|, takes the stronger event: guide it).
    let e = errorsMs(g, picks(g, FirstBreakParams(pickMethod: pmCoppens)))
    doAssert max(e) <= 2 * dt, $max(e)
    # Noisier (SNR about 10 dB over the first break's peak), over 3 noise
    # draws: 85 % of the picks within 3 samples of the method's bias (which a
    # filter's delay adds to), with a 60 Hz minimum-phase high cut, which
    # helps every method. The energy ratio needs the longer window.
    for m in pmStaLta..pmCoppens:
      var counts: array[2, int]
      for f, hc in [60.0, Inf]:
        var bp = guided
        bp.pickMethod = m
        bp.highCutHz = hc
        bp.windowMs = if m == pmEnergyRatio: 40 else: 20
        for seed in [2'i64, 20, 200]:
          let n = shot(0.3, seed)
          let ps = picks(n, bp)
          var lag: seq[float64]
          for r in 0 ..< n.len: lag.add ps[r].timeMs - onsetMs(n.keys[r].offset)
          let med = sorted(lag)[lag.len div 2]
          doAssert abs(med) <= 8 * dt, $m & ": " & $lag
          var good = 0
          for x in lag:
            if abs(x - med) <= 3 * dt: inc good
          if hc < Inf: doAssert good >= lag.len * 85 div 100, $m & ": " & $lag
          counts[f] += good
      doAssert counts[0] > counts[1], $m & ": " & $counts

  block confidence_against_snr:
    # Mean confidence falls with the SNR; noise alone is not confident.
    var last = 2.0
    for sigma in [0.02, 0.3, 1.0]:
      let c = meanOf(block:
        var cs: seq[float64]
        for q in picks(shot(sigma, 10), guided): cs.add q.confidence
        cs)
      doAssert c < last, $sigma & ": " & $c
      last = c
    var noise = shotGather[float32](1000, splitSpread(24, 25, 25), cols, dt)
    for r in 0 ..< noise.len:
      var row = newSeq[float32](cols)
      row.addNoise(1.0, 100 + r)
      for j in 0 ..< cols: noise.data[r, j] = row[j]
    for m in pmStaLta..pmCoppens:
      var p = guided
      p.pickMethod = m
      var cs: seq[float64]
      for q in picks(noise, p):
        cs.add q.confidence
        doAssert q.snrDb.isNaN or abs(q.snrDb) < 8, $q
      doAssert meanOf(cs) < 0.1, $m & ": " & $meanOf(cs)
    doAssert last < 0.5 # sigma 1: the break is buried

  block guided_and_fixed_windows:
    # A burst before the first break is picked without a guide, avoided with
    # one. The burst comes a window after the trace's start (Coppens picks
    # nothing before that) and the nearest first break 100 ms later.
    var g = shot(0.02, 3, splitSpread(24, 25, 200))
    for r in 0 ..< g.len:
      var row = newSeq[float32](cols)
      row.addOnset(dt, 24, 40, amp = 3, decayMs = 5)
      for j in 0 ..< cols: g.data[r, j] += row[j]
    let free = picks(g, FirstBreakParams(pickMethod: pmCoppens))
    var early = 0
    for r in 0 ..< g.len:
      if free[r].timeMs < 32: inc early
    doAssert early > g.len div 2
    doAssert max(errorsMs(g, picks(g, guided))) <= 2 * dt
    # A fixed window that starts after the burst works too.
    doAssert max(errorsMs(g, picks(g, FirstBreakParams(pickMethod: pmCoppens,
      searchStartMs: 60)))) <= 2 * dt
    # A window after every first break picks inside it.
    for q in picks(g, FirstBreakParams(searchStartMs: 600, searchEndMs: 700)):
      doAssert q.timeMs >= 600 and q.timeMs <= 700

  block no_picks:
    var g = shot(0.02, 4)
    g.keys[0].status = tsDead
    g.keys[1].offset = NaN
    for j in 0 ..< cols: g.data[2, j] = 0
    g.keys[3].t0Ms = NaN
    let ps = picks(g, guided)
    for r in 0..3:
      doAssert ps[r].timeMs.isNaN and ps[r].col == -1 and ps[r].confidence == 0, $r
    # Unguided, a NaN offset is not needed; a NaN t0 gives a column, no time.
    let pf = picks(g, FirstBreakParams(pickMethod: pmCoppens))
    doAssert not pf[1].timeMs.isNaN and pf[2].timeMs.isNaN
    doAssert pf[3].timeMs.isNaN and abs(float64(pf[3].col) * dt - onsetMs(g.keys[3].offset)) <= 2 * dt
    # The same in a window (firstSample 10): the column is the block's.
    let w = g.window(10, 400)
    let wmeta = initChunkMeta(w.rows, dt, firstSample = w.firstSample)
    let wplan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: pmCoppens), dt, cols)
    var wws = initWorkspace()
    wws.reserve(wplan.workspaceSize)
    var wp = newSeq[FirstBreakPick](w.len)
    wplan.pickInto(w.data, wmeta, wp, wws)
    doAssert wp[3].timeMs.isNaN and wp[3].col == pf[3].col - 10
    # A search window outside the trace.
    for q in picks(shot(0.02, 5), FirstBreakParams(searchStartMs: 5000)):
      doAssert q.timeMs.isNaN

  block window_block_and_single_trace:
    # A window of the gather (firstSample 10, a shorter live length) picks the
    # same times; the single-trace form agrees with the block form.
    var g = shot(0.02, 6)
    let full = picks(g, guided)
    let w = g.window(10, 400)
    let meta = initChunkMeta(w.rows, dt, firstSample = w.firstSample)
    let plan = initFirstBreakPlan(float32, guided, dt, cols)
    var ws = initWorkspace()
    ws.reserve(plan.workspaceSize)
    var ps = newSeq[FirstBreakPick](w.len)
    let before = w.data.clone()
    plan.pickInto(w.data, meta, ps, ws)
    doAssert w.data == before # the samples are not changed
    for r in 0 ..< g.len:
      doAssert abs(ps[r].timeMs - full[r].timeMs) <= dt
      doAssert float64(ps[r].col) == (ps[r].timeMs - 10 * dt) / dt
    var row = newSeq[float32](cols)
    for j in 0 ..< cols: row[j] = g.data[5, j]
    let one = plan.pick(row, ws, g.keys[5].offset, 0.0)
    doAssert one == full[5]
    # No allocation once the workspace is reserved.
    doAssert allocsIn(plan.pickInto(w.data, meta, ps, ws)) == 0

  block errors:
    doAssertRaises(ValueError): discard initFirstBreakPlan(float32, FirstBreakParams(), 0, cols)
    doAssertRaises(ValueError): discard initFirstBreakPlan(float32, FirstBreakParams(), dt, 0)
    doAssertRaises(ValueError):
      discard initFirstBreakPlan(float32, FirstBreakParams(windowMs: 0), dt, cols)
    doAssertRaises(ValueError):
      discard initFirstBreakPlan(float32, FirstBreakParams(ltaMs: 10), dt, cols)
    doAssertRaises(ValueError):
      discard initFirstBreakPlan(float32, FirstBreakParams(lowDb: 20, highDb: 20), dt, cols)
    doAssertRaises(ValueError):
      discard initFirstBreakPlan(float32, FirstBreakParams(searchStartMs: 100,
        searchEndMs: 50), dt, cols)
    doAssertRaises(ValueError):
      discard initFirstBreakPlan(float32, FirstBreakParams(guideVelocity: -1), dt, cols)
    doAssertRaises(ValueError):
      discard initFirstBreakPlan(float32, FirstBreakParams(stabilization: NaN), dt, cols)
    doAssertRaises(ValueError):
      discard initFirstBreakPlan(float32, FirstBreakParams(lowCutHz: 5, highCutHz: 300), dt,
        cols) # beyond Nyquist
    doAssertRaises(ValueError):
      discard initFirstBreakPlan(float32, FirstBreakParams(lowCutHz: 60, highCutHz: 10), dt, cols)
    doAssertRaises(ValueError):
      discard initFirstBreakPlan(float32, FirstBreakParams(lowCutHz: 5, slopeDbPerOctave: 10),
        dt, cols)
    var g = shot(0.02, 7)
    let meta = initChunkMeta(g.rows, dt)
    let plan = initFirstBreakPlan(float32, guided, dt, cols - 1)
    var ws = initWorkspace()
    ws.reserve(plan.workspaceSize)
    var ps = newSeq[FirstBreakPick](g.len)
    doAssertRaises(ValueError): plan.pickInto(g.data, meta, ps, ws) # too many columns
    let plan4 = initFirstBreakPlan(float32, guided, 4, cols)
    doAssertRaises(ValueError): plan4.pickInto(g.data, meta, ps, ws) # other interval
    # The interval is the plan's within rounding (a relative 1e-9, as the
    # filters and the correlation take it): 2 ms from a header's 2000 µs and
    # 2 ms computed are one interval.
    let plan2 = initFirstBreakPlan(float32, guided, dt, cols)
    ws.reserve(plan2.workspaceSize)
    var near = newSeq[FirstBreakPick](g.len)
    plan2.pickInto(g.data, initChunkMeta(g.rows, dt * (1 + 1e-12)), near, ws)
    doAssert near[5].col >= 0
    doAssertRaises(ValueError):
      plan2.pickInto(g.data, initChunkMeta(g.rows, dt * (1 + 1e-6)), near, ws)
    var short = newSeq[FirstBreakPick](1)
    doAssertRaises(ValueError): plan2.pickInto(g.data, meta, short, ws)

  block float64_traces:
    # float64 samples (the trace copy and the energy arrays share the float64
    # scratch) pick as float32 ones, with a filter.
    var g = shot(0.02, 8)
    var p = guided
    p.highCutHz = 60
    let p32 = picks(g, p)
    var d = newTensor[float64](g.len, cols)
    for r in 0 ..< g.len:
      for j in 0 ..< cols: d[r, j] = float64(g.data[r, j])
    let meta = initChunkMeta(g.rows, dt)
    let plan = initFirstBreakPlan(float64, p, dt, cols)
    var ws = initWorkspace()
    ws.reserve(plan.workspaceSize)
    var p64 = newSeq[FirstBreakPick](g.len)
    plan.pickInto(d, meta, p64, ws)
    for r in 0 ..< g.len:
      doAssert p64[r].timeMs == p32[r].timeMs
      doAssert abs(p64[r].snrDb - p32[r].snrDb) < 1e-3

  block batched_filter_matches_single_trace:
    # pickInto band-passes fftLanes rows at a time (the IIR filter's lanes);
    # `pick` filters one trace. Same picks, across lane groups, with short,
    # dead and failed rows (they shift which lane a row lands in).
    var g = shot(0.3, 7, splitSpread(30, 25, 25))
    g.setLive(3, 200)
    g.setLive(11, 1)
    g.keys[9].status = tsDead
    let failed = @[17]
    let meta = initChunkMeta(g.rows, dt, failed = failed)
    for m in pmStaLta..pmCoppens:
      var p = guided
      p.pickMethod = m
      p.lowCutHz = 8
      p.highCutHz = 70
      let plan = initFirstBreakPlan(float32, p, dt, cols)
      var ws = initWorkspace()
      ws.reserve(plan.workspaceSize)
      var got = newSeq[FirstBreakPick](g.len)
      plan.pickInto(g.data, meta, got, ws)
      for r in 0 ..< g.len:
        if not meta.isLive(r):
          doAssert got[r].col == -1
          continue
        var x = newSeq[float32](g.liveCols(r))
        for j in 0 ..< x.len: x[j] = g.data[r, j]
        let want = plan.pick(x, ws, g.keys[r].offset, g.keys[r].t0Ms)
        doAssert got[r].col == want.col,
          $m & " row " & $r & ": " & $got[r] & " vs " & $want
        doAssert abs(got[r].confidence - want.confidence) < 1e-4

  block filtered_batch_allocates_nothing_and_infinite_t0:
    # The batched band-pass of pickInto works in the reserved workspace.
    var g = shot(0.1, 3)
    let meta = initChunkMeta(g.rows, dt)
    var p = guided
    p.lowCutHz = 8
    p.highCutHz = 70
    let plan = initFirstBreakPlan(float32, p, dt, cols)
    var ws = initWorkspace()
    ws.reserve(plan.workspaceSize)
    var picks = newSeq[FirstBreakPick](g.len)
    plan.pickInto(g.data, meta, picks, ws) # warm
    doAssert allocsIn(plan.pickInto(g.data, meta, picks, ws)) == 0
    # An infinite t0 is no time axis (as NaN): no time window can apply, so a
    # guided pick is none, and an open window gives a column without a time.
    var x = newSeq[float32](cols)
    for j in 0 ..< cols: x[j] = g.data[4, j]
    for t0 in [Inf, -Inf]:
      doAssert plan.pick(x, ws, g.keys[4].offset, t0).col == -1
      let open = initFirstBreakPlan(float32, FirstBreakParams(), dt, cols)
      ws.reserve(open.workspaceSize)
      let q = open.pick(x, ws, NaN, t0)
      doAssert q.col >= 0 and q.timeMs.isNaN, $q

  const shotFile = currentSourcePath().parentDir.parentDir / "exampleFiles" /
    "00000151_12900_11300.sgd"

  block coppens_does_not_pick_its_own_warm_up:
    # Unguided, in noise a tenth of the onset: over the first window the
    # ratio's numerator is cut by the trace's start and rises from 0 with it,
    # which is no arrival.
    const rows = 200
    let w = int(FirstBreakParams().windowMs / dt)
    var g = shotGather[float32](0, endOn(rows, 25, 25), cols, dt)
    for r in 0 ..< rows:
      var row = newSeq[float32](cols)
      row.addOnset(dt, 300 + 0.37 * float64(r), 30)
      row.addNoise(0.1, 700 + r)
      for j in 0 ..< cols: g.data[r, j] = row[j]
    var good = 0
    for r, q in picks(g, FirstBreakParams(pickMethod: pmCoppens)):
      doAssert q.col >= w, "row " & $r & ": " & $q
      if abs(q.timeMs - (300 + 0.37 * float64(r))) <= 3 * dt: inc good
    doAssert good >= rows * 95 div 100, $good

  block coppens_on_the_example_record:
    if not fileExists(shotFile):
      echo "  skipped: the example SEG-D record is not present"
    else:
      var f = openSeismic(shotFile, keys = true)
      defer: f.close()
      let data = f.readTraces(0 ..< f.len, float32)
      let meta = chunkMeta(f, 0 ..< f.len)
      let plan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: pmCoppens),
        meta.dtMs, data.shape[1])
      var ws = initWorkspace()
      ws.reserve(plan.workspaceSize)
      var ps = newSeq[FirstBreakPick](meta.len)
      plan.pickInto(data, meta, ps, ws)
      let w = int(FirstBreakParams().windowMs / meta.dtMs)
      var early, picked = 0
      for q in ps:
        if q.col >= 0:
          inc picked
          if q.col < w: inc early
      echo "  example record: ", picked, " Coppens picks, ", early, " in the first window (",
        w, " samples)"
      doAssert picked > 3900 and early == 0 # 3210 of 3954 picked the warm-up

  block zeros_before_the_data_are_not_noise:
    # 100 zero samples (a recording delay, a padded start), then noise and
    # an onset at 400 ms: the step from zeros to noise is no first break, and
    # zeros are no noise to measure a confidence against.
    const rows = 100
    const edge = 100
    var g = shotGather[float32](0, endOn(rows, 25, 25), cols, dt)
    for r in 0 ..< rows:
      var row = newSeq[float32](cols)
      row.addOnset(dt, 400, 30)
      row.addNoise(0.02, 900 + r)
      for j in edge ..< cols: g.data[r, j] = row[j]
    for m in pmStaLta..pmCoppens:
      for hc in [Inf, 60.0]:
        let ps = picks(g, FirstBreakParams(pickMethod: m, highCutHz: hc))
        var atOnset = 0
        for r, q in ps:
          doAssert q.col < 0 or abs(q.col - edge) > 4 or q.confidence == 0,
            $m & " row " & $r & ": " & $q
          if abs(q.timeMs - 400) <= 8 * dt: inc atOnset
        doAssert atOnset >= rows * 95 div 100, $m & " " & $hc & ": " & $atOnset
      # A search window on the edge alone finds nothing to pick.
      for q in picks(g, FirstBreakParams(pickMethod: m, searchStartMs: 196, searchEndMs: 204)):
        doAssert q.col == -1 and q.confidence == 0, $m & ": " & $q
    # Zeros inside the trace (a dropout): the pick on their end has no noise
    # power before it, so no SNR and no confidence.
    var d = shotGather[float32](0, endOn(4, 25, 25), cols, dt)
    for r in 0 ..< d.len:
      var row = newSeq[float32](cols)
      row.addNoise(0.02, 950 + r)
      for j in 0 ..< cols:
        if j notin 60 ..< 200: d.data[r, j] = row[j]
    for q in picks(d, FirstBreakParams(pickMethod: pmEnergyRatio, searchStartMs: 380,
        searchEndMs: 420)):
      doAssert q.col == 200 and q.snrDb.isNaN and q.confidence == 0, $q

  block a_windowed_pick_reads_only_its_stretch:
    # With a search window, STA/LTA and the energy ratio read (and band-pass)
    # the window and what its picks depend on, no more: a burst a hundred
    # times the data, from the first sample they do not need, changes
    # nothing, bit for bit. (Read to its end, the trace would give another
    # stabilization and so another SNR.)
    var g = shot(0.1, 11)
    var loud = g.clone
    for r in 0 ..< g.len:
      # The window ends 80 ms after the guide; a pick on its last column reads
      # the longer of windowMs (20) and snrWindowMs (40) from there on.
      let first = int(ceil((onsetMs(g.keys[r].offset) + 80 + 40) / dt)) + 1
      var burst = newSeq[float32](cols)
      burst.addNoise(50, 300 + r)
      for j in first ..< cols: loud.data[r, j] += burst[j]
    for m in [pmStaLta, pmEnergyRatio]:
      for (lc, hc) in [(0.0, Inf), (8.0, 70.0)]:
        var p = guided
        p.pickMethod = m
        p.lowCutHz = lc
        p.highCutHz = hc
        doAssert picks(loud, p) == picks(g, p), $m & " " & $lc

  func same(a, b: FirstBreakPick): bool =
    # Equal picks, a NaN equal to a NaN.
    template eq(x, y: float64): bool = x == y or (x.isNaN and y.isNaN)
    eq(a.timeMs, b.timeMs) and a.col == b.col and eq(a.snrDb, b.snrDb) and
      a.confidence == b.confidence

  block a_zoom_window_with_the_required_margin_picks_the_same:
    # The first breaks come 500 ms and more into the traces. A window of the
    # block that holds requiredMargin samples on each side of every row's
    # search window picks as the whole traces do, bit for bit.
    var g = shot(0.1, 12, splitSpread(12, 25, 1000))
    let meta = initChunkMeta(g.rows, dt)
    for m in [pmStaLta, pmEnergyRatio]:
      for (lc, hc) in [(0.0, Inf), (8.0, 70.0)]:
        var p = guided
        p.pickMethod = m
        p.lowCutHz = lc
        p.highCutHz = hc
        let plan = initFirstBreakPlan(float32, p, dt, cols)
        let margin = plan.requiredMargin
        var ws = initWorkspace()
        ws.reserve(plan.workspaceSize)
        var full = newSeq[FirstBreakPick](g.len)
        plan.pickInto(g.data, meta, full, ws)
        # The search windows: 60 ms before the nearest break to 80 ms after
        # the farthest.
        let shown = int(floor((onsetMs(1000) - 60) / dt)) .. int(ceil((onsetMs(1275) + 80) / dt))
        let zoom = decodeWindow(shown, margin, cols)
        doAssert zoom.a > 0 and zoom.b < cols - 1, $m & " " & $lc & ": " & $zoom
        let w = g.window(zoom.a, zoom.len)
        let wmeta = initChunkMeta(w.rows, dt, firstSample = w.firstSample)
        var got = newSeq[FirstBreakPick](w.len)
        plan.pickInto(w.data, wmeta, got, ws)
        for r in 0 ..< g.len:
          doAssert full[r].col >= 0
          var want = full[r]
          want.col -= zoom.a
          doAssert same(got[r], want), $m & " " & $lc & " row " & $r & ": " & $got[r] &
            " vs " & $want
        # With a burst 60 ms behind every break, and the onsets before it.
        var loud = shot(0.03, 12, splitSpread(12, 25, 1000))
        for r in 0 ..< loud.len:
          var row = newSeq[float32](cols)
          row.addOnset(dt, onsetMs(loud.keys[r].offset) + 60, 30, amp = 20)
          for j in 0 ..< cols: loud.data[r, j] = loud.data[r, j] + row[j]
        var earlier = newSeq[FirstBreakPick](loud.len)
        plan.pickInto(loud.data, meta, full, earlier, ws)
        let lw = loud.window(zoom.a, zoom.len)
        var gotEarlier = newSeq[FirstBreakPick](lw.len)
        plan.pickInto(lw.data, wmeta, got, gotEarlier, ws)
        var offered = 0
        for r in 0 ..< loud.len:
          var (want, wantEarlier) = (full[r], earlier[r])
          want.col -= zoom.a
          if wantEarlier.col >= 0:
            inc offered
            wantEarlier.col -= zoom.a
          doAssert same(got[r], want) and sameBits(gotEarlier[r], wantEarlier),
            $m & " " & $lc & " row " & $r & ": " & $gotEarlier[r] & " vs " & $wantEarlier
        doAssert offered > 0, $m & " " & $lc
    # A plan that reads whole traces says so.
    for p in [FirstBreakParams(), FirstBreakParams(pickMethod: pmCoppens, guideVelocity: vel)]:
      doAssert initFirstBreakPlan(float32, p, dt, cols).requiredMargin == cols

  block the_pool_picks_the_same:
    # Rows of uneven cost and state, more rows than one run of a worker.
    var g = shot(0.3, 13, splitSpread(150, 5, 25))
    g.setLive(3, 200)
    g.setLive(11, 1)
    g.keys[9].status = tsDead
    g.keys[40].offset = NaN
    let failed = @[17, 130]
    let meta = initChunkMeta(g.rows, dt, failed = failed)
    for m in pmStaLta..pmCoppens:
      for (lc, hc) in [(0.0, Inf), (8.0, 70.0)]:
        var p = guided
        p.pickMethod = m
        p.lowCutHz = lc
        p.highCutHz = hc
        let plan = initFirstBreakPlan(float32, p, dt, cols)
        var ws = initWorkspace()
        ws.reserve(plan.workspaceSize)
        var want = newSeq[FirstBreakPick](g.len)
        plan.pickInto(g.data, meta, want, ws)
        for workers in [1, 3, 8]:
          var pool = newProcessPool(workers)
          var got = newSeq[FirstBreakPick](g.len)
          pool.pickInto(plan, g.data, meta, got)
          for r in 0 ..< g.len:
            doAssert same(got[r], want[r]), $m & " " & $workers & " workers, row " & $r
          pool.pickInto(plan, g.data, meta, got) # the workspaces are reserved now
          doAssert allocsIn(pool.pickInto(plan, g.data, meta, got)) == 0
    var pool = newProcessPool(2)
    let plan = initFirstBreakPlan(float32, guided, dt, cols)
    var short = newSeq[FirstBreakPick](1)
    doAssertRaises(ValueError): pool.pickInto(plan, g.data, meta, short)

  proc windowed(m: PickMethod, window: int, bandPass: bool): FirstBreakParams =
    # No search window (0), a fixed one (1), one guided at offset 800 (2).
    result = FirstBreakParams(pickMethod: m)
    case window
    of 0: discard
    of 1: (result.searchStartMs, result.searchEndMs) = (300.0, 600.0)
    else: result.guideVelocity = vel # 350 .. 500 ms
    if bandPass: (result.lowCutHz, result.highCutHz) = (8.0, 60.0)

  proc twoArrivals(seed: int64, burst: float64, noise = 0.05, burstMs = 460.0): seq[float32] =
    # An arrival of amplitude 1 at 400 ms and a burst after it.
    result = newSeq[float32](1000)
    result.addOnset(dt, 400, 30)
    if burst > 0: result.addOnset(dt, burstMs, 30, amp = burst)
    result.addNoise(noise, seed)

  block a_pick_behind_an_earlier_onset_is_doubtful:
    # The burst takes the pick, which was certain (confidence 1.00). Now it is
    # doubtful, and the arrival's own pick is returned beside it.
    var ws = initWorkspace()
    for m in pmStaLta..pmCoppens:
      for window in 0 .. 2:
        for bandPass in [false, true]:
          let plan = initFirstBreakPlan(float32, windowed(m, window, bandPass), dt, 1000)
          ws.reserve(plan.workspaceSize)
          # A whole trace is detrended before its band-pass: a burst of 100
          # and more tilts it enough to hide the arrival.
          let loud = if not bandPass: 5000.0 elif window == 0: 50.0 else: 200.0
          for burst in [20.0, loud]:
            for seed in 1'i64 .. 8:
              let at = $m & " window " & $window & " band-pass " & $bandPass & " burst " &
                $burst & " seed " & $seed & ": "
              let own = plan.pick(twoArrivals(seed, 0), ws, 800)
              var earlier: FirstBreakPick
              let p = plan.pick(twoArrivals(seed, burst), earlier, ws, 800)
              doAssert p.timeMs > 430 and p.snrDb > 20, at & $p
              doAssert p.confidence == 0, at & $p
              doAssert earlier.col >= 0 and abs(earlier.col - own.col) <= 2, at & $earlier &
                " vs " & $own
              doAssert earlier.timeMs == float64(earlier.col) * dt
              doAssert earlier.confidence == plan.params.confidence(earlier.snrDb)

  block a_lone_arrival_keeps_its_confidence:
    var ws = initWorkspace()
    for m in pmStaLta..pmCoppens:
      for window in 0 .. 2:
        let plan = initFirstBreakPlan(float32, windowed(m, window, false), dt, 1000)
        ws.reserve(plan.workspaceSize)
        for seed in 1'i64 .. 40:
          var earlier: FirstBreakPick
          let p = plan.pick(twoArrivals(seed, 0, noise = 0.03), earlier, ws, 800)
          doAssert earlier.col == -1 and p.confidence > 0.9,
            $m & " window " & $window & " seed " & $seed & ": " & $p & " " & $earlier

  # Traces of whole numbers (exact energies), 60 per cell: noise of three
  # levels, an arrival at column 200 and none or a stronger one at 230.
  proc seededTrace(seed, noise, late: int): seq[float64] =
    result = newSeq[float64](500)
    var state = uint32(seed) * 2654435761'u32 + 12345'u32
    for j in 0 ..< result.len:
      state = state * 1664525'u32 + 1013904223'u32
      result[j] = float64(int(state shr 16) mod (2 * noise + 1) - noise)
      for (at, amp) in [(200, 200), (230, late)]:
        let k = j - at
        if k >= 0 and k < 60:
          result[j] += float64((if k div 8 mod 2 == 0: amp else: -amp) div (1 + k div 8))

  # Per picker, window and band-pass, from the library before `earlierDb`:
  # the sums of column, SNR and confidence, each times the trace's number.
  const before: array[18, tuple[col: int, snrDb, confidence: float64]] = [
    (383859, 45035.964445723, 1596.968245726),
    (365707, 52523.027401564, 1695.948421472),
    (383859, 44991.337581424, 1596.967833320),
    (383368, 51896.296572129, 1682.214524222),
    (383859, 44957.317786548, 1596.967485943),
    (383368, 51859.509991752, 1682.219708989),
    (394650, 43460.505507018, 1525.457736084),
    (398547, 45758.460763632, 1535.739280730),
    (394650, 43455.108681796, 1525.457328690),
    (398547, 45752.161924919, 1535.763354627),
    (394650, 43450.064405458, 1525.456937854),
    (398547, 45708.963973801, 1535.507886376),
    (398307, 40967.323661079, 1499.448335379),
    (375628, 41922.931148485, 1466.745738779),
    (398307, 40967.323661079, 1499.448335379),
    (401260, 42510.285452998, 1508.699617673),
    (398307, 40967.323661079, 1499.448335379),
    (401260, 42510.285452998, 1508.699617673)]

  # The same sums over the onsets that library returned.
  const oldOnsets: array[18, tuple[col: int, snrDb, confidence: float64]] = [
    (85116, 6474.424789195, 264.646172808),
    (51732, 4863.659176385, 214.681371157),
    (84495, 6443.886924239, 263.978463405),
    (61273, 6748.680855376, 259.651791705),
    (84376, 6540.307715620, 269.448336719),
    (60967, 7141.110221737, 272.656240735),
    (169931, 16492.321616170, 620.576923347),
    (192744, 19669.564092011, 820.464064458),
    (180131, 17065.998198187, 640.931918506),
    (192744, 23030.426692297, 829.339028606),
    (180131, 17261.525761096, 651.529986290),
    (184032, 22906.357092240, 821.378472983),
    (194406, 21106.053983488, 752.760267130),
    (206531, 22783.851996670, 889.354510176),
    (204561, 21721.149817283, 772.526542663),
    (206934, 27458.583190407, 915.982242396),
    (204531, 21938.088417696, 781.157897766),
    (206862, 28958.638863296, 942.127499698)]

  block the_search_changes_nothing_but_the_confidence:
    var cell, doubtful = 0
    var ws = initWorkspace()
    for m in pmStaLta..pmCoppens:
      for window in 0 .. 2:
        for bandPass in [false, true]:
          var p = windowed(m, window, bandPass)
          let on = initFirstBreakPlan(float64, p, dt, 500)
          p.earlierDb = Inf
          let off = initFirstBreakPlan(float64, p, dt, 500)
          ws.reserve(on.workspaceSize)
          let at = $m & " window " & $window & " band-pass " & $bandPass & ": "
          var sums, onsets: typeof(before[0])
          # The column the search starts on, and the noise the whole of which
          # lay after it on every onset of that library.
          let start = [0, 150, 175][window]
          let gap = int(round(p.windowMs / dt)) div 2
          let quiet = int(round(p.snrWindowMs / dt)) div (if bandPass: 1 else: 2)
          for i in 1 .. 60:
            let x = seededTrace(i, [4, 20, 70][(i - 1) mod 3], [0, 400, 4000, 1000][(i - 1) mod 4])
            var earlier: FirstBreakPick
            let was = off.pick(x, earlier, ws, 800)
            doAssert earlier.col == -1, at & $earlier # Inf looks for nothing
            doAssert sameBits(was, off.pick(x, ws, 800))
            sums.col += i * was.col
            if not was.snrDb.isNaN: sums.snrDb += float64(i) * was.snrDb
            sums.confidence += float64(i) * was.confidence
            var now = on.pick(x, earlier, ws, 800)
            doAssert sameBits(now, on.pick(x, ws, 800))
            if earlier.col >= 0:
              if earlier.col - start - gap >= quiet:
                onsets.col += i * earlier.col
                onsets.snrDb += float64(i) * earlier.snrDb
                onsets.confidence += float64(i) * earlier.confidence
              inc doubtful
              doAssert earlier.snrDb >= 10 and earlier.col <= now.col - 10, at & $earlier
              doAssert now.confidence == 0, at & $now
              now.confidence = p.confidence(now.snrDb)
            doAssert sameBits(now, was), at & $now & " vs " & $was
          # Only the columns are exact. The sums hold to 1e-6, not to the bit
          # (their last bits depend on the compiler's rounding, so no hash): a
          # change in an SNR's last bits passes.
          let want = before[cell]
          doAssert sums.col == want.col, at & $sums
          doAssert abs(sums.snrDb - want.snrDb) < 1e-6, at & $sums
          doAssert abs(sums.confidence - want.confidence) < 1e-6, at & $sums
          # Every onset whose noise lies wholly on the searched samples, which
          # are all that library offered, is the one it offered.
          let old = oldOnsets[cell]
          doAssert onsets.col == old.col, at & $onsets
          doAssert abs(onsets.snrDb - old.snrDb) < 1e-6, at & $onsets
          doAssert abs(onsets.confidence - old.confidence) < 1e-6, at & $onsets
          inc cell
    doAssert doubtful > 200, $doubtful

  block a_band_passed_onset_needs_a_whole_noise_window:
    # Half a window of band-passed noise is one or two independent values, so
    # at the start of the search noise read as an onset (24, 6 and 12 of these
    # lone arrivals lost their confidence). The arrival before a burst is found
    # as often as with half a window.
    var ws = initWorkspace()
    for (m, least) in [(pmStaLta, 116), (pmEnergyRatio, 200), (pmCoppens, 200)]:
      let plan = initFirstBreakPlan(float32, windowed(m, 0, true), dt, 1000)
      ws.reserve(plan.workspaceSize)
      var lost, found = 0
      for seed in 1'i64 .. 200:
        var earlier: FirstBreakPick
        discard plan.pick(twoArrivals(seed, 0, noise = 0.03), earlier, ws)
        if earlier.col >= 0: inc lost
        discard plan.pick(twoArrivals(seed, 20, noise = 0.03), earlier, ws)
        if earlier.col >= 0 and abs(earlier.timeMs - 400) <= 30: inc found
      doAssert lost <= 4 and found >= least, $m & ": " & $lost & " lost, " & $found & " found"
      # Without a band-pass half a window of noise still does: an arrival
      # 36 ms after the search's start is offered.
      let raw = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: m,
        searchStartMs: 364), dt, 1000)
      ws.reserve(raw.workspaceSize)
      var earlier: FirstBreakPick
      discard raw.pick(twoArrivals(1, 20, noise = 0.03), earlier, ws)
      doAssert earlier.col >= 0 and abs(earlier.timeMs - 400) <= 30, $m & ": " & $earlier

  block a_guide_that_is_off_still_offers_the_arrival:
    # The window opens 50 ms before the guide, so a guide some ms late leaves
    # little or no room in the window for the onset's noise: that lies before
    # the window. Every pick on the burst is doubtful, and the arrival offered.
    var ws = initWorkspace()
    var pool = newProcessPool(2)
    var g = shotGather[float32](0, endOn(40, 0, 800), 1000, dt)
    for r in 0 ..< g.len:
      let x = twoArrivals(r + 1, 20, noise = 0.03)
      for j in 0 ..< x.len: g.data[r, j] = x[j]
    let meta = initChunkMeta(g.rows, dt)
    for m in pmStaLta..pmCoppens:
      for (lc, hc) in [(8.0, 60.0), (15.0, 80.0), (0.0, 60.0), (8.0, Inf), (0.0, Inf)]:
        for late in [0.0, 6.0, 12.0, 25.0, -25.0]:
          let at = $m & " " & $lc & "-" & $hc & " late " & $late & ": "
          var p = FirstBreakParams(pickMethod: m, guideVelocity: vel, guideT0Ms: late,
            lowCutHz: lc, highCutHz: hc)
          let plan = initFirstBreakPlan(float32, p, dt, 1000)
          p.earlierDb = Inf
          let off = initFirstBreakPlan(float32, p, dt, 1000)
          ws.reserve(plan.workspaceSize)
          proc check(got, onset: FirstBreakPick) =
            if got.timeMs > 430:
              doAssert got.confidence == 0, at & $got
              doAssert onset.col >= 0 and abs(onset.timeMs - 400) <= 30, at & $onset
          for r in 0 ..< 40:
            var earlier: FirstBreakPick
            let x = twoArrivals(r + 1, 20, noise = 0.03)
            let got = plan.pick(x, earlier, ws, 800)
            check(got, earlier)
            let was = off.pick(x, earlier, ws, 800)
            doAssert earlier.col == -1 and was.col == got.col, at & $was
            doAssert was.confidence == p.confidence(was.snrDb), at & $was
          var picks, earlier, pooled, pooledEarlier = newSeq[FirstBreakPick](40)
          plan.pickInto(g.data, meta, picks, earlier, ws)
          pool.pickInto(plan, g.data, meta, pooled, pooledEarlier)
          for r in 0 ..< 40:
            check(picks[r], earlier[r])
            doAssert sameBits(pooled[r], picks[r]) and sameBits(pooledEarlier[r], earlier[r]),
              at & $r

  block a_lone_band_passed_arrival_with_an_early_guide_keeps_its_confidence:
    # The guide 25 ms early: a few in 200 lose it to noise, not more.
    var ws = initWorkspace()
    for m in pmStaLta..pmCoppens:
      for (lc, hc) in [(8.0, 60.0), (15.0, 80.0)]:
        let plan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: m,
          guideVelocity: vel, guideT0Ms: -25, lowCutHz: lc, highCutHz: hc), dt, 1000)
        ws.reserve(plan.workspaceSize)
        var lost = 0
        for seed in 1'i64 .. 200:
          var earlier: FirstBreakPick
          discard plan.pick(twoArrivals(seed, 0, noise = 0.03), earlier, ws, 800)
          if earlier.col >= 0: inc lost
        doAssert lost <= 6, $m & " " & $lc & "-" & $hc & ": " & $lost

  block a_strong_event_before_the_window_is_no_onset:
    # 5 times the arrival, over 20 ms before the window opens at 380 ms.
    var ws = initWorkspace()
    for m in pmStaLta..pmCoppens:
      for (lc, hc) in [(8.0, 60.0), (15.0, 80.0)]:
        let plan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: m,
          searchStartMs: 380, lowCutHz: lc, highCutHz: hc), dt, 1000)
        ws.reserve(plan.workspaceSize)
        for seed in 1'i64 .. 40:
          var x = twoArrivals(seed, 0, noise = 0.03)
          for k in 0 ..< 20: # columns 160 ..< 180
            x[160 + k] += float32(5 * sin(2 * PI * 30 * float64(k) * dt / 1000) *
              exp(-float64(k) / 5))
          var earlier: FirstBreakPick
          discard plan.pick(x, earlier, ws)
          doAssert earlier.col == -1,
            $m & " " & $lc & "-" & $hc & " seed " & $seed & ": " & $earlier

  block no_onset_needs_samples_before_the_first_non_zero_one:
    # Zeros to 200 ms, the arrival 30 ms after them and a burst 60 ms later:
    # no whole band-passed noise window lies before the arrival.
    var ws = initWorkspace()
    for m in pmStaLta..pmCoppens:
      for (lc, hc) in [(8.0, 60.0), (15.0, 80.0)]:
        let plan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: m,
          lowCutHz: lc, highCutHz: hc), dt, 1000)
        ws.reserve(plan.workspaceSize)
        for seed in 1'i64 .. 40:
          var x = newSeq[float32](1000)
          x.addNoise(0.03, seed)
          for j in 0 ..< 100: x[j] = 0
          x.addOnset(dt, 230, 30)
          x.addOnset(dt, 290, 30, amp = 20)
          var earlier: FirstBreakPick
          discard plan.pick(x, earlier, ws)
          doAssert earlier.col == -1,
            $m & " " & $lc & "-" & $hc & " seed " & $seed & ": " & $earlier

  block an_onset_on_the_windows_first_columns_is_offered:
    # The window opens just after the arrival, on its band-passed rise: the
    # onset is within the guard gap of the window's first column, so all of
    # its noise lies before the window.
    var ws = initWorkspace()
    for (m, startMs) in [(pmEnergyRatio, 402.0), (pmEnergyRatio, 406.0), (pmCoppens, 402.0)]:
      let plan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: m,
        searchStartMs: startMs, lowCutHz: 8, highCutHz: 60), dt, 1000)
      ws.reserve(plan.workspaceSize)
      for seed in 1'i64 .. 40:
        var earlier: FirstBreakPick
        discard plan.pick(twoArrivals(seed, 20, noise = 0.03, burstMs = 500), earlier, ws)
        doAssert earlier.col >= 0 and earlier.timeMs >= startMs and earlier.timeMs <= 430,
          $m & " from " & $startMs & " seed " & $seed & ": " & $earlier

  block no_onset_without_a_positive_attribute:
    # The window opens on the falling side of the arrival, where the attribute
    # of the samples searched need not rise anywhere: nothing is offered, not
    # even the column before the window.
    var ws = initWorkspace()
    for (m, startMs, lc, hc) in [(pmCoppens, 400.0, 0.0, Inf), (pmStaLta, 390.0, 15.0, 80.0),
        (pmCoppens, 410.0, 15.0, 80.0)]:
      let plan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: m,
        searchStartMs: startMs, lowCutHz: lc, highCutHz: hc), dt, 1000)
      ws.reserve(plan.workspaceSize)
      for seed in 1'i64 .. 40:
        var earlier: FirstBreakPick
        discard plan.pick(twoArrivals(seed, 20, noise = 0.03, burstMs = 500), earlier, ws)
        doAssert earlier.col == -1 or earlier.timeMs >= startMs,
          $m & " from " & $startMs & " seed " & $seed & ": " & $earlier

  block no_earlier_onset_from_outside_the_window:
    # The window opens after the arrival, or the burst comes too soon after it
    # for a signal window. A window that opens 16 ms before the arrival still
    # offers it: the onset's noise lies before the window.
    var ws = initWorkspace()
    for m in pmStaLta..pmCoppens:
      for (startMs, burstMs, least) in [(430.0, 520.0, 430.0), (NaN, 436.0, Inf)]:
        let plan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: m,
          searchStartMs: startMs), dt, 1000)
        ws.reserve(plan.workspaceSize)
        for seed in 1'i64 .. 20:
          var earlier: FirstBreakPick
          discard plan.pick(twoArrivals(seed, 20, burstMs = burstMs), earlier, ws)
          doAssert earlier.col == -1 or earlier.timeMs >= least,
            $m & " from " & $startMs & " seed " & $seed & ": " & $earlier
    for m in [pmEnergyRatio, pmCoppens]:
      let plan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: m,
        searchStartMs: 384), dt, 1000)
      ws.reserve(plan.workspaceSize)
      for seed in 1'i64 .. 20:
        var earlier: FirstBreakPick
        discard plan.pick(twoArrivals(seed, 20), earlier, ws)
        doAssert earlier.col >= 0 and abs(earlier.timeMs - 400) <= 30,
          $m & " seed " & $seed & ": " & $earlier
    # A pick within a window of the trace's start leaves nothing to search
    # (a prefix sum read before its start is an AddressSanitizer error).
    let plan = initFirstBreakPlan(float32,
      FirstBreakParams(pickMethod: pmEnergyRatio, windowMs: 60), dt, 1000)
    ws.reserve(plan.workspaceSize)
    for seed in 1'i64 .. 20:
      var x = newSeq[float32](1000)
      x.addNoise(0.05, seed)
      x.addOnset(dt, 34, 30, amp = 20)
      var earlier: FirstBreakPick
      let p = plan.pick(x, earlier, ws)
      doAssert p.col in 15 .. 25 and earlier.col == -1, $p & " " & $earlier

  block a_lull_and_a_dropout_are_no_noise_level:
    # Even noise with a quiet stretch (0.1 of it) or zeros (after 10 samples
    # of data) up to 340 ms, then a burst at 460 ms: the noise's return is no
    # onset. (Behind zeros only a burst this strong takes the pick; Coppens
    # can place an onset a few samples into the noise that follows them.)
    var ws = initWorkspace()
    for m in pmStaLta..pmCoppens:
      let plan = initFirstBreakPlan(float32, FirstBreakParams(pickMethod: m), dt, 1000)
      ws.reserve(plan.workspaceSize)
      for (first, level, burst) in [(125, 0.1'f32, 100.0), (10, 0'f32, 1e5)]:
        if not (m == pmCoppens and level == 0):
          for seed in 1'i64 .. 20:
            var x = newSeq[float32](1000)
            x.addNoise(1, seed)
            for j in first ..< 170: x[j] *= level
            x.addOnset(dt, 460, 30, amp = burst)
            var earlier: FirstBreakPick
            let p = plan.pick(x, earlier, ws)
            doAssert p.timeMs > 430 and earlier.col == -1 and p.confidence > 0.9,
              $m & " level " & $level & " seed " & $seed & ": " & $p & " " & $earlier

  block earlier_level_and_confidence:
    for bad in [NaN, -Inf]:
      doAssertRaises(ValueError):
        discard initFirstBreakPlan(float32, FirstBreakParams(earlierDb: bad), dt, cols)
    for level in [-3.0, 0.0, 40.0, Inf]:
      discard initFirstBreakPlan(float32, FirstBreakParams(earlierDb: level), dt, cols)
    let p = FirstBreakParams(lowDb: 5, highDb: 15)
    for (snr, want) in [(NaN, 0.0), (-Inf, 0.0), (5.0, 0.0), (10.0, 0.5), (15.0, 1.0),
        (Inf, 1.0)]:
      doAssert p.confidence(snr) == want, $snr

  block every_form_returns_the_same_earlier_onsets:
    # Block, tensor, one trace and pool, on rows with and without an earlier
    # onset, dead, failed, NaN, all-zero and short ones; what was in the
    # arrays before does not stay.
    var g = shotGather[float32](0, endOn(61, 0.5, 780), 1000, dt)
    for r in 0 ..< g.len:
      let x = twoArrivals(r, [20.0, 20.0, 0.0][r mod 3])
      for j in 0 ..< x.len: g.data[r, j] = x[j]
    g.keys[1].status = tsDead
    g.keys[7].offset = NaN
    g.keys[10].t0Ms = NaN
    g.data[13, 210] = NaN
    for j in 0 ..< 1000: g.data[16, j] = 0
    g.setLive(19, 1)
    g.setLive(22, 210)
    let failed = @[4]
    let meta = initChunkMeta(g.rows, dt, failed = failed)
    let junk = FirstBreakPick(timeMs: 1, col: 1, snrDb: 1, confidence: 1)
    for m in pmStaLta..pmCoppens:
      for window in 0 .. 2:
        for bandPass in [false, true]:
          let at = $m & " window " & $window & " band-pass " & $bandPass & " row "
          let plan = initFirstBreakPlan(float32, windowed(m, window, bandPass), dt, 1000)
          var ws = initWorkspace()
          ws.reserve(plan.workspaceSize)
          var plain, picks, earlier = newSeq[FirstBreakPick](g.len)
          for r in 0 ..< g.len: (picks[r], earlier[r]) = (junk, junk)
          plan.pickInto(g.data, meta, plain, ws)
          plan.pickInto(rowBlock(g.data), meta, picks, earlier, ws)
          var offered = 0
          for r in 0 ..< g.len:
            doAssert sameBits(picks[r], plain[r]), at & $r
            if earlier[r].col >= 0: inc offered
            if r in [1, 4, 13, 16, 19]: doAssert earlier[r].col == -1 and picks[r].col == -1
            if not bandPass and meta.isLive(r): # one trace filters another way
              var one: FirstBreakPick
              var x = newSeq[float32](g.liveCols(r))
              for j in 0 ..< x.len: x[j] = g.data[r, j]
              let p = plan.pick(x, one, ws, g.keys[r].offset, g.keys[r].t0Ms)
              doAssert sameBits(p, picks[r]) and sameBits(one, earlier[r]), at & $r
          doAssert offered >= 10, at & $offered
          if window == 0: doAssert earlier[10].col >= 0 and earlier[10].timeMs.isNaN
          var gotPicks, got = newSeq[FirstBreakPick](g.len)
          plan.pickInto(g.data, meta, gotPicks, got, ws)
          for r in 0 ..< g.len:
            doAssert sameBits(got[r], earlier[r]) and sameBits(gotPicks[r], picks[r]), at & $r
          doAssert allocsIn(plan.pickInto(g.data, meta, gotPicks, got, ws)) == 0
          # A gather of no rows.
          var none, noneEarlier: seq[FirstBreakPick]
          let noRows = rowBlock(newSeq[float32](0), 0, 1000)
          let noMeta = initChunkMeta(default(TraceRows), dt)
          plan.pickInto(noRows, noMeta, none, ws)
          plan.pickInto(noRows, noMeta, none, noneEarlier, ws)
    let plan = initFirstBreakPlan(float32, FirstBreakParams(), dt, 1000)
    var ws = initWorkspace()
    ws.reserve(plan.workspaceSize)
    var picks = newSeq[FirstBreakPick](g.len)
    var short = newSeq[FirstBreakPick](g.len - 1)
    doAssertRaises(ValueError): plan.pickInto(g.data, meta, picks, short, ws)
    doAssertRaises(ValueError): plan.pickInto(g.data, meta, short, picks, ws)

when isMainModule: main()
