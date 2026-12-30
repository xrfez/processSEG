## Semblance of a gather over trial velocities (velocity/semblance) on
## synthetic hyperbolas and noise: the maximum of one event, two events that
## cross on the far traces, noise alone at 1/N, a reversed trace, the value
## against a direct evaluation of the definition (linear and cubic, unequal
## start times, dead and failed rows, zeros at both ends, a stretch mute),
## rows left out, the ends of the output axis, windows of one sample and
## longer than the axis, the stop, refusals and no allocation. Then its peaks:
## their order, distance and number, the parabolas, what lies on each side of
## those that are not bracketed (by hand, on random panels against the
## definition, and on gathers whose events lie beside the mute or outside the
## trial velocities), few traces and noise alone.
## Seen fail, each with one thing taken out of the module: every refusal (its
## own line in `refusals`); a row left out for its status, offset, start time,
## samples or zeros (`the_definition`, `rows_left_out`); the count of
## `minTraces` traces per time (`the_definition`, `no_peak_from_one_trace`); the
## column more that NMO gets (`one_sample_window_on_one_time_is_muted`); the
## mute without its ramp, the start of the live span, the cubic taps and the
## records before time 0 (`the_definition`); the rounding slack and the start
## at time 0 (`times_on_a_decimal_grid`); the last block of the window sums
## (`axis_ends_do_not_matter`); the stop (`stops_when_asked`). Of the peaks:
## the least value (`from_the_largest_down`), the greater neighbour
## (`parabolas`), the distance and its neighbour buckets
## (`two_events_that_cross`, `from_the_largest_down`), one number for both lists
## and the end of the trial velocities (`ends_of_the_range`; the latter in
## `refusals` too), a NaN at the next velocity (`nan_ends_a_neighbourhood`, and
## alone `random_panels` and `events_and_the_border`), the cell's own place for
## what is not bracketed and the NaN on either side in time
## (`nan_ends_a_neighbourhood`), the equal neighbour, the plateau's cell that is
## not bracketed and the first of several (`plateaus`), the first and the last
## time (`first_last_and_lone_time`).
## The one-time workspace accepted negative or infinite `dtMs` with its checks removed.

import std/[algorithm, assertions, math, random, sequtils, strutils]
import processSEG
import processSEG/velocity/semblance
import utils/[allocs, synth]

const dt = 2.0

func trials(first, step: float64, count: int): seq[float64] =
  for i in 0 ..< count: result.add first + step * float64(i)

func spread(count: int, near, far: float64): seq[float64] =
  for i in 0 ..< count:
    result.add near + (far - near) * float64(i) / float64(count - 1)

proc panelOf[T](g: SynthGather[T], velocities: openArray[float64], axis: SemblanceAxis,
    windowMs: float64, nmo: NmoParams, used: var int, failed: seq[int] = @[],
    minTraces = DefaultSemblanceMinTraces): seq[float32] =
  let meta = initChunkMeta(g.rows, g.dtMs, g.firstSample, failed)
  var ws = initWorkspace()
  ws.reserve(semblanceWorkspace(T, g.len, g.dtMs, axis, windowMs))
  result = newSeq[float32](velocities.len * axis.count)
  used = semblanceInto(g.data, meta, velocities, axis, windowMs, nmo, result, ws,
    minTraces = minTraces)

proc panelOf[T](g: SynthGather[T], velocities: openArray[float64], axis: SemblanceAxis,
    windowMs = 40.0, nmo = initNmoParams(maxStretch = Inf),
    minTraces = DefaultSemblanceMinTraces): seq[float32] =
  var used: int
  panelOf(g, velocities, axis, windowMs, nmo, used, minTraces = minTraces)

func maxCell(panel: openArray[float32]): int =
  result = -1
  for c, v in panel:
    if not v.isNaN and (result < 0 or v > panel[result]): result = c

proc sameBits(a, b: openArray[float32]): bool =
  result = a.len == b.len
  for i in 0 ..< min(a.len, b.len):
    if cast[uint32](a[i]) != cast[uint32](b[i]) and not (a[i].isNaN and b[i].isNaN):
      result = false

proc direct[T](g: SynthGather[T], velocity, firstMs: float64, count: int, nmo: NmoParams,
    failed: seq[int], minTraces: int): seq[(float64, float64)] =
  ## C and E of `count` times from `firstMs` on, a sample apart, from their
  ## definition, one interpolated sample at a time. A time from 0 on with fewer
  ## than `minTraces` traces has a NaN E.
  result = newSeq[(float64, float64)](count)
  var sums, energies, ns = newSeq[float64](count)
  let meta = initChunkMeta(g.rows, g.dtMs, g.firstSample, failed)
  let margin = (if nmo.interp == siCubic: 1.0 else: 0.0)
  for r in 0 ..< g.len:
    let x = g.keys[r].offset
    if not meta.isLive(r) or x.isNaN or g.keys[r].t0Ms.isNaN: continue
    let live = g.liveCols(r)
    var row = newSeq[float64](live)
    for j in 0 ..< live: row[j] = float64(g.data[r, j])
    var a = 0
    while a < live and row[a] == 0: inc a
    var z = live - 1
    while z >= a and row[z] == 0: dec z
    template at(i: int): float64 = (if i in 0 ..< live: row[i] else: 0.0)
    for j in 0 ..< count:
      let t = firstMs + float64(j) * g.dtMs
      if t < 0: continue
      let recorded = nmoTime(x, velocity, t)
      # The stretch as NMO measures it: from this output sample to the next.
      let slower = nmoTime(x, velocity, t + g.dtMs) - recorded
      let col = (recorded - meta.sampleTimeMs(r, 0)) / g.dtMs
      if z < a or col < float64(a) + margin - 1e-6 or col > float64(z) - margin + 1e-6 or
          g.dtMs / slower - 1 > nmo.maxStretch: continue
      let k = int(floor(col))
      let f = col - float64(k)
      let v = case nmo.interp
        of siLinear: (1 - f) * at(k) + f * at(k + 1)
        of siCubic:
          at(k) + 0.5 * f * (at(k + 1) - at(k - 1) + f * (2 * at(k - 1) - 5 * at(k) +
            4 * at(k + 1) - at(k + 2) + f * (3 * (at(k) - at(k + 1)) + at(k + 2) - at(k - 1))))
      sums[j] += v
      energies[j] += v * v
      ns[j] += 1
  for j in 0 ..< count:
    if ns[j] >= float64(minTraces): result[j] = (sums[j] * sums[j] / ns[j], energies[j])
    elif firstMs + float64(j) * g.dtMs > -1e-6: result[j] = (0.0, NaN)

proc oneEvent[T](): SynthGather[T] =
  result = cmpGather[T](0, spread(48, 50, 2400), 1000, dt)
  result.addHyperbola(1000, 2000, freqHz = 30)

proc noise[T](g: var SynthGather[T], level: float64, draw = 0) =
  for r in 0 ..< g.len:
    var x = newSeq[T](g.cols)
    x.addNoise(level, seed = 100 * draw + r + 1)
    for j in 0 ..< g.cols: g.data[r, j] += x[j]

proc peaks() =
  ## `semblancePeaks`, on gathers and on panels written by hand.
  let velocities = trials(1500, 50, 51)
  let axis = SemblanceAxis(startMs: 0, intervalMs: dt, count: 900)

  block one_event:
    # What the pages promise: 12 reflections between two trial velocities.
    const events = [(800.6, 1827.0), (850.0, 2175.0), (900.4, 2525.0), (951.0, 3075.0),
      (1001.0, 2027.0), (1050.5, 2375.0), (1100.0, 2925.0), (1151.3, 1925.0),
      (1200.7, 2625.0), (1250.2, 3275.0), (1300.9, 2225.0), (1400.0, 2775.0)]
    let late = SemblanceAxis(startMs: 700, intervalMs: dt, count: 400)
    for (t, v) in events:
      var g = cmpGather[float32](0, spread(48, 50, 2400), 1000, dt)
      g.addHyperbola(t, v, freqHz = 30)
      g.noise(0.05)
      for (windowMs, stretch, timeMs, part) in [(10.0, 0.05, 4.0, 0.008),
          (8.0, 0.05, 4.0, 0.008), (20.0, 0.1, 10.0, 0.006), (24.0, 0.1, 10.0, 0.006)]:
        let panel = g.panelOf(velocities, late, windowMs, initNmoParams(maxStretch = stretch))
        let best = semblancePeaks(panel, velocities, late, 0.5, 40, 1).peaks[0]
        doAssert abs(best.timeMs - t) <= timeMs, $(t, v, windowMs) & ": " & $best
        doAssert abs(best.velocity / v - 1) <= part, $(t, v, windowMs) & ": " & $best
        doAssert best.value > 0.97 and best.value <= 1, $best

  block two_events_that_cross:
    # 800 ms at 1800 m/s and 1000 ms at 2600 m/s cross at 1500 m.
    var g = cmpGather[float32](0, spread(48, 50, 2400), 1000, dt)
    g.addHyperbola(800, 1800, freqHz = 30)
    g.addHyperbola(1000, 2600, freqHz = 30)
    g.noise(0.05)
    let panel = g.panelOf(velocities, axis, 20)
    let found = semblancePeaks(panel, velocities, axis, 0.5, 60, 2).peaks
    doAssert found.len == 2, $found
    let (a, b) = (if found[0].timeMs < found[1].timeMs: (found[0], found[1])
      else: (found[1], found[0]))
    doAssert abs(a.velocity / 1800 - 1) < 0.02 and abs(a.timeMs - 800) <= 10, $a
    doAssert abs(b.velocity / 2600 - 1) < 0.02 and abs(b.timeMs - 1000) <= 10, $b

  # Panels of 5 velocities and 9 times, low but for the cells given.
  let vs = [2000.0, 2100, 2200, 2300, 2400]
  let at = SemblanceAxis(startMs: 100, intervalMs: 10, count: 9)
  proc sheet(cells: openArray[(int, int, float64)]): seq[float32] =
    for i in 0 ..< 45: result.add float32(0.1)
    for (i, k, v) in cells: result[9 * i + k] = float32(v)

  block from_the_largest_down:
    let p = sheet([(1, 1, 0.5), (3, 4, 0.9), (2, 7, 0.7)])
    let all = semblancePeaks(p, vs, at, 0.3, 0, 10)
    doAssert all.unbracketed.len == 0 and all.peaks.len == 3
    # (Equal neighbours pull the top off its cell a little: the trials are not
    # evenly spaced in 1/V².)
    for i, (t, v, value) in [(140.0, 2300.0, 0.9), (170.0, 2200.0, 0.7), (110.0, 2100.0, 0.5)]:
      let p = all.peaks[i]
      doAssert abs(p.timeMs - t) < 1e-6 and abs(p.velocity / v - 1) < 0.004, $p
      doAssert p.value == float64(float32(value)), $p
    doAssert semblancePeaks(p, vs, at, 0.6, 0, 10).peaks == all.peaks[0 .. 1]
    doAssert semblancePeaks(p, vs, at, float64(p[9 * 2 + 7]), 0, 10).peaks == all.peaks[0 .. 1],
      "a peak of the least value itself is kept"
    doAssert semblancePeaks(p, vs, at, 0.3, 0, 1).peaks == all.peaks[0 .. 0]
    # 30 ms apart each: a distance of 30 keeps them, one above drops both
    # others from the largest, and the smallest is not kept for want of a
    # neighbour that was itself dropped.
    doAssert semblancePeaks(p, vs, at, 0.3, 29.999, 10).peaks.len == 3
    doAssert semblancePeaks(p, vs, at, 0.3, 30.001, 10).peaks == all.peaks[0 .. 0]
    doAssert semblancePeaks(p, vs, at, 2, 0, 10) == SemblanceMaxima()

  block a_dropped_peak_drops_none:
    # 0.9 at 110, 0.8 at 130 (dropped by it), 0.7 at 150 (40 ms from 110).
    let p = sheet([(1, 1, 0.9), (3, 3, 0.8), (1, 5, 0.7)])
    let found = semblancePeaks(p, vs, at, 0.3, 30, 10).peaks
    doAssert found.len == 2 and found[1].value == float64(p[9 * 1 + 5]), $found

  block parabolas:
    # Sampled from a parabola in 1/V² and time, whose top it gives back.
    let (s0, t0) = (1 / (2230.0 * 2230), 143.0)
    var p = newSeq[float32](45)
    for i in 0 ..< 5:
      for k in 0 ..< 9:
        p[9 * i + k] = float32(0.9 - 1e13 * (1 / (vs[i] * vs[i]) - s0) ^ 2 -
          1e-4 * (100 + 10 * float64(k) - t0) ^ 2)
    let found = semblancePeaks(p, vs, at, 0.3, 0, 10).peaks
    doAssert found.len == 1 and abs(found[0].velocity - 2230) < 0.01 and
      abs(found[0].timeMs - 143) < 0.01, $found
    doAssert found[0].value == float64(p[9 * 2 + 4]), "the value is not one of the panel"

  block not_beyond_the_neighbours:
    # As lopsided as a maximum can be: half way at most.
    for (low, high) in [(0.1, 0.89999), (0.89999, 0.1)]:
      let q = semblancePeaks(sheet([(2, 4, 0.9), (1, 4, low), (3, 4, high), (2, 3, low),
        (2, 5, high)]), vs, at, 0.3, 0, 10).peaks
      doAssert q.len == 1 and q[0].velocity in 2100.0 .. 2300.0 and q[0].timeMs in 134.9 .. 145.1,
        $q
      doAssert (q[0].velocity > 2200) == (high > low) and (q[0].timeMs > 140) == (high > low), $q

  func beside(i, k: int, value: float64, slower, faster: SemblanceSide): SemblanceUnbracketed =
    SemblanceUnbracketed(timeMs: 100 + 10 * float64(k), velocity: vs[i],
      value: float64(float32(value)), slower: slower, faster: faster)

  block nan_ends_a_neighbourhood:
    # Nothing judged at the next slower or faster velocity: no peak, and the
    # entry is the cell's, though its neighbours in time are unequal.
    for (nan, slower, faster) in [(@[1], ssNotJudged, ssJudged), (@[3], ssJudged, ssNotJudged),
        (@[1, 3], ssNotJudged, ssNotJudged)]:
      var cells = @[(2, 4, 0.8), (1, 4, 0.7), (3, 4, 0.7), (2, 3, 0.7), (2, 5, 0.3)]
      for i in nan: cells.add (i, 4, NaN)
      let found = semblancePeaks(sheet(cells), vs, at, 0.3, 0, 10)
      doAssert found.peaks.len == 0 and found.unbracketed == @[beside(2, 4, 0.8, slower, faster)],
        $found
    # NaN at another time of the next velocity takes nothing away.
    let near = semblancePeaks(sheet([(2, 4, 0.8), (1, 3, NaN), (1, 5, NaN), (3, 3, NaN)]), vs, at,
      0.3, 0, 10)
    doAssert near.peaks.len == 1 and near.unbracketed.len == 0, $near
    # In time a missing neighbour is allowed: the time is the cell's.
    for k in [3, 5]:
      let u = semblancePeaks(sheet([(2, 4, 0.8), (3, 4, 0.7), (2, 8 - k, 0.7), (2, k, NaN)]), vs,
        at, 0.3, 0, 10).peaks
      doAssert u.len == 1 and u[0].timeMs == 140 and u[0].velocity > 2201, $u
    var none = newSeq[float32](45)
    for v in none.mitems: v = NaN
    doAssert semblancePeaks(none, vs, at, -1, 0, 10) == SemblanceMaxima()

  block ends_of_the_range:
    # The first and last velocity, with a value and with nothing beyond.
    let p = sheet([(0, 1, 0.9), (4, 6, 0.8), (4, 4, 0.2), (2, 3, 0.6)])
    let found = semblancePeaks(p, vs, at, 0.3, 0, 10)
    doAssert found.unbracketed == @[beside(0, 1, 0.9, ssRangeEnd, ssJudged),
      beside(4, 6, 0.8, ssJudged, ssRangeEnd)], $found
    doAssert found.peaks.len == 1 and abs(found.peaks[0].timeMs - 130) < 1e-9, $found
    let cut = semblancePeaks(sheet([(0, 1, 0.9), (1, 1, NaN), (4, 6, 0.8), (3, 6, NaN)]), vs, at,
      0.3, 0, 10)
    doAssert cut.peaks.len == 0 and cut.unbracketed == @[
      beside(0, 1, 0.9, ssRangeEnd, ssNotJudged),
      beside(4, 6, 0.8, ssNotJudged, ssRangeEnd)], $cut
    let once = SemblanceAxis(startMs: 100, intervalMs: 10, count: 1)
    doAssert semblancePeaks([0.9'f32], vs[0 .. 0], once, 0.3, 0, 10) == SemblanceMaxima(
      unbracketed: @[beside(0, 0, 0.9, ssRangeEnd, ssRangeEnd)])
    # One choice for both, from the largest down: the 0.9 at 110 ms drops the
    # peak 20 ms from it, not the 0.8 50 ms from it; the number counts both.
    let near = semblancePeaks(p, vs, at, 0.3, 30, 10)
    doAssert near.peaks.len == 0 and near.unbracketed == found.unbracketed, $near
    let two = semblancePeaks(p, vs, at, 0.3, 0, 2)
    doAssert two.unbracketed == found.unbracketed and two.peaks.len == 0, $two
    # A larger peak drops one, too: the list is empty all the same.
    let q = sheet([(2, 3, 0.9), (0, 4, 0.8)])
    for (apartMs, most) in [(30.0, 10), (0.0, 1)]:
      let under = semblancePeaks(q, vs, at, 0.3, apartMs, most)
      doAssert under.peaks.len == 1 and under.unbracketed.len == 0, $under

  block plateaus:
    # Equal up to the last velocity: one entry, at that velocity.
    let flat = semblancePeaks(sheet([(2, 4, 0.9), (3, 4, 0.9), (4, 4, 0.9)]), vs, at, 0.3, 0, 10)
    doAssert flat.peaks.len == 0 and
      flat.unbracketed == @[beside(4, 4, 0.9, ssJudged, ssRangeEnd)], $flat
    # Equal along the times: the first cell with nothing judged beside it, or
    # the first cell where there are several.
    let long = semblancePeaks(sheet([(2, 3, 0.9), (2, 4, 0.9), (2, 5, 0.9), (1, 4, NaN),
      (3, 5, NaN)]), vs, at, 0.3, 0, 10)
    doAssert long.peaks.len == 0 and
      long.unbracketed == @[beside(2, 4, 0.9, ssNotJudged, ssJudged)], $long
    # Two equal cells in the middle are one peak between them.
    let pair = semblancePeaks(sheet([(2, 4, 0.9), (3, 4, 0.9)]), vs, at, 0.3, 0, 10)
    doAssert pair.unbracketed.len == 0 and pair.peaks.len == 1, $pair
    doAssert pair.peaks[0].velocity in 2240.0 .. 2255.0, $pair
    # A plateau that touches a larger value anywhere is no maximum: the cell at
    # 120 ms touches neither.
    let step = semblancePeaks(sheet([(2, 2, 0.5), (2, 3, 0.5), (2, 4, 0.5), (2, 5, 0.9)]), vs, at,
      0.3, 0, 10)
    doAssert step.peaks.len == 1 and step.unbracketed.len == 0 and step.peaks[0].value > 0.8, $step
    # Equal values: velocity index, then time.
    let same = semblancePeaks(sheet([(3, 1, 0.9), (1, 7, 0.9), (1, 4, 0.9)]), vs, at, 0.3, 0, 2)
    doAssert same.peaks.len == 2 and abs(same.peaks[0].timeMs - 140) < 1e-9 and
      abs(same.peaks[1].timeMs - 170) < 1e-9, $same

  block first_last_and_lone_time:
    # The first and last time are peaks, at that time; so is a lone time. (0.2
    # is the panel's value before the one and after the other: not neighbours.)
    let ends = semblancePeaks(sheet([(2, 0, 0.9), (2, 8, 0.8), (1, 8, 0.2), (3, 0, 0.2)]), vs, at,
      0.3, 0, 10)
    doAssert ends.unbracketed.len == 0 and ends.peaks.len == 2 and ends.peaks[0].timeMs == 100 and
      ends.peaks[1].timeMs == 180, $ends
    let once = SemblanceAxis(startMs: 100, intervalMs: 10, count: 1)
    doAssert semblancePeaks([0.1'f32, 0.2, 0.9, 0.2, 0.1], vs, once, 0.3, 0, 10).peaks.len == 1

  block random_panels:
    # Against the definition: a maximum is a set of touching equal cells that
    # touches no larger one, and a peak when each of its cells has a value,
    # none larger, at the next slower and faster velocity.
    var rng = initRand(7)
    var peakCount, openCount, chosenApart = 0
    for _ in 0 ..< 2000:
      let (rows, cols) = (rng.rand(1 .. 7), rng.rand(1 .. 9))
      let levels = rng.sample([3, 8, 1000])
      var p = newSeq[float32](rows * cols)
      for v in p.mitems: v = float32(rng.rand(levels)) / float32(levels)
      for _ in 1 .. rng.rand(3): # patches of NaN
        let (i0, k0) = (rng.rand(rows - 1), rng.rand(cols - 1))
        for i in i0 .. min(i0 + rng.rand(2), rows - 1):
          for k in k0 .. min(k0 + rng.rand(2), cols - 1): p[i * cols + k] = NaN
      template value(i, k: int): float32 =
        (if i in 0 ..< rows and k in 0 ..< cols: p[i * cols + k] else: float32(NaN))
      # Equal cells that touch get the least index among them.
      var label = newSeq[int](p.len)
      for c in 0 ..< p.len: label[c] = c
      var changed = true
      template neighbours(c: int, body: untyped) =
        for di in -1 .. 1:
          for dk in -1 .. 1:
            let (ni {.inject.}, nk {.inject.}) = (c div cols + di, c mod cols + dk)
            if ni in 0 ..< rows and nk in 0 ..< cols: body
      while changed:
        changed = false
        for c in 0 ..< p.len:
          neighbours(c):
            if value(ni, nk) == p[c] and label[ni * cols + nk] < label[c]:
              label[c] = label[ni * cols + nk]
              changed = true
      var greatest, bracketed = newSeqWith(p.len, true)
      var cellOf = newSeqWith(p.len, -1) # the first that is not bracketed
      for c in 0 ..< p.len:
        neighbours(c):
          if value(ni, nk) > p[c]: greatest[label[c]] = false
        let (i, k) = (c div cols, c mod cols)
        if not (value(i - 1, k) <= p[c] and value(i + 1, k) <= p[c]) and bracketed[label[c]]:
          bracketed[label[c]] = false
          cellOf[label[c]] = c
      let velocities = trials(2000, 100, rows)
      let times = SemblanceAxis(startMs: 100, intervalMs: 10, count: cols)
      let all = semblancePeaks(p, velocities, times, 0.2, 0, int.high)
      func side(i, k: int): SemblanceSide =
        if i notin 0 ..< rows: ssRangeEnd elif value(i, k).isNaN: ssNotJudged else: ssJudged
      var maxima: seq[(float32, int)] # value and cell, those kept apart below 0
      for c in 0 ..< p.len:
        if p[c] >= 0.2 and label[c] == c and greatest[c]:
          maxima.add (-p[c], (if bracketed[c]: c else: cellOf[c]))
      maxima.sort
      var order: seq[(float64, bool, int)] # time, whether a peak, index in its list
      var a, b = 0
      for (minus, c) in maxima:
        let (i, k) = (c div cols, c mod cols)
        if bracketed[label[c]]:
          doAssert a < all.peaks.len, $all & " of " & $p
          let q = all.peaks[a]
          doAssert value(i - 1, k) <= q.value and value(i + 1, k) <= q.value, $q & " of " & $p
          doAssert q.value == -minus and abs(q.timeMs - (100 + 10 * float64(k))) <= 5.001 and
            q.velocity > velocities[i - 1] and q.velocity < velocities[i + 1], $q & " of " & $p
          order.add (q.timeMs, true, a)
          inc a
        else:
          doAssert b < all.unbracketed.len and all.unbracketed[b] == SemblanceUnbracketed(
            timeMs: 100 + 10 * float64(k), velocity: velocities[i], value: -minus,
            slower: side(i - 1, k), faster: side(i + 1, k)), $all & " of " & $p
          order.add (all.unbracketed[b].timeMs, false, b)
          inc b
      doAssert a == all.peaks.len and b == all.unbracketed.len, $all & " of " & $p
      peakCount += a
      openCount += b
      # The choice over both lists, one after the other.
      let most = rng.rand(1 .. 4)
      var chosen: SemblanceMaxima
      var taken: seq[float64]
      for (t, isPeak, n) in order:
        if taken.len < most and not taken.anyIt(abs(it - t) < 17):
          taken.add t
          if isPeak: chosen.peaks.add all.peaks[n]
          else: chosen.unbracketed.add all.unbracketed[n]
      doAssert semblancePeaks(p, velocities, times, 0.2, 17, most) == chosen, $p
      if chosen.peaks.len > 0 and chosen.unbracketed.len > 0: inc chosenApart
    doAssert peakCount > 500 and openCount > 2000 and chosenApart > 200,
      $(peakCount, openCount, chosenApart)

  block events_and_the_border:
    # One event per gather, below the trial velocities, inside and above them,
    # at both recommended settings, where the mute's NaN lies among the events.
    # A peak near the event has its velocity, and an event with a value at the
    # trials around it has a peak.
    const canBracket = [[52, 64], [11, 35]] # of 68: the gathers do test it
    for a, traces in [48, 24]:
      var bracketed: array[2, int]
      for draw in 0 ..< 34:
        let t = 400 + 800 * float64(draw) / 33
        let around = SemblanceAxis(startMs: dt * round(t / dt) - 100, intervalMs: dt, count: 101)
        var base = cmpGather[float32](0, spread(traces, 50, 2400), 1000, dt)
        base.noise(0.05, draw)
        for v in [1450.0, 1925, 2625, 4100, 4150]:
          var g = base.clone
          g.addHyperbola(t, v, freqHz = 30)
          for b, (windowMs, stretch) in [(10.0, 0.05), (24.0, 0.1)]:
            let panel = g.panelOf(velocities, around, windowMs, initNmoParams(maxStretch = stretch))
            let found = semblancePeaks(panel, velocities, around, 0.6, 40, int.high)
            let what = $(traces, windowMs, t, v) & ": " & $found
            var hit = false
            for p in found.peaks:
              if abs(p.timeMs - t) <= 20:
                doAssert abs(p.velocity / v - 1) <= 0.03, what
                hit = true
            if v == 1925 or v == 2625:
              let i = int((v - 1500) / 50)
              if (i - 1 .. i + 1).allIt(not panel[it * around.count + 50].isNaN):
                inc bracketed[b]
                doAssert hit, what
            else: # a peak beside it is lower than the event's own maximum
              for p in found.peaks:
                doAssert found.unbracketed.len > 0 and found.unbracketed[0].value > p.value, what
              # At 48 traces the mute leaves the last velocity judged.
              if v == 4100 and traces == 48:
                doAssert found.unbracketed[0].faster == ssRangeEnd, what
      doAssert bracketed == canBracket[a], $(traces, bracketed)

    # Above the last trial the event's maximum is the end's, unbracketed. A peak on the
    # trial next to that end may still be the event's, and is not judged by the 3 %
    # above: 24 traces to 2600 m, 10 ms and 0.05, noise draw 38 gives one at 3971 m/s,
    # 14 ms after the event at 1170 ms.
    # a documented limit: drop this case if the choice changes
    var edge = cmpGather[float32](0, spread(24, 80, 2600), 1000, dt)
    edge.noise(0.05, 38)
    edge.addHyperbola(1170, 4150, freqHz = 30)
    let nearEdge = SemblanceAxis(startMs: dt * round(1170 / dt) - 100, intervalMs: dt, count: 101)
    let edgePanel = edge.panelOf(velocities, nearEdge, 10.0, initNmoParams(maxStretch = 0.05))
    let edgeFound = semblancePeaks(edgePanel, velocities, nearEdge, 0.6, 40, int.high)
    doAssert edgeFound.peaks.anyIt(it.velocity in 3900.0 .. 4000.0 and abs(it.timeMs - 1170) <= 20),
      $edgeFound

  block few_traces:
    # 12 traces to 2400 m: the eighth is at 1545 m. At the recommended settings
    # it has no sample at the event yet; at 40 ms and 0.5 the event is found.
    # 7 traces give nothing: both lists are empty.
    let long = SemblanceAxis(startMs: 0, intervalMs: dt, count: 960)
    for traces in [12, 7]:
      var g = cmpGather[float32](0, spread(traces, 50, 2400), 1000, dt)
      g.addHyperbola(900, 2625, freqHz = 30)
      g.noise(0.05)
      for (windowMs, stretch, perV) in [(10.0, 0.05, 3.12), (24.0, 0.1, 2.18), (40.0, 0.5, 0.89)]:
        let panel = g.panelOf(velocities, long, windowMs, initNmoParams(maxStretch = stretch))
        let found = semblancePeaks(panel, velocities, long, 0.6, 40, 20)
        if traces == 7:
          for v in panel: doAssert v.isNaN
          doAssert found == SemblanceMaxima()
        else:
          let i = 22 # 2600 m/s
          var first = 0
          while first < long.count and panel[i * long.count + first].isNaN: inc first
          let due = perV * 1e3 * (50 + 2350 * 7 / 11) / 2600 + windowMs / 2
          doAssert abs(float64(first) * dt - due) <= 6, $(windowMs, first, due)
          if windowMs == 40:
            # Two maxima of one event, on the lobes to either side of it.
            doAssert found.peaks.len in 1 .. 2 and found.unbracketed.len == 0, $found
            for p in found.peaks:
              doAssert abs(p.timeMs - 900) <= 40 and abs(p.velocity / 2625 - 1) <= 0.03, $found
          else:
            for p in found.peaks: doAssert abs(p.timeMs - 900) > 40, $found

  block noise_alone_gives_no_peak:
    # With the least value the pages give for each setting.
    for (windowMs, stretch, least) in [(10.0, 0.05, 0.65), (24.0, 0.1, 0.45), (40.0, 0.5, 0.4)]:
      for traces in [48, 24, 12]:
        for draw in 0 ..< 4:
          var g = cmpGather[float32](0, spread(traces, 50, 2400), 1000, dt)
          g.noise(1, draw)
          let found = semblancePeaks(g.panelOf(velocities, axis, windowMs,
            initNmoParams(maxStretch = stretch)), velocities, axis, least, 40, 20)
          doAssert found.peaks.len == 0, $(windowMs, traces, draw) & ": " & $found

  block a_range_that_holds_the_events:
    # Both reflections inside the trial velocities: nothing outranks them.
    var g = cmpGather[float32](0, spread(48, 50, 2400), 1000, dt)
    g.addHyperbola(600, 1900, freqHz = 30)
    g.addHyperbola(1000, 2310, freqHz = 30)
    g.noise(0.05)
    let nmo = initNmoParams(maxStretch = 0.5)
    let found = semblancePeaks(g.panelOf(velocities, axis, 40, nmo), velocities, axis, 0.3, 40, 20)
    doAssert found.peaks.len >= 2, $found
    for p in found.peaks[0 .. 1]:
      doAssert abs(p.timeMs - 600) < 40 or abs(p.timeMs - 1000) < 40, $found
    for m in found.unbracketed: doAssert m.value < found.peaks[1].value, $found
    # A reflection below the trial velocities is unbracketed on the
    # first, at its time; a range that holds it gives its peak.
    var slow = cmpGather[float32](0, spread(48, 50, 2400), 1000, dt)
    slow.addHyperbola(1000, 1400, freqHz = 30)
    let narrow = semblancePeaks(slow.panelOf(velocities, axis, 24, initNmoParams(maxStretch = 0.1)),
      velocities, axis, 0.3, 40, 20)
    doAssert narrow.unbracketed.len > 0 and narrow.unbracketed[0].velocity == 1500 and
      narrow.unbracketed[0].slower == ssRangeEnd and
      abs(narrow.unbracketed[0].timeMs - 1000) <= 20, $narrow
    doAssert narrow.peaks.len == 0 or narrow.peaks[0].value < narrow.unbracketed[0].value, $narrow
    let wider = trials(1000, 50, 61)
    let wide = semblancePeaks(slow.panelOf(wider, axis, 24, initNmoParams(maxStretch = 0.1)),
      wider, axis, 0.3, 40, 20)
    doAssert wide.peaks[0].value > 0.95 and abs(wide.peaks[0].velocity / 1400 - 1) < 0.01, $wide
    # Without noise its side lobes stay high: beside the mute, not the ends.
    for m in wide.unbracketed:
      doAssert m.value < wide.peaks[0].value, $wide
      if m.slower == ssRangeEnd or m.faster == ssRangeEnd: doAssert m.value < 0.5, $wide

  block no_peak_from_one_trace:
    # The mute leaves two far traces, for a while the nearer one alone.
    var g = cmpGather[float32](0, [600.0, 1326.65], 1000, dt)
    g.noise(1)
    let panel = g.panelOf(velocities, axis, 40, initNmoParams(maxStretch = 0.2), 2)
    var alone, judged = 0
    for i, v in velocities:
      # A stretch of at most 0.2 is t₀ ≥ x / (v·√(1.2² − 1)).
      let (near, far) = (600e3 / (v * sqrt(0.44)), 1326.65e3 / (v * sqrt(0.44)))
      for k in 0 ..< axis.count:
        let (t, beta) = (float64(k) * dt, panel[i * axis.count + k])
        if t > near and t < far - 20 - dt:
          inc alone
          doAssert beta.isNaN, $v & " m/s, " & $t & " ms: " & $beta
        elif not beta.isNaN: inc judged
    doAssert alone > 5000 and judged > 5000
    let all = semblancePeaks(panel, velocities, axis, 0, 0, int.high)
    let first = 1326.65e3 / (4000 * sqrt(0.44)) - 20 - 2 * dt
    for p in all.peaks: doAssert p.timeMs >= first, $p
    for m in all.unbracketed: doAssert m.timeMs >= first, $m

  block peak_refusals:
    let p = sheet([])
    template refused(text: string, body: untyped) =
      block:
        var message = "nothing raised"
        try: discard body
        except ValueError as e: message = e.msg
        doAssert text in message, text & ": " & message
    refused("must rise"): semblancePeaks(p, [2000.0, 2100, 2100, 2300, 2400], at, 0.3, 0, 10)
    refused("must rise"): # 1/V² is the same number
      semblancePeaks(p, [2000.0, 4000.003, 4000.0030000000006, 4500, 4600], at, 0.3, 0, 10)
    refused("must rise"): semblancePeaks(p, [2400.0, 2300, 2200, 2100, 2000], at, 0.3, 0, 10)
    refused("trial velocity 0"): semblancePeaks(p, [NaN, 2100, 2200, 2300, 2400], at, 0.3, 0, 10)
    refused("at least one trial"): semblancePeaks(p, [], at, 0.3, 0, 10)
    refused("panel holds 45"): semblancePeaks(p, vs[0 .. 3], at, 0.3, 0, 10)
    refused("intervalMs must be"): semblancePeaks(p, vs, SemblanceAxis(count: 9), 0.3, 0, 10)
    refused("minValue"): semblancePeaks(p, vs, at, NaN, 0, 10)
    for d in [-1.0, NaN, Inf]: refused("minDistanceMs"): semblancePeaks(p, vs, at, 0.3, d, 10)
    refused("maxPeaks"): semblancePeaks(p, vs, at, 0.3, 0, 0)

proc main*() =
  let velocities = trials(1500, 50, 51)
  let axis = SemblanceAxis(startMs: 0, intervalMs: dt, count: 900)
  # Where the values, not the search, are checked.
  let few = trials(1500, 250, 5)
  let short = SemblanceAxis(startMs: 700, intervalMs: dt, count: 300)
  let keepAll = initNmoParams(maxStretch = Inf)

  block one_hyperbola:
    template check(T: typedesc) =
      let g = oneEvent[T]()
      let before = g.data.clone
      for p in [keepAll, initNmoParams(), initNmoParams(siCubic, 0.5)]:
        # A window longer than the wavelet's middle lobe has a flat top: NMO
        # stretches each trace differently, and the time is good to the window.
        for (windowMs, least, timeMs) in [(10.0, 0.99, dt), (40.0, 0.96, 20.0)]:
          let panel = g.panelOf(velocities, axis, windowMs, p)
          let best = panel.maxCell
          let at = float64(best mod axis.count) * dt
          doAssert velocities[best div axis.count] == 2000, $velocities[best div axis.count]
          doAssert abs(at - 1000) <= timeMs, "window " & $windowMs & ": " & $at & " ms"
          doAssert panel[best] > least and panel[best] <= 1, $panel[best]
      doAssert g.data == before, "the samples were changed"
    check(float32)
    check(float64)

  block row_block_as_the_tensor:
    let g = oneEvent[float32]()
    let meta = initChunkMeta(g.rows, dt)
    var ws = initWorkspace()
    ws.reserve(semblanceWorkspace(float32, g.len, dt, short, 40))
    var panel = newSeq[float32](few.len * short.count)
    doAssert semblanceInto(rowBlock(g.data), meta, few, short, 40, keepAll, panel, ws) == 48
    doAssert sameBits(panel, g.panelOf(few, short))

  block noise_alone_is_one_over_n:
    var g = cmpGather[float32](0, spread(48, 50, 2400), 1000, dt)
    g.noise(1)
    let panel = g.panelOf(velocities, axis)
    var sum = 0.0
    for v in panel: sum += float64(v)
    let mean = sum / float64(panel.len)
    doAssert abs(mean * 48 - 1) < 0.2, "the mean is " & $(mean * 48) & " / 48"

  block a_reversed_trace_lowers_it:
    var g = oneEvent[float32]()
    let at = SemblanceAxis(startMs: 1000, intervalMs: dt, count: 1)
    let whole = g.panelOf([2000.0], at)[0]
    for j in 0 ..< g.cols: g.data[7, j] = -g.data[7, j]
    let reversed = g.panelOf([2000.0], at)[0]
    # Σx is 46 of 48 traces: β = (46/48)².
    doAssert abs(reversed / whole - (46 / 48) ^ 2) < 0.005, $whole & " and " & $reversed

  block the_definition:
    # Split spread, unequal start times and lengths, zeros at both ends, a
    # dead and a failed row, a NaN offset, a NaN start time.
    template check(T: typedesc, tolerance: float64) =
      var g = cmpGather[T](0, spread(14, -1200, 1400), 500, dt)
      g.addHyperbola(400, 2100, freqHz = 30)
      g.noise(0.3)
      for r in 0 ..< g.len: g.keys[r].t0Ms = 0.7 * float64(r) - 4
      # A near trace recorded from before time 0, and one with leading zeros;
      # one that ends before time 0, and one that starts long after the axis.
      g.keys[0].offset = 10
      g.keys[0].t0Ms = -40
      g.keys[1].offset = 30
      for j in 0 ..< 150: g.data[1, j] = 0
      g.keys[10].offset = 20
      g.keys[10].t0Ms = -1100
      g.setLive(2, 200) # ends before its own moveout at the slow velocity
      g.keys[11].t0Ms = 1e300
      for j in 300 ..< g.cols: g.data[3, j] = 0
      for j in 210 ..< 230: g.data[4, j] = 0 # inside the live span: these count
      g.setLive(5, 260)
      g.keys[6].status = tsDead
      g.keys[7].offset = NaN
      g.keys[8].t0Ms = NaN
      let failed = @[9]
      let at = SemblanceAxis(startMs: -13, intervalMs: 14, count: 80)
      let vs = [2600.0, 1400, 2100] # in any order
      for p in [keepAll, initNmoParams(siCubic, Inf), initNmoParams(siLinear, 0.4),
          initNmoParams(siCubic, 0.4, taperMs = 60)]:
        for (windowMs, minTraces) in [(1.0, 2), (2.0, 5), (30.0, 2), (30.0, 6), (2000.0, 2)]:
          var used: int
          let panel = g.panelOf(vs, at, windowMs, p, used, failed, minTraces)
          doAssert used == 10, "used " & $used
          let half = int(floor(windowMs / 2 / dt + 1e-6))
          for i, v in vs:
            let columns = g.direct(v, at.startMs - float64(half) * dt,
              7 * (at.count - 1) + 1 + 2 * half, p, failed, minTraces)
            for k in 0 ..< at.count:
              var c, e = 0.0
              for w in 7 * k .. 7 * k + 2 * half:
                c += columns[w][0]
                e += columns[w][1]
              let want = (if e > 0: c / e else: NaN)
              let got = float64(panel[i * at.count + k])
              doAssert got.isNaN == want.isNaN and (want.isNaN or abs(got - want) < tolerance),
                $T & " " & $p.interp & " window " & $windowMs & " velocity " & $v & " time " &
                $k & ": " & $got & ", the definition gives " & $want
    check(float32, 2e-5)
    check(float64, 1e-6)

  block rows_left_out:
    # Each fault in one row gives the panel of the gather without that row.
    var base = oneEvent[float32]()
    base.noise(0.2)
    var without = base.clone
    without.keys[11].status = tsDead
    var used: int
    let want = without.panelOf(few, short, 40, keepAll, used)
    doAssert used == 47
    template check(name: string, change: untyped) =
      block:
        var g {.inject.} = base.clone
        change
        let got = g.panelOf(few, short, 40, keepAll, used)
        doAssert used == 47, name & ": " & $used & " rows used"
        doAssert sameBits(got, want), name & " changed the panel"
    check("a NaN sample"): g.data[11, 400] = NaN
    check("an infinite sample"): g.data[11, 999] = -Inf
    check("a NaN offset"): g.keys[11].offset = NaN
    check("an infinite offset"): g.keys[11].offset = Inf
    check("a NaN start time"): g.keys[11].t0Ms = NaN
    check("an infinite start time"): g.keys[11].t0Ms = -Inf
    check("a row of zeros"):
      for j in 0 ..< g.cols: g.data[11, j] = 0

  block times_on_a_decimal_grid:
    # 0.1 ms has no exact float: no sample at either end, or at time 0, may
    # be lost to rounding.
    var g = cmpGather[float64](0, [0.0, 0], 40, 0.1)
    for r in 0 .. 1:
      for j in 0 ..< 40: g.data[r, j] = float64(j mod 7 + 1)
    var startMs = 0.0
    for before in 0 .. 60:
      let at = SemblanceAxis(startMs: startMs, intervalMs: 0.1, count: before + 45)
      startMs -= 0.1 # rounds to either side of -0.1 * (before + 1)
      for k, v in g.panelOf([2000.0], at, 0.1, minTraces = 2):
        if k - before in 0 ..< 40: doAssert v == 1, $before & " before, time " & $k & ": " & $v
        else: doAssert v.isNaN, $before & " before, time " & $k & ": " & $v
    # 0.6 ms at 0.1 ms is 7 samples, as 0.65 ms is.
    g.noise(1)
    let at = SemblanceAxis(startMs: 0, intervalMs: 0.1, count: 40)
    let (six, half) = (g.panelOf([2000.0], at, 0.6, minTraces = 2),
      g.panelOf([2000.0], at, 0.65, minTraces = 2))
    doAssert sameBits(six, half) and not six[20].isNaN

  block energy_beyond_float64:
    var g = cmpGather[float64](0, spread(4, 50, 200), 200, dt)
    g.noise(1e200)
    for v in g.panelOf([2000.0], SemblanceAxis(startMs: 200, intervalMs: dt, count: 20)):
      doAssert v.isNaN, $v

  block fewer_than_two_traces:
    var g = oneEvent[float32]()
    for live in [1, 0]:
      for r in live ..< g.len: g.keys[r].status = tsDead
      var used: int
      let panel = g.panelOf(few, short, 40, keepAll, used)
      doAssert used == live
      for v in panel: doAssert v.isNaN, "one trace gave a semblance of " & $v

  block one_trace_in_part_of_the_window:
    # Two far traces, the second stretched beyond the mute until 1,000 ms:
    # around that time the window holds many samples of the first trace alone,
    # which fit any velocity. The two are noise, so 1 is never right.
    var g = cmpGather[float32](0, [600.0, 1326.65], 1000, dt)
    g.noise(1)
    let at = SemblanceAxis(startMs: 900, intervalMs: dt, count: 120)
    var judged = 0
    for v in g.panelOf([2000.0], at, 40, initNmoParams(maxStretch = 0.2), 2):
      if not v.isNaN:
        inc judged
        doAssert v < 0.95, $v
    doAssert judged > 10 and judged < 100, $judged

  block a_window_needs_every_time_from_0_on:
    # Eight zero-offset rows, the eighth from 20 ms to 100 ms only.
    var g = cmpGather[float32](0, newSeq[float64](8), 100, dt)
    g.noise(1)
    for j in 0 ..< 10: g.data[7, j] = 0
    for j in 51 ..< g.cols: g.data[7, j] = 0
    let at = SemblanceAxis(startMs: -20, intervalMs: dt, count: 71)
    let panel = g.panelOf([2000.0], at, 8, keepAll, 8)
    for k, v in panel:
      let t = -20 + float64(k) * dt
      # Judged: the five times of the window, those before 0 aside, all have 8.
      doAssert v.isNaN == not (t - 4 >= 20 and t + 4 <= 100), $t & " ms: " & $v
    let seven = g.panelOf([2000.0], at, 8, keepAll, 7)
    for k, v in seven: # times before 0 are not asked for traces
      let t = -20 + float64(k) * dt
      doAssert v.isNaN == not (t + 4 >= 0 and t + 4 <= 198), $t & " ms: " & $v

  block time_0_on_a_decimal_grid:
    # An axis start summed in steps of 0.1 ms puts time 0 a hair below 0; the
    # eighth row has no sample there, so the windows that hold it are NaN.
    var g = cmpGather[float64](0, newSeq[float64](8), 40, 0.1)
    for r in 0 ..< 8:
      for j in 0 ..< 40: g.data[r, j] = float64(j mod 7 + 1)
    g.data[7, 0] = 0
    var startMs = 0.0
    for before in 1 .. 60:
      startMs -= 0.1
      let at = SemblanceAxis(startMs: startMs, intervalMs: 0.1, count: before + 3)
      let panel = g.panelOf([2000.0], at, 0.3, keepAll, 8)
      for k in before - 1 .. before + 1: doAssert panel[k].isNaN, $before & " before, time " & $k
      doAssert panel[before + 2] == 1, $before & " before: " & $panel[before + 2]

  block one_sample_window_on_one_time_is_muted:
    var g = cmpGather[float32](0, [2000.0, 2100, 2200], 1000, dt)
    g.noise(1)
    let at = SemblanceAxis(startMs: 300, intervalMs: dt, count: 1)
    doAssert g.panelOf([2000.0], at, 1, initNmoParams(maxStretch = 0.3), 2)[0].isNaN
    doAssert not g.panelOf([2000.0], at, 1, keepAll, 2)[0].isNaN

  block axis_ends_do_not_matter:
    var g = oneEvent[float32]()
    g.noise(0.3)
    for p in [keepAll, initNmoParams(siLinear, 0.3, taperMs = 100)]:
      let whole = g.panelOf([1800.0, 2400], axis, 60, p)
      let part = SemblanceAxis(startMs: 500, intervalMs: 3 * dt, count: 40)
      let got = g.panelOf([1800.0, 2400], part, 60, p)
      for i in 0 .. 1:
        for k in 0 ..< part.count:
          let (a, b) = (got[i * part.count + k], whole[i * axis.count + 250 + 3 * k])
          doAssert a.isNaN == b.isNaN and (a.isNaN or abs(a - b) < 1e-5), $a & " and " & $b
    # Past the end of every trace there is nothing to judge.
    let late = SemblanceAxis(startMs: 1900, intervalMs: 20, count: 30)
    let tail = g.panelOf([2000.0], late)
    doAssert not tail[0].isNaN and tail[^1].isNaN

  block a_quiet_event_after_a_loud_one:
    # The window sums hold only what lies in the window: 1e12 in amplitude
    # apart, a difference of running sums would lose the quiet event.
    var g = cmpGather[float64](0, spread(24, 50, 1200), 1000, dt)
    g.addHyperbola(400, 2000, freqHz = 30, amp = 1e12)
    var quiet = cmpGather[float64](0, spread(24, 50, 1200), 1000, dt)
    quiet.addHyperbola(1400, 2000, freqHz = 30)
    for r in 0 ..< g.len:
      for j in 600 ..< g.cols: g.data[r, j] = quiet.data[r, j]
    let at = SemblanceAxis(startMs: 1400, intervalMs: dt, count: 1)
    let along = SemblanceAxis(startMs: 0, intervalMs: dt, count: 701)
    let got = g.panelOf([2000.0], along)[700]
    doAssert got > 0.99 and abs(got - quiet.panelOf([2000.0], at)[0]) < 1e-5, $got

  block stops_when_asked:
    let g = oneEvent[float32]()
    let meta = initChunkMeta(g.rows, dt)
    var ws = initWorkspace()
    ws.reserve(semblanceWorkspace(float32, g.len, dt, short, 40))
    var panel = newSeq[float32](few.len * short.count)
    for v in panel.mitems: v = -7
    var asked = 0
    var limit = 1
    let stop = proc (): bool {.gcsafe, raises: [].} =
      inc asked
      asked == limit
    template run(): int =
      semblanceInto(g.data, meta, few, short, 40, keepAll, panel, ws, stop)
    doAssert run() == Stopped and asked == 1
    for v in panel: doAssert v == -7, "stopped at once, but the panel was written"
    asked = 0
    limit = 3
    doAssert run() == Stopped and asked == 3
    asked = 0
    limit = 0
    doAssert run() == 48 and asked == few.len, "asked " & $asked & " times"
    doAssert sameBits(panel, g.panelOf(few, short)), "the workspace was left unusable"

  block allocates_nothing:
    let g = oneEvent[float32]()
    let meta = initChunkMeta(g.rows, dt)
    var ws = initWorkspace()
    ws.reserve(semblanceWorkspace(float32, g.len, dt, short, 40))
    var panel = newSeq[float32](few.len * short.count)
    let made = allocsIn:
      discard semblanceInto(g.data, meta, few, short, 40, keepAll, panel, ws)
    doAssert made == 0, $made & " allocations"

  block refusals:
    let g = oneEvent[float32]()
    let meta = initChunkMeta(g.rows, dt)
    var ws = initWorkspace()
    ws.reserve(semblanceWorkspace(float32, g.len, dt, axis, 40))
    var panel = newSeq[float32](axis.count)
    template refused(text: string, body: untyped) =
      block:
        var message = "nothing raised"
        try: discard body
        except ValueError as e: message = e.msg
        doAssert text in message, text & ": " & message
    proc run(vs: openArray[float64], at: SemblanceAxis, windowMs = 40.0, p = keepAll): int =
      semblanceInto(g.data, meta, vs, at, windowMs, p, panel, ws)
    doAssert run([2000.0], axis) == 48
    for v in [0.0, -2000, NaN, Inf]:
      refused("trial velocity 0 must be finite and positive"): run([v], axis)
    for v in [1e-200, 1e200]:
      refused("trial velocity 0 is out of range: 1/V²"): run([v], axis)
    refused("minTraces must be at least 2"):
      semblanceInto(g.data, meta, [2000.0], axis, 40, keepAll, panel, ws, minTraces = 1)
    refused("at least one trial velocity"): run([], axis)
    for w in [0.0, -1, NaN, Inf]: refused("windowMs must be"): run([2000.0], axis, w)
    for s in [NaN, Inf, -Inf]:
      refused("startMs must be"): run([2000.0], SemblanceAxis(startMs: s, intervalMs: dt, count: 9))
    for s in [0.0, -dt, NaN, Inf]:
      refused("intervalMs must be finite"): run([2000.0], SemblanceAxis(intervalMs: s, count: 9))
    for s in [1.0, 3, 5.001]:
      refused("whole number of sample intervals"):
        run([2000.0], SemblanceAxis(intervalMs: s, count: 900))
    refused("at least one time"): run([2000.0], SemblanceAxis(intervalMs: dt))
    let oneTime = SemblanceAxis(startMs: 1000, count: 1)
    for sampleMs in [-dt, 0.0, Inf, -Inf, NaN]:
      refused("dtMs must be finite and positive, got " & $sampleMs):
        semblanceWorkspace(float32, 48, sampleMs, oneTime, 40)
    # One time has no axis interval.
    var one = newSeq[float32](1)
    for s in [3.0, 0, -1, NaN, Inf]:
      let single = SemblanceAxis(startMs: 1000, intervalMs: s, count: 1)
      doAssert semblanceInto(g.data, meta, [2000.0], single, 40, keepAll, one, ws) == 48
      doAssert one[0] > 0.9
      let found = semblancePeaks(one, [2000.0], single, 0.3, 40, 1)
      doAssert found.unbracketed.len == 1 and found.unbracketed[0].timeMs == 1000, $found
    refused("the most is"): run([2000.0], SemblanceAxis(intervalMs: dt, count: int.high))
    refused("the most is"): run([2000.0], axis, 1e12)
    refused("the most is"): semblanceWorkspace(float32, 48, dt, axis, 1e12)
    refused("maxStretch must be positive"): run([2000.0], axis, 40, NmoParams())
    refused("dst holds"): run([2000.0, 2100], axis)
    refused("dst holds"): run([2000.0], SemblanceAxis(intervalMs: dt, count: 899))
    var small = initWorkspace()
    small.reserve(semblanceWorkspace(float32, g.len, dt, axis, 20))
    refused("reserve semblanceWorkspace"):
      semblanceInto(g.data, meta, [2000.0], axis, 40, keepAll, panel, small)
    refused("rows"):
      semblanceInto(rowBlock(g.data).sub(0 .. 5), meta, [2000.0], axis, 40, keepAll, panel, ws)

  peaks()

when isMainModule: main()
