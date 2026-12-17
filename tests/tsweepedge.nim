## The top frequency of a reference sweep matches the original arithmetic:
## every numeric field with == (NaN equal to NaN), the reason with the original
## sentence. Seeded random inputs, and the edges the comments name: no sweep,
## a record too short to read, a step end, no ramp, a tail after the sweep, a
## cut record, noise, a dB-per-octave law, three taper lengths, a law that
## gives no top, a fall that cannot be fitted, an uncertainty above
## UncertainFraction.
##
## The line's top (`lineTopHz`) matches its original arithmetic bit for bit on
## tracked and bare tracks, its window being `windowCycles` (D61), with the edges
## its doc names: no track, 19 and 20 points, a NaN edge, holes, the line lost,
## a falling sweep, no top, `minReferenceDb`, refusals. `plausible`,
## `markedTopHz` (any order, none to three, no allocation) and `roundedTop`
## at their limits.
##
## Broke one line and saw this fail, then restored: notBefore's max turned
## into min; weighShapes's weight sign flipped; readTop's direction sign flipped;
## lineTopHz's 20 points, its 1 % and its positive-top check; plausible's 0.995;
## markedTopHz's mean of two and its ordering; roundedTop's 0.005.

import std/[algorithm, assertions, math, random]
import processSEG
import utils/allocs

# The original arithmetic, under other names.
const
  srcUncertainFraction = 0.006
    ## an uncertainty (three standard errors) above this fraction of the top frequency marks
    ## the reading uncertain
  FallHigh = 0.5 # the fall is fitted from this fraction of the plateau's amplitude ...
  FallLow = 0.03 # ... to this one at the least (-30 dB), or the noise's reach, or the knee
  SlopeKnee = 0.35 # the fall ends where its steepness (in ln A) drops under this share of
                     # the steepest so far: a tail leaves the ramp there, as a gentle slope
  Shapes = [(false, 1.0), (false, 1.25), (false, 1.5), (false, 1.75), (false, 2.0),
    (false, 2.5), (false, 3.0), (false, 4.0), (true, 1.0), (true, 2.0)]
    ## the shapes of the end the fall is tried against, each making a straight line in time:
    ## a power of the time left, A ~ x^q (false, q), or a quarter sine to the power p,
    ## A ~ sin^p(pi x / 2) (true, p: p = 2 is the cosine squared ramp, the commonest one)
  Coverage = 3.0 # the stated uncertainty is this many standard errors
  ModelShare = 0.15 # of the extrapolated stretch, counted as error
  MisfitFloor = 0.001 # a fit's misfit below this share of its range tells no shapes apart
  OwnMisfit = 0.25 # shapes are told apart by more than this share of the best one's own misfit
  ExtrapolationShare = 0.1 # of the law's change beyond its fitted points, counted as error
  Overlap = 5.0 # track points counted as one in this many

type SrcReading = object
  ## `hz` NaN: no reading. `endMs` is where the sweep is taken to end (its top-frequency end).
  hz*: float64
  uncertaintyHz*: float64 = Inf
  uncertain*: bool
  endMs*: float64 = NaN
  lastMs*: float64 = NaN  ## the last point of the fall that was fitted
  rateHzS*: float64 = NaN ## the sweep's rate at its end, Hz per second
  why*: string            ## in plain words, when `uncertain` or there is no reading

type Poly = object
  ## a polynomial in u = (t - t0) / h fitted by least squares
  c: array[3, float64]
  inv: array[9, float64] # (XtX)^-1, row-major, of the degree + 1 first columns
  deg: int
  t0, h, s: float64      # the residuals' standard deviation `s`
  ok: bool

func srcMedian(v: openArray[float64]): float64 =
  if v.len == 0: return NaN
  let s = sorted(v)
  if s.len mod 2 == 1: s[s.len div 2] else: 0.5 * (s[s.len div 2 - 1] + s[s.len div 2])

func powers(u: float64): array[3, float64] = [1.0, u, u * u]

func fitPoly(ts, ys: openArray[float64]; deg: int): Poly =
  ## least squares of degree `deg` (1 or 2) with the outliers (beyond 3.5 median deviations)
  ## dropped, three rounds
  result = Poly(deg: deg, s: Inf)
  let m = deg + 1
  if ts.len < m + 2: return
  result.t0 = 0.5 * (ts[0] + ts[^1])
  result.h = max(1e-9, 0.5 * abs(ts[^1] - ts[0]))
  var keep = newSeq[bool](ts.len)
  for i in 0 ..< ts.len: keep[i] = true
  for round in 0 .. 3:
    var a: array[9, float64] # XtX
    var b: array[3, float64] # Xty
    var count = 0
    for i in 0 ..< ts.len:
      if keep[i]:
        inc count
        let p = powers((ts[i] - result.t0) / result.h)
        for r in 0 ..< m:
          b[r] += p[r] * ys[i]
          for c in 0 ..< m: a[r * m + c] += p[r] * p[c]
    if count < m + 2: return Poly(deg: deg, s: Inf)
    # Gauss-Jordan on [a | 1]
    var inv: array[9, float64]
    for r in 0 ..< m: inv[r * m + r] = 1.0
    for col in 0 ..< m:
      var piv = col
      for r in col + 1 ..< m:
        if abs(a[r * m + col]) > abs(a[piv * m + col]): piv = r
      if abs(a[piv * m + col]) < 1e-12: return Poly(deg: deg, s: Inf)
      if piv != col:
        for c in 0 ..< m:
          swap(a[piv * m + c], a[col * m + c])
          swap(inv[piv * m + c], inv[col * m + c])
      let d = a[col * m + col]
      for c in 0 ..< m:
        a[col * m + c] /= d
        inv[col * m + c] /= d
      for r in 0 ..< m:
        if r != col:
          let f = a[r * m + col]
          for c in 0 ..< m:
            a[r * m + c] -= f * a[col * m + c]
            inv[r * m + c] -= f * inv[col * m + c]
    result.inv = inv
    result.c = [0.0, 0.0, 0.0]
    for r in 0 ..< m:
      for c in 0 ..< m: result.c[r] += inv[r * m + c] * b[c]
    var res = newSeq[float64](ts.len)
    var ss = 0.0
    for i in 0 ..< ts.len:
      let p = powers((ts[i] - result.t0) / result.h)
      var f = 0.0
      for r in 0 ..< m: f += result.c[r] * p[r]
      res[i] = abs(ys[i] - f)
      if keep[i]: ss += res[i] * res[i]
    result.s = sqrt(ss / max(1.0, float64(count - m)))
    result.ok = true
    if round < 3:
      let lim = max(3.5 * 1.4826 * srcMedian(res), 1e-9)
      for i in 0 ..< ts.len: keep[i] = res[i] <= lim

func at(p: Poly; t: float64): float64 =
  let u = powers((t - p.t0) / p.h)
  for r in 0 .. p.deg: result += p.c[r] * u[r]

func slope(p: Poly; t: float64): float64 =
  ## d/dt
  let u = (t - p.t0) / p.h
  (p.c[1] + (if p.deg == 2: 2 * p.c[2] * u else: 0.0)) / p.h

func variance(p: Poly; t: float64): float64 =
  ## the prediction's variance at `t`, the points counted as one in `Overlap`
  let x = powers((t - p.t0) / p.h)
  let m = p.deg + 1
  var q = 0.0
  for r in 0 ..< m:
    for c in 0 ..< m: q += x[r] * p.inv[r * m + c] * x[c]
  p.s * p.s * q * Overlap

type Law = object
  ## the frequency law near the top: a polynomial in f or in ln f
  p: Poly
  logged: bool

func hz(l: Law; t: float64): float64 =
  if l.logged: exp(l.p.at(t)) else: l.p.at(t)

func rate(l: Law; t: float64): float64 =
  abs(if l.logged: l.hz(t) * l.p.slope(t) else: l.p.slope(t))

func sd(l: Law; t: float64): float64 =
  ## the standard error of the frequency at `t`
  let v = sqrt(l.p.variance(t))
  if l.logged: v * l.hz(t) else: v

func chooseLaw(ts, fs: openArray[float64]): Law =
  ## the best of a line and a parabola in f and in ln f by Akaike's criterion over the
  ## residuals in Hz (the worst tenth left out)
  var lf = newSeq[float64](fs.len)
  for i in 0 ..< fs.len: lf[i] = ln(fs[i])
  var best = Inf
  for logged in [false, true]:
    for deg in 1 .. 2:
      let p = fitPoly(ts, (if logged: lf else: @fs), deg)
      if p.ok:
        let cand = Law(p: p, logged: logged)
        var r2: seq[float64] = @[]
        for i in 0 ..< ts.len: r2.add (cand.hz(ts[i]) - fs[i]) ^ 2
        r2.sort()
        let keep = max(3, r2.len * 9 div 10)
        var rss = 0.0
        for i in 0 ..< keep: rss += r2[i]
        let aic = float64(keep) * ln(max(rss / float64(keep), 1e-30)) + 2.0 * float64(deg + 1)
        if aic < best:
          best = aic
          result = cand

func meanOf(cum: openArray[float64]; a, b: int): float64 =
  ## the mean of the values in `a ..< b` from their running sums, the range cut to the record
  let (lo, hi) = (max(0, a), min(cum.len - 1, b))
  if hi <= lo: 0.0 else: (cum[hi] - cum[lo]) / float64(hi - lo)

func srcNotBefore(tEnd, tLast: float64; dir: int): float64 =
  ## `tEnd` kept at or past `tLast`, the last point of the fall that was fitted, in the sweep's
  ## direction (`dir` 1: later in time, -1: earlier): the sweep does not end before its own
  ## envelope does.
  if dir > 0: max(tEnd, tLast) else: min(tEnd, tLast)

type SrcWeighed = object
  ## the shapes' roots weighed by their fits
  tEnd*: float64   ## the weighted root, kept at or past the last point fitted
  seSq*: float64   ## the weighted squared standard error of the roots that count
  spread*: float64 ## the standard deviation of the roots between the shapes
  best*: int       ## the shape that fits best

func srcWeighShapes(roots, sses, floors, rootSe: openArray[float64]; n: int;
    kCorr, tLast: float64; dir: int): SrcWeighed =
  ## The shapes weighted by how well each fits (a Gaussian likelihood: the misfit above the
  ## best one's over twice its floor, which includes the noise's share and a share of the
  ## range; the points overlap, so only one in `kCorr` of the `n` counts). The end is never
  ## short of the last point fitted.
  var sw, sr, sr2, se2 = 0.0
  var bestSse = Inf
  for v in sses: bestSse = min(bestSse, v)
  for qi in 0 ..< roots.len:
    if sses[qi] < sses[result.best]: result.best = qi
    if not roots[qi].isNaN:
      let fl = max(floors[qi], OwnMisfit * bestSse / float64(n))
      let w = exp(-(sses[qi] - bestSse) / (2.0 * fl * kCorr))
      sw += w
      sr += w * roots[qi]
      sr2 += w * roots[qi] * roots[qi]
      if w > 1e-3: se2 += w * rootSe[qi] ^ 2
  let mean = sr / sw
  result.spread = sqrt(max(0.0, sr2 / sw - mean * mean))
  result.seSq = se2 / sw
  # never short of the last point fitted
  result.tEnd = srcNotBefore(mean, tLast, dir)

func shapeAmp(sine: bool; q, y: float64): float64 =
  ## the amplitude a shape gives at the straight line's value `y` (0 at the end, 1 at one)
  let v = clamp(y, 0.0, 1.0)
  if sine: pow(sin(PI / 2 * v), q) else: pow(v, q)

proc srcReadTop(x: openArray[float32]; dtMs: float64; track: SweepTrack;
    extent: SweepExtent): SrcReading =
  ## The reference's top frequency: the end of the sweep where its frequency is highest.
  ## `x` is the reference's samples (the first at 0 ms), `track` its frequency track and
  ## `extent` its measured sweep and flat part (where the plateau is; no shape is assumed).
  result = SrcReading(hz: NaN, why: "the reference has no sweep to read")
  let n = x.len
  if n < 64 or not (dtMs > 0): return
  var ts, fs: seq[float64] = @[]
  for m in 0 ..< track.len:
    let f = track.referenceHz[m]
    if not f.isNaN and f > 0:
      ts.add track.timeMs[m] / 1000
      fs.add f
  if ts.len < 20: return
  let (e0, e1) = (extent.flatStartMs, extent.flatEndMs)
  if e0.isNaN or e1.isNaN: return
  # which end is the top: where the frequency is highest
  let tenth = max(5, ts.len div 10)
  let (fa, fb) = (srcMedian(fs[0 ..< tenth]), srcMedian(fs[^tenth .. ^1]))
  let dir = if fb > fa: 1 else: -1
  # the envelope: the analytic one of the record less its mean, squared, as running sums
  var mean = 0.0
  for v in x: mean += float64(v)
  mean /= float64(n)
  var xs = newSeq[float64](n)
  for j in 0 ..< n: xs[j] = float64(x[j]) - mean
  var env = newSeq[float64](n)
  block:
    let hp = initHilbertPlan(float64, n)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    hp.envelopeInto(xs, env, ws)
  var cum = newSeq[float64](n + 1)
  for j in 0 ..< n: cum[j + 1] = cum[j] + env[j] * env[j]
  let (jIn, jOut) = (clamp(int(round((if dir > 0: e0 else: e1) / dtMs)), 0, n - 1),
    clamp(int(round((if dir > 0: e1 else: e0) / dtMs)), 0, n - 1))
  let inside = (jOut - jIn) * dir
  let skip = min(int(round(200.0 / dtMs)), inside div 8)
  let reach = min(inside, int(round(800.0 / dtMs)))
  if inside < 100 or reach - skip < 50: return
  # the plateau's level and the noise in it: the squared envelope of a sweep in noise has the
  # mean m = A^2 + N and the variance 2 N A^2 + N^2 (N: the noise's share), so N follows from
  # the scatter about the trend
  # (the stretch is cut where the frequency falls under half the top: the envelope of a few low
  # cycles ripples, which is no noise)
  var rFar = jOut - dir * reach
  let top0 = max(fa, fb)
  var jf = jOut - dir * skip
  while (jf - dir * 10 - rFar) * dir > 0 and jf - dir * 10 >= 0 and jf - dir * 10 < n:
    let i = clamp(lowerBound(ts, float64(jf - dir * 10) * dtMs / 1000), 0, ts.len - 1)
    if fs[i] < 0.5 * top0: break
    jf -= dir * 10
  if abs(jf - (jOut - dir * skip)) >= 50: rFar = jf
  let (rA, rB) = (rFar, jOut - dir * skip)
  let (rLo, rHi) = (min(rA, rB), max(rA, rB))
  let m = meanOf(cum, rLo, rHi + 1)
  if not (m > 0): return
  let wt = max(5, int(round(100.0 / dtMs))) div 2 * 2 + 1
  func scatter(k: int): float64 =
    ## the variance of the squared envelope's `k`-sample means about their 100 ms mean
    for j in rLo .. rHi:
      var s = 0.0
      let (a, b) = (j - k div 2, j + k div 2 + 1)
      s = meanOf(cum, a, b) - meanOf(cum, j - wt div 2, j + wt div 2 + 1)
      result += s * s
    result /= float64(rHi - rLo + 1)
  let v = scatter(1) * float64(wt) / float64(wt - 1)
  var noise = m - sqrt(max(0.0, m * m - v))
  noise = min(noise, 0.9 * m)
  let level = m - noise
  # the correlation length of the squared envelope's noise, in samples
  let kb = max(3, int(round(10.0 / dtMs)))
  let rho = if v > 0: clamp(float64(kb) * scatter(kb) / v, 1.0, float64(kb)) else: 1.0
  # the window: wide enough that the lowest level the fall is fitted to stands 3 scatters above
  # the noise
  func reachOf(k: int): float64 =
    ## the lowest amplitude (of the plateau's) the noise leaves readable with `k` samples
    let neff = float64(k) / rho
    sqrt(9.0 * noise * (1.0 + sqrt(1.0 + neff / 9.0)) / neff / level)
  let kMax = max(3, int(round(400.0 / dtMs)))
  var k = max(3, int(round(6.0 / dtMs)))
  while k < kMax and reachOf(k) > 0.12: k = max(k + 1, int(float64(k) * 1.25))
  let lowest = max(FallLow, reachOf(k))
  let highest = clamp(4.0 * lowest, 0.3, FallHigh)
  var pe = newSeq[float64](n) # the squared amplitude as a share of the plateau's
  for j in 0 ..< n:
    pe[j] = max(0.0, meanOf(cum, j - k div 2, j + k div 2 + 1) - noise) / level
  # the plateau's top-side edge: from a point well inside it, to where the envelope falls
  # below half the plateau's level
  var jb = jOut - dir * skip
  while jb + dir >= 0 and jb + dir < n and pe[jb + dir] >= 0.5: jb += dir
  let tEdge = float64(jb) * dtMs / 1000
  # the law near the top: the last part of the plateau
  let plateauS = float64(abs(jb - jIn)) * dtMs / 1000
  let lawSpan = min(0.9 * plateauS, max(1.0, 0.3 * plateauS))
  var lt, lf: seq[float64] = @[]
  for i in 0 ..< ts.len:
    if (ts[i] - tEdge) * float64(dir) <= 0 and abs(tEdge - ts[i]) <= lawSpan:
      lt.add ts[i]
      lf.add fs[i]
  if lt.len < 20: return
  let law = chooseLaw(lt, lf)
  if not law.p.ok: return
  # the fall: from the plateau's edge outward while the envelope stays above `lowest`
  let width = float64(k) * dtMs / 1000
  var tAll, aAll: seq[float64] = @[]
  var j = jb
  var below = 0 # samples in a row under the lowest level
  var scanLast = tEdge
  while j + dir >= 0 and j + dir < n and below < max(3, k):
    j += dir
    let a = sqrt(pe[j])
    if a < lowest:
      inc below
    else:
      below = 0
      scanLast = float64(j) * dtMs / 1000
    tAll.add float64(j) * dtMs / 1000
    aAll.add max(a, 1e-9)
  var tt, aa: seq[float64] = @[]
  for i in 0 ..< tAll.len:
    if (tAll[i] - scanLast) * float64(dir) <= 0 and aAll[i] >= lowest and aAll[i] <= highest:
      tt.add tAll[i]
      aa.add aAll[i]
  # a step: the envelope is down to the fit's levels within two windows of the plateau's edge,
  # so there is no ramp to fit
  let kneeSpan = max(3, k)
  var step = false
  if tt.len > 0 and abs(tt[0] - tEdge) < 2.0 * width:
    tt.setLen 0
    aa.setLen 0
    step = true
  # the knee: a taper falls ever more steeply (in ln A) towards its end, a tail or a floor
  # leaves it as a gentle slope; the fall is kept to where its steepness (over `kneeSpan`
  # samples) stays above `SlopeKnee` of the steepest so far
  if tt.len > 2 * kneeSpan + 3:
    var steepest = 0.0
    var cut = tt.len
    for i in kneeSpan ..< tt.len - kneeSpan:
      let sl = abs(ln(aa[i - kneeSpan]) - ln(aa[i + kneeSpan])) /
        (2 * float64(kneeSpan) * dtMs / 1000)
      steepest = max(steepest, sl)
      if steepest > 0 and sl < SlopeKnee * steepest:
        cut = i
        break
    tt.setLen cut
    aa.setLen cut
  let tLast = if tt.len > 0: tt[^1] else: tEdge
  # each shape: the root of its straight line in time, its misfit and the noise's share of it
  var roots, sses, floors, spans, lineA, lineB, rootSe: seq[float64] = @[]
  let kCorr = float64(max(k, 2 * kneeSpan)) # the points are one in this many independent
  let nFit = tt.len
  var bestSse = Inf
  let relNoise = noise / level
  if nFit >= 4:
    let kEff = float64(max(k, 3)) * 1.5
    for (sine, q) in Shapes:
      var ys: seq[float64] = @[]
      var share = 0.0
      for a in aa:
        ys.add (if sine: arcsin(min(1.0, pow(a, 1.0 / q))) * 2.0 / PI else: pow(a, 1.0 / q))
        # scatter of the mean square (relative to the plateau's) and of the amplitude
        let sig = sqrt(2.0 / kEff * (relNoise * relNoise + 2.0 * relNoise * a * a)) +
          0.01 * a * a
        let da = sig / (2.0 * a)
        let sl = pow(a, 1.0 / q - 1.0) / q
        share += (da * (if sine: 2.0 / PI * sl / sqrt(max(1e-9, 1.0 - pow(a, 2.0 / q)))
          else: sl)) ^ 2
      let p = fitPoly(tt, ys, 1)
      if not p.ok or p.c[1] / p.h * float64(dir) > 0:
        roots.add NaN
        sses.add Inf
        floors.add 0.0
        spans.add 1.0
        lineA.add 0.0
        lineB.add 0.0
        rootSe.add Inf
      else:
        # y = c0 + c1 u, u = (t - t0) / h: the root is where y = 0
        let root = p.t0 - p.c[0] * p.h / p.c[1]
        let span = max(1e-9, abs(ys[0] - ys[^1]))
        roots.add root
        sses.add p.s * p.s * float64(tt.len - 2)
        spans.add span
        floors.add max(share / float64(tt.len), (MisfitFloor * span) ^ 2)
        lineA.add p.c[0] - p.c[1] * p.t0 / p.h
        lineB.add p.c[1] / p.h
        bestSse = min(bestSse, sses[^1])
        # the scatter is the larger of the fit's own, which a handful of points understates,
        # the noise's expected share and the misfit floor; the points are one in `kCorr`
        let sy = max(p.s, sqrt(floors[^1]))
        let neff = max(2.0, float64(tt.len) / kCorr)
        rootSe.add sy / abs(p.c[1] / p.h) *
          sqrt((1.0 + 3.0 * (root - p.t0) ^ 2 / (p.h * p.h)) / neff)
  var tEnd = NaN
  var sigT = Inf
  var why = ""
  if nFit >= 4 and bestSse < Inf:
    let weighed = srcWeighShapes(roots, sses, floors, rootSe, tt.len, kCorr, tLast, dir)
    let (bestAt, se2, spread) = (weighed.best, weighed.seSq, weighed.spread)
    tEnd = weighed.tEnd
    sigT = sqrt(se2 + spread ^ 2 + (ModelShare * abs(tEnd - tLast)) ^ 2 +
      (0.25 * width) ^ 2)
    # a ramp that ends on a floor, then a step: the best shape still has the envelope above the
    # lowest level two windows past the last point reached, the measured one is below it
    let (sine, q) = Shapes[bestAt]
    let probe = scanLast + float64(dir) * 2.0 * width
    let model = shapeAmp(sine, q, lineA[bestAt] + lineB[bestAt] * probe)
    let measured = sqrt(pe[clamp(int(round(probe * 1000.0 / dtMs)), 0, n - 1)])
    if model > 0.7 * lowest and measured < 0.5 * model and
        (tEnd - scanLast) * float64(dir) > 2.0 * width:
      let was = tEnd
      tEnd = scanLast
      sigT = max(sigT, 0.5 * abs(was - scanLast))
  else:
    # the fall could not be fitted: a step or no ramp ends at the plateau's edge; a fall the
    # envelope still follows beyond it ends no earlier than its last point, and the error is at
    # least what lies between
    tEnd = if step or abs(scanLast - tEdge) <= 2.5 * width: tEdge else: scanLast
    sigT = max(0.5 * width, abs(scanLast - tEdge))
    if not (step or abs(scanLast - tEdge) <= 2.5 * width):
      why = "the end taper of the sweep is too short or too noisy to be fitted"
  let est = law.hz(tEnd)
  if not (est > 0 and est < Inf):
    result.why = "the sweep's frequency law gives no top"
    return
  # the law taken beyond the points it was fitted to: a tenth of the change over that stretch,
  # times its length over the fitted one, is counted as error (a law of another form than the
  # parabola, or a ramp longer than the plateau's end part)
  let reachOut = min(2.0, abs(tEnd - tEdge) / max(1e-3, lt[^1] - lt[0]))
  let extra = ExtrapolationShare * abs(law.hz(tEnd) - law.hz(tEdge)) * reachOut
  let u = Coverage * sqrt(law.sd(tEnd) ^ 2 + extra ^ 2 + (law.rate(tEnd) * sigT) ^ 2)
  result = SrcReading(hz: est, uncertaintyHz: u, endMs: tEnd * 1000, lastMs: tLast * 1000,
    rateHzS: law.rate(tEnd))
  if why.len > 0 or u > srcUncertainFraction * est:
    result.uncertain = true
    result.why = if why.len > 0: why else: "the end of the sweep is not sure enough"

# The line's top as it was written, under another name; its window is
# `windowCycles`, the one window rule (D61).
func srcLineTopHz(track: SweepTrack; e: SweepExtent): float64 =
  result = NaN
  if e.startMs.isNaN or e.endMs.isNaN or e.flatStartMs.isNaN or e.flatEndMs.isNaN: return
  var ts, fs: seq[float64] = @[]
  for m in 0 ..< track.len:
    let (t, f) = (track.timeMs[m], track.referenceHz[m])
    if not f.isNaN and f > 0 and t >= e.flatStartMs and t <= e.flatEndMs:
      ts.add t / 1000
      fs.add f
  if ts.len < 20: return
  func line(xs, ys: seq[float64]): (float64, float64) =
    var (sx, sy, sxx, sxy) = (0.0, 0.0, 0.0, 0.0)
    for i in 0 ..< xs.len:
      sx += xs[i]
      sy += ys[i]
      sxx += xs[i] * xs[i]
      sxy += xs[i] * ys[i]
    let n = float64(xs.len)
    let d = n * sxx - sx * sx
    if d == 0: return (sy / n, 0.0)
    let b = (n * sxy - sx * sy) / d
    ((sy - b * sx) / n, b)
  var lf: seq[float64] = @[]
  for f in fs: lf.add ln(f)
  let (a1, b1) = line(ts, fs)
  let (a2, b2) = line(ts, lf)
  var (e1, e2) = (0.0, 0.0)
  for i in 0 ..< ts.len:
    e1 += (a1 + b1 * ts[i] - fs[i]) ^ 2
    e2 += (exp(a2 + b2 * ts[i]) - fs[i]) ^ 2
  let rising = fs[^1] > fs[0]
  let share = 2 / PI * arcsin(sqrt(pow(10.0, -abs(TrackParams().minReferenceDb) / 20)))
  let more = share / (1 - share)
  func predict(t: float64): float64 =
    if e1 <= e2: a1 + b1 * t else: exp(a2 + b2 * t)
  let (p0, flatStart, flatEnd) = (TrackParams(), e.flatStartMs, e.flatEndMs)
  var edge = if rising: flatEnd else: flatStart
  var lost = false
  for k in 0 ..< track.len:
    let m = if rising: k else: track.len - 1 - k
    let (t, f) = (track.timeMs[m], track.referenceHz[m])
    if not ((rising and t <= flatEnd) or (not rising and t >= flatStart)):
      if (rising and t > e.endMs) or (not rising and t < e.startMs): break
      if f.isNaN: break
      if abs(f - predict(t / 1000)) > 0.01 * f:
        lost = true
        break
      edge = t
  let endHz = max(1.0, if rising: fs[^1] else: fs[0])
  let slack = 500.0 * float64(windowCycles(p0, endHz)) / endHz
  let toEnd = abs((if rising: e.endMs - edge else: edge - e.startMs) - slack)
  let clean = toEnd <= 0.25 * slack
  let reach = if lost: slack else: 0.0
  let endMs = if clean: e.endMs else: min(e.endMs, edge + reach)
  let startMs = if clean: e.startMs else: max(e.startMs, edge - reach)
  let at = (if rising: endMs + more * max(0.0, endMs - flatEnd)
    else: startMs - more * max(0.0, flatStart - startMs)) / 1000
  let est = if e1 <= e2: a1 + b1 * at else: exp(a2 + b2 * at)
  if not (est > 0 and est < Inf): return
  result = est

proc sentence(w: TopReason): string =
  case w
  of tpNone: ""
  of tpNoSweep: "the reference has no sweep to read"
  of tpTaperShort: "the end taper of the sweep is too short or too noisy to be fitted"
  of tpNoTop: "the sweep's frequency law gives no top"
  of tpNotSure: "the end of the sweep is not sure enough"

func sameFloat(a, b: float64): bool =
  a == b or (a.isNaN and b.isNaN)

proc sameReading(a: TopReading; b: SrcReading): bool =
  sameFloat(a.hz, b.hz) and sameFloat(a.uncertaintyHz, b.uncertaintyHz) and
    a.uncertain == b.uncertain and sameFloat(a.endMs, b.endMs) and
    sameFloat(a.lastMs, b.lastMs) and sameFloat(a.rateHzS, b.rateHzS) and
    sentence(a.why) == b.why

proc sameWeighed(a: Weighed; b: SrcWeighed): bool =
  sameFloat(a.tEnd, b.tEnd) and sameFloat(a.seSq, b.seSq) and
    sameFloat(a.spread, b.spread) and a.best == b.best

proc gauss(rng: var Rand): float64 =
  sqrt(-2.0 * ln(max(1e-12, rng.rand(1.0)))) * cos(2.0 * PI * rng.rand(1.0))

proc tracked(x: seq[float32]; dtMs: float64): tuple[track: SweepTrack; extent: SweepExtent] =
  let tp = initSweepTrackPlan(float32, TrackParams(), dtMs, x.len)
  var ws = initWorkspace()
  ws.reserve(tp.workspaceSize)
  var reference = initSweepReference(tp)
  result.track = initSweepTrack(tp)
  tp.referenceInto(x, reference, ws)
  tp.trackInto(x, reference, result.track, ws)
  result.extent = reference.extent

proc bareTrack(n: int; f: float64): SweepTrack =
  result.timeMs = newSeq[float64](n)
  result.referenceHz = newSeq[float64](n)
  for i in 0 ..< n:
    result.timeMs[i] = float64(i) * 10
    result.referenceHz[i] = f

proc main*() =
  block sentences:
    doAssert sentence(tpNone) == ""
    doAssert sentence(tpNoSweep) == "the reference has no sweep to read"
    doAssert sentence(tpTaperShort) ==
      "the end taper of the sweep is too short or too noisy to be fitted"
    doAssert sentence(tpNoTop) == "the sweep's frequency law gives no top"
    doAssert sentence(tpNotSure) == "the end of the sweep is not sure enough"

  block not_before:
    # Kept at or past the last fitted point: later in time, or earlier.
    doAssert notBefore(1.0, 2.0, 1) == 2.0
    doAssert notBefore(3.0, 2.0, 1) == 3.0
    doAssert notBefore(1.0, 2.0, -1) == 1.0
    doAssert notBefore(3.0, 2.0, -1) == 2.0
    doAssert notBefore(2.0, 2.0, 1) == 2.0
    doAssert notBefore(1.0, 2.0, 0) == 1.0
    doAssert sameFloat(notBefore(NaN, 1.0, 1), srcNotBefore(NaN, 1.0, 1))
    doAssert sameFloat(notBefore(1.0, NaN, -1), srcNotBefore(1.0, NaN, -1))
    var rng = initRand(20261123)
    for _ in 0 ..< 200:
      let tEnd = rng.rand(20.0) - 10.0
      let tLast = rng.rand(20.0) - 10.0
      let dir = int(rng.rand(3.0)) - 1
      doAssert notBefore(tEnd, tLast, dir) == srcNotBefore(tEnd, tLast, dir)

  block weigh_shapes:
    proc check(roots, sses, floors, rootSe: openArray[float64]; n: int;
        kCorr, tLast: float64; dir: int) =
      let a = weighShapes(roots, sses, floors, rootSe, n, kCorr, tLast, dir)
      let b = srcWeighShapes(roots, sses, floors, rootSe, n, kCorr, tLast, dir)
      doAssert sameWeighed(a, b), "weighShapes " & $a.tEnd & " " & $b.tEnd
    # The end is never short of the last point fitted.
    check([1.0, 1.2], [0.01, 0.02], [0.01, 0.01], [0.1, 0.1], 8, 3.0, 5.0, 1)
    doAssert weighShapes([1.0, 1.2], [0.01, 0.02], [0.01, 0.01], [0.1, 0.1],
      8, 3.0, 5.0, 1).tEnd == 5.0
    check([4.0, 4.2], [0.01, 0.01], [0.01, 0.01], [0.05, 0.05], 8, 2.0, 3.0, -1)
    doAssert weighShapes([4.0, 4.2], [0.01, 0.01], [0.01, 0.01], [0.05, 0.05],
      8, 2.0, 3.0, -1).tEnd == 3.0
    # A root that is not a number does not count; an empty set neither.
    check([NaN, 2.0], [Inf, 0.01], [0.0, 0.01], [Inf, 0.2], 6, 2.0, 1.0, 1)
    check(newSeq[float64](0), newSeq[float64](0), newSeq[float64](0),
      newSeq[float64](0), 0, 1.0, 0.0, 1)
    check([3.0], [0.2], [0.05], [0.4], 4, 1.5, 0.0, 1)
    var rng = initRand(20261123)
    for _ in 0 ..< 80:
      let n = 1 + int(rng.rand(8.0))
      var roots, sses, floors, rootSe = newSeq[float64](n)
      for i in 0 ..< n:
        roots[i] = if rng.rand(1.0) < 0.15: NaN else: rng.rand(10.0) - 2.0
        sses[i] = if roots[i].isNaN: Inf else: 0.001 + rng.rand(1.0)
        floors[i] = 0.0001 + rng.rand(0.05)
        rootSe[i] = if roots[i].isNaN: Inf else: rng.rand(0.5)
      check(roots, sses, floors, rootSe, n + int(rng.rand(4.0)),
        1.0 + rng.rand(6.0), rng.rand(8.0) - 1.0, if rng.rand(1.0) < 0.5: 1 else: -1)
    doAssertRaises(ValueError):
      discard weighShapes([1.0], [1.0, 2.0], [1.0], [1.0], 4, 1.0, 0.0, 1)
    doAssertRaises(ValueError):
      discard weighShapes([1.0], [1.0], [1.0, 2.0], [1.0], 4, 1.0, 0.0, 1)
    doAssertRaises(ValueError):
      discard weighShapes([1.0], [1.0], [1.0], [1.0, 2.0], 4, 1.0, 0.0, 1)

  block read_top:
    var seen: set[TopReason]
    proc check(label: string; x: seq[float32]; dtMs: float64; track: SweepTrack;
        extent: SweepExtent) =
      let a = readTop(x, dtMs, track, extent)
      let b = srcReadTop(x, dtMs, track, extent)
      doAssert sameReading(a, b), label & " hz " & $a.hz & " / " & $b.hz &
        " why " & $a.why & " / " & b.why
      seen.incl a.why

    # Too short to read, or no sweep: the early returns the comments name.
    check("short samples", newSeq[float32](32), 2.0, bareTrack(0, 0), SweepExtent())
    check("bad interval", newSeq[float32](80), 0.0, bareTrack(30, 40.0), SweepExtent())
    check("negative interval", newSeq[float32](80), -2.0, bareTrack(30, 40.0), SweepExtent())
    check("few track points", newSeq[float32](200), 2.0, bareTrack(8, 40.0), SweepExtent())
    var nanExtent = SweepExtent(startMs: 0, endMs: 400, flatStartMs: NaN, flatEndMs: 300)
    check("flat part unknown", newSeq[float32](200), 2.0, bareTrack(40, 40.0), nanExtent)
    let shortFlat = SweepExtent(startMs: 0, endMs: 400, flatStartMs: 10, flatEndMs: 40)
    check("flat part too short", newSeq[float32](400), 2.0, bareTrack(40, 40.0), shortFlat)

    proc finish(label: string; spec: SweepSpec; x: seq[float32]) =
      let tr = tracked(x, spec.dtMs)
      check(label, x, spec.dtMs, tr.track, tr.extent)

    var noiseRng = initRand(20261123)
    for te in [80.0, 250.0, 500.0]:
      let tap = initSweepTaper(te, te, tpCos2)
      for (law, spec) in [("lin", linearSweep(8, 80, 4000, 2, tap)),
          ("oct", dbPerOctaveSweep(8, 80, 4000, 2, 6, tap))]:
        let name = law & " " & $te
        finish(name, spec, spec.sweepSamples(float32))
        var noisy = spec.sweepSamples(float32)
        for v in noisy.mitems: v += float32(0.08 * gauss(noiseRng))
        finish(name & " noise", spec, noisy)
        var tailed = spec.sweepSamples(float32)
        let n0 = tailed.len
        let tail = int(300.0 / spec.dtMs)
        tailed.setLen(n0 + tail)
        for j in 0 ..< tail:
          let t = float64(j) * spec.dtMs / 1000
          tailed[n0 + j] = float32(0.25 * exp(-t / 0.05) * sin(2 * PI * spec.f2Hz * t))
        finish(name & " tail", spec, tailed)
        var cut = spec.sweepSamples(float32)
        cut.setLen(max(2, cut.len * 7 div 10))
        finish(name & " cut", spec, cut)

    # A ramp that ends on a step, or on none, ends at the last point reached.
    let stepSpec = linearSweep(8, 80, 4000, 2, initSweepTaper(200, 0, tpCos2))
    finish("step", stepSpec, stepSpec.sweepSamples(float32))
    let noneSpec = linearSweep(8, 80, 4000, 2, noTaper())
    finish("no ramp", noneSpec, noneSpec.sweepSamples(float32))
    let down = linearSweep(80, 8, 4000, 2, initSweepTaper(250, 250, tpCos2))
    finish("down", down, down.sweepSamples(float32))

    # The envelope stays above the fit's band: the fall cannot be fitted.
    var held = stepSpec.sweepSamples(float32)
    let h0 = held.len
    let extra = int(400.0 / stepSpec.dtMs)
    held.setLen(h0 + extra)
    for j in 0 ..< extra:
      let t = float64(h0 + j) * stepSpec.dtMs / 1000
      held[h0 + j] = float32(0.35 * sin(2 * PI * stepSpec.f2Hz * t))
    finish("hold", stepSpec, held)

    # The law, taken past its points, is not a frequency.
    block no_top:
      let spec = linearSweep(8, 80, 4000, 2, initSweepTaper(200, 300, tpCos2))
      var x = spec.sweepSamples(float32)
      let n0 = x.len
      let extra = int(1500.0 / spec.dtMs)
      x.setLen(n0 + extra)
      for j in 0 ..< extra: x[n0 + j] = 0.02'f32
      var tr = tracked(x, spec.dtMs)
      let n = tr.track.len
      for i in 0 ..< n:
        let t = tr.track.timeMs[i]
        let f = 40.0 - 0.05 * (t - 2800)
        tr.track.referenceHz[i] = if t < 2000: 8.0 elif f > 0.05: f else: NaN
      let tenth = max(5, n div 10)
      for i in n - tenth ..< n: tr.track.referenceHz[i] = 60.0
      check("no top", x, spec.dtMs, tr.track, tr.extent)

    # A clean linear sweep is a reading; a record under 64 samples is not.
    let clean = linearSweep(8, 80, 4000, 2, initSweepTaper(200, 200, tpCos2))
    let cx = clean.sweepSamples(float32)
    let cr = tracked(cx, clean.dtMs)
    let got = readTop(cx, clean.dtMs, cr.track, cr.extent)
    doAssert got.hz > 70 and got.hz < 90, "a linear sweep's top, got " & $got.hz
    doAssert got.why == tpNone

    var rng = initRand(7)
    for i in 0 ..< 4:
      let f1 = 6.0 + rng.rand(8.0)
      let f2 = 50.0 + rng.rand(40.0)
      let te = 60.0 + rng.rand(200.0)
      let tap = initSweepTaper(te, te, tpCos2)
      let spec = if i mod 2 == 0: linearSweep(f1, f2, 4000, 2, tap)
        else: dbPerOctaveSweep(f1, f2, 4000, 2, rng.rand(4.0), tap)
      var x = spec.sweepSamples(float32)
      if i == 3:
        x.setLen(x.len * 3 div 4)
      finish("rand " & $i, spec, x)

    doAssert tpNone in seen
    doAssert tpNoSweep in seen
    doAssert tpTaperShort in seen
    doAssert tpNoTop in seen
    doAssert tpNotSure in seen

    var bad = bareTrack(5, 10.0)
    bad.referenceHz.setLen(4)
    doAssertRaises(ValueError):
      discard readTop(newSeq[float32](80), 2.0, bad, SweepExtent())

  block line_top:
    # The line's top against the arithmetic as it was written, bit for bit, on tracked
    # sweeps (up, down, a law in dB per octave, a cut record, noise after the end) and on
    # bare tracks with the edges the doc names.
    proc check(label: string; track: SweepTrack; e: SweepExtent) =
      let a = lineTopHz(track, e)
      let b = srcLineTopHz(track, e)
      doAssert sameFloat(a, b), label & ": " & $a & " / " & $b
    var finite = 0
    proc checkSweep(label: string; spec: SweepSpec; cut = 1.0; noise = 0.0) =
      var x = spec.sweepSamples(float32)
      if cut < 1: x.setLen(int(float64(x.len) * cut))
      if noise > 0:
        var rng = initRand(11)
        x.setLen(x.len + 1500)
        for v in x.mitems: v += float32(noise * gauss(rng))
      let r = tracked(x, spec.dtMs)
      check(label, r.track, r.extent)
      if lineTopHz(r.track, r.extent) > 0: inc finite
    let tap = initSweepTaper(200, 200, tpCos2)
    checkSweep("up", linearSweep(8, 80, 4000, 2, tap))
    checkSweep("down", linearSweep(80, 8, 4000, 2, tap))
    checkSweep("db per octave", dbPerOctaveSweep(6, 90, 5000, 1, 3, tap))
    checkSweep("cut", linearSweep(8, 80, 4000, 2, tap), cut = 0.8)
    checkSweep("noise after", linearSweep(10, 70, 4000, 2, tap), noise = 0.05)
    var rng = initRand(5)
    for i in 0 ..< 6:
      let te = 60.0 + rng.rand(400.0)
      let (f1, f2) = (6.0 + rng.rand(10.0), 40.0 + rng.rand(60.0))
      let spec = if i mod 2 == 0: linearSweep(f1, f2, 2.0 * float64(1500 + rng.rand(1500)), 2,
          initSweepTaper(te, te, tpCos2))
        else: dbPerOctaveSweep(f2, f1, 4000, 2, rng.rand(4.0), initSweepTaper(te, te, tpCos2))
      checkSweep("rand " & $i, spec)
    doAssert finite >= 9, "tracked sweeps with a top: " & $finite

    # A clean rising track: the top lies past the flat part's end, near the line's value.
    let ext = SweepExtent(startMs: 0, endMs: 1000, flatStartMs: 100, flatEndMs: 900)
    var up = bareTrack(101, 0)
    for i in 0 ..< up.len: up.referenceHz[i] = 10 + 0.05 * up.timeMs[i]
    let top = lineTopHz(up, ext)
    doAssert top > 55 and top < 70, $top
    check("bare up", up, ext)
    # No track, a short row (19 points of the flat part), NaN edges, NaN or zero points.
    doAssert lineTopHz(SweepTrack(), ext).isNaN
    let short = SweepExtent(startMs: 0, endMs: 1000, flatStartMs: 100, flatEndMs: 280)
    doAssert lineTopHz(up, short).isNaN, "19 points"
    doAssert not lineTopHz(up, SweepExtent(startMs: 0, endMs: 1000, flatStartMs: 100,
      flatEndMs: 290)).isNaN, "20 points"
    for broken in [SweepExtent(endMs: 1000, flatStartMs: 100, flatEndMs: 900),
        SweepExtent(startMs: 0, flatStartMs: 100, flatEndMs: 900),
        SweepExtent(startMs: 0, endMs: 1000, flatEndMs: 900),
        SweepExtent(startMs: 0, endMs: 1000, flatStartMs: 100)]:
      doAssert lineTopHz(up, broken).isNaN
    proc holed(first: int): SweepTrack =
      # the flat part's points from `first` on (and every one after it) NaN or 0
      result = up
      for i in first ..< up.len: result.referenceHz[i] = if i mod 2 == 0: NaN else: 0
    doAssert lineTopHz(holed(29), ext).isNaN, "19 points with a frequency"
    doAssert not lineTopHz(holed(30), ext).isNaN, "20 points with a frequency"
    check("holes", holed(30), ext)
    # The line lost past the flat part (a jump of more than 1 %): the end is a half window on.
    var jump = up
    for i in 93 ..< jump.len: jump.referenceHz[i] *= 1.5
    check("lost", jump, ext)
    doAssert lineTopHz(jump, ext) < top
    # A falling track reads its top at the start.
    var down = bareTrack(101, 0)
    for i in 0 ..< down.len: down.referenceHz[i] = 60 - 0.05 * down.timeMs[i]
    check("bare down", down, ext)
    doAssert lineTopHz(down, ext) > 60
    # A line that gives no top: the last point above the first, the line falling through 0
    # before the sweep's end (2 Hz there: a half window of 1000 ms, the points end clean).
    var dive = bareTrack(91, 0)
    for i in 0 ..< dive.len: dive.referenceHz[i] = 100 - 98 * (dive.timeMs[i] - 100) / 800
    dive.referenceHz[10] = 1
    let diveExt = SweepExtent(startMs: 0, endMs: 1900, flatStartMs: 100, flatEndMs: 900)
    doAssert lineTopHz(dive, diveExt).isNaN, "a negative top: " & $lineTopHz(dive, diveExt)
    check("no top", dive, diveExt)
    # The taper's share follows `minReferenceDb`.
    doAssert lineTopHz(up, ext, TrackParams(minReferenceDb: -20)) > top
    var bad = up
    bad.referenceHz.setLen(100)
    doAssertRaises(ValueError):
      discard lineTopHz(bad, ext)
    doAssertRaises(ValueError):
      discard lineTopHz(up, ext, TrackParams(cycles: 1))

  block plausible_marked_rounded:
    doAssert plausible(100, NaN, 250)
    doAssert not plausible(0, NaN, 250)
    doAssert not plausible(250, NaN, 250), "at Nyquist"
    doAssert not plausible(NaN, NaN, 250)
    doAssert plausible(99.5, 100, 250), "0.995 of the chord"
    doAssert not plausible(99.49, 100, 250)
    # median of three, mean of two, the one, none
    for (a, b, c) in [(90.0, 95.0, 100.0), (90.0, 100.0, 95.0), (95.0, 90.0, 100.0),
        (95.0, 100.0, 90.0), (100.0, 90.0, 95.0), (100.0, 95.0, 90.0)]:
      doAssert markedTopHz(a, b, c, NaN, 250) == 95, "the median in any order"
    doAssert markedTopHz(90, 300, 100, NaN, 250) == 95
    doAssert markedTopHz(NaN, 300, 100, NaN, 250) == 100
    doAssert markedTopHz(NaN, 300, -1, NaN, 250).isNaN
    doAssert markedTopHz(90, 120, 100, 100, 250) == 110, "90 is below the chord"
    let count = allocsIn:
      discard markedTopHz(90, 100, 95, NaN, 250)
    doAssert count == 0, $count & " allocations"
    doAssert roundedTop(220.4) == 220
    doAssert roundedTop(200.9) == 201, "within 0.5 % of a whole hertz"
    doAssert roundedTop(20.09) == 20
    doAssert roundedTop(20.11) == 20.1, "0.11 from 20 is more than 0.5 % of 20.11"
    doAssert roundedTop(20.4) == 20.4
    doAssert roundedTop(NaN).isNaN
    doAssert roundedTop(-3.2) == -3.2

when isMainModule: main()
