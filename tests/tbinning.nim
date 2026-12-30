## CMP binning (stack/binning): header CDPs, a rotated 2D line, a rotated
## 3D grid (both handednesses) and header inline/crossline numbers binned
## from known synthetic geometry, bin locations round-tripping, edges, NaN,
## validation and no allocation.
## Geometry accessors failed to compile on the base. Returning the other
## axis or removing a kind check fails the spacing or NaN assertions.
## The midpoint fit failed without bin-size, coordinate, and extent validation,
## the two refusal checks, or the orientation toward the first midpoint.

import std/[algorithm, assertions, math, random]
import parseSEG
import processSEG
import utils/[allocs, synth]

proc main*() =
  func near(a, b: float64, tol = 1e-9): bool = abs(a - b) <= tol * max(1, abs(b))

  proc keysAt(x, y: float64): TraceKeys =
    result = initTraceKeys()
    result.cmpX = x
    result.cmpY = y
    result.status = tsLive

  block fit_straight_line:
    let x = [500.0, 503, 506, 509, 512]
    let y = [800.0, 804, 808, 812, 816]
    let fit = fitLineBinning(x, y, 5)
    doAssert fit.kind == lfFitted and fit.used == x.len
    let b = fit.binning
    doAssert b.kind == bnLine and b.len == x.len
    doAssert near(b.azimuthDeg, radToDeg(arctan2(3.0, 4.0)))
    doAssert near(fit.medianOffLine, 0) and near(fit.maxOffLine, 0)
    for i in 0..<x.len:
      doAssert b.binAt(x[i], y[i]) == i
      doAssert b.binOf(keysAt(x[i], y[i])) == i
    doAssert b.binAt(518, 824) == -1
    let edge = fitLineBinning([0.0, 0.5], [0.0, 0], 1)
    doAssert edge.binning.binAt(0.5, 0) == 1

  block fit_far_from_the_origin:
    # 2 m of line with 2 cm steps and 5 mm to either side: the scatter is
    # tiny beside coordinates of 6e6 m.
    proc fitAt(origin: float64): LineFit =
      var x, y: array[101, float64]
      for i in 0..<x.len:
        let along = 0.02 * float64(i)
        let across = if i mod 4 in [1, 2]: 0.005 else: -0.005
        x[i] = origin + 0.6 * along + 0.8 * across
        y[i] = origin + 0.8 * along - 0.6 * across
      fitLineBinning(x, y, 0.02)
    let near0 = fitAt(0)
    let far = fitAt(6e6)
    doAssert near0.kind == lfFitted and far.kind == lfFitted
    doAssert abs(far.binning.azimuthDeg - near0.binning.azimuthDeg) < 1e-4, "far azimuth"
    doAssert abs(far.medianOffLine - near0.medianOffLine) < 1e-6, "far median"
    doAssert abs(far.maxOffLine - near0.maxOffLine) < 1e-6, "far maximum"

  block fit_gentle_bend:
    var x, y: array[91, float64]
    x[0] = 650_000
    y[0] = 5_750_000
    for i in 1..<x.len:
      let bearing = degToRad(if i <= 60: 70.0 else: 75.0)
      x[i] = x[i - 1] + 25 * sin(bearing)
      y[i] = y[i - 1] + 25 * cos(bearing)
    var meanX, meanY: float64
    for i in 0..<x.len:
      meanX += x[i] / float64(x.len)
      meanY += y[i] / float64(y.len)
    proc misfit(bearing: float64): float64 =
      let a = degToRad(bearing)
      for i in 0..<x.len:
        let d = (x[i] - meanX) * cos(a) - (y[i] - meanY) * sin(a)
        result += d * d
    # Minimize squared perpendicular distances directly over the planted bearings.
    var lo = 70.0
    var hi = 75.0
    for _ in 0..<40:
      let a = (2 * lo + hi) / 3
      let b = (lo + 2 * hi) / 3
      if misfit(a) < misfit(b): hi = b
      else: lo = a
    let bearing = (lo + hi) / 2
    let a = degToRad(bearing)
    var distances: array[x.len, float64]
    for i in 0..<x.len:
      distances[i] = abs((x[i] - meanX) * cos(a) - (y[i] - meanY) * sin(a))
    distances.sort()
    let fit = fitLineBinning(x, y, 12.5)
    doAssert fit.kind == lfFitted and fit.used == x.len
    doAssert abs(fit.binning.azimuthDeg - bearing) < 0.01, "bend fit azimuth"
    doAssert abs(fit.medianOffLine - distances[x.len div 2]) < 0.1, "bend fit median"
    doAssert abs(fit.maxOffLine - distances[^1]) < 0.1, "bend fit maximum"
    for i in 0..<x.len:
      doAssert fit.binning.binAt(x[i], y[i]) >= 0, "bend midpoint excluded"

  block fit_right_angle:
    let fit = fitLineBinning([0.0, 90, 90, 90], [0.0, 0, 0, 90], 10)
    doAssert fit.kind == lfFitted and fit.used == 4
    doAssert near(fit.binning.azimuthDeg, 45)
    # Two midpoints at the vertex have equal weight, including in the median.
    doAssert near(fit.medianOffLine, 45 / sqrt(2.0))
    doAssert near(fit.maxOffLine, 45 / sqrt(2.0))
    let uneven = fitLineBinning([0.0, 90, 90, 0], [0.0, 0, 90, 0], 10)
    doAssert uneven.kind == lfFitted
    let a = degToRad(uneven.binning.azimuthDeg)
    var distances = [abs(-45 * cos(a) + 22.5 * sin(a)),
      abs(45 * cos(a) + 22.5 * sin(a)), abs(45 * cos(a) - 67.5 * sin(a)),
      abs(-45 * cos(a) + 22.5 * sin(a))]
    distances.sort()
    doAssert near(uneven.medianOffLine, (distances[1] + distances[2]) / 2)

  block fit_underdetermined:
    for n in 0..3:
      let fit = fitLineBinning(newSeq[float64](n), newSeq[float64](n), 10)
      doAssert fit.kind == lfTooFew and fit.used == n, "fewer than two distinct midpoints"
    let fit = fitLineBinning([0.0, 100, 0, 100], [0.0, 0, 100, 100], 10)
    doAssert fit.kind == lfNoDirection and fit.used == 4, "isotropic midpoints have no direction"

  block fit_bad_arguments:
    for size in [0.0, -1, NaN, Inf]:
      doAssertRaises ValueError: discard fitLineBinning([], [], size)
    doAssertRaises ValueError: discard fitLineBinning([], [0.0], 10)
    for bad in [NaN, Inf, NegInf]:
      for (x, y) in [([0.0, bad, 100], [0.0, 0, 0]), ([0.0, 0, 100], [0.0, bad, 0])]:
        var message = ""
        try:
          discard fitLineBinning(x, y, 10)
        except ValueError as e:
          message = e.msg
        doAssert message == "fitLineBinning: midpoint 1 must have finite coordinates", message
    doAssertRaises ValueError: discard fitLineBinning([0.0, 1], [0.0, 0], 1e-30)

  block fit_first_midpoint:
    for (x, y, bearing) in [([0.0, 0, 0], [60.0, 0, 80], 180.0),
        ([60.0, 0, 80], [0.0, 0, 0], 270.0)]:
      let fit = fitLineBinning(x, y, 10)
      doAssert fit.kind == lfFitted
      doAssert near(fit.binning.azimuthDeg, bearing), "bin zero is at the nearer end"
      doAssert fit.binning.binAt(x[2], y[2]) == 0
      doAssert fit.binning.binAt(x[1], y[1]) == 8

  proc checkGridRoundTrip(b: Binning; azimuth, along, across: float64; clockwise = true) =
    doAssert near(b.crosslineSpacing, along), "crossline spacing must be along the azimuth"
    doAssert near(b.inlineSpacing, across), "inline spacing must be across the azimuth"
    doAssert near(b.azimuthDeg, azimuth), "azimuth must match the grid bearing"
    let origin = b.location(0)
    let rebuilt = gridBinning(origin.x, origin.y, b.azimuthDeg,
      crosslineSpacing = b.crosslineSpacing, inlineSpacing = b.inlineSpacing,
      inlines = b.inlines, crosslines = b.crosslines, clockwise = clockwise)
    for i in 0..<b.len:
      let original = b.location(i)
      let copy = rebuilt.location(i)
      doAssert copy.x == original.x and copy.y == original.y, "rebuilt bin centre differs"
    let a = degToRad(azimuth)
    let c = degToRad(azimuth + (if clockwise: 90.0 else: -90.0))
    var rng = initRand(372)
    for _ in 0..<400:
      let u = rng.rand(-1.0 .. float64(b.crosslines)) * along
      let v = rng.rand(-1.0 .. float64(b.inlines)) * across
      let k = keysAt(origin.x + u * sin(a) + v * sin(c), origin.y + u * cos(a) + v * cos(c))
      doAssert b.binOf(k) == rebuilt.binOf(k), "rebuilt grid assigns a different bin"

  block grid_geometry_round_trip:
    for az in [0.0, 30.0, 90.0, 200.0, 359.5, -0.5, 719.5]:
      for (inlines, crosslines) in [(1, 5), (4, 1), (1, 1), (4, 5)]:
        for clockwise in [true, false]:
          let b = gridBinning(500, 800, az, 12.5, 7.75, inlines, crosslines, clockwise = clockwise)
          doAssert b.azimuthDeg == az
          checkGridRoundTrip(b, az, 12.5, 7.75, clockwise)

  block survey_grid_geometry_round_trip:
    for az in [0.0, 30.0, 90.0, 200.0, 359.5]:
      var g = initSurveyGeometry()
      let a = degToRad(az)
      g.addReceiver(1, 1, 1, 500, 800, 0)
      g.addReceiver(1, 2, 1, 500 + 50 * sin(a), 800 + 50 * cos(a), 0)
      g.addSource(2, 1, 1, 500, 800, 0)
      g.addSource(2, 2, 1, 500 + 60 * cos(a), 800 - 60 * sin(a), 0)
      let natural = surveyGrid(g, centre = false)
      doAssert natural.inlines == 2 and natural.crosslines == 2
      checkGridRoundTrip(natural, az, 25, 30)
      for (inlines, across) in [(1, 100.0), (4, 10.0)]:
        for (crosslines, along) in [(1, 100.0), (3, 12.5)]:
          let b = surveyGrid(g, binInline = along, binCrossline = across,
            azimuthDeg = az, centre = false)
          doAssert b.inlines == inlines and b.crosslines == crosslines
          checkGridRoundTrip(b, az, along, across)

  block line_and_header_geometry:
    let line = lineBinning(500, 800, 359.5, binSize = 12.5, count = 1)
    doAssert line.crosslineSpacing == 12.5, "line spacing must match binSize"
    doAssert line.inlineSpacing.isNaN, "a line has no spacing across it"
    doAssert line.azimuthDeg == 359.5, "line azimuth must match the line bearing"
    for header in [cdpBinning(1, 10), inlineCrosslineBinning(1, 2, 1, 3)]:
      doAssert header.crosslineSpacing.isNaN, "header bins have no crossline spacing"
      doAssert header.inlineSpacing.isNaN, "header bins have no inline spacing"
      doAssert header.azimuthDeg.isNaN, "header bins have no azimuth"

  block header_cdp:
    let b = cdpBinning(firstCdp = 101, count = 10, step = 2)
    doAssert b.kind == bnCdp and b.len == 10 and not b.is3D
    var k = initTraceKeys()
    for (cdp, want) in [(101.0, 0), (103, 1), (119, 9), (121, -1), (99, -1),
                        (102, 1), (101.9, 0), (NaN, -1)]:
      k.ensemble = cdp
      doAssert b.binOf(k) == want, $cdp
    doAssert b.location(3).cdp == 107 and b.location(3).x.isNaN

  block split_spread_shots_on_a_line:
    # Shots every 50 m along x into a split spread at 25 m: midpoints every
    # 12.5 m, binned by projection onto the line and by header CDP.
    var keys: seq[TraceKeys]
    var numbers: seq[float64]
    for s in 0..<8:
      let g = shotGather[float32](1000 + 50 * float64(s), splitSpread(12, 25,
          12.5), 4, 2)
      for k in g.keys:
        var kk = k
        let cdp = (kk.cmpX - 706.25) / 12.5 + 1 # CDP 1 at x = 706.25
        doAssert cdp == round(cdp)
        kk.ensemble = cdp
        keys.add kk
        numbers.add cdp
    let counts = newSeq[int](keys.len)
    let rows = rowsOf(keys, counts)
    let line = lineBinning(706.25, 0, azimuthDeg = 90, binSize = 12.5, count = 200)
    let hdr = cdpBinning(1, 200)
    var a = newSeq[int](keys.len)
    var c = newSeq[int](keys.len)
    binsInto(rows, line, a)
    binsInto(rows, hdr, c)
    for i in 0..<keys.len:
      doAssert a[i] == int(numbers[i]) - 1 and c[i] == a[i]
      doAssert line.location(a[i]).cdp == numbers[i]
      doAssert near(line.location(a[i]).x, keys[i].cmpX)

  block rotated_line:
    let az = 30.0
    let (ux, uy) = (sin(degToRad(az)), cos(degToRad(az)))
    let b = lineBinning(500, 800, az, binSize = 10, count = 50, firstCdp = 1001,
      maxOffLine = 15)
    var rng = initRand(3)
    for i in 0..<50:
      let along = float64(i) * 10 + rng.rand(-4.9 .. 4.9)
      let off = rng.rand(-14.9 .. 14.9)
      let k = keysAt(500 + along * ux + off * uy, 800 + along * uy - off * ux)
      doAssert b.binOf(k) == i, $i
      let loc = b.location(i)
      doAssert loc.cdp == 1001 + float64(i)
      doAssert near(loc.x, 500 + float64(i) * 10 * ux) and near(loc.y, 800 +
          float64(i) * 10 * uy)
    doAssert b.binOf(keysAt(500 + 20 * uy, 800 - 20 * ux)) == -1 # 20 m off the line
    doAssert b.binOf(keysAt(500 - 6 * ux, 800 - 6 * uy)) == -1 # before bin 0
    doAssert b.binOf(keysAt(500 + 5 * ux, 800 + 5 * uy)) == 1 # half-way: higher
    doAssert b.binOf(keysAt(NaN, 800)) == -1

  block rotated_grid:
    for clockwise in [true, false]:
      let az = 120.0
      let b = gridBinning(10_000, 20_000, az, crosslineSpacing = 25,
        inlineSpacing = 12.5, inlines = 6, crosslines = 9, firstInline = 1001,
        firstCrossline = 2001, clockwise = clockwise)
      doAssert b.kind == bnGrid and b.len == 54 and b.inlines == 6 and
          b.crosslines == 9 and b.is3D
      let (ux, uy) = (sin(degToRad(az)), cos(degToRad(az)))
      let va = degToRad(az + (if clockwise: 90.0 else: -90.0))
      let (vx, vy) = (sin(va), cos(va))
      var rng = initRand(5)
      for i in 0..<6:
        for j in 0..<9:
          let a = float64(j) * 25 + rng.rand(-12.4 .. 12.4)
          let c = float64(i) * 12.5 + rng.rand(-6.2 .. 6.2)
          let k = keysAt(10_000 + a * ux + c * vx, 20_000 + a * uy + c * vy)
          let bin = b.binOf(k)
          doAssert bin == i * 9 + j, $i & " " & $j & " " & $bin
          let loc = b.location(bin)
          doAssert loc.inline == 1001 + float64(i) and loc.crossline == 2001 +
              float64(j) and loc.cdp.isNaN
          doAssert near(loc.x, 10_000 + float64(j) * 25 * ux + float64(i) * 12.5 * vx)
          doAssert near(loc.y, 20_000 + float64(j) * 25 * uy + float64(i) * 12.5 * vy)
      # One bin past the last inline, and before the first crossline.
      doAssert b.binOf(keysAt(10_000 + 6 * 12.5 * vx, 20_000 + 6 * 12.5 * vy)) == -1
      doAssert b.binOf(keysAt(10_000 - 13 * ux, 20_000 - 13 * uy)) == -1

  block grid_handedness_pinned:
    # Azimuth 0: crosslines increase to the north (+y); clockwise inlines to
    # the east (+x), anticlockwise to the west.
    let cw = gridBinning(0, 0, 0, crosslineSpacing = 25, inlineSpacing = 12.5,
      inlines = 2, crosslines = 2)
    let ccw = gridBinning(100, 0, 0, 25, 12.5, 2, 2, clockwise = false)
    doAssert cw.binOf(keysAt(0, 25)) == 1 and cw.binOf(keysAt(12.5, 0)) == 2
    doAssert cw.binOf(keysAt(-12.5, 0)) == -1
    doAssert ccw.binOf(keysAt(87.5, 0)) == 2 and ccw.binOf(keysAt(112.5, 0)) == -1
    # Azimuth 90: crosslines to the east, clockwise inlines to the south.
    let east = gridBinning(0, 0, 90, 25, 12.5, 2, 2)
    doAssert east.binOf(keysAt(25, 0)) == 1 and east.binOf(keysAt(0, -12.5)) == 2
    doAssert abs(east.location(3).x - 25) < 1e-12 and abs(east.location(3).y +
        12.5) < 1e-12

  block header_inline_crossline:
    let b = inlineCrosslineBinning(1001, 3, 10, 4, inlineStep = 2,
      crosslineStep = 5)
    doAssert b.kind == bnInlineCrossline and b.len == 12
    var k = initTraceKeys()
    for (il, xl, want) in [(1001.0, 10.0, 0), (1003, 15, 5), (1005, 25, 11),
                           (1007, 10, -1), (1001, 30, -1), (NaN, 10, -1)]:
      k.inline = il
      k.crossline = xl
      doAssert b.binOf(k) == want, $il & " " & $xl
    let loc = b.location(5)
    doAssert loc.inline == 1003 and loc.crossline == 15 and loc.x.isNaN

  block numbering_steps:
    # Line and grid bins are numbered in steps: CDP firstCdp + i·cdpStep,
    # inline firstInline + i·inlineStep, crossline firstCrossline +
    # j·crosslineStep (1 by default, as before). The steps number the bins;
    # where a midpoint falls does not depend on them.
    let plain = lineBinning(500, 800, 30, binSize = 10, count = 50, firstCdp = 1001)
    let line = lineBinning(500, 800, 30, binSize = 10, count = 50, firstCdp = 1001,
      cdpStep = 2)
    for i in [0, 1, 17, 49]:
      doAssert plain.location(i).cdp == 1001 + float64(i)
      doAssert line.location(i).cdp == 1001 + 2 * float64(i)
      doAssert line.location(i).x == plain.location(i).x
    let k = keysAt(500 + 170 * sin(degToRad(30.0)), 800 + 170 * cos(degToRad(30.0)))
    doAssert line.binOf(k) == 17 and plain.binOf(k) == 17
    let half = lineBinning(0, 0, 90, 12.5, 4, firstCdp = 10, maxOffLine = 5,
      cdpStep = 0.5)
    doAssert half.location(3).cdp == 11.5
    let plainGrid = gridBinning(10_000, 20_000, 120, crosslineSpacing = 25,
      inlineSpacing = 12.5, inlines = 6, crosslines = 9, firstInline = 1001,
      firstCrossline = 2001)
    let grid = gridBinning(10_000, 20_000, 120, crosslineSpacing = 25,
      inlineSpacing = 12.5, inlines = 6, crosslines = 9, firstInline = 1001,
      firstCrossline = 2001, inlineStep = 2, crosslineStep = 5)
    for (i, j) in [(0, 0), (1, 0), (0, 1), (5, 8), (3, 4)]:
      let loc = grid.location(i * 9 + j)
      doAssert loc.inline == 1001 + 2 * float64(i) and loc.crossline == 2001 +
          5 * float64(j)
      let was = plainGrid.location(i * 9 + j)
      doAssert was.inline == 1001 + float64(i) and was.crossline == 2001 + float64(j)
      doAssert loc.x == was.x and loc.y == was.y
      doAssert grid.binAt(loc.x, loc.y) == i * 9 + j
    for bad in [0.0, -1, NaN, Inf]:
      doAssertRaises ValueError: discard lineBinning(0, 0, 0, 10, 10, cdpStep = bad)
      doAssertRaises ValueError: discard gridBinning(0, 0, 0, 25, 25, 2, 2,
          inlineStep = bad)
      doAssertRaises ValueError: discard gridBinning(0, 0, 0, 25, 25, 2, 2,
          crosslineStep = bad)

  block bin_edges:
    # A bin holds [centre − half a bin, centre + half a bin): the lower edge of
    # bin 0 is in, the upper edge of the last bin is out, and no position gives
    # a bin past the end. One ulp below an upper edge, u + 0.5 rounds up to the
    # next integer: with one bin on the axis that was bin `len`, which ended the
    # process in the stack accumulator of a prefetch worker.
    let below = 0.49999999999999994 # pred(0.5)
    doAssert below < 0.5 and below + 0.5 == 1.0
    let one = lineBinning(0, 0, 90, binSize = 1, count = 1)
    doAssert one.binAt(below, 0) == 0
    doAssert one.binAt(-0.5, 0) == 0 and one.binAt(0.5, 0) == -1
    doAssert one.binAt(-0.5000000000000001, 0) == -1
    let line = lineBinning(0, 0, 90, binSize = 10, count = 4)
    for (x, want) in [(-5.0, 0), (-5.000000000000001, -1), (4.999999999999999, 0),
                      (5.0, 1), (15.0, 2), (25.0, 3), (34.99999999999999, 3),
                      (35.0, -1)]:
      doAssert line.binAt(x, 0) == want, $x
    # Every position of a fine sweep over the line lands in 0 ..< len or −1.
    for i in -100 .. 4100:
      let bin = line.binAt(float64(i) * 0.01 - 5.5, 0)
      doAssert bin >= -1 and bin < line.len
    var k = initTraceKeys()
    let cdp = cdpBinning(firstCdp = 0, count = 1)
    k.ensemble = below
    doAssert cdp.binOf(k) == 0
    k.ensemble = -0.5
    doAssert cdp.binOf(k) == 0
    let cdps = cdpBinning(firstCdp = 0, count = 4)
    k.ensemble = below # nearer CDP 0 than CDP 1
    doAssert cdps.binOf(k) == 0
    k.ensemble = 0.5 # half-way: the higher one
    doAssert cdps.binOf(k) == 1
    k.ensemble = 3.4999999999999996
    doAssert cdps.binOf(k) == 3
    k.ensemble = 3.5
    doAssert cdps.binOf(k) == -1
    # A 3 × 1 grid: the crossline axis has one bin, so a crossline one ulp
    # below its upper edge must stay on its own inline (it gave the next
    # inline's bin, and bin 3 of 3 on the last inline).
    let grid = inlineCrosslineBinning(0, 3, 0, 1)
    for il in 0 .. 2:
      k.inline = float64(il)
      k.crossline = below
      doAssert grid.binOf(k) == il, $il
      k.crossline = -0.5
      doAssert grid.binOf(k) == il
      k.crossline = 0.5
      doAssert grid.binOf(k) == -1
    # The same on a grid of midpoints (on its first inline: off it, the
    # rotation's rounding moves a position by an ulp).
    let rot = gridBinning(0, 0, 90, crosslineSpacing = 1, inlineSpacing = 1,
      inlines = 3, crosslines = 1, clockwise = false)
    doAssert rot.binAt(below, 0) == 0 and rot.binAt(-0.5, 0) == 0
    doAssert rot.binAt(0.5, 0) == -1 and rot.binAt(0, 2.4) == 2
    var acc = initStackAccumulator[float32](cdp.len, 4, 2.0)
    k.ensemble = below
    doAssert acc.addLive(cdp.binOf(k), [0'f32, 1, 0, 0])

  block validation_and_allocation:
    doAssertRaises ValueError: discard cdpBinning(NaN, 10)
    doAssertRaises ValueError: discard cdpBinning(1, 0)
    doAssertRaises ValueError: discard cdpBinning(1, 10, step = 0)
    doAssertRaises ValueError: discard lineBinning(0, 0, 0, 0, 10)
    doAssertRaises ValueError: discard lineBinning(0, 0, NaN, 10, 10)
    doAssertRaises ValueError: discard lineBinning(0, 0, 0, 10, 10,
        maxOffLine = 0)
    doAssertRaises ValueError: discard gridBinning(0, 0, 0, 25, -1, 2, 2)
    doAssertRaises ValueError: discard gridBinning(0, 0, 0, 25, 25, 0, 2)
    doAssertRaises ValueError: discard gridBinning(0, 0, 0, 25, 25, high(int), 2)
    doAssertRaises ValueError: discard inlineCrosslineBinning(1, 2, 1, 2,
        crosslineStep = Inf)
    let b = cdpBinning(1, 4)
    doAssertRaises ValueError: discard b.location(4)
    doAssertRaises ValueError: discard b.location(-1)
    var g = cmpGather[float32](0, [100.0, 200], 4, 2, cdp = 2)
    var bins = newSeq[int](2)
    doAssert allocsIn(binsInto(g.rows, b, bins)) == 0
    doAssert bins == @[1, 1]
    let meta = initChunkMeta(g.rows, dtMs = 2)
    bins = @[0, 0]
    binsInto(meta, b, bins)
    doAssert bins == @[1, 1]
    var short = newSeq[int](1)
    doAssertRaises ValueError: binsInto(g.rows, b, short)

when isMainModule: main()
