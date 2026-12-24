## The mirror query against midpoint distances and the offset choice against
## nearest unused traces. Seen fail with empty queries and empty offset picks.
## The radius limit fails with the former scaling path restored.
## The grid tests fail without the cell cap, fine cell indexing, empty grid
## checks or box rejection.

import std/[algorithm, assertions, importutils, math, random]
import processSEG
import utils/allocs

func xy(x, y: float64): SurveyPoint =
  SurveyPoint(x: x, y: y)

proc orderedHits(index: ReceiverIndex, source, place: SurveyPoint): seq[int] =
  for i in index.receiversNear(source, place):
    result.add i

proc hits(index: ReceiverIndex, source, place: SurveyPoint): seq[int] =
  result = index.orderedHits(source, place)
  result.sort()

func cellOrder(position: SurveyPoint, width: float64; i: int): (float64, float64, int) =
  (floor(position.x / width), floor(position.y / width), i)

proc main*() =
  block mirror_edges:
    let receivers = [xy(179, 0), xy(180, 0), xy(200, 0), xy(220, 0), xy(221, 0),
      xy(212, 16), xy(212, 17), xy(0, 0), xy(219, 19), xy(200, 0)]
    let index = initReceiverIndex(receivers, 10)
    doAssert index.hits(xy(0, 0), xy(100, 0)) == @[1, 2, 3, 5, 9],
      "mirror centre, closed circle, and coincident receivers"

  block line:
    let index = initReceiverIndex([xy(-31, 0), xy(-30, 0), xy(-20, 0),
      xy(-10, 0), xy(-9, 0)], 5)
    doAssert index.hits(xy(30, 0), xy(5, 0)) == @[1, 2, 3], "negative cells on a 2D line"
    doAssert index.hits(xy(30, 0), xy(500, 0)).len == 0, "no receivers at a distant place"

  block random_survey:
    var rng = initRand(0x513)
    var receivers: array[300, SurveyPoint]
    var sources: array[131, SurveyPoint]
    var places: array[17, SurveyPoint]
    for r in receivers.mitems: r = xy(rng.rand(800.0) - 400, rng.rand(800.0) - 400)
    for s in sources.mitems: s = xy(rng.rand(600.0) - 300, rng.rand(600.0) - 300)
    for p in places.mitems: p = xy(rng.rand(200.0) - 100, rng.rand(200.0) - 100)
    const radius = 37.5
    let index = initReceiverIndex(receivers, radius)
    for s in sources:
      for p in places:
        var expected: seq[int]
        for i, r in receivers:
          if hypot((s.x + r.x) * 0.5 - p.x, (s.y + r.y) * 0.5 - p.y) <= radius:
            expected.add i
        expected.sort(proc(a, b: int): int =
          cmp(cellOrder(receivers[a], 2 * radius, a), cellOrder(receivers[b], 2 * radius, b)))
        doAssert index.orderedHits(s, p) == expected, "indexed matches differ from midpoint scan"

  block regular_survey:
    const spacing = 82.1
    var receivers: seq[SurveyPoint]
    for y in countdown(8, 0):
      for x in countdown(12, 0):
        receivers.add xy(2345678.3 + float64(x) * spacing, -987654.3 + float64(y) * spacing)
    for radius in [0.0, spacing / 2, spacing, 3 * spacing]:
      let index = initReceiverIndex(receivers, radius)
      let width = if radius == 0: 1.0 else: 2 * radius
      for s in receivers:
        for j in countup(0, receivers.high, 9):
          let p = receivers[j]
          let mx = p.x + (p.x - s.x)
          let my = p.y + (p.y - s.y)
          let first = cellOrder(xy(mx - 2 * radius, my - 2 * radius), width, 0)
          let last = cellOrder(xy(mx + 2 * radius, my + 2 * radius), width, 0)
          var expected: seq[int]
          for i, r in receivers:
            let key = cellOrder(r, width, i)
            if key[0] in first[0]..last[0] and key[1] in first[1]..last[1]:
              if hypot(r.x - mx, r.y - my) <= 2 * radius:
                expected.add i
          expected.sort(proc(a, b: int): int =
            cmp(cellOrder(receivers[a], width, a), cellOrder(receivers[b], width, b)))
          doAssert index.orderedHits(s, p) == expected, "regular survey differs from mirror scan"

  block coarsened_cells:
    privateAccess(ReceiverIndex)
    let index = initReceiverIndex([xy(1.1, 3.9), xy(1.1, 4.2), xy(0.9, 4.1),
      xy(0, 0), xy(2047, 2047), xy(0.8, 4.1), xy(0.1, 4.8)], 0.5)
    doAssert index.cellStarts.len <= (1 shl 20) + 1, "fine survey exceeded the dense cell cap"
    doAssert index.orderedHits(xy(1, 4), xy(1, 4)) == @[2, 5, 0, 1],
      "coarsening preserves fine cell order and receiver order"
    var total = 0
    let allocations = allocsIn:
      for i in index.receiversNear(xy(1, 4), xy(1, 4)):
        total += i
    doAssert total == 8 and allocations == 0, "coarsened query uses no heap storage"

  block outside_box:
    privateAccess(ReceiverIndex)
    var index = initReceiverIndex([xy(0, 0)], 0.5)
    privateAccess(typeof(index.receivers[0]))
    # Put a detectable hit in the cell while leaving the receiver bounds at
    # the origin. Each query square touches that cell but its circle misses the box.
    for mirror in [xy(1.1, 0), xy(0, 1.1), xy(0.8, 0.8)]:
      index.receivers[0].position = mirror
      doAssert index.orderedHits(mirror, mirror).len == 0,
        "mirror circle outside receiver bounds looked up a cell"
    let corner = initReceiverIndex([xy(0, 0)], 2.5)
    doAssert corner.orderedHits(xy(3, 4), xy(3, 4)) == @[0], "circle touches the box corner"

  block empty_grid:
    privateAccess(ReceiverIndex)
    var index = initReceiverIndex([], 1)
    # Even with bounds that permit this mirror point, there is no cell to read.
    index.minPosition = xy(0, 0)
    index.maxPosition = xy(0, 0)
    doAssert index.orderedHits(xy(0, 0), xy(0, 0)).len == 0, "empty grid skips the query"

  block unknown_positions:
    let index = initReceiverIndex([xy(NaN, 0), xy(200, NaN), xy(Inf, 0), xy(200, 0)], 10)
    doAssert index.hits(xy(0, 0), xy(100, 0)) == @[3], "skip unknown receiver positions"
    doAssert index.hits(xy(NaN, 0), xy(100, 0)).len == 0, "skip unknown source"
    doAssert index.hits(xy(0, 0), xy(100, NaN)).len == 0, "skip unknown place"
    let discardedAllocations = allocsIn:
      let empty = initReceiverIndex([xy(NaN, NaN)], 10)
      doAssert empty.hits(xy(0, 0), xy(0, 0)).len == 0, "empty receiver index"
    doAssert discardedAllocations == 0, "unknown receivers do not allocate grid entries"

  block allocation_free:
    let index = initReceiverIndex([xy(0, 0), xy(1, 2)], 10)
    var total = 0
    let allocations = allocsIn:
      for j in 0..<100:
        for i in index.receiversNear(xy(0, 0), xy(float64(j mod 2), 0)):
          total += i
    doAssert total == 100, "receiver iterator did not consume the expected matches"
    doAssert allocations == 0, "receiver iterator allocated"

  block radius_validation:
    for radius in [-1.0, Inf, NaN, 1e308]:
      try:
        discard initReceiverIndex([xy(0, 0)], radius)
        doAssert false, "invalid midpoint radius accepted: " & $radius
      except ValueError:
        doAssert getCurrentExceptionMsg() == "midpoint radius must be non-negative and finite"
    let widest = initReceiverIndex([xy(2e150, 0)], 1e150)
    doAssert widest.hits(xy(0, 0), xy(0, 0)) == @[0], "largest supported radius includes its edge"

  block zero_radius:
    let index = initReceiverIndex([xy(0, 0), xy(0.125, 0)], 0)
    doAssert index.hits(xy(0, 0), xy(0, 0)) == @[0], "zero radius matches the exact midpoint"

  block extreme_coordinates:
    let wide = initReceiverIndex([xy(-1.5e308, 0), xy(1.5e308, 0)], 1e150)
    doAssert wide.hits(xy(1.5e308, 0), xy(1.5e308, 0)) == @[1],
      "large coordinates keep their finite distance comparison"
    let small = initReceiverIndex([xy(1e9, 0), xy(1e9 + 1, 0)], 1e-9)
    doAssert small.hits(xy(1e9, 0), xy(1e9, 0)) == @[0],
      "cell coordinate saturation preserves candidates in a fine grid"

  block offset_targets:
    let offsets = [0.0, 100, 200, 300, 400, 500, 600, 700, 800, 900]
    doAssert spreadByOffset(offsets, 4) == @[0, 3, 6, 9], "evenly spaced offsets"
    doAssert spreadByOffset([10.0, 5, 0], 6) == @[2, 1, 0], "fewer traces than requested"
    doAssert spreadByOffset([5.0, 5, 5, 5], 3) == @[0, 1, 2], "equal offsets"
    doAssert spreadByOffset([90.0, 50, 10], 1) == @[2], "one target starts at the minimum"
    doAssert spreadByOffset([1.0], 0).len == 0, "no requested offsets"
    doAssert spreadByOffset([], 4).len == 0, "no recorded offsets"
    doAssertRaises ValueError:
      discard spreadByOffset([1.0], -1)

  block offset_ties:
    doAssert spreadByOffset([60.0, 40, 100, 0], 3) == @[3, 0, 2], "ties use lower index"
    doAssert spreadByOffset([0.0, 0, 0, 99, 100, 100], 4) == @[0, 1, 3, 4],
      "reused nearest offsets still select distinct traces in offset order"
    doAssert spreadByOffset([0.0, 0, 0, 9, 100], 4) == @[0, 1, 3, 4],
      "a target can pick a high offset before a later target picks lower"
    doAssert spreadByOffset([0.0, 80, 90, 100], 3) == @[0, 1, 3],
      "use the higher offset when none remain below the target"
    doAssert spreadByOffset([NaN, 5, Inf, -5, 0], 5) == @[3, 4, 1],
      "skip non-finite offsets"
    doAssert spreadByOffset([-1.7e308, -1.0, 0.0, 1e308, 1.7e308], 3) == @[0, 2, 4],
      "opposite extremes still give a finite central target"
    doAssert spreadByOffset([-1e16, 0, 1], 2) == @[0, 2],
      "the final target is the maximum even when the span rounds"

when isMainModule: main()
