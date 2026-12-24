## The mirror query against midpoint distances and the offset choice against
## nearest unused traces. Seen fail with empty queries and empty offset picks.

import std/[algorithm, assertions, math, random]
import processSEG
import utils/allocs

func xy(x, y: float64): SurveyPoint =
  SurveyPoint(x: x, y: y)

proc hits(index: ReceiverIndex, source, place: SurveyPoint): seq[int] =
  for i in index.receiversNear(source, place):
    result.add i
  result.sort()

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
        doAssert index.hits(s, p) == expected, "indexed matches differ from midpoint scan"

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
    for radius in [-1.0, Inf, NaN]:
      doAssertRaises ValueError:
        discard initReceiverIndex([xy(0, 0)], radius)

  block zero_radius:
    let index = initReceiverIndex([xy(0, 0), xy(0.125, 0)], 0)
    doAssert index.hits(xy(0, 0), xy(0, 0)) == @[0], "zero radius matches the exact midpoint"

  block extreme_coordinates:
    let wide = initReceiverIndex([xy(-1.5e308, 0), xy(1.5e308, 0)], 1e308)
    doAssert wide.hits(xy(1.5e308, 0), xy(1.5e308, 0)) == @[1],
      "large radius and coordinates keep their finite distance comparison"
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
