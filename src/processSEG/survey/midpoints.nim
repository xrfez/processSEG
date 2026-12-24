## Finds common-midpoint gathers around map positions and samples their offsets.

import std/[algorithm, math, tables]

type
  SurveyPoint* = object
    ## A planar survey position in metres. Use y = 0 for a straight 2D line.
    x*, y*: float64

  ReceiverIndex* {.requiresInit.} = object
    ## A reusable receiver grid for one midpoint search radius.
    cells: Table[Cell, CellSpan]
    receivers: seq[IndexedReceiver]
    scale, searchRadius, cellWidth: float64

  Cell = tuple[x, y: int64]

  CellSpan = object
    first, past: int

  IndexedReceiver = object
    position: SurveyPoint
    index: int

  OffsetTrace = object
    offset: float64
    index: int

  OffsetGroup = object
    offset: float64
    first, next, past: int

func finite(x: float64): bool {.inline.} =
  abs(x) < Inf

func cellCoordinate(x, width: float64): float64 {.inline.} =
  # Coalesce extreme cells so every key and its successor fit exactly.
  const limit = 4503599627370496.0 # 2^52
  clamp(floor(x / width), -limit, limit)

func cellOf(position: SurveyPoint, width: float64): Cell {.inline.} =
  (int64(cellCoordinate(position.x, width)), int64(cellCoordinate(position.y, width)))

proc initReceiverIndex*(receivers: openArray[SurveyPoint], radius: float64): ReceiverIndex =
  ## Indexes receivers for a midpoint radius in metres. The index owns the
  ## positions and preserves their input indices. Non-finite positions are
  ## skipped. A zero radius matches exact midpoints. Raises ValueError unless
  ## radius is non-negative and finite.
  if not (radius >= 0 and radius < Inf):
    raise newException(ValueError, "midpoint radius must be non-negative and finite")
  else:
    # Preserve small distances, and leave room for doubling very large radii
    # and reflecting positions when the radius is on the same scale.
    let scale = if radius > 1e150: 0.25 else: 1.0
    let distance = 2 * (radius * scale)
    let width = if distance == 0: 1.0 else: distance
    result = ReceiverIndex(cells: default(Table[Cell, CellSpan]), receivers: @[],
      scale: scale, searchRadius: distance, cellWidth: width)
    var known: seq[IndexedReceiver]
    for i, r in receivers:
      if r.x.finite and r.y.finite:
        let position = SurveyPoint(x: r.x * scale, y: r.y * scale)
        known.add IndexedReceiver(position: position, index: i)
        inc result.cells.mgetOrPut(position.cellOf(width), CellSpan()).past

    # Reserve one contiguous span for each cell and fill it in input order.
    var first = 0
    for span in result.cells.mvalues:
      let count = span.past
      span = CellSpan(first: first, past: first)
      first += count
    result.receivers = newSeq[IndexedReceiver](known.len)
    for receiver in known:
      let cell = receiver.position.cellOf(width)
      let i = result.cells[cell].past
      result.receivers[i] = receiver
      inc result.cells[cell].past

iterator receiversNear*(index: ReceiverIndex, source, place: SurveyPoint): int {.raises: [].} =
  ## Yields the original receiver indices whose midpoint with source is within
  ## the index radius of place, including the boundary. A non-finite source
  ## or place yields no indices. The query allocates nothing. Results are
  ## visited in cell order.
  let
    radius = index.searchRadius
    width = index.cellWidth
    px = place.x * index.scale
    py = place.y * index.scale
    mx = px + (px - source.x * index.scale)
    my = py + (py - source.y * index.scale)
    xLast = cellCoordinate(mx + radius, width)
    yFirst = cellCoordinate(my - radius, width)
    yLast = cellCoordinate(my + radius, width)
  var x = cellCoordinate(mx - radius, width)
  # Limit the search to cells touching the mirror point's bounding square.
  # A NaN bound makes its range empty.
  while x <= xLast:
    var y = yFirst
    while y <= yLast:
      let span = index.cells.getOrDefault((int64(x), int64(y)))
      for i in span.first..<span.past:
        let r = index.receivers[i]
        if hypot(r.position.x - mx, r.position.y - my) <= radius:
          yield r.index
      y += 1
    x += 1

proc spreadByOffset*(offsets: openArray[float64], count: int): seq[int] =
  ## Returns up to count original indices, ordered by offset and then index.
  ## Visits evenly spaced targets from the smallest finite offset to the
  ## largest, taking the nearest unused trace at each step. A single target
  ## is the smallest offset. Ties favour the lower original index.
  ## Skips non-finite offsets. Raises ValueError for a negative count.
  if count < 0:
    raise newException(ValueError, "offset selection count must be non-negative")
  else:
    var ordered = newSeqOfCap[OffsetTrace](offsets.len)
    for i, offset in offsets:
      if offset.finite:
        ordered.add OffsetTrace(offset: offset, index: i)
    let wanted = min(count, ordered.len)
    if wanted > 0:
      # Stable sort keeps traces at the same offset in original index order.
      ordered.sort(proc (a, b: OffsetTrace): int = cmp(a.offset, b.offset))
      var groups: seq[OffsetGroup]
      for i, trace in ordered:
        if groups.len == 0 or groups[^1].offset != trace.offset:
          groups.add OffsetGroup(offset: trace.offset, first: i, next: i, past: i)
        inc groups[^1].past

      let
        lo = ordered[0].offset
        hi = ordered[^1].offset
        span = hi - lo
        steps = float64(max(1, wanted - 1))
      var left = newSeqOfCap[int](groups.len)
      var right = 0
      for i in 0..<wanted:
        let fraction = float64(i) / steps
        let target =
          if fraction == 1: hi
          elif span.finite: lo + span * fraction
          else: lo * (1 - fraction) + hi * fraction
        # Sweep the available offsets as the targets rise. The left stack
        # keeps the nearest lower offset on top.
        while right < groups.len and groups[right].offset <= target:
          left.add right
          inc right
        let chosen =
          if left.len == 0: right
          elif right == groups.len: left[^1]
          else:
            let
              lower = left[^1]
              a = groups[lower]
              b = groups[right]
              before = (target - a.offset, ordered[a.next].index)
              after = (b.offset - target, ordered[b.next].index)
            (if before <= after: lower else: right)
        inc groups[chosen].next
        if groups[chosen].next == groups[chosen].past:
          if chosen == right:
            inc right
          else:
            discard left.pop()

      result = newSeqOfCap[int](wanted)
      for group in groups:
        for i in group.first..<group.next:
          result.add ordered[i].index
