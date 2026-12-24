## Finds common-midpoint gathers around map positions and samples their offsets.

import std/[algorithm, math]

type
  SurveyPoint* = object
    ## A survey position in the same planar unit as the radius, such as metres.
    ## Use y = 0 for a straight 2D line.
    x*, y*: float64

  ReceiverIndex* {.requiresInit.} = object
    ## A reusable receiver grid for one midpoint search radius.
    cellStarts: seq[int]
    fineCells: seq[Cell]
    receivers: seq[IndexedReceiver]
    minPosition, maxPosition: SurveyPoint
    minCell, maxCell: Cell
    height, shift: int
    searchRadius, cellWidth: float64

  Cell = tuple[x, y: int64]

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

func cellCoordinate(x, width: float64): int64 {.inline.} =
  # Keep cell differences and their successors representable.
  const limit = 4503599627370496.0 # 2^52
  int64(clamp(floor(x / width), -limit, limit))

func cellOf(position: SurveyPoint, width: float64): Cell {.inline.} =
  (cellCoordinate(position.x, width), cellCoordinate(position.y, width))

func slot(cell, origin: Cell, height, shift: int): int {.inline.} =
  int((cell.x - origin.x) shr shift) * height +
    int((cell.y - origin.y) shr shift)

proc sortByCell(receivers: var openArray[IndexedReceiver], width: float64) =
  receivers.sort(proc(a, b: IndexedReceiver): int =
    cmp((a.position.cellOf(width), a.index), (b.position.cellOf(width), b.index)))

proc initReceiverIndex*(receivers: openArray[SurveyPoint], radius: float64): ReceiverIndex =
  ## Indexes receivers for a midpoint radius in the same planar unit as the
  ## positions. The index owns the positions and keeps their original indices.
  ## Skips non-finite positions. Raises ValueError unless the radius is in 0..1e150.
  if not (radius >= 0 and radius <= 1e150):
    raise newException(ValueError, "midpoint radius must be non-negative and finite")
  else:
    let distance = 2 * radius
    let width = if distance == 0: 1.0 else: distance
    var lo = SurveyPoint(x: Inf, y: Inf)
    var hi = SurveyPoint(x: -Inf, y: -Inf)
    var known = default(seq[IndexedReceiver])
    for i, r in receivers:
      if r.x.finite and r.y.finite:
        known.add IndexedReceiver(position: r, index: i)
        lo = SurveyPoint(x: min(lo.x, r.x), y: min(lo.y, r.y))
        hi = SurveyPoint(x: max(hi.x, r.x), y: max(hi.y, r.y))

    result = ReceiverIndex(cellStarts: default(seq[int]), fineCells: default(seq[Cell]),
      receivers: default(seq[IndexedReceiver]),
      minPosition: lo, maxPosition: hi, minCell: (0'i64, 0'i64), maxCell: (0'i64, 0'i64),
      height: 0, shift: 0,
      searchRadius: distance, cellWidth: width)
    if known.len > 0:
      let first = lo.cellOf(width)
      let last = hi.cellOf(width)
      let xSpan = last.x - first.x
      let ySpan = last.y - first.y
      const maxCells = 1 shl 20
      var shift = 0
      # Group adjacent fine cells in powers of two until the grid fits.
      while (xSpan shr shift) + 1 > maxCells div ((ySpan shr shift) + 1):
        inc shift
      let height = int(ySpan shr shift) + 1
      let count = (int(xSpan shr shift) + 1) * height
      result.minCell = first
      result.maxCell = last
      result.height = height
      result.shift = shift
      result.cellStarts = newSeq[int](count + 1)
      result.receivers = newSeq[IndexedReceiver](known.len)
      if shift != 0:
        known.sortByCell(width)
        result.fineCells = newSeq[Cell](known.len)

      for receiver in known:
        inc result.cellStarts[slot(receiver.position.cellOf(width), first, height, shift)]
      var past = 0
      for i in 0..<count:
        past += result.cellStarts[i]
        result.cellStarts[i] = past
      result.cellStarts[count] = past

      # Fill each span backwards to keep the order within a fine cell.
      for i in countdown(known.high, 0):
        let receiver = known[i]
        let cell = receiver.position.cellOf(width)
        let id = slot(cell, first, height, shift)
        dec result.cellStarts[id]
        let at = result.cellStarts[id]
        result.receivers[at] = receiver
        if shift != 0:
          result.fineCells[at] = cell

func overlaps(index: ReceiverIndex, mx, my: float64): bool {.inline.} =
  let dx = abs(mx - clamp(mx, index.minPosition.x, index.maxPosition.x))
  let dy = abs(my - clamp(my, index.minPosition.y, index.maxPosition.y))
  let radius = index.searchRadius
  # The closest point on the box gives the same distance test as a receiver.
  dx <= radius and dy <= radius and (dx == 0 or dy == 0 or hypot(dx, dy) <= radius)

func fineSpan(cells: openArray[Cell], first, past: int, key: Cell): Slice[int] =
  result.a = first + cells.toOpenArray(first, past - 1).lowerBound(key)
  result.b = first + cells.toOpenArray(first, past - 1).lowerBound((key.x, key.y + 1)) - 1

iterator receiversNear*(index: ReceiverIndex, source, place: SurveyPoint): int {.raises: [].} =
  ## Yields the original receiver indices whose midpoint with source is within
  ## the index radius of place. At the boundary, floating-point rounding
  ## determines inclusion. Use half the bin spacing to gather around a bin
  ## centre. A non-finite source or place yields no indices.
  ## The query allocates nothing. Fine cells are visited by x, then y, with
  ## receivers in input order within each fine cell.
  let
    radius = index.searchRadius
    width = index.cellWidth
    mx = place.x + (place.x - source.x)
    my = place.y + (place.y - source.y)
  if index.cellStarts.len > 0 and index.overlaps(mx, my):
    let
      xFirst = max(index.minCell.x, cellCoordinate(mx - radius, width))
      xLast = min(index.maxCell.x, cellCoordinate(mx + radius, width))
      yFirst = max(index.minCell.y, cellCoordinate(my - radius, width))
      yLast = min(index.maxCell.y, cellCoordinate(my + radius, width))
    for x in xFirst..xLast:
      for y in yFirst..yLast:
        let id = slot((x, y), index.minCell, index.height, index.shift)
        let first = index.cellStarts[id]
        let past = index.cellStarts[id + 1]
        let span =
          if index.shift == 0: first .. past - 1
          else: fineSpan(index.fineCells, first, past, (x, y))
        for i in span:
          let r = index.receivers[i]
          if hypot(r.position.x - mx, r.position.y - my) <= radius:
            yield r.index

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
