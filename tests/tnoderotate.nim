## `nodes/rotate`: `groupComponents` and `rotateInto` on a block.
##
## Seen to fail with each of these removed from `nodes/rotate.nim`, one at a
## time: the roles-length check, the turns-length check, the row-outside-block
## check, the liveness check, the empty-component check, the doubled check, the
## start-time check, the interval check, the zeros
## after the shortest row, the NaN fill of a faulted group, the clamp of a
## faulted row to the block's width.

import std/[assertions, math, random]
import processSEG/core/[rows, types]
import processSEG/nodes/[frame, rotate]
import parseSEG
import utils/allocs

type
  Spec = object
    point, record: float64
    role: ComponentRole

  Node[T] = object
    keys: seq[TraceKeys]
    counts: seq[int]
    roles: seq[ComponentRole]
    data: seq[T]
    cols: int

proc spec(point, record: float64, role: ComponentRole): Spec =
  Spec(point: point, record: record, role: role)

proc makeBlock[T](specs: openArray[Spec], cols = 64): Node[T] =
  var rng = initRand(7)
  result.cols = cols
  for s in specs:
    var k = initTraceKeys()
    k.rcvLine = 10
    k.rcvPoint = s.point
    k.rcvIndex = 1
    k.record = s.record
    k.time = 1000
    k.t0Ms = 0
    k.intervalUs = 2000
    k.status = tsLive
    result.keys.add k
    result.counts.add cols
    result.roles.add s.role
    for j in 0 ..< cols:
      result.data.add T(rng.rand(-1.0 .. 1.0))

proc meta[T](n: Node[T], failed: openArray[int] = []): ChunkMeta =
  initChunkMeta(rowsOf(n.keys, n.counts), 2.0, failed = failed)

proc view[T](n: var Node[T]): RowBlock[T] =
  rowBlock(n.data, n.keys.len, n.cols)

proc row[T](n: Node[T], data: seq[T], r: int): seq[T] =
  data[r * n.cols ..< (r + 1) * n.cols]

proc rowOf[T](n: Node[T], point, record: float64, role: ComponentRole): int =
  result = -1
  for r in 0 ..< n.keys.len:
    if n.keys[r].rcvPoint == point and n.keys[r].record == record and n.roles[r] == role:
      return r

proc checkTurned[T](n: Node[T], before: seq[T], r: Rotation, point, record: float64,
    live = -1) =
  # The group of `(point, record)` holds `before` turned by `r`, 0 after `live`.
  let count = (if live < 0: n.cols else: live)
  let at = [n.rowOf(point, record, crX), n.rowOf(point, record, crY),
    n.rowOf(point, record, crZ)]
  var x = n.row(before, at[0])[0 ..< count]
  var y = n.row(before, at[1])[0 ..< count]
  var z = n.row(before, at[2])[0 ..< count]
  r.rotate(x, y, z)
  let want = [x, y, z]
  for i in 0 .. 2:
    let got = n.row(n.data, at[i])
    for j in 0 ..< n.cols:
      let w = (if j < count: want[i][j] else: T(0))
      doAssert got[j] == w, "node " & $point & " record " & $record & " component " &
        $i & " sample " & $j & ": " & $got[j] & ", want " & $w

proc sameBits[T](a, b: seq[T]): bool =
  a.len == b.len and (a.len == 0 or
    equalMem(unsafeAddr a[0], unsafeAddr b[0], a.len * sizeof(T)))

proc allNan[T](a: openArray[T]): bool =
  result = true
  for x in a: result = result and x.isNaN

const
  FileOrder = [spec(1, 5, crNone), spec(1, 5, crX), spec(1, 5, crY), spec(1, 5, crZ),
    spec(2, 5, crNone), spec(2, 5, crX), spec(2, 5, crY), spec(2, 5, crZ),
    spec(1, 6, crNone), spec(1, 6, crX), spec(1, 6, crY), spec(1, 6, crZ)]
  Sorted = [spec(1, 5, crZ), spec(2, 5, crZ), spec(1, 6, crZ), spec(1, 5, crNone),
    spec(2, 5, crNone), spec(1, 6, crNone), spec(2, 5, crY), spec(1, 6, crY),
    spec(1, 5, crY), spec(1, 6, crX), spec(1, 5, crX), spec(2, 5, crX)]

proc turnsFor(groups: openArray[NodeGroup]): seq[Rotation] =
  for g in groups:
    result.add initRotation(10 * g.station.point + 30 * g.record, 3, -4)

proc manyNodes[T](specs: openArray[Spec]) =
  var n = makeBlock[T](specs)
  # A NaN payload and a negative zero in the hydrophone must come back as they are.
  let hydrophone = n.rowOf(1, 5, crNone) * n.cols
  n.data[hydrophone] = T(-0.0)
  n.data[hydrophone + 1] = T(NaN)
  let before = n.data
  let m = n.meta
  let groups = groupComponents(m, n.roles)
  doAssert groups.len == 3, $groups.len
  for g in groups:
    doAssert g.fault == cfNone and g.station.line == 10, $g.fault
    var seen: set[ComponentRole]
    for row, role in g.rows:
      doAssert n.roles[row] == role and n.keys[row].record == g.record and
        n.keys[row].rcvPoint == g.station.point
      seen.incl role
    doAssert seen == {crX, crY, crZ}
  let turns = turnsFor(groups)
  doAssert rotateInto(n.view, groups, turns) == 3
  for i, g in groups:
    n.checkTurned(before, turns[i], g.station.point, g.record)
  for r in 0 ..< n.keys.len:
    if n.roles[r] == crNone:
      doAssert sameBits(n.row(n.data, r), n.row(before, r)), "hydrophone row " & $r

type Broken = enum
  missing, doubled, dead, failed, otherTime, otherT0, otherInterval, otherTimeAndInterval

proc faulted[T](how: Broken) =
  # Node 2 of record 5 is broken in one way; the other two groups are turned.
  var specs = @FileOrder
  if how == missing: specs.delete(7) # its Z
  if how == doubled: specs.add spec(2, 5, crY)
  var n = makeBlock[T](specs)
  let y = n.rowOf(2, 5, crY)
  var lost: seq[int]
  case how
  of dead: n.keys[y].status = tsDead
  of failed: lost.add y
  of otherTime: n.keys[y].time = 1001
  of otherT0: n.keys[y].t0Ms = 4
  of otherInterval: n.keys[y].intervalUs = 1000
  of otherTimeAndInterval:
    n.keys[y - 1].intervalUs = 1000
    n.keys[y + 1].time = 1001
  of missing, doubled: discard
  # Padding past a row's length stays as it is.
  n.counts[y] = 40
  let before = n.data
  let m = n.meta(lost)
  let groups = groupComponents(m, n.roles)
  let want = case how
    of missing, dead, failed: cfMissing
    of doubled: cfDoubled
    of otherTime, otherT0, otherTimeAndInterval: cfStartTime
    of otherInterval: cfInterval
  doAssert groups.len == 3, $how
  doAssert [groups[0].fault, groups[1].fault, groups[2].fault] == [cfNone, want, cfNone],
    $how & ": " & $groups[1].fault
  doAssert groups[1].station.point == 2 and groups[1].record == 5
  let turns = turnsFor(groups)
  doAssert rotateInto(n.view, groups, turns) == 2, $how
  n.checkTurned(before, turns[0], 1, 5)
  n.checkTurned(before, turns[2], 1, 6)
  for r in 0 ..< n.keys.len:
    let got = n.row(n.data, r)
    if n.roles[r] != crNone and n.keys[r].rcvPoint == 2:
      doAssert allNan(got[0 ..< n.counts[r]]), $how & " row " & $r
      doAssert sameBits(got[n.counts[r] .. ^1], n.row(before, r)[n.counts[r] .. ^1]),
        $how & " padding of row " & $r
    elif n.roles[r] == crNone:
      doAssert sameBits(got, n.row(before, r)), $how & " hydrophone row " & $r

proc unequalLengths[T]() =
  var n = makeBlock[T]([spec(1, 5, crX), spec(1, 5, crY), spec(1, 5, crZ)])
  n.counts = @[64, 41, 50]
  let before = n.data
  let m = n.meta
  let groups = groupComponents(m, n.roles)
  let turn = initRotation(33, 6, 2)
  doAssert rotateInto(n.view, groups, [turn]) == 1
  n.checkTurned(before, turn, 1, 5, live = 41)

proc narrowBlock() =
  # A block cut narrower than the traces, faulted and not.
  var n = makeBlock[float32]([spec(1, 5, crX), spec(1, 5, crY), spec(1, 5, crZ),
    spec(2, 5, crX)], cols = 16)
  n.counts = @[100, 100, 100, 100]
  let m = n.meta
  let groups = groupComponents(m, n.roles)
  doAssert rotateInto(n.view, groups, turnsFor(groups)) == 1
  doAssert allNan(n.row(n.data, 3))

proc unknownStation() =
  # Rows whose station or record is unknown are never taken for one node's.
  for field in 0 .. 2:
    var n = makeBlock[float32]([spec(1, 5, crX), spec(1, 5, crY), spec(1, 5, crZ)])
    for k in n.keys.mitems:
      case field
      of 0: k.rcvLine = NaN
      of 1: k.rcvPoint = NaN
      else: k.record = NaN
    let m = n.meta
    let groups = groupComponents(m, n.roles)
    doAssert groups.len == 3, "field " & $field & ": " & $groups.len
    for g in groups:
      doAssert g.fault == cfMissing

proc refused() =
  var n = makeBlock[float32](FileOrder)
  let before = n.data
  let m = n.meta
  doAssertRaises ValueError: discard groupComponents(m, n.roles[0 ..< 3])
  let groups = groupComponents(m, n.roles)
  doAssertRaises ValueError:
    discard rotateInto(n.view, groups, turnsFor(groups)[0 ..< 2])
  # The first group fits a block of eight rows, the third does not.
  doAssertRaises ValueError:
    discard rotateInto(n.view.sub(0 .. 7), groups, turnsFor(groups))
  doAssert sameBits(n.data, before), "a refused call changed samples"

proc steadyState() =
  var specs = @FileOrder
  specs.add spec(3, 5, crX) # a faulted group as well
  var n = makeBlock[float32](specs)
  let m = n.meta
  let groups = groupComponents(m, n.roles)
  let turns = turnsFor(groups)
  let b = n.view
  var turned = 0
  let allocations = allocsIn:
    for _ in 0 ..< 3:
      turned += rotateInto(b, groups, turns)
  doAssert turned == 9 and allocations == 0, $allocations & " allocations"

proc main*() =
  manyNodes[float32](FileOrder)
  manyNodes[float64](FileOrder)
  manyNodes[float32](Sorted)
  manyNodes[float64](Sorted)
  for how in Broken:
    faulted[float32](how)
    faulted[float64](how)
  unequalLengths[float32]()
  unequalLengths[float64]()
  narrowBlock()
  unknownStation()
  refused()
  steadyState()

when isMainModule: main()
