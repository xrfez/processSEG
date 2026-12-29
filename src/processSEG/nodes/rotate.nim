## Finds the X, Y and Z rows of each node and record in a block
## (`groupComponents`) and turns them with `nodes/frame` rotations
## (`rotateInto`).
##
## Calibrate first: a turn mixes the three components, so they must be in the
## same units.

import std/[math, tables]
import parseSEG
import ../core/[rows, types]
import frame

type
  ComponentRole* = enum
    ## What a row holds. The caller says it: `TraceKeys.component` does not
    ## mean the same in every file. `crNone` rows (a hydrophone) are left as
    ## they are.
    crNone, crX, crY, crZ

  ComponentFault* = enum
    ## Why a group is not turned; `cfNone` when it is. Where several hold, the
    ## first in this order is given.
    cfMissing, ## A component has no row, or its row is dead, auxiliary or failed.
    cfDoubled, ## A component has more than one row.
    cfStartTime, ## The rows differ in `time` or `t0Ms`.
    cfInterval, ## The rows differ in their keys' sample interval.
    cfNone

  ComponentRow = object
    row, samples: int
    role: ComponentRole

  NodeGroup* = object
    ## The component rows of one receiver station in one record.
    station: StationKey
    record: float64
    fault: ComponentFault
    rows: seq[ComponentRow]

func station*(g: NodeGroup): StationKey {.inline, raises: [].} =
  ## The receiver station: `stationKey` of `rcvLine`, `rcvPoint`, `rcvIndex`.
  g.station

func record*(g: NodeGroup): float64 {.inline, raises: [].} =
  ## The record the rows share (`TraceKeys.record`).
  g.record

func fault*(g: NodeGroup): ComponentFault {.inline, raises: [].} =
  ## Why the group is not turned, or `cfNone`.
  g.fault

iterator rows*(g: NodeGroup): tuple[row: int, role: ComponentRole] =
  ## The group's rows of the block and what each holds, in block order.
  for c in g.rows:
    yield (c.row, c.role)

func same(a, b: float64): bool {.inline.} =
  # Equal, or both unknown.
  a == b or (a.isNaN and b.isNaN)

func faultOf(meta: ChunkMeta, rows: openArray[ComponentRow]): ComponentFault =
  var count: array[ComponentRole, int]
  var dead = false
  for c in rows:
    inc count[c.role]
    if not meta.isLive(c.row): dead = true
  if dead or count[crX] == 0 or count[crY] == 0 or count[crZ] == 0:
    result = cfMissing
  elif rows.len > 3:
    result = cfDoubled
  else:
    result = cfNone
    for i in 1 .. 2:
      let a = meta.keys(rows[0].row)
      let b = meta.keys(rows[i].row)
      if not (same(a.time, b.time) and same(a.t0Ms, b.t0Ms)):
        result = cfStartTime
      elif result == cfNone and not same(a.intervalUs, b.intervalUs):
        result = cfInterval

proc groupComponents*(meta: ChunkMeta,
    roles: openArray[ComponentRole]): seq[NodeGroup] =
  ## One group for every receiver station and record with a row of role X, Y
  ## or Z, in the order of their first rows. `roles` holds one role per row of
  ## `meta`; raises `ValueError` when it does not. A row whose receiver line,
  ## point or record is unknown (NaN) matches no other row, so its group lacks
  ## two components.
  if roles.len != meta.len:
    raise newException(ValueError, "need one ComponentRole per row: " & $meta.len &
      " rows, " & $roles.len & " roles")
  var index: Table[(StationKey, float64), int]
  for r in 0 ..< meta.len:
    if roles[r] != crNone:
      let k = meta.keys(r)
      let id = (stationKey(k.rcvLine, k.rcvPoint, k.rcvIndex), k.record)
      var g = index.getOrDefault(id, -1)
      if g < 0:
        g = result.len
        result.add NodeGroup(station: id[0], record: id[1])
        # NaN equals nothing: such keys would never be found, only slow the table.
        if not (id[0].line.isNaN or id[0].point.isNaN or id[1].isNaN):
          index[id] = g
      result[g].rows.add ComponentRow(row: r,
        samples: max(meta.rows.numSamples(r) - meta.firstSample, 0), role: roles[r])
  for g in result.mitems:
    g.fault = faultOf(meta, g.rows)

proc rotateInto*[T: SampleType](b: RowBlock[T], groups: openArray[NodeGroup],
    turns: openArray[Rotation]): int =
  ## Turns each group of `b` in place with `turns[i]`, so its X, Y and Z rows
  ## become north, east and down (radial, transverse and down after
  ## `toRadial`), and returns the number of groups turned. `b` is the block of
  ## the meta the groups were made from. Where the three lengths differ, the
  ## shortest is turned and all three are 0 after it. The rows of a group with
  ## a fault become NaN up to their lengths; their turn is not used. Other rows
  ## are not touched. Raises `ValueError`, before changing anything, when there
  ## is not one turn per group or a group's row is outside `b`. Allocates
  ## nothing.
  if turns.len != groups.len:
    raise newException(ValueError, "need one Rotation per group: " & $groups.len &
      " groups, " & $turns.len & " rotations")
  for g in groups:
    for c in g.rows:
      if c.row >= b.len:
        raise newException(ValueError, "row " & $c.row & " of a group is outside 0 ..< " &
          $b.len)
  for i in 0 ..< groups.len: # `for i, g in groups` would copy each group
    if groups[i].fault == cfNone:
      var at: array[crX .. crZ, int]
      var n = b.cols
      for c in groups[i].rows:
        at[c.role] = c.row
        n = min(n, c.samples)
      turns[i].rotate(b.row(at[crX], n), b.row(at[crY], n), b.row(at[crZ], n))
      for row in at:
        for j in n ..< b.cols:
          b.rowPtr(row)[j] = 0
      inc result
    else:
      for c in groups[i].rows:
        for x in b.row(c.row, min(c.samples, b.cols)).mitems:
          x = T(NaN)
