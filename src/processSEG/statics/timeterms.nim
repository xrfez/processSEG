## Fits source and receiver delays and a refractor velocity per cell from first breaks.
## Unreleased pending a check for ambiguity between station delays and velocity. On a line shot
## from one end, the fit can be exact while the delays are wrong.

import std/math
from ../core/types import StopCheck

type
  TimePick* = object
    ## First break on one arrival branch, 20 bytes. Indices are the caller's, from 0.
    source*, receiver*: int32
    cell*: int32     ## Velocity cell of the source-receiver midpoint.
    offset*: float32 ## Source-receiver distance in metres, at least zero when finite.
    ms*: float32     ## Pick time in ms. A nonfinite time or offset makes the pick unusable.

  TimeTermParams* = object
    ## Limits of the solve and of what it reports.
    minPicks*: int = 8            ## Kept picks a station or a cell needs, at least 2.
    outlierFloorMs*: float64 = 6  ## Minimum rejection limit in ms. Inf disables rejection.
    outlierSigmas*: float64 = 2.5 ## Nonnegative finite multiplier of the RMS residual.
    toleranceMs*: float64 = 0.01
      ## Positive finite limit on the stopping metric of a round. It says how little the next step
      ## has left to correct, averaged over all kept picks. It is not the error of the terms. On a
      ## line many times longer than its spread, a slow tilt of source against receiver terms hardly
      ## shows in it, nor do a few picks that alone join two large blocks. On a synthetic 200 km
      ## line with receivers up to 3,000 m ahead and 800 m behind, 0.001 stopped with stations 10 to
      ## 14 ms off and the default with less than 1 ms.
    maxRounds*: int = 12 ## Maximum selections, at least 1.
    maxSteps*: int = 1000 ## Maximum CG steps per round, at least 1.

  TermWhy* = enum
    twSolved ## The term is resolved.
    twTooFew ## Fewer than `minPicks` kept picks.

  StationTerm* = object
    ## Delay of one source or receiver with its evidence.
    ms*: float64 = NaN      ## Delay in ms, NaN unless resolved. Its constant is the part's.
    rmsMs*: float32 = NaN   ## RMS residual of the kept picks in ms.
    picks*, leftOut*: int32 ## Kept picks and picks rejected by the residual limit.
    part*: int32 = -1       ## Connected part, -1 without a kept pick.
    why*: TermWhy = twTooFew

  CellWhy* = enum
    cwSolved      ## The velocity is resolved.
    cwTooFew      ## Fewer than `minPicks` kept picks.
    cwNotPositive ## Fitted slowness is zero or negative.

  CellVelocity* = object
    ## Refractor velocity of one cell with its evidence.
    velocity*: float64 = NaN ## In m/s, NaN unless resolved.
    rmsMs*: float32 = NaN    ## RMS residual of the kept picks in ms.
    picks*: int32            ## Kept picks.
    why*: CellWhy = cwTooFew

  TimeTerms* = object
    ## Result of `solveTimeTerms`.
    sources*, receivers*: seq[StationTerm] ## By the caller's index.
    cells*: seq[CellVelocity]              ## By the caller's index.
    parts*: int                            ## Connected parts over the kept picks.
    kept*, leftOut*, unusable*: int        ## Picks kept, rejected, and nonfinite.
    limitMs*: float64 = NaN                ## Limit used to select the final round's picks.
    rmsMs*: float64 = NaN                  ## RMS residual over all kept picks, in ms.
    rounds*, steps*: int                   ## Selections made, and CG steps in all.
    converged*: bool
      ## `toleranceMs` met and the selection settled. Says that the solve ended by its own rule, not
      ## that the terms are right. On a long line with a short spread, pick noise alone can tilt
      ## them by about 1 ms with a perfect `rmsMs`, and a looser `toleranceMs` can leave them 10 ms
      ## off with `converged` true.
    stopped*: bool ## The caller stopped the solve. Results are empty.

  Work = object
    model, gradient, direction, product, diagonal: seq[float64]
    omitted: seq[uint64]
    parent: seq[int32]

  Selection = object
    kept, changed: int

  FitStatus = enum
    fsStopped, fsStepLimit, fsConverged

func maskWords(picks: int): int {.inline.} =
  picks div 64 + int(picks mod 64 != 0)

func timeTermsMemory*(picks, sources, receivers, cells: int): int {.raises: [ValueError].} =
  ## Bytes of work and result buffers, excluding allocator overhead and the caller's
  ## `picks * sizeof(TimePick)` list. Raises `ValueError` for a negative count or a total
  ## beyond `int`.
  if min(min(picks, sources), min(receivers, cells)) < 0:
    raise newException(ValueError, "time-term counts must be nonnegative")
  const
    floats = 5 * sizeof(float64)
    stationBytes = floats + sizeof(int32) + sizeof(StationTerm)
    cellBytes = floats + sizeof(CellVelocity)
  var remaining = int.high - maskWords(picks) * sizeof(uint64)
  for (count, bytes) in [(sources, stationBytes), (receivers, stationBytes), (cells, cellBytes)]:
    if count > remaining div bytes:
      raise newException(ValueError, "time-term memory exceeds int")
    remaining -= count * bytes
  result = int.high - remaining

func indicesIn(k: TimePick; sources, receivers, cells: int): bool {.inline, raises: [].} =
  k.source >= 0 and k.source < sources and k.receiver >= 0 and k.receiver < receivers and
    k.cell >= 0 and k.cell < cells

func omittedAt(bits: openArray[uint64]; i: int): bool {.inline, raises: [].} =
  {.push boundChecks: off.}
  result = ((bits[i shr 6] shr (i and 63)) and 1) != 0
  {.pop.}

func errorMs(k: TimePick; model: openArray[float64]; sources, stations: int): float64 {.
    inline, raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  result = float64(k.ms) - (model[k.source] + model[sources + int(k.receiver)] +
    float64(k.offset) * model[stations + int(k.cell)])
  {.pop.}

func selectPicks(picks: openArray[TimePick]; model: openArray[float64]; sources, stations: int;
    limit: float64; gradient, diagonal: var openArray[float64];
    bits: var openArray[uint64]): Selection {.raises: [].} =
  for i in 0..<model.len:
    gradient[i] = 0
    diagonal[i] = 0
  # All pick indices were validated. A nonfinite time or offset gives a nonfinite residual.
  {.push boundChecks: off, overflowChecks: off.}
  for i, k in picks:
    let e = errorMs(k, model, sources, stations)
    let keep = abs(e) < Inf and abs(e) <= limit
    if keep == omittedAt(bits, i):
      inc result.changed
      bits[i shr 6] = bits[i shr 6] xor (1'u64 shl (i and 63))
    if keep:
      let r = sources + int(k.receiver)
      let c = stations + int(k.cell)
      let x = float64(k.offset)
      inc result.kept
      gradient[k.source] += e
      gradient[r] += e
      gradient[c] += x * e
      diagonal[k.source] += 1
      diagonal[r] += 1
      diagonal[c] += x * x
  {.pop.}

func normalProduct(picks: openArray[TimePick]; direction: openArray[float64];
    bits: openArray[uint64]; sources, stations: int;
    product: var openArray[float64]): float64 {.raises: [].} =
  for v in product.mitems: v = 0
  # A direction is first acted on by A, then accumulated by A-transpose.
  {.push boundChecks: off, overflowChecks: off.}
  for i, k in picks:
    if not omittedAt(bits, i):
      let r = sources + int(k.receiver)
      let c = stations + int(k.cell)
      let x = float64(k.offset)
      let value = direction[k.source] + direction[r] + x * direction[c]
      result += value * value
      product[k.source] += value
      product[r] += value
      product[c] += x * value
  {.pop.}

func startDirection(gradient: openArray[float64]; diagonal, direction: var openArray[float64]):
    float64 {.raises: [].} =
  {.push boundChecks: off.}
  for i in 0..<gradient.len:
    diagonal[i] = if diagonal[i] > 0: 1 / diagonal[i] else: 0.0
    direction[i] = gradient[i] * diagonal[i]
    result += gradient[i] * direction[i]
  {.pop.}

func advanceModel(direction, product, diagonal: openArray[float64]; alpha: float64;
    model, gradient: var openArray[float64]): float64 {.raises: [].} =
  {.push boundChecks: off.}
  for i in 0..<direction.len:
    model[i] += alpha * direction[i]
    gradient[i] -= alpha * product[i]
    result += gradient[i] * (gradient[i] * diagonal[i])
  {.pop.}

func advanceDirection(gradient, diagonal: openArray[float64]; beta: float64;
    direction: var openArray[float64]) {.raises: [].} =
  {.push boundChecks: off.}
  for i in 0..<gradient.len:
    direction[i] = gradient[i] * diagonal[i] + beta * direction[i]
  {.pop.}

func stoppingResidualMs(rho: float64; kept: int): float64 {.inline, raises: [].} =
  sqrt(rho * float64(kept))

proc fitRound(picks: openArray[TimePick]; sources, stations, kept: int; params: TimeTermParams;
    stop: StopCheck; w: var Work; steps: var int): FitStatus {.raises: [].} =
  var rho = startDirection(w.gradient, w.diagonal, w.direction)
  var step = 0
  while step < params.maxSteps and stoppingResidualMs(rho, kept) > params.toleranceMs:
    if stop != nil and stop():
      return fsStopped
    let energy = normalProduct(picks, w.direction, w.omitted, sources, stations, w.product)
    if energy == 0:
      break
    let next = advanceModel(w.direction, w.product, w.diagonal, rho / energy, w.model, w.gradient)
    advanceDirection(w.gradient, w.diagonal, next / rho, w.direction)
    rho = next
    inc step
    inc steps
  result = if stoppingResidualMs(rho, kept) <= params.toleranceMs: fsConverged else: fsStepLimit

func rmsResidual(picks: openArray[TimePick]; model: openArray[float64];
    bits: openArray[uint64]; sources, stations, kept: int): float64 {.raises: [].} =
  var squares = 0.0
  for i, k in picks:
    if not omittedAt(bits, i):
      let e = errorMs(k, model, sources, stations)
      squares += e * e
  result = sqrt(squares / float64(kept))

func root(parent: var openArray[int32]; station: int): int {.inline, raises: [].} =
  {.push boundChecks: off.}
  result = station
  while parent[result] != int32(result):
    parent[result] = parent[parent[result]]
    result = int(parent[result])
  {.pop.}

func collectEvidence(picks: openArray[TimePick]; model: openArray[float64];
    bits: openArray[uint64]; sums: var openArray[float64]; parent: var openArray[int32];
    sources, receivers: var openArray[StationTerm]; cells: var openArray[CellVelocity]) {.
    raises: [].} =
  for i in 0..<sums.len: sums[i] = 0
  for i in 0..<parent.len: parent[i] = int32(i)
  {.push boundChecks: off, overflowChecks: off.}
  for i, k in picks:
    if not omittedAt(bits, i):
      let r = sources.len + int(k.receiver)
      let e = errorMs(k, model, sources.len, parent.len)
      let square = e * e
      sums[k.source] += square
      sums[r] += square
      sums[parent.len + int(k.cell)] += square
      inc sources[k.source].picks
      inc receivers[k.receiver].picks
      inc cells[k.cell].picks
      let a = root(parent, int(k.source))
      let b = root(parent, r)
      parent[max(a, b)] = int32(min(a, b))
    elif abs(k.ms) < Inf and abs(k.offset) < Inf:
      inc sources[k.source].leftOut
      inc receivers[k.receiver].leftOut
  {.pop.}

proc reportTerms(t: var TimeTerms; w: var Work; minPicks: int) {.raises: [].} =
  # Every nonempty component has a source as its lowest index and therefore as its root.
  for i, term in t.sources.mpairs:
    if term.picks > 0:
      let a = root(w.parent, i)
      if a == i:
        term.part = int32(t.parts)
        inc t.parts
      else:
        term.part = t.sources[a].part
      term.rmsMs = float32(sqrt(w.gradient[i] / float64(term.picks)))
  for i, term in t.receivers.mpairs:
    if term.picks > 0:
      let r = t.sources.len + i
      let a = root(w.parent, r)
      term.part = t.sources[a].part
      term.rmsMs = float32(sqrt(w.gradient[r] / float64(term.picks)))

  # Reuse the CG vectors to accumulate source and receiver means at each part's root.
  for i in 0..<w.parent.len:
    w.gradient[i] = 0
    w.direction[i] = 0
    w.product[i] = 0
    w.diagonal[i] = 0
  for i, term in t.sources:
    if term.picks >= minPicks:
      let a = root(w.parent, i)
      w.gradient[a] += w.model[i]
      w.direction[a] += 1
  for i, term in t.receivers:
    if term.picks >= minPicks:
      let r = t.sources.len + i
      let a = root(w.parent, r)
      w.product[a] += w.model[r]
      w.diagonal[a] += 1
  for i in 0..<w.parent.len:
    w.gradient[i] = if w.direction[i] > 0 and w.diagonal[i] > 0:
      (w.gradient[i] / w.direction[i] - w.product[i] / w.diagonal[i]) / 2
    else: 0.0
  for i, term in t.sources.mpairs:
    if term.picks >= minPicks:
      term.ms = w.model[i] - w.gradient[root(w.parent, i)]
      term.why = twSolved
  for i, term in t.receivers.mpairs:
    if term.picks >= minPicks:
      let r = t.sources.len + i
      term.ms = w.model[r] + w.gradient[root(w.parent, r)]
      term.why = twSolved

  for i, cell in t.cells.mpairs:
    let c = w.parent.len + i
    if cell.picks > 0:
      cell.rmsMs = float32(sqrt(w.gradient[c] / float64(cell.picks)))
    if cell.picks >= minPicks:
      if w.model[c] > 0:
        cell.velocity = 1000 / w.model[c]
        cell.why = cwSolved
      else:
        cell.why = cwNotPositive

proc solveTimeTerms*(picks: openArray[TimePick]; sources, receivers, cells: int;
    params = TimeTermParams(); stop: StopCheck = nil): TimeTerms {.raises: [ValueError].} =
  ## Splits first-break times as `ms = source + receiver + offset * 1000 / velocity`.
  ## Pass one arrival branch in any order. Append every shot before solving. Conjugate gradients
  ## on the normal equations read the list once per step. The next round leaves out residuals
  ## beyond `max(outlierFloorMs, outlierSigmas * RMS)` and can take earlier picks back. A large
  ## share of late picks can raise the RMS enough to stay in. Read `rmsMs` and `converged`.
  ## The stopping metric is the square root of the sum of squared normal residuals divided
  ## by their squared column norms and by the kept pick count. A selection settles when at most
  ## one pick in 10,000 changes sides, or rejection is disabled.
  ##
  ## In each part, the mean resolved source term equals the mean resolved receiver term when both
  ## exist. In a part with resolved terms on one side only, their constant is arbitrary and only
  ## differences between them hold. Source plus receiver holds within one part. One wild pick
  ## between parts can join them and move their constants. Velocity is assumed constant within a
  ## cell. Azimuths are left to the caller. On a line shot from one end the reported delays can be
  ## wrong despite a small RMS.
  ##
  ## Runs on the calling thread. All buffers are allocated before the first step. Calls `stop`
  ## once before each pass. Bad limits, negative counts, excessive sizes, out-of-range indices and
  ## negative finite offsets raise `ValueError`. A nonfinite time or offset counts as unusable.
  result = TimeTerms()
  discard timeTermsMemory(picks.len, sources, receivers, cells)
  if picks.len > int32.high or sources > int32.high - receivers:
    raise newException(ValueError, "time-term pick and station counts must fit int32")
  if params.minPicks < 2 or not (params.outlierFloorMs >= 0) or
      not (params.outlierSigmas >= 0 and params.outlierSigmas < Inf) or
      not (params.toleranceMs > 0 and params.toleranceMs < Inf) or
      params.maxRounds < 1 or params.maxSteps < 1:
    raise newException(ValueError, "invalid time-term parameters")

  template checkStop() =
    if stop != nil and stop():
      result = TimeTerms(stopped: true)
      return

  checkStop()
  for k in picks:
    if not indicesIn(k, sources, receivers, cells):
      raise newException(ValueError, "time-pick index outside its count")
    if k.offset < 0 and k.offset > -Inf:
      raise newException(ValueError, "negative time-pick offset")
    result.unusable += int(not (abs(k.ms) < Inf and abs(k.offset) < Inf))

  let
    stations = sources + receivers
    unknowns = stations + cells
  var w = Work(model: newSeq[float64](unknowns), gradient: newSeq[float64](unknowns),
    direction: newSeq[float64](unknowns), product: newSeq[float64](unknowns),
    diagonal: newSeq[float64](unknowns), omitted: newSeq[uint64](maskWords(picks.len)),
    parent: newSeq[int32](stations))
  result.sources = newSeq[StationTerm](sources)
  result.receivers = newSeq[StationTerm](receivers)
  result.cells = newSeq[CellVelocity](cells)

  if result.unusable < picks.len:
    var limit = Inf
    for round in 0..<params.maxRounds:
      checkStop()
      let selection = selectPicks(picks, w.model, sources, stations, limit,
        w.gradient, w.diagonal, w.omitted)
      result.limitMs = limit
      result.kept = selection.kept
      result.leftOut = picks.len - result.unusable - result.kept
      inc result.rounds
      if selection.kept == 0:
        result.rmsMs = NaN
        break
      let status = fitRound(picks, sources, stations, selection.kept, params, stop, w, result.steps)
      if status == fsStopped:
        return TimeTerms(stopped: true)
      checkStop()
      result.rmsMs = rmsResidual(picks, w.model, w.omitted, sources, stations, selection.kept)
      limit = max(params.outlierFloorMs, params.outlierSigmas * result.rmsMs)
      if status == fsConverged and
          (limit == Inf or (round > 0 and selection.changed <= selection.kept div 10_000)):
        result.converged = true
        break
    checkStop()
    collectEvidence(picks, w.model, w.omitted, w.gradient, w.parent, result.sources,
      result.receivers, result.cells)
    reportTerms(result, w, params.minPicks)

func residualMs*(t: TimeTerms; pick: TimePick): float64 {.raises: [].} =
  ## Pick time minus the solution in ms. NaN for an unusable pick, an unresolved term or velocity,
  ## and a source and receiver of different parts, whose constants are unrelated. Compare its
  ## magnitude with `limitMs` to screen the pick against the final fit. NaN is not a good pick.
  result = NaN
  if indicesIn(pick, t.sources.len, t.receivers.len, t.cells.len) and
      pick.offset >= 0 and pick.offset < Inf and abs(pick.ms) < Inf:
    let source = t.sources[pick.source]
    let receiver = t.receivers[pick.receiver]
    if source.part == receiver.part:
      result = float64(pick.ms) - (source.ms + receiver.ms +
        float64(pick.offset) * (1000 / t.cells[pick.cell].velocity))
