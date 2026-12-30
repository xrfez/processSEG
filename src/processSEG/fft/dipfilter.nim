## Remove slow dips from one whole receiver line in a seismic gather.

import std/[math, sets]
from parseSEG import TraceKeys, numSamples, tcrRev2
import ../core/[rows, types, workspace]
import ./plan

type
  DipCutKind* = enum
    ## How the filter selects arrivals to remove.
    dcFan ## Every arrival slower than a velocity.

  DipCut* = object
    ## What is removed from a gather. Build it with `fanCut`.
    case kind: DipCutKind
    of dcFan: cutMps, passMps, maxHz: float64

  DipPlan*[T: SampleType] = object
    ## A cut for one spacing, interval, trace length and number of places.
    ## Immutable after construction. Threads may borrow it with separate workspaces.
    dtMs: float64
    samples, places, bands, lanes: int
    timeFft, spaceFft: FftPlan[T]
    gain: seq[T]
    fftScratch, scratch: WorkspaceSize

  DipEvidence* = object
    ## What a call did to the gather.
    filtered*: int ## Rows filtered, or `Stopped` on cancellation.
    left*: int     ## Rows left bit for bit, including unusable rows.
    empty*: int    ## Places without a usable trace, filled only for the transform.

proc badDip(msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, msg)

func validFan(cut: DipCut): bool =
  cut.cutMps > 0 and cut.passMps > cut.cutMps and cut.passMps < Inf and cut.maxHz > 0

func fanCut*(cutMps, passMps: float64; maxHz = Inf): DipCut =
  ## Removes arrivals slower than `cutMps` in both directions and keeps those faster than
  ## `passMps`, with a cos² ramp in slowness between. Fades out from `maxHz` to 1.25 `maxHz`.
  ## Raises `ValueError` unless `0 < cutMps < passMps < Inf` and `maxHz > 0`.
  result = DipCut(kind: dcFan, cutMps: cutMps, passMps: passMps, maxHz: maxHz)
  if not result.validFan:
    badDip("a fan needs 0 < cut < pass, in m/s, and maxHz > 0")

func aliasHz*(velocityMps, spacing: float64): float64 {.raises: [].} =
  ## The frequency above which this velocity folds at the given spacing in metres.
  velocityMps / (2 * spacing)

func elems(s: WorkspaceSize; T: typedesc): int {.inline.} =
  when T is float32: s.f32
  else: s.f64

func laneElems[T](p: FftPlan[T]): int {.inline.} =
  p.lanesFor * (p.len + 2 * p.bins)

func fade(x: float64): float64 {.inline.} =
  let s = sin(0.5 * PI * clamp(x, 0.0, 1.0))
  s * s

proc initDipPlan*(T: typedesc[SampleType]; cut: DipCut; dtMs, spacing: float64;
    samples, places: int): DipPlan[T] =
  ## Plan for `samples` columns at `dtMs` ms. Set `places` to the highest place number
  ## among the rows to filter minus the lowest, plus one. This includes gaps in the line.
  ## `spacing` is the distance in metres between two places whose numbers differ by one.
  ## It serves only to convert dips to velocities.
  ##
  ## Time is padded by at least 1.25× and space by at least 2×. Raises `ValueError` for
  ## an invalid cut, a nonpositive or nonfinite interval or spacing, or invalid sizes.
  if not cut.validFan:
    badDip("a fan needs 0 < cut < pass, in m/s, and maxHz > 0")
  if not (dtMs > 0 and dtMs < Inf and spacing > 0 and spacing < Inf):
    badDip("a dip plan needs a finite positive interval in ms and spacing in m")
  # Leave room for padding, complex spectra, workspace alignment and byte counts.
  const maxCells = min(int32.high.int, int.high div (32 * sizeof(T)))
  if samples < 1 or places < 1 or places > maxCells div samples:
    badDip("invalid dip plan size: " & $places & " places by " & $samples & " samples")

  let nt = nextFastLen(samples + (samples + 3) div 4)
  let nk = nextFastLen(2 * places)
  result = DipPlan[T](dtMs: dtMs, samples: samples, places: places,
    timeFft: initFftPlan(T, nt), spaceFft: initFftPlan(T, nk))
  result.lanes = result.spaceFft.lanesFor
  let perBand = result.lanes div 2
  let df = (1000 / float64(nt)) / dtMs
  let lastHz = min(1.25 * cut.maxHz, aliasHz(cut.passMps, spacing))
  # DC has no temporal dip. Above lastHz every spatial gain is unity.
  var nf = 0
  while nf + 1 < result.timeFft.bins and float64(nf + 1) * df < lastHz:
    inc nf
  result.bands = (nf + perBand - 1) div perBand
  let nkBins = result.spaceFft.bins
  result.gain = newSeq[T](result.bands * nkBins * result.lanes)
  for f in 1..nf:
    let hz = float64(f) * df
    let band = (f - 1) div perBand
    let lane = 2 * ((f - 1) mod perBand)
    let timeWeight = fade(5 - 4 * (hz / cut.maxHz))
    for k in 1..<nkBins:
      let velocity = (hz * spacing) / (float64(k) / float64(nk))
      let slowness = if velocity <= cut.cutMps: 1.0
                     elif velocity >= cut.passMps: 0.0
                     else: (cut.cutMps / velocity) *
                       ((cut.passMps - velocity) / (cut.passMps - cut.cutMps))
      let gain = T(-timeWeight * fade(slowness))
      let at = (band * nkBins + k) * result.lanes + lane
      result.gain[at] = gain
      result.gain[at + 1] = gain

  result.fftScratch = max(result.timeFft.workspaceSize, result.spaceFft.workspaceSize)
  result.scratch = result.fftScratch
  let work = max(result.timeFft.laneElems, result.spaceFft.laneElems)
  let panel = result.bands * places * result.lanes
  when T is float32: result.scratch.f32 += work + panel
  else: result.scratch.f64 += work + panel
  result.scratch.f64 += 2 * places + 1
  result.scratch.u32 = 2 * places + 1

func workspaceSize*[T](p: DipPlan[T]): WorkspaceSize {.raises: [].} =
  ## The scratch `filterDips` needs. Reserve it once per concurrent call.
  p.scratch

func rms[T](x: openArray[T]): float64 {.raises: [].} =
  var power, peak: float64
  {.push boundChecks: off, overflowChecks: off.}
  for value in x:
    let a = abs(float64(value))
    peak = max(peak, a)
    power += a * a
  # Scale before squaring if float64 could lose the energy or overflow.
  if peak > 0:
    if peak < 1e-150 or peak > 1e150:
      power = 0
      for value in x:
        let scaled = float64(value) / peak
        power += scaled * scaled
      result = peak * sqrt(power / float64(x.len))
      if result == 0: result = peak # A subnormal RMS may round to zero.
    else:
      result = sqrt(power / float64(x.len))
  {.pop.}

proc mixedRecords(meta: ChunkMeta) {.noinline, noreturn.} =
  var records: HashSet[float64]
  for r in 0..<meta.len:
    let id = meta.keys(r).record
    if abs(id) < Inf: records.incl id
  badDip("the rows hold " & $records.len & " records")

proc mixedLine(values: string) {.noinline, noreturn.} =
  badDip("the traces state " & values &
    ": filter one component and one receiver line at a time")

func identification(k: TraceKeys): int16 {.inline.} =
  # Rev 2 marks an interpolated trace by bit 14, beside the code of its component.
  if k.traceCodeRev == tcrRev2 and k.traceCode >= 0: k.traceCode and 0x3FFF
  else: k.traceCode

proc checkGather[T](p: DipPlan[T]; b: RowBlock[T]; meta: ChunkMeta;
    places: openArray[float64]; gatherTraces: int) =
  if b.len != gatherTraces:
    badDip("the block holds " & $b.len & " of the gather's " & $gatherTraces &
      " traces: read the whole gather")
  meta.checkShape(b)
  if places.len != b.len:
    badDip("a dip filter needs one place per row")
  const windowed = "the rows are a window of their traces: filter whole traces, then cut the window"
  if meta.firstSample > 0: badDip(windowed)
  if not sameInterval(meta.dtMs, p.dtMs):
    badDip("the rows' interval " & $meta.dtMs & " ms is not the plan's " & $p.dtMs & " ms")
  var record, line = NaN
  var code = 0'i16
  for r in 0..<b.len:
    if meta.rows.numSamples(r) > b.cols: badDip(windowed)
    let id = meta.keys(r).record
    if abs(id) < Inf:
      if abs(record) < Inf and id != record: mixedRecords(meta)
      record = id
    if meta.isLive(r):
      let rowCode = meta.keys(r).identification
      let rowLine = meta.keys(r).rcvLine
      let newCode = rowCode != 0 and rowCode != code
      let newLine = abs(rowLine) < Inf and rowLine != line
      if newCode or newLine:
        # A zero or nonfinite row is not filtered, so what it states does not count.
        if rms(b.row(r, meta.liveSamples(r, b.cols))) > 0:
          if newCode:
            if code != 0: mixedLine("trace identification codes " & $code & " and " & $rowCode)
            code = rowCode
          if newLine:
            if abs(line) < Inf: mixedLine("receiver lines " & $line & " and " & $rowLine)
            line = rowLine
  if b.cols != p.samples:
    badDip("the block has " & $b.cols & " samples, the dip plan needs " & $p.samples)

proc gridRows[T](p: DipPlan[T]; b: RowBlock[T]; meta: ChunkMeta; places: openArray[float64];
    grid, rowOf: ptr UncheckedArray[uint32]; levels, rowLevel: ptr UncheckedArray[float64]):
    DipEvidence =
  var used, step: int
  var lowest = Inf
  var highest = -Inf
  var fraction = b.len
  for r in 0..<b.len:
    if meta.isLive(r):
      let level = rms(b.row(r, meta.liveSamples(r, b.cols)))
      if level > 0: # Exclude zero rows and NaN levels from nonfinite samples.
        let place = places[r]
        if not (abs(place) < Inf):
          badDip("trace " & $(r + 1) & " has no place: give its station or channel number")
        if place != trunc(place):
          fraction = min(fraction, r)
        else:
          # One extra row guarantees a duplicate if the span fits. Keep checking
          # the remaining places because missing numbers, span and step come first.
          if used <= p.places:
            rowOf[used] = uint32(r)
            rowLevel[used] = level
            inc used
          lowest = min(lowest, place)
          highest = max(highest, place)
          # The gcd is the same from any anchor. Halve before subtracting opposite
          # extremes and cap distances that will be refused by the span check.
          let half = abs(place * 0.5 - places[rowOf[0]] * 0.5)
          step = gcd(step, int(2 * min(half, 0.5 * float64(p.places))))
  if fraction < b.len:
    badDip("trace " & $(fraction + 1) & " stands at " & $places[fraction] &
      ": a place is a whole number")
  const exact = 1'i64 shl 53 # Beyond this, float64 skips whole numbers.
  let halfSpan = highest * 0.5 - lowest * 0.5
  if halfSpan >= 0.5 * float64(p.places):
    let span = if halfSpan >= 0.5 * float64(exact): "more than " & $exact
               else: $(int64(2 * halfSpan) + 1)
    badDip("the traces span " & span & " places, the dip plan has " & $p.places)
  if step > 1:
    let size = if abs(lowest) < float64(exact): $abs(int64(lowest)) else: $abs(lowest)
    let (sign, shift) = if lowest < 0: ("-", " + ") else: ("", " - ")
    badDip("the places step by " & $step & " from " & sign & size & ": give (place" & shift &
      size & ") / " & $step & ", and plan with " & $(int(2 * halfSpan) div step + 1) &
      " places and the distance covered by " & $step & " original station or channel intervals")

  for j in 0..<p.places:
    grid[j] = 0
    levels[j] = 0
  for k in 0..<used:
    let j = int(places[rowOf[k]] - lowest)
    if grid[j] != 0:
      badDip("traces " & $grid[j] & " and " & $(rowOf[k] + 1) &
        " stand at one place: pass one receiver line and one component")
    grid[j] = rowOf[k] + 1
    levels[j] = rowLevel[k]

  result.empty = p.places - used
  result.left = b.len
  if result.empty > p.places div 2:
    badDip("more than half the " & $p.places & " places are empty")
  if used < 12:
    badDip("a dip filter needs 12 live traces, got " & $used)

proc dipGain[T](gain: openArray[T]; re, im: var openArray[T]) {.noinline, raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  for k in 0..<gain.len:
    re[k] *= gain[k]
    im[k] *= gain[k]
  {.pop.}

proc transformBand[T](p: DipPlan[T]; band: int; panel, work: ptr UncheckedArray[T];
    levels: ptr UncheckedArray[float64]; ws: var Workspace) {.raises: [].} =
  let lanes = p.lanes
  let nx = p.spaceFft.len * lanes
  let nb = p.spaceFft.bins * lanes
  let base = band * p.places * lanes
  # Interpolate balanced traces in frequency (linear fill commutes with the time FFT).
  # Extend the nearest live trace at an end where there are no two neighbours.
  copyMem(work, addr panel[base], p.places * lanes * sizeof(T))
  var first = 0
  while first < p.places:
    if levels[first] > 0:
      inc first
    else:
      var after = first + 1
      # Row selection leaves only positive levels and exactly zero for gaps.
      while after < p.places and not (levels[after] > 0): inc after
      let lo = if first == 0: after else: first - 1
      let hi = if after == p.places: lo else: after
      for j in first..<after:
        let mix = if lo == hi: T(0) else: T(j - lo) / T(hi - lo)
        for l in 0..<lanes:
          let a = panel[base + lo * lanes + l]
          let z = panel[base + hi * lanes + l]
          work[j * lanes + l] = a + mix * (z - a)
      first = after
  zeroMem(addr work[p.places * lanes], (nx - p.places * lanes) * sizeof(T))
  template x: untyped = toOpenArray(work, 0, nx - 1)
  template re: untyped = toOpenArray(work, nx, nx + nb - 1)
  template im: untyped = toOpenArray(work, nx + nb, nx + 2 * nb - 1)
  p.spaceFft.forwardLanes(lanes, x, re, im, ws)
  dipGain(p.gain.toOpenArray(band * nb, (band + 1) * nb - 1), re, im)
  p.spaceFft.inverseLanes(lanes, re, im, x, ws)
  copyMem(addr panel[base], work, p.places * lanes * sizeof(T))

proc timeRun[T](p: DipPlan[T]; b: RowBlock[T]; meta: ChunkMeta; first: int;
    grid: ptr UncheckedArray[uint32]; levels: ptr UncheckedArray[float64];
    panel, work: ptr UncheckedArray[T]; ws: var Workspace; inverse: static bool): int {.
    raises: [].} =
  let lanes = p.timeFft.lanesFor
  let nx = p.timeFft.len * lanes
  let nb = p.timeFft.bins * lanes
  let count = min(lanes, p.places - first)
  let perBand = p.lanes div 2
  let nf = min(p.timeFft.bins - 1, p.bands * perBand)
  template x: untyped = toOpenArray(work, 0, nx - 1)
  template re: untyped = toOpenArray(work, nx, nx + nb - 1)
  template im: untyped = toOpenArray(work, nx + nb, nx + 2 * nb - 1)
  when inverse:
    zeroMem(addr work[nx], 2 * nb * sizeof(T))
  else:
    zeroMem(work, nx * sizeof(T))
    for l in 0..<count:
      let level = levels[first + l]
      if level > 0:
        let r = int(grid[first + l]) - 1
        let src = b.rowPtr(r)
        let n = meta.liveSamples(r, b.cols)
        for i in 0..<n:
          work[i * lanes + l] = T(float64(src[i]) / level)
  when not inverse:
    p.timeFft.forwardLanes(lanes, x, re, im, ws)
  for f in 1..nf:
    let band = (f - 1) div perBand
    let slot = 2 * ((f - 1) mod perBand)
    let base = (band * p.places + first) * p.lanes + slot
    for l in 0..<count:
      let at = base + l * p.lanes
      let bin = f * lanes + l
      when inverse:
        work[nx + bin] = panel[at]
        work[nx + nb + bin] = panel[at + 1]
      else:
        panel[at] = work[nx + bin]
        panel[at + 1] = work[nx + nb + bin]
  when inverse:
    p.timeFft.inverseLanes(lanes, re, im, x, ws)
    for l in 0..<count:
      let level = levels[first + l]
      if level > 0:
        let r = int(grid[first + l]) - 1
        let dst = b.rowPtr(r)
        let n = meta.liveSamples(r, b.cols)
        for i in 0..<n:
          dst[i] = T(float64(dst[i]) + level * float64(work[i * lanes + l]))
        inc result

proc filterDips*[T: SampleType](p: DipPlan[T]; b: RowBlock[T]; meta: ChunkMeta;
    places: openArray[float64]; gatherTraces: int; ws: var Workspace;
    stop: StopCheck = nil): DipEvidence =
  ## Filter one complete gather in place. Supply its full trace count and each row's
  ## whole-numbered place along one receiver line. Use station numbers (`rcvPoint`),
  ## or channels (`channel`) if the file has no stations. The parseSEG keys are float64
  ## and use NaN for unknown numbers. With coordinates alone, round distance along
  ## the line divided by spacing yourself. Rows may come in any order. Only differences
  ## count, with the lowest usable number at the first place.
  ##
  ## A receiver off its place is filtered as if it stood there. Nothing is resampled.
  ## With ±20% and ±40% scatter in a synthetic gather, the losses were 0.81 and 1.73 dB
  ## of about 17 dB of ground-roll attenuation. Over 12 draws the mean losses were 0.29
  ## and 0.57 dB and the worst were 0.84 and 1.67 dB. A separate study measured 0.4
  ## and 1.2 dB at the same scatter levels.
  ##
  ## It is for spacings of 1 to 10 m: at 25 m slow ground roll folds and a low cut does
  ## nearly as well.
  ##
  ## Usable rows are balanced by RMS and restored to their own scale. Dead, auxiliary,
  ## failed, zero and nonfinite rows keep their bits and their place numbers are ignored.
  ## Padding past trace ends also keeps its bits. The padded 0 Hz bin stays unchanged,
  ## but cutting off the padding can change a trace's mean.
  ##
  ## Raises `ValueError` before writing samples for a partial gather, a trace window,
  ## multiple records, usable rows that state two trace identification codes
  ## (`traceCode`) or two receiver lines (`rcvLine`), missing or fractional places, a
  ## span beyond the plan, a common step greater than one, duplicate places, more than
  ## half the places empty, fewer than 12 usable traces, or incompatible plan and input.
  ## An unknown code (0) or line (NaN) agrees with any. Reserve `p.workspaceSize` in `ws`.
  ##
  ## A true `stop` before writeback returns `Stopped` in `filtered` and leaves every sample
  ## unchanged. The check is called between transform batches and once before writeback.
  ## A valid, reserved call does not allocate.
  checkGather(p, b, meta, places, gatherTraces)
  let grid = ws.scratch(uint32, p.places)
  let rowOf = ws.scratch(uint32, p.places + 1, p.places)
  let rowLevel = ws.scratch(float64, p.places + 1, p.scratch.f64 - 2 * p.places - 1)
  let levels = ws.scratch(float64, p.places, p.scratch.f64 - p.places)
  result = gridRows(p, b, meta, places, grid, rowOf, levels, rowLevel)
  if p.bands > 0:
    let workAt = p.fftScratch.elems(T)
    let workLen = max(p.timeFft.laneElems, p.spaceFft.laneElems)
    let work = ws.scratch(T, workLen, workAt)
    let panelLen = p.bands * p.places * p.lanes
    let panel = ws.scratch(T, panelLen, workAt + workLen)
    # The unused lanes of the last frequency group must have zero input on reuse.
    zeroMem(panel, panelLen * sizeof(T))
    for first in countup(0, p.places - 1, p.timeFft.lanesFor):
      if stop != nil and stop():
        result.filtered = Stopped
        return
      discard timeRun(p, b, meta, first, grid, levels, panel, work, ws, false)
    for band in 0..<p.bands:
      if stop != nil and stop():
        result.filtered = Stopped
        return
      transformBand(p, band, panel, work, levels, ws)
    if stop != nil and stop():
      result.filtered = Stopped
      return
    for first in countup(0, p.places - 1, p.timeFft.lanesFor):
      result.filtered += timeRun(p, b, meta, first, grid, levels, panel, work, ws, true)
    result.left -= result.filtered
