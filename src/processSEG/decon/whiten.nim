## Spectral whitening by zero-phase band-passes and per-band RMS gain.

import ../core/[rows, types, workspace]
import ../filter/[apply, design]
import ../gain/gain

type
  WhitenPlan*[T: SampleType] = object
    ## A bank of complementary cosine-squared band-passes and a centred RMS AGC.
    filters: seq[FilterPlan[T]]
    agc: AgcPlan
    margin: int
    scratch: WorkspaceSize

proc initWhitenPlan*(T: typedesc[SampleType]; band: Corners; dtMs: float64; samples: int;
    bands = 6; windowMs = 500.0; epsilon = DefaultAgcEpsilon): WhitenPlan[T] =
  ## Splits the passband into overlapping filters whose responses add up to
  ## `band`. Crossovers are spaced equally in Hz. On a synthetic narrowing
  ## spectrum the late 12–68 Hz range was 2.0 dB, versus 5.3 dB with octave
  ## spacing. Each band uses an RMS AGC of `windowMs` milliseconds. The sum has
  ## an arbitrary overall level.
  ##
  ## `epsilon` times a band's RMS over the block is added to that band's window
  ## level, which limits the gain. The default is that of `agcOp`. A larger one
  ## keeps quiet stretches quieter, and a zoom then differs from the whole trace
  ## when a stronger event lies outside it: with 0.01 by 9 % for an event 40 dB
  ## stronger and by 71 % for 60 dB (synthetic noise). No value protects a
  ## band that holds only rounding noise from being raised towards the level of
  ## the others, since the RMS is that band's own: keep `band` inside the signal.
  ## Mute after whitening, which raises the filters' ringing in a muted stretch.
  ##
  ## Raises `ValueError` for corners that `bandPass` or `validate` refuses, a
  ## missing low or high cut, fewer than one band, more bands than the passband
  ## has room for, or an AGC window or `epsilon` that `initAgcPlan` refuses.
  bandPass(band).validate(dtMs)
  if band.f2 == 0 or band.f3 == Inf:
    raise newException(ValueError, "whitening needs both a low cut and a high cut")
  if bands < 1:
    raise newException(ValueError, "whitening needs at least one band, got " & $bands)
  if bands > 1:
    if band.f2 == band.f3:
      raise newException(ValueError, "whitening in " & $bands & " bands needs f2 < f3, got " &
        $band.f2 & " Hz for both: use one band")
    # The crossovers are equally wide, so the first one stands for them all.
    let width = (band.f3 - band.f2) / float64(bands - 1)
    try:
      discard highCut(band.f2, band.f2 + width).impulseLength(dtMs)
    except ValueError:
      raise newException(ValueError, $bands & " whitening bands are too many between f2 = " &
        $band.f2 & " and f3 = " & $band.f3 & " Hz at " & $dtMs & " ms: use fewer bands")
  result.agc = initAgcPlan(windowMs, dtMs, samples, epsilon = epsilon)
  result.scratch = result.agc.workspaceSize
  var lowStop = band.f1
  var lowPass = band.f2
  for i in 0..<bands:
    # The next band's rising ramp is this band's falling ramp.
    let highPass = if i == bands - 1: band.f3 else: lowPass
    let highStop = if i == bands - 1: band.f4
                   elif i == bands - 2: band.f3
                   else: band.f2 + (band.f3 - band.f2) * (float64(i + 1) / float64(bands - 1))
    let spec = bandPass(Corners(f1: lowStop, f2: lowPass, f3: highPass, f4: highStop))
    let filter = initFilterPlan(T, spec, dtMs, samples)
    result.margin = max(result.margin, filter.requiredMargin)
    result.scratch = max(result.scratch, filter.workspaceSize)
    result.filters.add filter
    lowStop = highPass
    lowPass = highStop
  result.margin += result.agc.requiredMargin

func requiredMargin*[T](plan: WhitenPlan[T]): int {.inline, raises: [].} =
  ## Samples per side for a zoom window: the largest filter margin plus the
  ## half-width of the AGC window. It is enough with the default `epsilon`. With
  ## a larger one a stronger event outside the window still changes the result,
  ## whatever the margin (see `initWhitenPlan`).
  plan.margin

func workspaceSize*[T](plan: WhitenPlan[T]): WorkspaceSize {.raises: [].} =
  ## Scratch for `whiten`. Reserve it before applying the plan.
  let samples = plan.agc.samples
  when T is float32: plan.scratch + WorkspaceSize(f32: 2 * samples)
  else: plan.scratch + WorkspaceSize(f64: 2 * samples)

proc copyRow[T](src: openArray[T]; dst: var openArray[T]) {.raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  for i in 0..<src.len: dst[i] = src[i]
  {.pop.}

proc addBand[T](src: openArray[T]; dst: var openArray[T]) {.raises: [].} =
  {.push boundChecks: off, overflowChecks: off.}
  for i in 0..<src.len: dst[i] += src[i]
  {.pop.}

proc whitenRow[T](plan: WhitenPlan[T]; x: var openArray[T]; ws: var Workspace) {.raises: [].} =
  let offset = (when T is float32: plan.scratch.f32 else: plan.scratch.f64)
  let n = x.len
  let original = ws.scratch(T, n, offset)
  let buffer = ws.scratch(T, n, offset + n)
  template saved: untyped = original.toOpenArray(0, n - 1)
  template part: untyped = buffer.toOpenArray(0, n - 1)
  copyRow(x, saved)
  plan.filters[0].applyFilter(x, ws)
  plan.agc.agc(x, ws)
  for i in 1..<plan.filters.len:
    copyRow(saved, part)
    plan.filters[i].applyFilter(part, ws)
    plan.agc.agc(part, ws)
    addBand(part, x)

proc whiten*[T: SampleType](plan: WhitenPlan[T]; b: RowBlock[T]; meta: ChunkMeta;
    ws: var Workspace) =
  ## Whitens the live samples of each live row in place. Reserve `plan.workspaceSize`
  ## for blocks with live samples.
  ## Raises `ValueError` if the metadata shape, sample interval or block width
  ## disagrees with the block or plan.
  meta.checkShape(b)
  if not sameInterval(meta.dtMs, plan.agc.dtMs):
    raise newException(ValueError, "whitening sample interval does not match the plan")
  if b.cols > plan.agc.samples:
    raise newException(ValueError, "the block has " & $b.cols & " columns, the whitening plan " &
      "takes " & $plan.agc.samples & " samples")
  for row in 0..<b.len:
    let n = if meta.isLive(row): meta.liveSamples(row, b.cols) else: 0
    if n > 0:
      plan.whitenRow(b.row(row, n), ws)
