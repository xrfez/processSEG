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
    bands = 6; windowMs = 500.0; epsilon = 0.01): WhitenPlan[T] =
  ## Splits the passband into overlapping filters whose responses add up to
  ## `band`. Crossovers are spaced equally in Hz. On a synthetic narrowing
  ## spectrum the late 12–68 Hz range was 2.1 dB, versus 5.4 dB with octave
  ## spacing. Each band uses an RMS AGC of `windowMs` milliseconds. `epsilon`
  ## multiplies that band's trace RMS to limit gain. The sum has an arbitrary
  ## overall level. Raises `ValueError` for fewer than one band, a missing
  ## low or high cut, or parameters refused by the filter or AGC.
  if bands < 1:
    raise newException(ValueError, "whitening needs at least one band, got " & $bands)
  if band.f2 == 0 or band.f3 == Inf:
    raise newException(ValueError, "whitening needs both a low cut and a high cut")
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
    # Preserve the local convolution on a zoom window without fitting a trace-wide trend.
    let filter = initFilterPlan(T, spec, dtMs, samples, trNone)
    result.margin = max(result.margin, filter.requiredMargin)
    result.scratch = max(result.scratch, filter.workspaceSize)
    result.filters.add filter
    lowStop = highPass
    lowPass = highStop
  result.margin += result.agc.requiredMargin

func requiredMargin*[T](plan: WhitenPlan[T]): int {.inline, raises: [].} =
  ## Samples per side for a zoom window: the largest filter margin plus the
  ## half-width of the AGC window.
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
