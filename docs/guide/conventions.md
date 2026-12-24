# Calling processSEG

Import `parseSEG, processSEG` when you work with files, trace keys or tensors. parseSEG owns
those types and operations. processSEG also exposes the shared leap-second table, the
`SampleType` constraint and the standard option helpers used by its API.

## Rows, time and units

- Use milliseconds for time, hertz for frequency and decibels for gain. Use the same distance
  unit for coordinates and offsets, and that unit per second for velocity. Read the file's
  `summary.coordinateUnits` and convert coordinates and velocities together if needed.
- A block's column `j` in row `r` is at `t0Ms[r] + (firstSample + j) * dtMs`. For a
  decoded window, pass its first column in the full trace as `firstSample`. For full traces
  use zero. Supply a finite, positive `dtMs`.
- A row is live with status `tsLive` or `tsUnknown` and no decode failure. Its live sample
  count is `numSamples - firstSample`, clamped to the block width. Most processing uses
  only those samples. Dead, auxiliary and failed rows and right-hand padding are generally
  skipped. [Calibration](calibration.md) has separate rules for dead and auxiliary rows.
- An absent floating-point trace key is NaN. Keep missing times and offsets as NaN and check the
  operation's documented fallback or status. Zero is a valid time and offset. The other keys have
  their own unknown value: `traceCode` is 0 and `status` is `tsUnknown`. A SEG-Y header can leave
  the sample interval at 0: `intervalMs` raises `ValueError` for it as for NaN, so pass `dtMs` to
  `chunkMeta` then.
- Amplitudes keep their recorded units until calibrated. Supply sensitivities, descales and
  masses with their units. The converted values are held in SI.

## Call forms and storage

A plan usually comes first, followed by input and optional output samples, `ChunkMeta`,
operation parameters, caller-owned result buffers, then scratch and any defaulted options.
A standalone row kernel usually takes a `var openArray[T]` and the live length comes from
the slice you pass. Tensor and `RowBlock[T]` forms process a block with its metadata.
Operations without a plan often start with the data, as in `b.applyNmo(meta, velocity,
params, ws)`.

Use `plan.apply(b, meta, ws)` to process in place or `plan.apply(src, dst, meta, ws)` to keep
the raw samples. The latter copies the rows as part of the first operation. For a plan that
stores coefficients in the sample type, give that type when creating the plan
(`flow.compile(float32, ...)`, for example). Some plans, such as `AgcPlan` and `NormalizePlan`,
serve both sample types. Kernels generally sum in float64.

Reserve the requested workspace before using a kernel that takes one. `ws.reserve(size)`
grows scratch only if needed and does not preserve its contents when it grows. A plan's
`workspaceSize` or operation-specific workspace query gives the size. For example, the
`measureShape` overload with a caller-owned `HilbertPlan` uses `hp.shapeWorkspace`. Pool
operations manage scratch for their workers. Constructors, helpers returning sequences,
and higher-level batch and survey routines can allocate. An `Into` form fills a
caller-supplied result. See the [API reference](../api.md) for required lengths and scratch.

Keep a view's tensor, row metadata and any borrowed columns alive until the last call
that uses the view. For parallel processing, share an immutable plan where its contract
permits it, use one workspace per worker, and give each worker disjoint writable rows.
See [pipelines](pipelines.md#your-own-threads) and the
[integration contract](../integration.md#plans-and-buffers-the-interactive-loop).

## Argument checks

Validate shapes, intervals and options when preparing a block or a plan. Use the procedure's
signature to find its exception contract. Many row kernels declare `{.raises: [].}` and
expect the caller to satisfy their preconditions. The checked `clip`, `taperPads` and
`percentileAbs` row forms raise `ValueError` for invalid limits, a ramp that does not fit
or a percentile outside 0–100, respectively. See [limits and errors](../limits.md) for
common mistakes and missing results.
