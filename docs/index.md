# processSEG documentation

Use this index to find the page for your task. Each fenced `nim` example in a guide
is a complete program. The documentation tests compile and run those examples.

To filter a SEG-Y and write the result with its headers, start from the
[README example](../README.md#example-filter-your-own-file). To turn field shots into a stacked
section, start from [field-stack.md](guide/field-stack.md).

| You want to | Read |
|---|---|
| Understand the model: `ChunkMeta`, `RowBlock`, `Workspace`, live rows, the time axis; a first kernel call; metas from a file | [getting-started.md](guide/getting-started.md) (start here) |
| Build, edit and compile a processing flow; apply it in place or `src → dst` | [pipelines.md](guide/pipelines.md#build-compile-apply) |
| Process a zoom window with enough margin (`requiredMargin`, `decodeWindow`) | [pipelines.md](guide/pipelines.md#zoom-windows) |
| Design and apply predictive deconvolution | [deconvolution.md](guide/deconvolution.md) |
| Cut ground roll on whole shot gathers and choose between a fan and a low cut | [dip-filter.md](guide/dip-filter.md) |
| Spread the work over threads (`ProcessPool`, or your own threads with plan parts) | [pipelines.md](guide/pipelines.md#the-process-pool) |
| Convert recorded counts to volts or physical units; enter sensor sensitivities; check what a file says about its scale | [calibration.md](guide/calibration.md) |
| Apply fixed, normalized, AGC or time-variant gain | [gain.md](guide/gain.md) |
| Compute statistics for a GPU display gain (`traceStatsInto`, `panelStats`) | [gain.md](guide/gain.md#statistics-for-a-shader-uniform) |
| Show an amplitude spectrum of a selection | [gain.md](guide/gain.md#amplitude-spectra) |
| Build velocity functions and fields; read VELF, HANDVEL or CSV picks | [velocity-and-stack.md](guide/velocity-and-stack.md) |
| Draw moveout ticks over a gather; flatten first breaks (LMO) | [velocity-and-stack.md](guide/velocity-and-stack.md#moveout-overlays) |
| Apply datum statics, NMO, bin and stack | [velocity-and-stack.md](guide/velocity-and-stack.md#nmo-and-stacking-by-hand) |
| Find the velocity that flattens a gather (semblance and its peaks) | [velocity-and-stack.md](guide/velocity-and-stack.md#which-velocity-flattens-a-gather) |
| Turn a land SEG-Y and SPS survey into a stacked section and PNG | [field-stack.md](guide/field-stack.md) |
| Brute-stack a whole file and write the stack as SEG-Y | [velocity-and-stack.md](guide/velocity-and-stack.md#a-brute-stack-of-a-file) |
| Check geometry from the keys, pick first breaks, find swapped receivers | [qc.md](guide/qc.md) |
| Estimate a receiver position from first breaks | [Receiver position](guide/qc.md#estimating-a-receiver-position) |
| Measure signal-to-noise per trace or per gather | [qc.md](guide/qc.md#signal-to-noise-ratios) |
| Generate a sweep or read a recorded pilot; write it as SEG-Y with its sweep fields | [vibroseis.md](guide/vibroseis.md#sweeps-and-pilots) |
| Resample a pilot, or pass it through the recorder's filter | [vibroseis.md](guide/vibroseis.md#matching-the-pilot-to-the-data) |
| Correlate vibroseis records, or deconvolve the sweep | [vibroseis.md](guide/vibroseis.md#correlation-and-sweep-deconvolution) |
| Stack repeated sweeps (vertical, diversity) | [vibroseis.md](guide/vibroseis.md#stacking-repeated-sweeps) |
| Cut continuous node recordings into records at shot times | [vibroseis.md](guide/vibroseis.md#continuous-recordings) |
| Rotate a bottom node's components to north, east, down or radial, transverse | [nodes.md](guide/nodes.md) |
| QC a vibrator's wireline signals (reference, ground force, mass, baseplate): every plot's values, limits, the ground force from mass and baseplate | [vibrator-qc.md](guide/vibrator-qc.md) |
| Track phase, force and harmonic distortion against sweep time | [vibrator-qc.md](guide/vibrator-qc.md#against-sweep-time) |
| Correlate a signal with its reference; compare two signals; a time-frequency picture | [vibrator-qc.md](guide/vibrator-qc.md#correlation-with-the-reference) |
| Read SPS, join traces by station; describe patches, generate X records | [survey-qc.md](guide/survey-qc.md#patches-describing-and-generating-x-records) |
| Bin a survey automatically; pre-plot and actual fold maps, their difference | [survey-qc.md](guide/survey-qc.md#binning-and-fold-maps) |
| Check field records against the XPS (missing, unlisted, mismatched records) | [survey-qc.md](guide/survey-qc.md#record-completeness) |
| Flag dead, clipped, spiky, noisy traces by their amplitudes | [survey-qc.md](guide/survey-qc.md#amplitude-qc) |
| Run field QC on public Line 001 or your own SEG-Y and SPS files | [Tried on public data](proof.md) |
| Build a small synthetic shot gather, or a ground force with a known phase error and harmonic distortion | [synthetic.md](guide/synthetic.md) |
| Look up a type, procedure or exception contract | [API reference](api.md) |
| Check units, live rows, buffer layout and workspaces | [Calling conventions](guide/conventions.md) |
| Diagnose an error, missing result or unsupported operation | [Limits and errors](limits.md) |
| Connect processSEG to a seismic viewer | [Integration contract](integration.md) |
| Install dependencies, build or change the library | [Development guide](guide/development.md) |
| Check measured kernel, pool and batch performance | [Benchmarks](../bench/README.md) |

See [parseSEG](https://github.com/xrfez/parseSEG) for opening, prefetching, reading sample
windows, editing headers and writing seismic files.

The [API reference](api.md) starts with a list of modules. To find a declaration by name
and see its line number, run this command from the checkout root.

```sh
grep -n "^### " docs/api.md
```

Names re-exported from Nim's standard library are in a list of their own at the end.
