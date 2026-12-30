# processSEG

processSEG filters, gains, calibrates and stacks seismic traces in Nim. Use it with
[parseSEG](https://github.com/xrfez/parseSEG) to process a decoded sample tensor one chunk at a
time, from an interactive viewer or a batch job.

- Run a compiled flow in place or keep the raw samples in a separate buffer. A plan gives you
  the sample margin needed to filter a zoom window and reports relative amplitudes after AGC,
  normalization, whitening or a scale, gain, clip, gain curve or deconvolution of calibrated
  amplitudes.
- Reuse scratch memory between calls and use a persistent process pool when you want to
  distribute traces across cores.
- Measure geometry, first breaks, amplitudes and vibrator signals with evidence for each result.
  Pick first breaks with STA/LTA without a velocity guide, then pick again beside a shot fit.
  Compare paired station positions for a feet/metres mismatch or a common shift.
  Use finite `fitBreakLine` model times to guide first-break picks at supported rows.
  Use `checkCycles` to compare picks with their neighbours. Above a reach of five,
  it reports “on another cycle” when both the near and wide checks agree.
- Estimate bottom-node headings from calibrated first arrivals. Supply the remaining tilt,
  position error and horizontal sensitivity ratio to see how much they could turn the heading.
  See the [node guide](docs/guide/nodes.md#estimating-the-heading-from-first-arrivals).
- Inspect what the file's scale headers provide and which values went unused with
  `scaleReport`. See the [calibration guide](docs/guide/calibration.md#the-files-own-factors).
- Remove slow arrivals from a whole gather with `filterDips`. Supply whole station or channel
  numbers for one receiver line and the metres one step of those numbers means. It is for
  spacings of 1 to 10 m: at 25 m slow ground roll folds and a low cut does nearly as well.
- Run predictive deconvolution in a whole-trace flow, or design per trace or per gather
  and inspect the evidence. In a brute stack, the flow runs on chunks that have the stack's
  sample interval.
- Query the offset class and azimuth sector for individual traces. Find a cutoff for unusually
  low record scores with `lowOutlierLimit`.
- Fit a line through trace midpoints with `fitLineBinning` and measure departures from it.
  Write line stacks at the mean midpoint of each bin by enabling `meanMidpoints`.

An FFT band-pass over 2,000 traces of 2,001 float32 samples took **3.15 ms on four
workers** in the recorded benchmark. See the [benchmark program](bench/bfilter.nim)
and the [test conditions and results](bench/README.md#filters).

## Install

Requires Nim 2.4.0 or later.

### Use processSEG in your program

From your project's directory, add the dependency with [Atlas](https://github.com/nim-lang/atlas).

```sh
atlas use https://github.com/xrfez/processSEG
```

You can also declare the dependency in your project's `.nimble` file.

```nim fragment
requires "https://github.com/xrfez/processSEG"
```

### Work on a clone

Clone the repository and fetch its pinned dependencies into `deps/`.

```sh
git clone https://github.com/xrfez/processSEG.git
cd processSEG
atlas rep atlas.lock
```

For a program in the checkout, add `--path:src` to the Nim command. The checkout's
`nim.cfg` supplies the dependency paths. See the
[development guide](docs/guide/development.md) for build and test commands.
Without a local Nim, use the container in [`contrib/devcontainer`](contrib/devcontainer/README.md),
with an editor or with Docker alone (then run `atlas rep atlas.lock` inside).

## Example

```nim
import processSEG

var trace = [2'f32, 4'f32, 6'f32]
demean(trace)
echo trace  # [-2.0, 0.0, 2.0]
```

## Documentation

Start with the [documentation index](docs/index.md) to find a guide, look up a name or
diagnose an error.

## Licence

[MIT](LICENSE).
