# processSEG

processSEG is a Nim library that cleans, checks and stacks seismic recordings. It is for
people who write their own programs: you read a file, call a few procedures, and write a file.
A trace is what one sensor recorded after one shot. A stack lines up the traces that share a
midpoint between shot and sensor and averages them, so echoes from below stand out from the noise.

[![A stacked seismic section: position along the line across, 0 to 3 seconds down](docs/images/line001-stack.png)](docs/proof.md#stacking-line-001)

*A public 2-D land line, from 251 field shots to this section by one example program. A person typed
the velocities. The run took 4.9 s and 149 MiB of memory (Ryzen 9 3950X). The bands may be
reflections; a stack alone proves none. [Repeat it yourself](docs/proof.md#stacking-line-001).*

## What you can do with it

- **Check a field recording.** Find [missing records and bad traces](docs/guide/survey-qc.md)
  and [wrong positions](docs/guide/qc.md), or run the ready program [lineqc](examples/README.md).
- **Clean it.** [Filter, mute and even out amplitudes](docs/guide/pipelines.md), cut slow
  [surface waves](docs/guide/dip-filter.md), suppress [ringing](docs/guide/deconvolution.md), or
  convert counts to [physical units](docs/guide/calibration.md).
- **[Pick first breaks](docs/guide/qc.md#first-breaks),** the first arrival on each trace.
- **Find velocities and stack.** Follow [field shots to a section](docs/guide/field-stack.md), or
  take the [single steps](docs/guide/velocity-and-stack.md).
- **Work with vibrators,** trucks that shake the ground in place of a blast.
  [Correlate and stack sweeps](docs/guide/vibroseis.md), and measure each vibrator's
  [phase, force and distortion](docs/guide/vibrator-qc.md).
- **Work with ocean-bottom nodes.** Estimate the heading and [rotate](docs/guide/nodes.md) the
  components, and [cut continuous recordings](docs/guide/vibroseis.md#continuous-recordings) by shot.

## Why this one

- **Its numbers are checked against NumPy and SciPy.** Band-pass, Butterworth, deconvolution and
  pilot correlation differ by less than 0.00001 of the peak on two synthetic records
  ([table, with the samples left out](docs/proof.md#numerical-agreement-with-numpy-and-scipy)).
- **It is fast.** A band-pass over 2,000 traces of 2,001 float32 samples takes 11.9 ms on one thread
  and 3.15 ms on four (Ryzen 9 3950X, `-d:danger`, AVX2; [conditions](bench/README.md#filters)).
- **You control memory and threads.** A flow works in place on the block of traces you give it, on
  your thread. For more cores, create a [pool](docs/guide/pipelines.md#the-process-pool) or give
  the [file stack](docs/guide/velocity-and-stack.md#a-brute-stack-of-a-file) more workers.
- **It says why it refuses.** A filter that does not fit the data stops with
  `op 0 (opFilter): f4 = 300.0 Hz is above Nyquist (250.0 Hz at 2.0 ms)`. A measurement it
  cannot judge comes back marked so ([meanings](docs/limits.md#what-an-error-or-status-means)).

Other free software may suit you better:

- [ObsPy](https://docs.obspy.org/), if you work in Python or with earthquakes: a framework for
  seismology that also fetches waveforms, events and stations from data centres.
- [Seismic Unix](https://wiki.seismic-unix.org/start), if you want finished commands: more than 450
  tools, migration among them, for teaching and for 2-D data of moderate size.
- [Madagascar](https://ahay.org/wiki/Main_Page), for research that others can repeat: more than
  1,000 programs, and processing flows written in Python.

## Example: filter your own file

[Install](#install) first. Save this as `first.nim` beside `line.sgy`, your recording in SEG-Y, the
usual file format. It writes `line-filtered.sgy` with the same trace headers.
[parseSEG](https://github.com/xrfez/parseSEG) reads and writes the files.

```nim
import parseSEG, processSEG

var f = openSeismic("line.sgy", keys = true)           # keys: offsets, intervals, trace status
let flow = initPipeline([
  bandPassOp(Corners(f1: 4, f2: 8, f3: 60, f4: 80)),   # keeps 8 to 60 Hz, fades out to 4 and 80
  agcOp(windowMs = 500)])                              # evens out loud and quiet parts
let plan = flow.compile(float32, chunkMeta(f, 0 .. 0).dtMs, f.maxSamples)
var ws = initWorkspace()                               # scratch memory, used again for each block
ws.reserve(plan)

var w = openSeismicWriter("line-filtered.sgy", like = f, segyFormat = st1)
for first in countup(0, f.len - 1, 1000):              # 1000 traces at a time
  let traces = first .. min(first + 999, f.len - 1)
  var samples = f.readTraces(traces)                   # one row per trace
  plan.apply(samples, chunkMeta(f, traces), ws)        # in place
  for row in 0 ..< traces.len:
    w.writeTrace(f, first + row, samples, row)
for problem in w.close(): echo problem                 # the output file appears here
echo f.len, " traces written to line-filtered.sgy"
```

For your file, change the two names and the four frequencies, which must stay below half the
sampling rate (250 Hz at 2 ms). `agcOp` hides true amplitude differences: `gainDbOp(6)` in its
place doubles every sample instead. Keep `st1`, which writes floating-point samples: the AGC brings
them to about 1, and a file of whole numbers would lose them.

## Install

You need [Nim](https://nim-lang.org/install.html) 2.4.0 or later with a C compiler, on Linux or
Windows, and [Atlas](https://github.com/nim-lang/atlas), which fetches Nim packages. In a new
folder, save the line `requires "https://github.com/xrfez/processSEG"` as `first.nimble`. Then fetch
the packages, and build and run `first.nim`:

```sh
atlas install
nim c -d:release -r first.nim
```

In a project you already have, run `atlas use https://github.com/xrfez/processSEG`.
To work on the library or run its example programs, clone it and run `atlas rep atlas.lock` there
([development guide](docs/guide/development.md)). Without a local Nim, use the container in
[`contrib/devcontainer`](contrib/devcontainer/README.md).

## What it does not do

- **Migration,** which moves dipping echoes to their true place: use Seismic Unix or Madagascar.
- **Choose velocities for you.** It shows where to look, and you decide.
- **Show data.** It has no viewer. Yours can call it: [integration contract](docs/integration.md).
- **Read or write recordings itself.** That is parseSEG's work, for SEG-Y, SEG-D and SEG-2.

See [limits and errors](docs/limits.md) for the rest.

## For a coding agent

[docs/index.md](docs/index.md) names the page for each task; its `nim` blocks are complete programs
that the tests run. [docs/api.md](docs/api.md) holds every public name with its signature
(`grep -n "^### " docs/api.md`). Read the [common mistakes](docs/limits.md#common-mistakes)
before you write code. Import both `parseSEG` (files, trace keys, tensors) and `processSEG`.

Licence: [MIT](LICENSE).
