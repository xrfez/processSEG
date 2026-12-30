# Limits, errors and common mistakes

## What the library does not do

- Use parseSEG to open, decode and write seismic files. The batch helpers take opened files
  and use parseSEG to read traces and write the stack. `readVelocities` reads a velocity
  pick file.
- Use an explicit resampling step for recordings with different sample intervals. A
  brute stack needs one live-trace interval. A plan works at the interval it was built for.
- Convert coordinate units before applying geometry or velocity operations. A local
  transverse Mercator grid from `measuregrid` includes projection distortion, which grows
  away from the central meridian. Near the equator, accuracy degrades beyond about 75° of
  longitude from the central meridian.
- Supply the sensor response and recording gain for calibration. One sensitivity applies
  in the sensor's flat band. See [calibration](guide/calibration.md).
- Treat QC results as estimates with evidence. A receiver fit assumes fixed shots and picks
  from one arrival branch. Mixed branches, timing errors or shifted shot coordinates can
  produce a misleading displacement. See [first breaks and geometry QC](guide/qc.md).
- Look at the first-break picks with confidence 0 and an earlier onset. The picker does not
  choose between the two; `chooseByLine` does where the record's picks show one line, and
  leaves the doubtful picks at 0 where two good lines disagree, unless the caller says which.
  It can be wrong, with confidence, when noise before the breaks lines up across the traces
  and only its line is good, and with a first arrival near the noise.
- A confident first-break pick can sit on another cycle than its neighbours: the confidence
  measures the SNR at the pick, not agreement along the line. `checkCycles` looks for such picks.
- A right first-break pick can be unsure when the noise window includes side lobes of a
  zero-phase wavelet. For records you know to be clean, `fitBreakLine` can be asked for a second
  fit through unsure picks (`retryFrom = 0.25`). It reports the cutoff of its line, and each pick
  keeps its own SNR and confidence.
- A trusted line can lie on a later arrival stronger than the first, and nothing in the result
  says so. It happens on short spreads with a strong reflection, and more often when the second
  fit from 0.25 is asked for ([how often](guide/qc.md#a-trimmed-model-of-the-picks)).
- A first-break line follows the picks' place on the wavelet, not the onset. The velocity holds,
  but the intercept and the model times carry the picker's lag.
- In a narrow guided window with a weak first swing about half a period before a strong one, `pmCoppens`
  can take the strong swing as the noise grows, and `pmStaLta` with a `windowMs` of 40 nearly
  always does, late by about half a period. `pmEnergyRatio` does so least in that window. Picks
  that look steady from trace to trace are not shown to be on the first movement.
- Without a velocity guide, the default picker is STA/LTA, including in a fixed search window.
  A straight velocity guide can miss a bent arrival. The two-round workflow fits a bend from the
  confident first picks, then searches beside it. Check the line across offsets, especially where
  arrival branches cross or `fitBreakLine` discarded most of the picks.
  See [first breaks](guide/qc.md#first-breaks).
- The search for the earlier onset misses an arrival less than about 40 ms before a stronger
  one, near the noise, with a strong event in the noise just before it (an event inside the
  search window may itself be returned as the onset), or within 30 ms of the first non-zero
  sample (50 ms with a band-pass, up to about 100 ms with a low cut as low as
  8 Hz). In a search window the arrival has to lie about 30 ms (STA/LTA), 20 ms (Coppens) or 10 ms
  (energy ratio) after the window's start, so with the default windows a guide may be about
  20 ms late. With a band-pass, noise takes the confidence of a few right picks in 200, with
  or without a search window. The search was tried on synthetic traces only. See
  [first breaks](guide/qc.md#first-breaks).
- `checkCycles` compares picks relative to their neighbours. With a reach above five,
  “on another cycle” needs agreement from both the near and wide neighbours. About eight
  or more picks that jump together can read “cannot judge”, as can jumps near line ends
  or beside dead traces. It can miss most picks late together or half a line on another cycle.
  Where about half the picks are on each cycle, the half it names can be the earlier one. Where the breaks step by nearly the half width of
  a guided search window, the window's edge cuts the picks and right picks are named.
  “On another cycle” says a pick differs from its neighbours, not that it is the wrong
  one. Where a stronger arrival closes in on the first, right picks can still be named,
  with `pmCoppens` more often than with `pmEnergyRatio`. A real delay and a whole lost
  cycle look the same. Tried on synthetic data and on one real record only.
  See [cycle agreement](guide/qc.md#cycle-agreement-along-a-receiver-line).
- Keep synthetic traces in memory with `synth`; use parseSEG to save them.

## Brute stacks of large files

Plain `openSeismic(path)` maps a local file by default. For unmapped reads, use
`openSeismic(path, opts = OpenOptions(access: faUnmapped))`. Both calls leave keys
for the stack's decode workers to read in chunks. Stored keys make the index almost nine
times as large. A mapped open counts file pages in resident memory.
`bruteStackMemory` estimates the stack and its working buffers, including the key
buffers shared with the caller.
[Larger-than-memory stack](proof.md#larger-than-memory-stack) gives the measured memory use
and a worked estimate that includes the file index and reader.
Without stored keys the stack starts before it has read all keys, so a second sample
interval or a selection outside the binning is refused during or after the work.

An address-space limit such as `ulimit -v` must allow the file's full size, even with
unmapped reads. Allow additional address space for the index, stack and other buffers.

## SEG-Y stack export

| Output revision | Layout and limits |
|---|---|
| Rev 2.1 (default `writeStack`) | One 3,200-byte extended text record and a second 240-byte header on every trace. Programs that read only Rev 0 or 1 may refuse it or show wrong traces. |
| Rev 1 | No extended text and one 240-byte header per trace. Fractional intervals (after rounding to a whole microsecond within a relative 1e-9), intervals above 65,535 µs and counts above 65,535 samples cause `ValueError`. Counts above 32,767 need a reader that takes the field as unsigned. CDP X/Y is rounded to fit the coordinate fields, and the CDP number is clamped to the signed 32-bit range. See [stack export and header fields](guide/velocity-and-stack.md#stack-export-and-header-fields). |

## What an error or status means

| Error or status | What happened | What to do |
|---|---|---|
| `ValueError` from a constructor | A plan or options object has an invalid value. Filter corners may be out of order or outside Nyquist, or a length or interval may be invalid. | Read the named option in the [API reference](api.md) and correct it before compiling the plan. |
| `ValueError` applying a block operation | The tensor rank, layout, row count, sample count or interval does not meet the operation's contract. Some block forms also reject a short workspace or a mismatched side column. | Use a rank-2 C-contiguous tensor and metadata from the same read. Size buffers from the plan's queries and reserve its scratch before applying. |
| `AssertionDefect` or `IndexDefect` | A caller supplied invalid options, buffers or indices to an operation whose checks are assertions or bounds checks, or gave a workspace not reserved for the plan. The workspace check runs in every build mode; `-d:danger` turns bounds checks off. | Fix the call. Reserve the workspace for the plan. Check output lengths and index ranges in the declaration. |
| `ValueError` from a velocity parser | A pick or record is malformed. The message includes the line number. | Correct the line in the VELF, HANDVEL or CSV text and retry. |
| `ValueError` from brute stack | The inputs have no common interval, no selected header keys fit the binning in a file opened without stored keys, an option is invalid, the velocity does not cover the stack, or the inputs or accumulator disagree. | Select traces on one interval and match the velocity, grid and accumulator to the output axis. If geometry is missing from the headers, open with `keys = true` and use `applySurvey`. |
| `IOError` | A velocity file could not be read, or seismic output could not be created, written or moved into place. `writeStack` raises it when the finished file cannot be renamed to the output path. | Check the path, permissions and free space before retrying. |
| `SegFormatError` from `writeStack` | The selected SEG-Y format cannot represent a sample or output value. | Choose appropriate SEG-Y options or bring the values into the format's range. |
| `SegCancelledError` from brute stack | The progress callback requested a stop. | Discard a partially filled accumulator, or retry from a copy taken before the call. |
| `Stopped` from a spectrum operation with a stop callback | The operation stopped between units of work and its output buffer is unspecified. | Discard the output and reuse the plan and workspace on the next call. |
| NaN, an empty result or a refusal verdict | The operation has no defensible result for the supplied data. Examples include unknown keys, unusable picks and missing scale factors. A spectrum average that skipped every row is not one: it returns 0 and an all-zero spectrum. | Check eligibility and any counts, reasons or diagnostics returned by the operation. Preserve missing values as gaps in displays. Test a spectrum average's returned row count before showing its bins. |
| Problems returned by `useLeapTableNif` | The supplied leap-second document failed validation. The active table stays in use. | Correct the reported entries and pass the document text again. |

At a 4 ms interval, Nyquist is 125 Hz. This example checks the rejected filter and
then builds one whose corners fit the sample interval.

```nim
import std/assertions
import processSEG

let tooHigh = bandPass(Corners(f1: 4, f2: 8, f3: 100, f4: 140))
doAssertRaises ValueError:
  discard initFilterPlan(float32, tooHigh, dtMs = 4, samples = 501)

let spec = bandPass(Corners(f1: 4, f2: 8, f3: 60, f4: 80))
let plan = initFilterPlan(float32, spec, dtMs = 4, samples = 501)
doAssert plan.samples == 501
```

## Common mistakes

| Mistake | Use this form |
|---|---|
| Treating the tensor width as every trace's length | Use `meta.liveSamples(r, cols)` for the row and `meta.isLive(r)` for eligibility. |
| Using `j * dtMs` as the absolute time of a window column | Use `meta.sampleTimeMs(r, j)`. It includes both the trace time origin and the window origin. |
| Passing seconds to a time parameter | Pass milliseconds. For example, use `windowMs = 500` for half a second. |
| Giving an unreserved workspace to a plan | Call `ws.reserve(plan)` where that overload applies, or reserve the size queried for the operation. |
| Keeping a `RowBlock` over a temporary tensor | Bind the tensor to a variable and keep its storage alive while the view is in use. |
| Filtering only the displayed columns | Ask the plan for its margin, decode that wider window, then display the requested columns. See [zoom windows](guide/pipelines.md#zoom-windows). |
| Using a dip fan on aliased ground roll | At 25 m spacing, 300–800 m/s roll folds above 6–16 Hz. Use a low cut on a line like public Line 001. See [dip filtering](guide/dip-filter.md#choose-the-fan-and-the-receiver-spacing). |
| Applying gain twice when calibrating a count | Enter only recording gain that the descale does not already include. Inspect the [file's factors](guide/calibration.md#the-files-own-factors) before applying a table. |
| Using an IIR plan with notches or explicit DC suppression | Use a compatible FFT filter plan, or build the IIR response from supported Butterworth edges. |
| Reusing a stack accumulator after cancellation as if it were empty | Discard it or restore a copy saved before the call. `finishBruteStack` resets a completed accumulator for reuse. |
| Installing a leap-second table for every record | Install the table once when needed. It is shared with parseSEG, and replaced copies stay reachable. |

See [calling conventions](guide/conventions.md) for the data layout, units and workspace rules.
