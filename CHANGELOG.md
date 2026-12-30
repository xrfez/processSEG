# Changelog

## Unreleased

- The field-stack program writes SEG-Y Rev 1 for older readers when the sample interval and
  count fit. It reports the revision, where it wrote the CDP positions, and when a reader must
  take the sample count as unsigned. If the sample axis needs Rev 2.1, it says why before stacking.
- [Independent SEG-Y read](docs/proof.md#independent-seg-y-read) describes the Rev 1 stack of
  Line 001, which segyio and ObsPy open.
- [Larger-than-memory stack](docs/proof.md#larger-than-memory-stack): 20 million traces, 30 GB,
  stacked in about 560 MB of memory, how to estimate the memory of your own job, and what has
  not been measured. A test holds the whole process to a quarter of its file's size.

## 0.29.0

- Built and tested with Nim 2.4.4 and against parseSEG 0.33.0, as 0.28.0 was. `requires`
  still names parseSEG 0.31.0 or newer. Calls written for 0.28.0 compile and give the same results.
- Band-pass, Butterworth, predictive deconvolution, pilot correlation and AGC are now compared
  with answers made by NumPy and SciPy in every test run
  ([table](docs/proof.md#numerical-agreement-with-numpy-and-scipy)).
- New example, from field files to a stacked section: `examples/linestack.nim` takes a SEG-Y
  of a 2-D land line with its SPS files and your velocities (one number such as `2200m/s`, or
  a small file) and writes a SEG-Y stack and a picture. It draws the semblance at three places
  to show where to look, and never picks. The [field stack guide](docs/guide/field-stack.md)
  walks through the steps, and [Tried on public data](docs/proof.md#stacking-line-001) shows
  a public line stacked with it.
- `fitBreakLine` takes an optional `retryFrom`, for records you know to be clean. With 0.25 it fits
  once more from picks at or above that confidence where 0.5 gives no trusted line, and takes a
  trusted line that keeps more than half the masked traces. That line can lie on a later arrival
  stronger than the first, and nothing in the result says so (see [limits](docs/limits.md)).
  Without `retryFrom` the lines are those of 0.28.0.
- `Trimmed.minConfidence` gives the confidence cutoff of a line from `fitBreakLine` or
  `chooseByLine`, NaN without a trusted line.
- `bruteStack` and `bruteStackInto` take a file opened without stored keys: the index then
  needs 24 bytes a trace instead of 208, 2.3 GB instead of 19.6 for 400 GB of data. The
  workers read each chunk's header keys themselves, so the stack starts at once and refuses
  a second sample interval, or a file with no trace in the binning, when it gets there. When
  the headers hold no geometry, open with `keys = true` and join the survey with `applySurvey`.
- `fitLineBinning` fits an orthogonal least-squares line through trace midpoints,
  with bins, a count, and median and maximum perpendicular distances. It returns a
  reason when the midpoints do not determine a direction.
- Enable `meanMidpoints` to write a line stack at the mean midpoint of each bin's
  traces. Line stacks use bin centres by default.
- `carryPicks` finds the wave at a user's pick along a caller-ordered gather and gives
  its likeness, source and carried time where the samples support one. It keeps the
  given times and shows both carries and their disagreement where two picks meet. Its defaults suit
  a pick on the first movement; use `afterMs: 10` for one on the peak. An unjudged
  (`coUnlike`) trace carries its likeness: at or above `minLikeness` the fit lay at the
  search's edge.
- `filterDips` removes ground roll and other slow arrivals from one whole shot gather by
  their velocity (`fanCut`, `initDipPlan`). Give each trace's station or channel number and
  the metres one step of that number means. When the plan covers the station span, numbers
  that step by two or more are refused with instructions for renumbering and the distance
  to use for the new interval. A trace off its place is filtered as if it stood
  there; nothing is resampled. It is for spacings of 1 to 10 m: at 25 m slow ground roll
  folds and a low cut does nearly as well. Dead and auxiliary traces keep their samples.
  Usable traces that state two trace identification codes or two receiver lines are refused
  with both values named: filter one component and one receiver line at a time.

## 0.28.0

- Built and tested with Nim 2.4.4 and against parseSEG 0.33.0, as 0.27.0 was. `requires`
  still names parseSEG 0.31.0 or newer.
- `FirstBreakParams.pickMethod` now defaults to the new `pmAuto`; the default was
  `pmEnergyRatio`. `pmAuto` uses STA/LTA without a velocity guide, including in a fixed search
  window, and the modified energy ratio beside a velocity guide. Explicit picker choices keep
  their results, and `plan.params.pickMethod` gives the resolved method. To keep the former
  default without a guide, set `pmEnergyRatio`.
- With a search window and no velocity guide, the new default reads more samples around the
  window: 60 instead of 25 on each side at 2 ms. `plan.requiredMargin` gives the number.
- `pmAuto` is the last value of `PickMethod`, so stored numbers 0 to 2 keep their meaning. Code
  that lists the methods has to act: a `case` without `else` needs a `pmAuto` branch, and an
  array literal indexed by `PickMethod` a fourth entry. A loop over the enum now also visits
  `pmAuto`, which runs one of the other methods again.
- The field QC example fits a line to confident first breaks, picks again beside it, and
  judges high RMS outside the source's exclusion area. It prints how many traces were judged
  and how many were left out, by reason.
- `amplitudeUnits` now also gives `paRelative` for AGC or normalization without a
  calibration in effect. Viewers that use it for the amplitude axis show "relative" for
  those flows. Flow results are unchanged.
- `trimmedModel` and `fitBreakLine` start once more from all confident picks when the first
  trim lost most of those within 500 m, so a slow layer near the shot is more often held.
- Their model times are NaN at offsets before the first pick kept, and in 500 m bands where most
  confident picks were dropped. A `trusted` record can have rows without a time: check each row,
  and search a row without one without the line's window.
- `fitBreakLine`'s `fit.modelMs` has one entry per row, all NaN, when the record is not trusted.
  Before, it was empty when no fit succeeded, and otherwise held a rejected fit's times.
- `chooseByLine` gives a doubtful trace a time within 12 ms (`TrimFloorMs`) of the line it takes.
  Before, a loose line allowed three times its sigma. That still holds where two lines compete
  and `prefer` names one. A trace where the line has no time stays doubtful.
- Estimate a bottom node's heading from calibrated first arrivals with `motionOf` and
  `fitHeading`. Supply the remaining tilt, position error and horizontal sensitivity ratio.
  One call gives a heading for each handedness and `hand`, the one the shots support or
  "cannot tell". Each frame reports the sizes' first-order effect as `turnDeg`, plus scatter
  and polarity. See the
  [node guide](docs/guide/nodes.md#estimating-the-heading-from-first-arrivals).
  Tried on synthetic data only.
- Brute stacks skip traces whose own and datum statics sum to a non-finite value.
  An infinite `staticMs` correction reports its index in `corrections`.
- `bruteStackMemory` includes each worker's statics buffer. Pass `listedTraces` and
  `withCorrections` to budget for a trace list and its correction lookup table.
- `semblanceWorkspace` requires a finite positive sample interval, including for scans
  with a single time.
- `waveSteps` compares waves around model times in a caller-ordered gather and reports
  model-relative steps, likeness and polarity evidence. `stepJumps` ranks pairs of sure
  picks by how far their step departs from the wave's. Use both with reusable output
  sequences and put `-1` in the order at a gap.

## 0.27.0

- Built and tested with Nim 2.4.4 and against parseSEG 0.33.0, as 0.26.0 was. `requires`
  still names parseSEG 0.31.0 or newer.
- Predictive deconvolution of 0.25.0 and 0.26.0 refused a block for a dead or auxiliary row
  longer than it. It no longer does: only a live trace longer than the block is refused, and the message
  names the trace. An interval that differs from the plan's in its last bits is accepted, as by
  the other operations.
- `deconOp(spec)` brings per-trace predictive deconvolution into processing flows. Pass the
  record length to `flow.requiredMargin` to decode whole traces. When design is refused for
  a row, the flow passes its samples from the preceding step to the next one.
  A brute stack skips chunks without the stack's interval before running statics and the flow.
  Tried on synthetic data only.
- `whitenOp(band)` whitens live traces with complementary zero-phase filters and per-band
  RMS AGC. It supports zoom windows with a filter and AGC margin and reports relative
  amplitudes. Its `epsilon` defaults to that of `agcOp`, now named `DefaultAgcEpsilon`.
  Keep the band inside the signal and mute after whitening. Tried on synthetic data only.
- Bottom-node component rotation: `Rotation` (from a heading with pitch and roll, a
  matrix or three angles) and `rotate` turn one node's three components into north, east,
  down or radial, transverse, down; `groupComponents` and `rotateInto` do it for a block
  of many nodes and records. See [the guide](docs/guide/nodes.md). Tried on synthetic
  data only.
- `scaleReport` groups traces by what their SEG-D, SEG-Y or SEG-2 scale headers provide.
  `ScaleGroup.outcome` describes the file scale and `unused` names the stated scale headers
  excluded from it.

## 0.26.0

- Built and tested with Nim 2.4.4 and against parseSEG 0.33.0 (the lock moved from 0.32.0).
  `requires` still names parseSEG 0.31.0 or newer.
- `checkCycles` compares the waves around picks on one receiver line and reports picks
  on another cycle than their neighbours, upside down, or late but alike, with their
  runs. The alignment search is held to half the period of the stack cut at the picks
  when that stack has a period. With reach above five, “on another cycle” requires
  agreement from both the wide check and a fresh check with five places on each side.
  If they disagree, the verdict is “cannot judge”. “On another cycle” says that a pick
  differs from its neighbours, not that it is the wrong one. Where a stronger arrival
  closes in on the first, right picks can still be named, with `pmCoppens` picks more often
  than with `pmEnergyRatio`. The check is opt-in and preserves pick times and confidences.
  Tried on synthetic data and on one real record only.

## 0.25.0

- Built and tested with Nim 2.4.4 and against parseSEG 0.32.0 (the lock moved from 0.31.0).
  `requires` now names parseSEG 0.31.0 or newer; the 0.21.0 it named was never tried with this code.
  Take 0.32.0 where several threads open multiplexed SEG-D files at once: before it they could
  read each other's samples without an error.
- `chooseByLine` gives doubtful first-break picks (confidence 0 and an earlier onset, new in
  0.24.0) the one of their two times that the record's first-break line supports, with the
  confidence of that time's SNR, and leaves the other in `earlier`. It returns a `LineChoice`.
  Where two good lines disagree the verdict is `lvCompeting` and nothing changes, unless the
  caller passes `prefer`. It can be wrong, with confidence, when noise before the breaks lines
  up across the traces and only its line is good. Tried on synthetic records only.
- `semblanceInto` fills a panel of trial velocities by times with the semblance of a gather
  after NMO with each velocity: how well it flattens the gather, 0 to 1. A value is NaN unless
  every time of its window, from time 0 on, has at least `minTraces` traces (8 unless given).
  `semblancePeaks` lists the panel's maxima as time, velocity and value: in `peaks` those with a
  judged value, not larger, at the next slower and the next faster trial velocity, and in
  `unbracketed` the others, with what lies on each side (`SemblanceSide`: a value, the end of the
  trial velocities, or nothing judged). On a synthetic 30 Hz reflection with 5 % noise,
  between trials 50 m/s apart, the largest value can sit on a side lobe about 15 ms and 1 to
  2 % from the event. On 12 such reflections of 48 traces, a window of 10 ms or less with
  `maxStretch` 0.05 stayed within 4 ms and 0.8 % (for the time), one of 20 to 24 ms with 0.1
  within 0.6 % and 10 ms (for the velocity); with 24 traces that one was up to 23 ms and 1.8 %
  off. Tried on synthetic gathers only.
- `processSEG/statics/timeterms`, which fits source and receiver delays and cell velocities from
  first breaks, is in the source but not released: `import processSEG` does not export it. On a
  line shot from one end the fit can be perfect while the delays are wrong, and it does not yet
  detect that ambiguity between delay and velocity.
- A SEG-Y trace whose transduction unit is NaN now names no quantity, as an unknown unit code
  does; `int` of a NaN was undefined behaviour. Other headers give the same scales as before.
- A SEG-Y transduction constant keeps its digits when its power of ten is subnormal or rounds to
  zero (an exponent of -308 or lower), and when it overflows: the exponent is split, and the
  constant is within two ulps of its decimal value where a float64 holds it. Ordinary exponents
  give the same bits as before.
- `$` of a `ScaleGroup` prints a header value with the digits that tell it from its neighbours:
  two constants that seven digits made alike now print apart. Whole numbers print as before when
  seven digits hold them, else all their digits, and a float32 field prints as its float32, not
  with 17 digits. The zeros at the end of a fraction before an exponent go, so 1e-5 prints as
  `1e-05` and 10000000 as `1e+07`; the text reads back as the same number.
- Predictive deconvolution designs one operator per trace or per gather and reports the
  design window, residual energy and reasons for skipped rows. Design uses whole traces.
  Reuse stored operators for a zoom window with leading context. Tried on synthetic data only.

## 0.24.0

- Built and tested with Nim 2.4.4 and against parseSEG 0.31.0 (the lock moved from 0.30.0).
- A first-break pick on a later, stronger arrival is no longer certain. When an earlier onset
  with an SNR of `FirstBreakParams.earlierDb` (10 dB) or more stands before the pick in the
  search window, the pick keeps its time, column and `snrDb` and gets confidence 0. This is on
  by default and changes the confidence of some picks, right ones behind a burst of noise
  included; `earlierDb: Inf` switches it off and gives the picks of 0.23.0.
- That onset lies in the search window; its noise may come from before the window, never from
  before the first non-zero sample. It is not found within 30 ms of that sample (50 ms with a
  band-pass, up to about 100 ms with a low cut as low as 8 Hz), nor with a strong event in the
  noise just before it; an event inside the search window may itself be returned. In a window it
  has to lie about 30 ms (STA/LTA), 20 ms (Coppens) or 10 ms (energy ratio) after the window's
  start: with the default windows a guide may be about 20 ms late. On lone synthetic arrivals in
  a noise of 0.03 it took the confidence of none of 200 without a band-pass (at 2 ms; one or two
  at 4 ms), and of a few in 200 band-passed, with or without a search window.
- `pickInto` and `pick`, and `ProcessPool.pickInto`, have forms with `earlier`, which return
  that onset as a pick. `checkPick` has one that checks its length too.
- `confidence(params, snrDb)` maps an SNR to a pick's confidence.
- The search adds up to about 20 % to the picking time without a search window, and up to 36 %
  in a guided one (400 traces of 2000 samples). Tried on synthetic traces only.
- `TraceCorrection.staticMs` gives each trace of `bruteStackInto` a static in ms, a fraction
  of a sample included, added to the times of its events (positive: later, the other way
  round from `shiftSamples`). It is applied with the datum static as one interpolated shift,
  before the flow and NMO. A trace with a NaN static is skipped and counted; an infinite
  static raises `ValueError`.
- `processSEG/statics/weathering` turns a station's first-break delay into its static
  (`weatheringStaticMs`, `stationStaticMs`) and checks the delays at a shot hole against the
  logged uphole time (`upholeCheckMs`). Both statics take a `DatumStatics`, which the module
  exports; a result that is not finite is NaN. Exact for flat layers; tried on synthetic numbers
  only.
- `measureSweepMatch` measures the delay, RMS difference, polarity and phase of a recorded
  sweep against its reference. Its outcome keeps input that cannot be judged
  (`smCannotJudge`) apart from a search without a usable peak (`smNoClearMatch`), and
  reports a NaN or infinite sample as `smNotFinite`: a damaged sample in samples as
  recorded, while calibrated samples may instead hold an `unresolved` row, filled with NaN.

## 0.23.0

- Built and tested with Nim 2.4.4 (2.4.0 or later is still enough) and against parseSEG
  0.30.0 (the lock moved from 0.29.0).
- `bruteStackInto` no longer changes an accumulator's `intervalUs` when the file's reader
  does not open.
- `fitBreakLine` returns the `trimmed` first-break model and a one- or two-segment fit.
- `fillGaps` returns the interpolated `times` and the number of positions `filled`.
- `lowOutlierLimit` computes a lower cutoff from the median and median absolute deviation
  of caller-supplied values.
- `positionUnitMismatch` and `commonShift` compare paired station positions for a feet/metres
  mismatch or a shared horizontal shift and report the agreeing and usable pair counts.
- `FoldOptions.offsetClass` and `FoldOptions.azimuthSector` classify trace keys or caller-supplied
  offsets and bearings using the same rules as the fold map.

## 0.22.0

- Built and tested against parseSEG 0.29.0 (the lock moved from 0.28.0).
- `GeophonePlan` restores a velocity geophone's low-frequency gain and phase with a
  configurable lift limit, a smooth low cut, and a margin in milliseconds.
  `geophoneOp` applies the correction to selected traces in a processing pipeline. Its
  list has a rule for every row's trace, 0 to leave one alone; `apply` refuses a list that
  ends sooner. The least-squares line of a corrected trace is removed and not restored.
  Noise is raised as much as the signal. Tried on synthetic traces only.
- Inspect Delaunay triangles and interpolation weights for scattered velocity
  places. Outside the hull use the nearest edge or corner.
- Build a velocity field from those places on a line or an inline ×
  crossline grid by blending V² at each node and sample time.
- Velocity picks can be read and written at map positions with `x,y,tMs,vrms`
  CSV. `writeVelocities` also writes CDP and inline/crossline picks in the
  formats that support them: every digit in CSV, whole numbers in 8-character
  columns in HANDVEL and VELF.
- Some velocity files that were read before are now refused: HANDVEL that mixes
  CDP and inline/crossline blocks, and CSV headers that mix kinds of place or
  name `x` or `y` other than as the first two of four columns. An `x,y` header
  gives map positions, no longer inline and crossline.
- `receiversNear` finds traces with midpoints inside a place's radius using a reusable
  receiver index. `spreadByOffset` selects distinct traces near evenly spaced offsets.
- Midpoint queries skip circles outside the receiver bounds and use a bounded array
  of cells. The index accepts radii up to `1e150` in the same planar unit as the positions.

## 0.21.0

- Built and tested against parseSEG 0.28.0 (the lock moved from 0.27.0).
- `MeasureGrid` projects geographic positions onto a local transverse Mercator grid
  in metres, recovers longitude and latitude, and gives meridian convergence.
  `toGridInto` fills caller-owned easting and northing arrays.
- `fileScalesInto` returns an unset scale when a SEG-Y trace's value unit (Pa, m/s, m/s²
  or N) contradicts its transduction constant: a finite, nonzero one in another of these units, or
  in the same unit and not 1. `ScaleGroup.reason` and the text of `scaleReport` say why.
  Any other constant, one to volts included, leaves the scale as it was.
- CI builds the container of `contrib/devcontainer` and runs the tests inside it, and
  a test keeps its Nim version and system packages in step with CI.
- Docker build instructions pass the host user's UID and GID, including when those IDs
  are already in use in the base image.

## 0.20.0

- Midpoint binnings expose `crosslineSpacing`, `inlineSpacing` and `azimuthDeg`
  so a grid can be saved and rebuilt even when an axis has only one bin.

## 0.19.0

- Built and tested against parseSEG 0.27.0 (the lock moved from 0.25.1).
- `expectedRange` skips negative and non-finite offsets before counting picks or indexing bins.
- `bruteStackInto` adds selected traces from successive files to one accumulator,
  with optional polarity and whole-sample shifts on each recorded trace before datum
  statics, the pre-stack flow and NMO with its stretch mute. `finishBruteStack`
  normalizes the combined stack and moves it into a `StackResult`.
- Float32 `demean` subtracts the rounded mean and its rounding remainder in two float32 steps.
- `fitStation` estimates a receiver position from one arrival branch of gather first breaks.
  It fits the apparent velocity and intercept jointly and reports when the picks cannot
  resolve a move. The search considers mirrored positions on crossing lines.
  Select the last branch using recorded offsets beyond an upper estimate of the crossover plus a
  position-error bound, and refit from the suggestion if the move exceeds the bound.
  The 95% ellipse reflects pick scatter. Sloping shot delays can mimic a move and the
  directional lean can disappear after it. A bend detected above `maxBendSigmas` returns
  `sfNoBetter` with `bent` set. Use `Inf` to disable this backstop.

## 0.18.0

- Built and tested against parseSEG 0.25.1 (the lock moved from 0.22.1).
- `analyticInto` accepts `FrequencyOptions` to average envelope-weighted phase
  steps over a centered window and return NaN below the envelope or agreement
  threshold. `minAgreement` (0 to 1) applies only with a positive `halfWidthSamples`
  (a sample count). The gate compares the ratio as computed, so above about
  0.999999 rounding can change gaps between builds.
  The options refuse a NaN or positive `floorDb`; -Inf turns the
  floor off in both overloads.
  Calls with the default settings use the original two-step estimate.

## 0.17.0

- `qc/snr` adds optional window mean removal, a configurable minimum window length
  (four live samples by default), per-row `windowPowersInto`, and `unitSnrDb` from
  summed component powers. Mean removal is on by default for the new measurements.
  Mean removal divides by `n − 1`, so the expected power of white noise is the
  same for every window length, for uncorrelated noise of constant mean and
  variance and `n ≥ 2`. The dB of a ratio between windows of unequal length is
  still biased (about 1.1 dB for 4 against 10 samples, as measured). `unitSnrDb`
  raises `ValueError` for a row listed twice, and
  `windowSnrDb` takes `minSamples: int`, giving NaN for a value below 1.
- `windowSnrInto` now gives NaN for a window of 1–3 live samples (the default
  `minSamples` is 4). Set `minSamples = 1` for the old behaviour.

## 0.16.1

- `forceAgreement` now compares only windows with matching start times and uses only phases inside both judged intervals. A missing window or a partially judged window could trigger a false warning or hide a real mismatch.

## 0.16.0

- `vibroseis/sweepshape` (new): a reference's sweep read from its own samples, `measureShape` (its first and last samples, the frequencies there off the phase of its analytic signal, its length; `why` a `ShapeReason` when not read; an empty row is `srNoSweep`), which takes the caller's `HilbertPlan` (`initHilbertPlan(T, max(x.len, 1))`, only read) beside a `Workspace` of `hp.shapeWorkspace` and allocates nothing, both free to move to another thread; `compareShapes` (`ShapeDiff`: which of the length, start and end frequency differ, and whether a recorded pilot is another sweep than the plan), and the `Sweep*` tolerances they use.

## 0.15.0

- `vibroseis/sweepedge` adds `lineTopHz` (the top of the line through a reference's frequency track, taken to the sweep's end with a taper's share), `plausible`, `markedTopHz` (the band's edge when a reading is uncertain: the median of the plausible estimates) and `roundedTop` (to a whole hertz within 0.5 %, else a tenth).
- `vibroseis/vibqc` adds `shortEndMs` and `recordedPct` for a trace shorter than its reference. `shortEndMs` returns the time of the last point whose window fits in the shortest row. It estimates window length from local frequency, so the cutoff is approximate on a changing sweep. `recordedPct` gives the share of the sweep judged. `ForceAgreement`, `forceAgreement` and `mismatch` compare the recorded ground force with the one formed from M and B, window by window (the level ratio's range in dB and the largest phase difference).
- `vibroseis/sweeptrack`: `windowCycles` is exported. It gives a window's periods at a frequency, the same rule the tracks are measured with. A frequency so high that the count would not fit an `int` now gives `high(int) - 1`; every finite frequency below that gives the same count as before.
- `qc/breakrule` adds first-break quality control for a record. `applyRule` returns per-trace verdicts, supplied-model mismatch and residual lean. `guideWindowMs`, `isComparable`, `isSupported`, `stationLines` and `expectedRange` prepare the guided comparison.

## 0.14.2

- `qc/breakfit`: the trimmed model no longer leaks its mask sequence (Nim 2.4 could overwrite an owned sequence without releasing it).
- Builds against parseSEG 0.22.1, whose replaced leap-second tables are kept alive rather than leaked; the test suite is clean under AddressSanitizer.
- CI runs on Linux and Windows.

## 0.14.1

- Slicing: the default trace times of a SEG-D Rev 3 file whose traces carry a time stamp (a first-sample time) are brought to time zero before the trace's start time is added; slices of such a file with a non-zero channel set start time were placed off by that start time. Times passed by the caller are used as given.

## 0.14.0

- `core/leaptime`: the GPS−UTC leap-second table, one process-wide table shared with parseSEG (`useLeapTable`, `useLeapTableNif`, `currentLeapTable`, `defaultLeapTable`, `parseLeapTable`, `withLeap`, `leapKnownAt`). `gpsUsToUtcSeconds` and `utcUsOfGps` convert microseconds since the GPS epoch. A float64 second near today is about a quarter microsecond coarse.
- `continuous/slice`: `initSliceShotGps` takes a shot time in GPS microseconds. `SliceShot.timeUs` holds the exact UTC microseconds when `timeUsKnown`; the planner uses it. `initSliceShot` does not set `timeUsKnown`, and those shots plan exactly as before.
- `continuous/slice`: `saSinc` shifts a cut window's sub-sample remainder with the Kaiser-windowed sinc (`SincHalf` taps each side, the same taps as `placedSinc`). The margin is `SincHalf`. A margin the segment does not cover is zero-filled as for the other alignments, so the first and last half-length output samples mix in those zeros. A remainder within the tolerance is no shift (the same bits as `saNearest`). `saNearest`, `saLinear` and `saCubic` are unchanged.
- `core/shift`: `sincInto` is that sinc keeping the length (`dst[j]` is `src` at `at + j + shift`, the sign of `shiftSamples`). `SincHalf` is the half-length. Allocates nothing.
- `continuous/slice`: cut one trace from the columns it names (`pieceSource`, `beginSliceTrace`, `addPiece`, `finishSliceTrace`, `checkSliceOverlap`, `prepareSliceReport`) instead of holding the row from sample 0. The alignment margin is already in the piece; a margin the segment does not cover is a gap piece, zero-filled. A data piece must be exactly the length `pieceSource` names. Pieces of one trace go in iterator order; traces may be cut in any order. `addPiece` and `finishSliceTrace` must share the output row. A failed read is zero-filled and recorded apart from coverage gaps (`failedSamples`, `failedCount`, `failedPieces`). `extractInto` is the same cut over a block already in memory (the same bits).

## 0.13.0

- Batched FFTs use `lanesFor`: float32 stays at 8 lanes below 262144 and drops to 4; float64 stays at 8 below 65536, drops to 4 below 262144, then to 2. `fftLanes` is still the maximum, and workspace sizes stay sized for it. An optimised build already gave different last bits per width, so sizes whose lane count changes can differ in the last place from the previous release. Below the thresholds the width is still 8.
- `ProcessPool.averageSpectrogramInto`: the averaged spectrogram on the pool (row block and tensor). Rows are summed in fixed batches of 16, then the batches in order, so the bits do not depend on the worker count; they can differ from the serial running sum in the last bits. No `stop` (the pool runs the job to completion).
- `ProcessPool.fkAmplitudeInto`: the f-k modulus with the time FFTs split across the workers in runs of `fftLanes` traces and the spatial pass split by frequency. The same bits as `FkPlan.fkAmplitudeInto` for any worker count, including a float64 window measured with `hypot`.
- `ProcessPool.averageAmplitudeInto`: the averaged amplitude spectrum on the pool (row block and tensor). Rows are summed in fixed batches of 16, then the batches in order, so the bits do not depend on the worker count; they can differ from the serial running sum in the last bits (within about 1e-12 of the peak). The same rows are left out.
- `fkAmplitudeInto`: the time FFTs run `fftLanes` traces at a time, and the modulus is a unit-stride `sqrt(re² + im²)` (within 1e-6 of the panel peak). A float64 window with a NaN, an infinity, a subnormal, or a sample below 1e-100 or above 1e140 is measured with `hypot`, so extreme values stay finite and accurate.
- `FkPlan.workspaceSize` holds the piece scratch, the shared spectrum (`2·traces·nFreq` of the sample type, after every buffer the time and spatial passes write) and the live-row index list. The serial form calls `fkTimeRun` and `fkFreqRun` and does not overlay that spectrum on the spatial buffers (`fkFreqRun` places those at `spaceFft.workspaceSize`). The float32 f64 region grows by the index list; the total can also be smaller than the old panel formula.
- `spectrogramInto` amplitudes are a packed float64 `sqrt(re² + im²)` per bin (within 1e-6 of the frame peak on values in range). A float64 trace with a NaN, an infinity, a subnormal, or a sample below 1e-100 or above 1e140 is measured with `hypot`. `averageSpectrogramInto` leaves out a float64 row that leaves that range (a NaN, an infinity, a subnormal, or a nonzero sample below 1e-100 or above 1e140: not summed, not counted, no FFT) and still drops a non-finite row with one exponent-bit check instead of `classify` per value.
- `placedSinc`: interior samples are summed one tap across a block of outputs, so the loop vectorizes (about 4× on an 8000-sample trace). The sum stays tap order: float32 results are the same bits; float64 interiors of an optimised build differ from 0.12.0 by up to about 10 units in the last place (a fused multiply-add where it multiplied and added), and a float64 debug build differs from an optimised one by the same amount.

## 0.12.0

- `core/shift`: `placedWhole` and `placedSinc` place a stored trace later by whole samples or a Kaiser-windowed sinc (24 taps each side, beta 8), returning a longer or shorter trace. A non-positive interval, an empty trace, or a shift that is NaN, infinite or beyond the range of a sample count returns a copy of the stored samples. Not a mode of `shiftSamples` (that one stays in place; a positive shift there moves samples earlier).
- `vibroseis/sweepedge`: the top frequency of a reference sweep, read from its samples, with the reading's uncertainty. `TopReading`, `TopReason` (`tpNone`, `tpNoSweep`, `tpTaperShort`, `tpNoTop`, `tpNotSure`), `notBefore`, `Weighed`, `weighShapes`, `readTop`, `UncertainFraction`. Parallel arrays of different length raise `ValueError`.
- `qc/signalend`: where a trace's signal ends. `blockLevels`, `lastLoudMs`, `signalEndMs`, `RippleFraction`. `levels` and `timesMs` of different lengths raise `ValueError`; an empty pair is NaN.
- `vibroseis/matchpeak`: the correlation envelope's peak, its time shift and the phase turn there. `MatchVerdict`, `Match`, `peakAt`, `matchOf`, `rotationOf`; constants `NoClearMatch`, `ClearPeakToSidelobe`, `SidelobeGapMs`, `MinSidelobeSpanMs`, `PreciseShiftPeakToSidelobe`, `PreciseShiftMatch`. Parallel arrays of different length raise `ValueError`.
- `qc/breakfit`: the robust start and trimmed model of first-break picks. `median`, `robustSigma`, `lineFit`, `medianIfCloser`, `medianLineStart`, `trimmedModel`, `keepSecond`, `ModelFn`, `Trimmed`; constants `ConfidentPick`, `MadToSigma`, `TrimSigmas`, `TrimFloorMs`, `TrimRounds`, `MinTrimmedPicks`, `StartLines`, `MinSecondPicks`, `SecondGain`, `SecondGainMs`, `RestartSigmaShare`, `RestartSigmaFloorMs`.
- `fkAmplitudeInto` and `averageSpectrogramInto` (each on a row block and on a tensor) take an optional `stop: StopCheck` and return `Stopped` (-1) when it asks them to stop. Nil never stops.
- `appliedResponseInto` is a corrected rotation per sample, one sine and cosine per frequency (about 20 times faster on long traces, results within 1e-9 relative).

## 0.11.0

- `qc/exclusion`: noisy and weak traces of a gather outside an exclusion area around its common point (the source of a shot, the receiver of a receiver gather), where the loud near-source traces are not judged noisy. `noiseQc` (with and without the caller's `ShotFit`) sets `robustZ`, `afNoisy` and `afWeak` and fills a `NoiseResult` that always states which rule set the area (`arModel`: the refraction model; `arRadius`: offsets from a survey or header coordinates; `arSteps`: a station count either side of the source on the lines the shot reaches; `arNone`; the automatic chain is model, radius, steps, none), why the earlier ones did not apply (`reasons`), the edge (the level rule: the arrival where the level falls within `levelDb` of the far traces'), and per trace `state`, `inside`, `arrival`. Overrides: `acFixedTime` (on the model), `acFixedRadius`, `acSteps` (default 8, `stepsOnAllLines`), `acOff`, and `acTrend` (`arTrend`, experimental, never chosen automatically). The model is refused when it is not physical (`rnBadModel`: velocities not positive or not finite, times falling with offset); a record whose far ends are all at one station has no area (`rnOneStation`), and a line of one station no steps; `rnOverrideNeedsModel` replaces `rnOverrideNeedsPicks`. Weak is judged everywhere. A second finding, louder than the neighbours on the same line (`louder`, `neighbourDb`, `neighbourState`), and a note `earlyBreak`. The hydrophone is its own group; unrotated node geophones are judged per node (`partial` for 2 of 3 components, `nsIncompleteNode` below), rotated ones per component; each group's level (`groups[].medianDb`) is returned for comparing the gathers of a folder. `traceRolesInto` (sensor class, group, node, line and station from the keys: header lines, else coordinates, else station numbers), `gatherDomainOf`, `validate`, `noiseWorkspace`. The experimental trend is a valley fit per line (earliest at the station nearest the source, not decreasing away from it on either side; `trendTraces` is now the stations without a pick it bridges): the most picks consistent with one apex within pick noise, a burst run at the apex cut off as a notch, the apex of a line in doubt by a few picks taken nearest the other lines' vote, and each flank's least-absolute-deviation monotone fit. It follows the picks within their noise at any moveout per station, and the area is one run of stations around each line's apex, so burst runs far from the source are judged; a piece with consistent picks for under half of its picks (random picks) has no trend. Experimental, with known failures: a late confident noise pick at a flank's outer end counts as consistent, so the trend ramps up to it and that line's near traces fall outside; a run of 6 or more burst picks just past the last visible break can win the flank and have the true apex cut; the vote between lines trusts station numbers that need not run along the line. The edge's level maximum is searched in the earlier half of the arrivals. Units tied with the edge are inside unless the whole group is tied. A header offset of 0 counts as unset unless every row carrying it is at one identified far-end station (a real 0); a multi-component record of unknown sensor classes is judged per station on the summed energy of its traces, never as one group (`TraceRole.guessed`); `AreaReason` also says when a group had too few arrivals for an edge, when the area covered a whole group (weak is then judged against all of it), when the sensors were unknown and when stations could not be identified (unrotated motion rows with no station identity are not judged: `nsUngrouped`, `nbUngrouped`), and that the model had no header offsets (`rnNoHeaderOffsets`, apart from `rnNoOffsets` for the radius). `groups[].medianDb` and `madDb` are NaN when the area covered a group. `earlyBreak` is also set inside the area, where a trace's own pick is earlier than its arrival by more than pick noise. `qc/amplitude` is unchanged.

## 0.10.0

- `vibroseis/recfilter`: a reference through a recorder's filter with its bulk delay backed out. `RecordingFilter` (`rfkNone`; `rfkLinearPhase` with `taps`, cutoffs and roll-offs; `rfkMinimumPhase` with typed `coefficients` or a Butterworth/Chebyshev `family`, orders, cutoffs and `rippleDb`; `shiftSamples`, whole samples), `applyRecordingFilter` (`rfkNone` returns the pilot bit for bit; the length and `t0Ms` are kept), `checkFilter`, `linearPhaseTaps`, `linearDelaySamples`, `responseAt`, `bulkDelaySamples`, `suggestedShift`, `shiftResidualDeg`. Nothing is read from headers: every parameter is the caller's. Typed `coefficients` replace the design under either kind; `linearShiftSamples`, `coefficientsSymmetric`, `minRippleDb`. A non-finite output and a ripple below 0.001 dB are refused.

## 0.9.0

- Behaviour change, one rule for lengths: a length in time is N × dt (12000 ms at 1 ms is 12000 samples, the first at 0 ms, the last at 11999 ms). `samplesInLength(lengthMs, dtMs)` and `lengthOfSamples(samples, dtMs)` are the shared helpers (a length that is not a whole multiple of dt is cut down to whole samples).
- `sweepLen` is `lengthMs / dtMs` (was `+ 1`): a sweep of 8000 ms at 2 ms has 4000 samples, not 4001; the end taper's ramp ends at `lengthMs`, one interval after the last sample. `Pilot.lengthMs` is `len · dtMs` (was `(len − 1) · dtMs`); `resamplePilot` gives `lengthMs / dtMs` samples. `applyTaper` takes the sweep to last `x.len · dtMs`.
- `initCorrelationPlan`: the default `outSamples` is the listen time, `recordSamples − pilot.len` (was `+ 1`).


## 0.8.0

- `TrackParams.harmonicBandHz`: THD over the harmonics within a band (`k·f ≤` the edge), as a vibrator controller's distortion; `trackedHarmonics`, `topFrequencyHz` (an estimate of the reference's top frequency).
- `TrackParams.maxFundamentalFraction` (default 0.8, as before); `SweepTrack.fundamentalCut` and `lastFundamentalMs` say where the fundamental stops being measured.
- `TrackParams.harmonicBandAuto` sets the band at the reference's top frequency inside `trackInto` (one pass); `SweepTrack.bandHz` is the edge used. In-band THD is NaN where harmonics are in band but none was measured (0 only where none is in band), and `lkHarmonic` judges the in-band harmonics only. `topFrequencyHz` is an estimate (a chord fit: about 0.4 % on a clean reference with tapers to 0.5 s; wrong with noise after the sweep, tapers over 1 s, short steep exponential sweeps or a cut reference): give `harmonicBandHz` from the sweep's design for QC. `largestChordHz` is a lower bound of the top.
- Behaviour change: `maxHarmonicFraction` no longer limits the fundamental (it follows `maxFundamentalFraction`, 0.8 by default): a caller that set a non-default `maxHarmonicFraction` gets the fundamental measured to 0.8 of Nyquist regardless.
- `windowStats` takes `originMs` (default the extent's start).
- `windowStats`, `WindowStats`, `WindowSummary`: per-window (500 ms) mean phase, force, peak and THD and their average and worst window over the sweep.
- `sweeptrack`: the peak interpolator has 16 taps each side (was 8): a pure fundamental reads within 3e-4 up to 0.8 of Nyquist (it read up to 4 % low from 0.7).

## 0.7.1

- `analyticInto`: the instantaneous frequency was wrong above a quarter of the sampling rate (it read the true value minus fs/2); the phase step is now taken per sample (circular mean of the two steps around the sample), so it is right up to Nyquist for a clean tone.
- `circularMeanDeg`: the circular mean of angles in degrees and the resultant length.

## 0.7.0

Exports added since 0.6.0:

- `timeShiftInto`, `timeShift`: a trace shifted by a whole number of samples, length kept. `wholeSamples` snaps milliseconds, round to nearest, ties away from zero.
- `FkAxes`, `FkPlan`, `initFkPlan`, `axes`, `nFreq`, `nK`, `dfHz`, `dkPerTrace`, `fkRows`, `fkAmplitudeInto`: f-k amplitude of a gather.
- `analyticInto`: envelope, phase and instantaneous Hz from one Hilbert.
- `averageWorkspace`, `averageSpectrogramInto`: a spectrogram averaged over traces.
- `unwrapPhaseInto`, `removeDelayInto`: phase unwrap and linear-delay removal. `SpectrumAccumulator`, `initSpectrumAccumulator`, `used`, `clear`, `amplitudesInto`: a power sum of spectra.
- `heldGain`: a gain curve held flat after a time.
- `appliedResponseInto`: the response of a flow as applied.
- `traces`: the trace count of an f-k plan. `samples`, `dtMs`, `workspaceSize`: overloads for `FkPlan`, and `dtMs` and `workspaceSize` also for `SpectrumAccumulator`.
- `bins`, `windowLen`, `nfft`, `binHz`: overloads for `SpectrumAccumulator`, as for `SpectrumPlan`.
- `add`: overloads for `SpectrumAccumulator`, adding a row block or a tensor.
- `toDbInto` gained a defaulted `refAmplitude = 1.0` parameter: with `dbAbsolute`, 0 dB is that amplitude. Calls that do not pass it compile unchanged.
