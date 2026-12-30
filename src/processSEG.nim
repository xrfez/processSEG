## processSEG: seismic processing on top of parseSEG.
##
## This umbrella module re-exports the whole public API of processSEG. It does
## not re-export parseSEG, except the leap-second table (`core/leaptime`):
## that table is one process-wide table shared with parseSEG, so a caller
## does not import parseSEG for it. Callers still import parseSEG for files,
## tensors and views (`import parseSEG, processSEG`), so the two packages stay
## separate:
## - `processSEG/core/types`: `ChunkMeta`, the metadata of a block of rows;
##   `StopCheck`, a caller's abandon check for a long kernel, and `Stopped`;
## - `processSEG/core/rows`: `RowBlock`, zero-copy rows of a tensor or buffer;
## - `processSEG/core/workspace`: `Workspace`, grow-only per-thread scratch;
## - `processSEG/core/basic`: demean, detrend, scale, clip, polarity, pad taper;
## - `processSEG/core/mute`: top and bottom mutes (`MuteCurve`);
## - `processSEG/core/units`: amplitude units; sensitivities and descales entered with their
##   units (`Sensitivity`, `Descale`, `FileScale`);
## - `processSEG/core/calibrate`: recorded values to volts or physical units per row
##   (`Calibration`, `CalibrationPlan`, `calibrate`, `resolveInto`);
## - `processSEG/core/leaptime`: the leap-second table shared with parseSEG
##   (`useLeapTable`, `useLeapTableNif`) and GPS time (`gpsUsToUtcSeconds`,
##   `utcUsOfGps`);
## - `processSEG/fft/plan`: `FftPlan`, real mixed-radix FFTs, batched across traces;
## - `processSEG/fft/spectrum`: `SpectrumPlan`, amplitude spectra and dB for display;
## - `processSEG/fft/hilbert`: `HilbertPlan`, the Hilbert transform and the envelope of a trace;
## - `processSEG/fft/spectrogram`: `SpectrogramPlan`, short-time Fourier amplitudes (time-frequency);
## - `processSEG/fft/fk`: `FkPlan`, the f-k amplitude of a gather;
## - `processSEG/fft/dipfilter`: `DipPlan`, a velocity fan applied to one whole gather;
## - `processSEG/filter/design`: `FilterSpec`, cos² trapezoid, Butterworth and notch responses;
## - `processSEG/filter/apply`: `FilterPlan`, zero-phase FFT filtering with edge handling;
## - `processSEG/filter/geophone`: `GeophonePlan`, velocity response correction;
## - `processSEG/filter/iir`: `IirPlan`, Butterworth biquads, zero and minimum phase;
## - `processSEG/gain/gain`: fixed dB gain, normalization (`NormalizePlan`), AGC (`AgcPlan`);
## - `processSEG/gain/curves`: time-variant gain (`GainCurve`, `GainCurvePlan`);
## - `processSEG/gain/stats`: per-trace and panel RMS, max and percentile clip;
## - `processSEG/decon/predictive`: predictive deconvolution with per-row evidence;
## - `processSEG/decon/whiten`: spectral whitening with complementary band-passes;
## - `processSEG/core/shift`: fractional time shifts of a row (`shiftSamples`,
##   `sincInto`, `SincHalf`); a stored trace placed later (`placedWhole`, `placedSinc`);
## - `processSEG/core/timeshift`: a whole-sample shift of a trace (`timeShift`,
##   `wholeSamples`);
## - `processSEG/velocity/model`: velocity functions, Dix, fields (`VelocityField`);
## - `processSEG/velocity/places`: scattered velocity places and interpolation weights;
## - `processSEG/velocity/formats`: VELF, HANDVEL and CSV velocity picks;
## - `processSEG/velocity/moveout`: LMO and NMO times for overlays (`Moveout`), LMO on samples;
## - `processSEG/velocity/semblance`: how well trial velocities flatten a gather
##   (`semblanceInto`), and the best of them (`semblancePeaks`);
## - `processSEG/statics/elevation`: datum statics from elevations (`DatumStatics`);
## - `processSEG/statics/weathering`: a station's static from its first-break delay, and the
##   uphole check of that delay (`weatheringStaticMs`, `stationStaticMs`, `upholeCheckMs`);
## - `processSEG/stack/nmo`: NMO correction with a stretch mute (`applyNmo`, `nmoInto`);
## - `processSEG/stack/binning`: CMP bins, 2D and 3D (`Binning`, `binsInto`);
## - `processSEG/stack/stack`: `StackAccumulator`, any order, per-sample fold;
## - `processSEG/batch`: `bruteStack` of a file, `bruteStackInto` for several, `writeStack`;
## - `processSEG/qc/geometry`: geometry QC flags per trace (`checkGeometryInto`),
##   and paired station comparisons (`positionUnitMismatch`, `commonShift`);
## - `processSEG/qc/firstbreak`: first-break pickers with a confidence (`FirstBreakPlan`, `pickInto`);
## - `processSEG/qc/snr`: windowed SNR per trace, per-unit SNR (`windowSnrInto`,
##   `windowPowersInto`, `unitSnrDb`), coherence SNR per gather versus time
##   (`coherenceSnrInto`);
## - `processSEG/qc/shotfit`: robust per-shot refraction fit, swapped-geometry flags (`fitShot`);
## - `processSEG/qc/breakfit`: robust start and trimmed model of first-break picks (`trimmedModel`);
## - `processSEG/qc/breakline`: trimmed first-break line with optional bend (`fitBreakLine`),
##   the choice between a doubtful pick and its earlier onset by that line (`chooseByLine`)
##   and interpolation of missing times (`fillGaps`);
## - `processSEG/qc/breakcycle`: cycle agreement among neighbouring picks (`checkCycles`);
## - `processSEG/qc/breakstep`: model-relative wave steps and pick jumps (`waveSteps`, `stepJumps`);
## - `processSEG/qc/breakcarry`: find the picked trace's wave along an order (`carryPicks`);
## - `processSEG/qc/breakrule`: per-trace first-break verdicts and model checks (`applyRule`);
## - `processSEG/qc/stationfit`: receiver position from gather first breaks (`fitStation`);
## - `processSEG/pipeline`: `Op`, `Pipeline`, `compile` → `PipelinePlan`, `apply`;
## - `processSEG/core/pool`: `ProcessPool`, persistent workers that apply plans;
## - `processSEG/adapters`: `chunkMeta` from a prefetch chunk or a trace read, `pilotFromTrace`;
## - `processSEG/filescales`: what a file's headers say about its scale (`fileScalesInto`,
##   `scaleReport`, `segyUnitOverrides`);
## - `processSEG/vibroseis/taper`: sweep-end tapers (`SweepTaper`);
## - `processSEG/vibroseis/sweep`: sweep generation (`SweepSpec`, `sweepSamples`,
##   `sweepHarmonics`);
## - `processSEG/vibroseis/pilot`: generated and recorded pilots (`Pilot`), resampling,
##   instrument filters, SEG-Y sweep headers;
## - `processSEG/vibroseis/correlate`: correlation and sweep deconvolution (`CorrelationPlan`);
## - `processSEG/vibroseis/vstack`: `RecordStack`, vertical and diversity stacks of repeated records;
## - `processSEG/vibroseis/sweeptrack`: vibrator signals against sweep time: phase, fundamental,
##   harmonics, THD, peak and frequency (`SweepTrackPlan`, `trackInto`);
## - `processSEG/vibroseis/sweepedge`: the top frequency of a reference sweep (`readTop`,
##   `TopReading`, `TopReason`; `lineTopHz`, `markedTopHz`, `roundedTop`);
## - `processSEG/vibroseis/sweepshape`: a reference's sweep read from its samples, its ends,
##   their frequencies and its length, and two of them compared (`measureShape`,
##   `compareShapes`, the `Sweep*` tolerances);
## - `processSEG/vibroseis/recfilter`: a reference through a recorder's filter, its bulk delay backed out
##   (`RecordingFilter`, `applyRecordingFilter`, `suggestedShift`);
## - `processSEG/vibroseis/crosscorrelate`: a signal against its reference: correlation over lags,
##   envelope, the lag window's spectrum and phase, comparisons (`CrossCorrelationPlan`);
## - `processSEG/vibroseis/matchpeak`: the correlation envelope's peak, its time shift and the
##   correlation's phase there (`matchOf`, `peakAt`, `rotationOf`);
## - `processSEG/vibroseis/sweepmatch`: recorded sweep delay and overlap against a reference
##   (`measureSweepMatch`);
## - `processSEG/vibroseis/vibqc`: vibrator QC of a record: roles, ground force from M and B, limits,
##   summaries (`VibUnit`, `analyzeVibrators`); a trace shorter than its reference (`shortEndMs`,
##   `recordedPct`); recorded against formed ground force (`forceAgreement`);
## - `processSEG/continuous/slice`: continuous recordings cut into records at shot times
##   (`planSlices`, `extractInto`);
## - `processSEG/nodes/frame`: how a bottom node's sensor lies, and three components turned into
##   north, east, down or radial, transverse, down (`Rotation`, `initRotation`, `rotate`);
## - `processSEG/nodes/heading`: a bottom node's heading from first arrivals
##   (`motionOf`, `fitHeading`);
## - `processSEG/nodes/rotate`: the component rows of each node in a block, turned
##   (`groupComponents`, `rotateInto`);
## - `processSEG/survey/measuregrid`: local transverse Mercator in metres
##   (`initMeasureGrid`, `toGridInto`, `toLonLat`, `convergence`);
## - `processSEG/survey/midpoints`: gathers at map positions and offset selection
##   (`initReceiverIndex`, `receiversNear`, `spreadByOffset`);
## - `processSEG/survey/patch`: receiver patches of an X survey, template and distance box,
##   low-outlier limit
##   (`describePatches`, `receiverLayout`);
## - `processSEG/qc/fold`: fold maps of a survey: its bin grid (`surveyGrid`), pre-plot and actual fold (`preplotFold`, `addFold`, `foldDifference`);
## - `processSEG/qc/record`: field records against the XPS (`recordCompleteness`, `summarize`);
## - `processSEG/qc/amplitude`: amplitude QC per trace and per record (`traceAmplitudeInto`, `recordAmplitude`);
## - `processSEG/qc/exclusion`: noisy and weak traces outside the exclusion area near the source, nodes and components, louder than neighbours (`noiseQc`, `traceRolesInto`);
## - `processSEG/qc/signalend`: where a trace's signal ends (`blockLevels`,
##   `lastLoudMs`, `signalEndMs`);
## - `processSEG/synth`: synthetic traces and gathers (`ricker`, `addSinusoid`, `addRicker`,
##   `addNoise`, `linearMs`, `hyperbolicMs`, `addLinear`, `addHyperbola`).

import processSEG/core/[types, rows, workspace, basic, mute, shift, timeshift, units, calibrate]
import processSEG/core/leaptime
import processSEG/fft/[plan, spectrum, hilbert, spectrogram, fk, dipfilter]
import processSEG/filter/[design, apply, iir]
import processSEG/filter/geophone
import processSEG/decon/[predictive, whiten]
import processSEG/gain/[gain, curves, stats]
import processSEG/[pipeline, adapters, batch, filescales]
import processSEG/core/pool
import processSEG/velocity/[model, formats, moveout]
import processSEG/velocity/[places, semblance]
export places, semblance
import processSEG/statics/[elevation, weathering]
import processSEG/stack/[nmo, binning, stack]
import processSEG/qc/[geometry, firstbreak, snr, shotfit, breakfit, breakrule, stationfit, fold, record]
import processSEG/qc/[amplitude, breakline, breakcycle, breakstep, breakcarry, exclusion, signalend]
import processSEG/vibroseis/[taper, sweep, pilot, correlate, vstack, sweeptrack, sweepedge]
import processSEG/vibroseis/[crosscorrelate, matchpeak, sweepmatch, vibqc, recfilter, sweepshape]
import processSEG/continuous/slice
import processSEG/survey/[measuregrid, patch]
import processSEG/survey/midpoints
import processSEG/synth
import processSEG/nodes/[frame, heading, rotate]
export types, rows, workspace, basic, mute, plan, spectrum, hilbert, spectrogram, fk,
    dipfilter, timeshift, design,
    apply, iir, gain, curves, stats, pipeline, adapters, pool, shift, model,
    formats, moveout, elevation, weathering,
    nmo, binning, stack, batch, geometry, firstbreak, snr,
    shotfit, breakfit, breakline, breakcycle, breakrule, stationfit, filescales
export taper, sweep, pilot, correlate, vstack, slice, measuregrid, patch, fold, record,
    amplitude, units,
    calibrate, sweeptrack, sweepedge, crosscorrelate, matchpeak,
    sweepmatch, vibqc, recfilter, synth,
    exclusion, signalend, leaptime, sweepshape
export midpoints, geophone, predictive, whiten
export frame, heading, rotate
export breakstep except lagSums, lagPeaks
export breakcarry
