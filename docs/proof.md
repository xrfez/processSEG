# Tried on public data

## Poland 2-D Vibroseis Line 001

Geofizyka Torun S.A. released the correlated prestack line into the public domain.
The [Zenodo record](https://zenodo.org/records/25550039) and its [file metadata](https://zenodo.org/api/records/25550039)
were checked on 2026-12-29. Zenodo labels the licence Public Domain (`other-pd`).
The acquisition notes in the archive also state that the data are public domain.

| Zenodo file | Bytes | Published MD5 |
|---|---:|---|
| `2D_Land_vibro_data_2ms.tgz` | 388,949,536 | `4266f70f1730f65185e4b7ee8f79c8e5` |
| `Line_001.TXT` | 841 | `6d4540ae668f3347733247f8419b6e52` |
| `README.md` | 1,758 | `64c22d4303eb488d5d5989e0e1fea62d` |

The archive holds `Line_001.sgy` (big-endian IBM float), `Line_001.SPS`
(sources), `Line_001.RPS` (receivers), `Line_001.XPS` (relations) and
`Line_001.TXT` (acquisition notes). Each trace has 1,501 samples at 2 ms.

## Reproduce the run

Build [the example](../examples/README.md) from the checkout root. Download only
the archive. A complete archive can be reused after checking its digest.
If an earlier download stopped, replace the partial archive and verify the
replacement before extracting. If only extraction stopped, verify the archive
and extract again. If you already have the four extracted inputs from the
verified archive, go straight to the run command.

On Linux, use the Zenodo file address and the SHA-256 from the deposit README:

```sh
mkdir -p exampleFiles/line001
(
  set -e
  cd exampleFiles/line001
  curl --fail --location \
    'https://zenodo.org/api/records/25550039/files/2D_Land_vibro_data_2ms.tgz/content' \
    --output 2D_Land_vibro_data_2ms.tgz.part
  printf '%s  %s\n' bc7036f0fe690337c2c1ad23fbf71a801105a234b07db1b6ce0361123651e8f9 \
    2D_Land_vibro_data_2ms.tgz.part | sha256sum -c -
  mv 2D_Land_vibro_data_2ms.tgz.part 2D_Land_vibro_data_2ms.tgz
  tar --no-same-owner -xf 2D_Land_vibro_data_2ms.tgz
)
```

```sh
./bin/lineqc exampleFiles/line001/Line_001.sgy exampleFiles/line001/Line_001.SPS \
  exampleFiles/line001/Line_001.RPS exampleFiles/line001/Line_001.XPS
```

On Windows, create the folder from the checkout root with
`New-Item -ItemType Directory -Force exampleFiles\line001`. Save the archive
from the record page there, then run in PowerShell:

```powershell
Set-Location exampleFiles\line001
$expected = 'bc7036f0fe690337c2c1ad23fbf71a801105a234b07db1b6ce0361123651e8f9'
if ((Get-FileHash 2D_Land_vibro_data_2ms.tgz -Algorithm SHA256).Hash -ne $expected) {
    throw 'Line 001 archive checksum mismatch'
}
tar -xf 2D_Land_vibro_data_2ms.tgz
if ($LASTEXITCODE -ne 0) { throw 'Line 001 extraction failed' }
Set-Location ..\..
```

```powershell
.\bin\lineqc.exe exampleFiles\line001\Line_001.sgy exampleFiles\line001\Line_001.SPS `
    exampleFiles\line001\Line_001.RPS exampleFiles\line001\Line_001.XPS
```

## The report

The line is of the kind lineqc is for: 251 runs of 284 traces, each with a field record
number of its own and one source point, all at 2 ms. A Linux x86-64 release build
produced 700 lines. The excerpt omits
repeated trace flags, record lines and zero counts.

```text
warning unsupportedRevision [exampleFiles/line001/Line_001.SPS]: no SPS revision in H00; read as 1.0 from the column layout (set SpsOptions.revision to choose)
warning unsupportedRevision [exampleFiles/line001/Line_001.RPS]: no SPS revision in H00; read as 1.0 from the column layout (set SpsOptions.revision to choose)
warning unsupportedRevision [exampleFiles/line001/Line_001.XPS]: no SPS revision in H00; read as 1.0 from the column layout (set SpsOptions.revision to choose)
XPS 231 (by FFID 231, traces by channel): 282 expected, 282 present (282 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 284: 282 live, 0 dead, 2 aux, 0 failed
  record 231 channel 222 {noisy}
  first breaks confident=214->201 SNR=18.11 dB rows=201
…
Records=251 matched=251 traces=71284 present=70782 expected-in-matched=70782 unknown negative-channel auxiliary=502
Missing records: 0 of 251
Header source points unlike the survey's, joined by record and channel: 251 of 251 records, all of them, as in record 231: header 32, X file 1/701
…
Station joins by record number=70782
…
First breaks confident=55154->56838
  Local SNR sets confidence. A later arrival can score high. Check the overlay.
…
dead traces=0
…
weak traces=5
noisy traces=156
  judged: 34438 traces
  not judged: inside the exclusion area: 36344 traces
  not judged: no usable samples: 502 traces
…
Header positions: none
Fold planned=70782 live=70782 differing bins=0 outside=0/0 no position=0/0 grid=25x1281 along/across=12.506098512337/25.151789200815 azimuth=81.514429236919 origin=(686263.284682472236, 3838588.754972676281) unit not stated
Worst records by measurable SNR
  record 396 SNR=11.17 dB
  record 450 SNR=11.47 dB
  record 346 SNR=12.25 dB
  record 344 SNR=12.28 dB
  record 363 SNR=12.38 dB
Elapsed 4877 ms
```

On an AMD Ryzen 9 3950X with Nim 2.4.4 and `-d:release`, the Linux process took
4.941 s wall time and peaked at 455,064 KiB RSS, measured with the operating
system's child-process resource usage. `noiseQc` flagged 156 traces after
applying the source exclusion. It left 36,344 of the 70,782 live traces (51 %) without
a noise verdict because they are near the shot, 154 of 282 on record 231. A noisy trace
among them is not counted. The 502 traces without usable samples are the auxiliary ones.
There were five weak flags and no dead traces.
A line with a finite positive velocity was fitted to all 251 records. The number of picks with confidence
of at least 0.5 rose from 55,154 to 56,838 after the second pass. The SNR compares
windows around those final picks. The five lowest measurable SNRs identify records
to inspect on the trace overlay.

An independent read of the SEG-Y and the survey files found 251 distinct FFIDs
(231 through 481), 284 headers per FFID, and 502 traces with identification
code 0 and channel −1. The 70,782 other traces carry code 1, one for every
XPS channel. The trace data contain no all-zero seismic trace. The 251 source
points and 782 receivers in SPS and RPS cover all the XPS stations. Independently
projecting their midpoints onto the grid printed in the report reproduced every
populated bin: 6,760 bins, 70,782 planned and recorded pairs, peak fold 31.

The count used Python's `struct` and the ASCII survey columns. Read the
big-endian FFID and channel at trace-header bytes 9 and 13, and the trace ID
at byte 29, starting at byte 3601 with stride `240 + 4 * 1501`. Expand XPS
columns 39–47 for the channels, use columns 8–11 for FFID, 30–37 for the
source, 64–79 for the receiver range, and compare the resulting (FFID, channel)
sets. S/R columns 47–65 give the endpoints. Subtract the printed grid origin
from their average, project along its azimuth and 90° clockwise across it,
divide by the printed spacings and round to the nearest bin centre. Count
all XPS pairs for planned fold and the header matches with nonzero samples
for live fold.

All 70,782 seismic headers have an energy-source point that differs from the
XPS station point. `joinStations` regards the point alone as a partial station
and returns a conflict. The example says in one line that all 251 records differ
and joins them by FFID and channel. The source and receiver XY bytes
are zero throughout the SEG-Y. The grid uses the survey coordinates, whose
files state no length unit. The two channel −1 rows at the start of each shot
have unknown status in `TraceKeys`. Their channel keys also come back missing. The example reads the
original trace header field to count them as auxiliary. The three geometry
files omit H00, so the parser identifies SPS 1.0 from its columns and reports
the assumption. The survey uses the literal name `LINE_001`, mapped through
its numeric suffix.

## First breaks by eye

Five records spaced across the line were examined as grey-scale shot panels,
with receivers in channel order and the first 1.5 seconds on the vertical
axis. Fifty seismic channels were sampled in each shot, at
`1 + round(i × 281 / 49)` for `i = 0..49`.
The former default energy-ratio picks were overlaid after inspecting the unmarked
panels. A pick counted only when it sat on the leading wavelet of the first
laterally coherent arrival. Later cycles, unclear edge traces and marks
outside the displayed early arrivals received no credit. The counts use the
initial picks, before the record's line can choose between two times.

| FFID | On first arrival / 50 | Positive-confidence picks off that arrival |
|---:|---:|---:|
| 231 | 22 | 4 |
| 293 | 22 | 3 |
| 356 | 26 | 11 |
| 419 | 29 | 4 |
| 481 | 22 | 6 |

The first arrival forms a split-spread event. The former default missed it
often, especially near the outside channels with strong coherent energy
and on some traces near the shot. It landed on the judged first arrival
on 121 of 250 traces. Of the 143 positive-confidence picks, 28 missed it.
These are coarse visual judgements on selected shots.

The Line 001 study scored 2,954 traces with hand-set arrival times across 12
records. We reproduced its comparison using the [guide's two-round code](guide/qc.md#first-breaks).
It accepts either marked arrival where two are visible and scores picks within
12 ms after correcting each method's median lag. A wrong pick counts as sure
when its confidence is at least 0.5.

| Picker | Right | Wrong and sure |
|---|---:|---:|
| Former default, energy ratio | 51.5% | 3.0% |
| Current default, one STA/LTA pass | 89.8% | 4.5% |
| STA/LTA in two rounds with a shot fit | 92.5% | 3.8% |

Accuracy on the remaining records, polarity, physical amplitude and results on
other surveys remain unverified.

## Stacking Line 001

[Build linestack](../examples/README.md#stack-a-2d-land-line) in release mode and
[extract the verified Line 001 archive](#reproduce-the-run). Run the automatic
velocity scan from the checkout root:

```sh
line=exampleFiles/line001
./bin/linestack "$line/Line_001.sgy" "$line/Line_001.SPS" "$line/Line_001.RPS" \
  "$line/Line_001.XPS" "$line/stack-auto"
```

For the picture below, save these two lines as `exampleFiles/line001/velocities.csv`:

```csv
cdp,tMs,vrms
1,0,2200
```

```sh
./bin/linestack "$line/Line_001.sgy" "$line/Line_001.SPS" "$line/Line_001.RPS" \
  "$line/Line_001.XPS" "$line/stack" "$line/velocities.csv"
```

Use the equivalent [PowerShell command](../examples/README.md#stack-a-2d-land-line)
on Windows and append the CSV path. For the statics and gain comparisons below,
use the three rows from the automatic run's velocity table in the CSV and append
`--no-statics` or `--no-gain`. Give each run its own output prefix.

![Grayscale Line 001 stack with CDP across and two-way time in milliseconds down](images/line001-stack.png)

The constant-velocity section has several nearly horizontal, slightly undulating bands
between about 650 and 1,000 ms, including a band near 750 ms across roughly CDPs 500–900.
These are reflection candidates. The stack alone cannot distinguish primaries from other
coherent energy. The strongest shallow bands and the steep events at the ends need particular
care. The tapered footprint follows the acquisition and the mute. Horizon identification
and positioning would require further evidence, such as well ties and migration.

Both runs read 251 shots, one shot at a time. SPS supplied geometry for all 70,782
seismic traces. It supplied a different source-point number from the input header on all
of them. The 502 negative-channel auxiliary traces were excluded. The binning projects
midpoints onto a straight line at azimuth 81.514° with 12.506 m bins. The SPS files leave
the grid unit unstated. The run assumes metres. The top mute used first-break picks and
left 11,090 live traces without a confident pick unmuted. Elevation statics used the
median of the trace-by-trace mean station elevations (47 m) and a replacement velocity of
2,000 m/s. The NMO stretch limit was 30% with a 20 ms taper. There were no decode failures
or traces flagged as dead, constant or non-finite.

Automatic RMS velocities came from bracketed maxima of semblance panels on three
CMP gathers of 71, 71 and 73 traces.

| CDP | Time (ms) | RMS velocity (m/s) | Semblance |
|---:|---:|---:|---:|
| 281 | 1026.3 | 1329 | 0.148 |
| 429 | 1186.4 | 1364 | 0.131 |
| 977 | 679.8 | 1278 | 0.149 |

Each panel yielded one usable peak. Those low scores and low velocities may be tracking
surface energy. The estimated field produced an inferior deeper section here. The
2,200 m/s constant was an explicit comparison value, and its higher score and more
continuous bands make it the section shown above. This comparison has no independent
velocity control. Under the stretch mute the automatic field contributed 50,956 traces
in 1,199 bins, and the constant contributed all 70,782 in 1,281 bins.
With Nim 2.4.4 in release mode on Linux x86-64 (AMD Ryzen 9 3950X), the automatic
run took 8.812 s and peaked at 145,096 KiB RSS. The constant run took 9.152 s
and peaked at 143,212 KiB. Both measurements include writing SEG-Y and PNG.
The Windows x64 build under Wine produced the same PNG for the constant run.
Its SEG-Y had the same ordinary CDP, centre, fold and sample axis headers.
The largest sample difference was 4.8 × 10⁻⁷.

The table uses zero-lag normalized dot products of successive stacked traces across CDPs
300–1000, summed over the indicated time window before normalization. It measures lateral
continuity and includes coherent noise. Changing velocity also changes the fold used in
the score. Each toggle used the same automatic velocity CSV.

| Section | 160–420 ms correlation | 650–1350 ms correlation | RMS ratio, 1200–2200 ms to 160–420 ms |
|---|---:|---:|---:|
| Automatic, statics and gain | 0.461 | 0.101 | 0.306 |
| Automatic, statics disabled | 0.445 | 0.100 | 0.307 |
| Constant 2,200 m/s, statics and gain | 0.147 | 0.505 | 0.304 |
| Automatic, gain disabled | 0.125 | −0.025 | 0.036 |

Keep the 500 ms RMS AGC for this display because it brings up the later weak events.
It also brings up noise and changes amplitude ratios. On the automatic stack the elevation
correction improved the shallow correlation slightly and barely changed the deeper one.
This run does not validate a near-surface model or residual statics.

### Independent SEG-Y read

Python's standard `struct` read both outputs without parseSEG. They are big-endian
Rev 2.1 with format 5 samples, one extended text block and one extra 240-byte trace header.
There are 1,281 traces with consecutive CDP numbers, zero offset and delay, and 1,501
samples at 2,000 µs. CDPs 1, 641 and 1281 are at
(686307.82, 3838290.24), (694224.11, 3839471.30) and (702140.39, 3840652.35) m.
Their header folds in the pictured stack are 1, 71 and 1 (maximum on the line 73).
The pictured CDP 641 at 300 and 1,000 ms is −0.34217709 and 0.04483844.
The automatic CDP 641 has fold 51 and samples −0.09763812 and −0.32759592.

To read the numbers, take the interval and count from binary-header offsets 16 and 20
and the extended text count and maximum additional trace headers from file offsets
3504 and 3506 (zero-based). The first trace here starts at 6800. Its stride is
`480 + 4 * 1501`. Within the trace, unpack CDP and fold at offsets 20 and 32
as `>i` and `>H`. Read X and Y at offsets 180 and 184 as `>ii` and divide by
the absolute value of the negative coordinate scalar at offset 70. The sample at
index `j` is `>f` at offset `480 + 4*j`.

## Numerical agreement with NumPy and SciPy

Two 512-sample synthetic records, at 2 ms and 1 ms, each contain seeded noise and two
pilot-shaped arrivals. [The Nim test](../tests/tyardstick.nim) reads the committed float64
answers and runs the public operations in float32 and float64. Each number below is the
largest absolute sample difference divided by the reference peak in the compared range,
maximized over both records and the tested Linux build modes (debug, danger,
AddressSanitizer and baseline CPU). The comparison checks numerical agreement for the same
definition on these inputs. Survey parameters still need to be chosen for the data.

| Operation | Reference | Float32 | Float64 | Tolerance | Samples left out and why |
|---|---|---:|---:|---:|---|
| FFT band-pass | [NumPy real FFT](https://numpy.org/doc/2.2/reference/routines.fft.html) and cos² ramps after linear detrending and zero padding | 7.12e-06 | 7.07e-06 | 1e-5 | 17 at each end, the filter's impulse length on these inputs. The NumPy grid is longer than the processSEG grid. |
| Zero-phase Butterworth | SciPy `butter`, low-cut then high-cut in one SOS cascade, and [`sosfiltfilt`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.sosfiltfilt.html) | 4.88e-08 | 6.59e-10 | 1e-5 | 70 at each end, the distance for the slowest SciPy pole to decay below 1e-8. SciPy uses odd reflection. processSEG removes a fitted line and starts the passes from rest for this band-pass. |
| Predictive deconvolution | SciPy [`solve_toeplitz`](https://docs.scipy.org/doc/scipy-1.15.3/reference/generated/scipy.linalg.solve_toeplitz.html) on the whole-trace autocorrelation with diagonal loading | 1.95e-07 | 1.56e-15 | 1e-4 | None. Both use zero history before the trace. |
| Pilot correlation | SciPy direct [`correlate`](https://docs.scipy.org/doc/scipy-1.15.3/reference/generated/scipy.signal.correlate.html) divided by pilot energy | 1.13e-07 | 6.62e-16 | 1e-5 | Lags outside the default listen time, which keeps 0 through `recordSamples − pilot.len − 1` by the output-length convention. |
| RMS AGC | processSEG's own documented formula, evaluated with NumPy | 1.31e-07 | 3.77e-16 | 1e-5 | None. The window clips to live samples at both ends. |

From the checkout root, regenerate the [answers](../tests/yardstick/answers.json) with
CPython 3.11 on Linux x86-64. The requirements pin wheel hashes for Linux and Windows x86-64.
Python is needed only to regenerate the answers.

```sh
python3.11 -m venv .scratch/yardstick-venv &&
  .scratch/yardstick-venv/bin/python -m pip --no-cache-dir install --only-binary=:all: --require-hashes -r tests/yardstick/requirements.txt &&
  .scratch/yardstick-venv/bin/python tests/yardstick/generate.py
```
