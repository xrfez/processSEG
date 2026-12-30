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
[extract the verified Line 001 archive](#reproduce-the-run). The velocities are the
user's: the program picks none. A first run takes one velocity with its unit. From
the checkout root:

```sh
line=exampleFiles/line001
./bin/linestack "$line/Line_001.sgy" "$line/Line_001.SPS" "$line/Line_001.RPS" \
  "$line/Line_001.XPS" "$line/first" 2200m/s
```

Beside a first section it writes `first-velocity.png`, the semblance at three places:

![Semblance panels at CDP 281, 778 and 977 of Line 001, trial velocity from 1,200 to 4,200 m/s across and two-way time in milliseconds down](images/line001-velocity.png)

Each panel is the semblance of every live trace of the fullest bin of one third of the
line and of two bins each side: 352, 352 and 356 traces at CDP 281, 778 and 977,
muted, gained and moved to the datum as for the stack. The trial velocities run from
1,200 to 4,200 m/s every 50 m/s, the times over the whole record every 10 ms in 24 ms
windows. A value is judged where 8 traces or more have samples, the library's default;
the hatched strip at the top is not judged. Black is the largest value, 0.584, and the
grey follows the square root, so that weak maxima show. The report then prints the
largest value of each 200 ms:

```text
Largest semblance per 200 ms: where to look, not picks.
from ms  CDP 281       CDP 778       CDP 977
0        1300 0.143    1450 0.175    1200 0.584
200      2000 0.177    1200 0.148    1200 0.390
400      2350 0.109    1250 0.119    1900 0.108
600      2050 0.110    2550 0.200    2450 0.246
800      2550 0.055    2550 0.080    2400 0.168
1000     2600 0.062    2550 0.067    2500 0.104
1200     2850 0.101    2700 0.154    2750 0.070
1400     3050 0.114    2950 0.111    2750 0.095
1600     2350 0.032    3100 0.035    2300 0.046
1800     3350 0.092    3400 0.070    3250 0.062
2000     2500 0.046    2300 0.040    2600 0.035
2200     2850 0.024    2300 0.037    1500 0.038
2400     2650 0.020    1250 0.025    1400 0.040
2600     1200 0.023    2750 0.024    1250 0.030
2800     1600 0.022    2950 0.044    1200 0.024
```

In all three panels a trend of maxima rises from about 2,000 m/s near 300 ms to about
3,400 m/s near 1,900 ms. Between 600 and 2,000 ms most rows of the table lie on it,
with values of 0.03 to 0.25. Above 600 ms several of the largest values are at the
slowest trials, where the first arrivals and the surface waves are. Below 2,000 ms
they are 0.02 to 0.05 and scatter over the whole range. The table says where to look. It
cannot say which maximum is a reflection, and the program takes no velocity from it.

A person read these four velocities off the panel picture and saved them as
`exampleFiles/line001/velocities.csv`:

```csv
cdp,tMs,vrms
1,300,2000
1,1100,2550
1,1500,3000
1,2100,3500
```

They are one reading of that picture, the same function for the whole line. Another
reader may read others, and no well or other control confirms them.

```sh
./bin/linestack "$line/Line_001.sgy" "$line/Line_001.SPS" "$line/Line_001.RPS" \
  "$line/Line_001.XPS" "$line/stack" "$line/velocities.csv"
cmp "$line/stack.png" docs/images/line001-stack.png
cmp "$line/stack-velocity.png" docs/images/line001-velocity.png
```

The panels do not use the velocity given, so both runs write the same panel picture.
Use the equivalent [PowerShell command](../examples/README.md#stack-a-2d-land-line)
on Windows. `--no-statics` and `--no-gain` are further runs of the program with the
same file, each with its own output prefix.

![Grayscale stack of Line 001 with the four velocities, CDP across and two-way time in milliseconds down](images/line001-stack.png)

The section shows nearly horizontal, gently undulating bands near 700, 1,250, 1,500
and 2,100 ms across the line. The group between about 550 and 750 ms is the
strongest. The band near 1,500 ms can be followed over most of the line, the one near
1,250 ms mainly between CDPs 400 and 900, and the one near 2,100 ms sags near the
middle. Above about 450 ms few traces are left after the mute and the picture is
broken. Below about 2,200 ms no band can be followed. Right of CDP 900 the bands
between 800 and 1,500 ms are weaker and broken, and at both ends the fold falls to
one. These bands are reflection candidates. A stack alone proves no reflection: it
cannot tell primaries from multiples or other coherent energy, and horizons and
their positions would need further evidence, such as well ties and migration.

Each run read 251 shots: 71,284 traces of 1,501 samples at 2 ms. SPS supplied
geometry for all 70,782 seismic traces, and a different source-point number from the
input header on all of them. The 502 negative-channel auxiliary traces were excluded.
The bins lie on the least-squares line through the 70,782 midpoints: azimuth 80.613°,
1,281 bins of 12.506 m. The midpoints lie a median 57.8 m (4.62 bins) and at most
292.8 m (23.41 bins) from that line. The stack mixes the ground over that width, and
no limit was set with `--off-line`. The CDP X and Y written are the mean midpoints of
the stacked traces. The SPS files leave the grid unit unstated. The run assumes
metres. The top mute used two rounds of first-break picks and left 3,442 live traces
without a pick unmuted. Elevation statics used two assumptions the report prints: a
datum of 47 m, the median over the live traces of the mean of source and receiver
elevation, and a replacement velocity of 2,000 m/s. The NMO stretch limit was 30%
with a 20 ms taper. There were no decode failures and no traces flagged as dead,
constant or non-finite.

The table compares the four velocities with constant velocities. Each score is the
zero-lag normalized dot product of successive stacked traces: the products of CDP
pairs 300–301 to 1000–1001 are summed over the samples from the first time of the
window up to, not including, the last, and divided by the root of the two energies
summed the same way. It measures lateral continuity and includes coherent noise.
Changing velocity also changes the fold used in the score. Each row is one run of the
program.

| Velocities | 160–420 ms | 650–1,350 ms | 1,350–2,400 ms |
|---|---:|---:|---:|
| The four velocities (the picture) | 0.226 | 0.680 | 0.500 |
| Constant 1,800 m/s | 0.392 | 0.285 | 0.232 |
| Constant 2,000 m/s | 0.257 | 0.370 | 0.296 |
| Constant 2,200 m/s | 0.163 | 0.503 | 0.365 |
| Constant 2,400 m/s | 0.110 | 0.671 | 0.404 |
| Constant 2,600 m/s | 0.068 | 0.613 | 0.416 |
| Constant 2,800 m/s | 0.040 | 0.434 | 0.453 |
| Constant 3,000 m/s | 0.023 | 0.319 | 0.443 |
| Constant 3,200 m/s | 0.012 | 0.221 | 0.414 |
| Constant 3,400 m/s | 0.004 | 0.159 | 0.429 |
| The four velocities, statics disabled | 0.224 | 0.649 | 0.466 |
| The four velocities, gain disabled | 0.097 | 0.009 | −0.047 |

No constant serves all three windows: 1,800 m/s is the most continuous in the first,
2,400 m/s in the second and 2,800 m/s in the third. The four velocities score above
every constant in the second and third window. In the first they score below 1,800
and 2,000 m/s: they start at 2,000 m/s, and the score there includes the slower
coherent noise. The score has no independent velocity control. Every run stacked
70,782 traces and the stretch mute removed none, except the constant 1,800 m/s, where
it removed 1,087 traces and 69,695 were stacked.

Keep the 500 ms RMS AGC for this display because it brings up the later weak
events. It also brings up noise and changes amplitude ratios. Without it the
650–1,350 ms score falls to 0.009. Disabling elevation statics, with the same
velocities, lowers that score from 0.680 to 0.649 and the deeper one from 0.500 to
0.466. This run does not validate a near-surface model or residual statics.

With Nim 2.4.4 in release mode on Linux x86-64 (AMD Ryzen 9 3950X), the run with one
velocity took 4.6 s and peaked at 151,328 KiB, and the run with the file 4.9 s and
152,336 KiB: each the fastest of three on a machine shared with other work, measured
from outside the program. Each figure includes the three panels and writing SEG-Y and
both PNGs. Each PNG is 270,808 bytes. The display clip of the pictured section is
±0.6877249.

### Independent SEG-Y read

Python's standard `struct` read the pictured output without parseSEG. It is
big-endian Rev 2.1 with format 5 samples, one extended text block and one extra
240-byte trace header. There are 1,281 traces with consecutive CDP numbers, zero
offset and delay, and 1,501 samples at 2,000 µs. The sample count 1,501 is in the
binary header and in each trace header. CDPs 1, 641 and 1281 are at
(686336.00, 3838084.85), (694256.38, 3839263.68) and (702103.90, 3840858.35) m, the
mean midpoints of their traces. Their header folds are 1, 71 and 1 (maximum on the
line 73, at CDP 778). CDP 641 at 300 and 1,000 ms is −0.35651737 and 0.05059414.

To read the numbers, take the interval and the sample count from binary-header
offsets 16 and 20; the trace header repeats the count at offset 114. The extended
text count and the maximum additional trace headers are at file offsets 3504 and
3506 (zero-based). The first trace starts at 6800. Its stride is `480 + 4 * 1501`.
Within the trace, unpack CDP and fold at offsets 20 and 32 as `>i` and `>H`. Read X
and Y at offsets 180 and 184 as `>ii` and divide by the absolute value of the
negative coordinate scalar at offset 70. The sample at index `j` is `>f` at offset
`480 + 4*j`.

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

## Larger-than-memory stack

The [regression test](../tests/tbigfile.nim) stacks a 417 MiB synthetic SEG-Y within a 104 MiB
resident-memory budget on Linux. It opens the file unmapped without stored keys and runs with
1, 3 and 8 workers. The test also runs with stored keys and a separate budget for the larger
index. Every result has the same sample bits as a stack of the file held in memory.

### Measured on 20 million traces

[`bbigfile`](../bench/README.md#seg-y-larger-than-memory) stacks a 30,080,006,800-byte SEG-Y
of 20,000,000 traces, all 256 samples long, into eight bins. It opens the file unmapped without
stored keys and uses the default chunk size and ring with 1, 4, 8 and 16 workers. These four runs
had no memory limit. The estimated resident column uses the sum below and excludes page tables.

| Workers | Open (s) | First progress (s) | Total (s) | Peak resident (KiB) | Estimated resident (KiB) | Page tables (KiB) | Load (1, 5, 15 min) |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 57.7 | 57.8 | 213.0 | 561,224 | 565,360 | 8,380 | 69.38, 69.03, 70.10 |
| 4 | 53.6 | 53.6 | 153.1 | 558,136 | 569,014 | 54,252 | 71.69, 67.60, 68.96 |
| 8 | 63.2 | 63.3 | 155.4 | 559,056 | 573,886 | 58,468 | 72.51, 69.60, 70.53 |
| 16 | 62.8 | 62.8 | 149.4 | 558,920 | 583,886 | 58,556 | 77.04, 68.26, 68.79 |

Each row is one pass on a busy machine (AMD Ryzen 9 3950X, 32 logical CPUs, 31 GiB of RAM, Linux
7.3.10, Nim 2.4.4, `-d:release`), so the times show the order of size and not a rate. No run used
swap. The file has no fixed-length flag (binary header bytes 3503-3504), so the open walks every
trace header. With traces this short, that reads the whole file once before the stack reads it
again. For an eligible Rev 1 file with the flag set, parseSEG can build the index from the file
size after checking sampled trace headers.

Page tables reached about 58 MiB on the 30 GB file (0.2% of the file). A container counts them
toward its memory limit. No run used a container memory limit.

With 8 workers and `prlimit --as` at 32 GiB, the same stack finished with 30,149,092 KiB of
address space at its peak, 774,085 KiB more than the file. At 28 GiB, less than the file, the open
failed.

### Estimating a job

For a job like the four 30 GB runs above, add these parts to estimate peak resident memory.

- The index at 24 bytes a trace, or 208 bytes a trace with stored keys (`keys = true`).
- The stack and its working buffers from `bruteStackMemory(...)`, using the job's options.
- The unmapped reader at 80 MiB for the cache and read-ahead (64 MiB kept, up to 16 MiB read
  ahead), plus 0.03% of the file's size for the cache's block list.

For 1, 4, 8 and 16 workers in the table, the estimate was respectively 0.7%, 1.9%, 2.7% and 4.5%
above peak resident memory. Those gaps apply to the benchmark file and options above.

For a worked estimate, take an unmapped 400 GB file with 94 million traces of 1,001 float32
samples each, the default chunk and ring, 8 workers and 500,000 bins. The page-table row
extrapolates the 0.2% measured on the 30 GB file.

| Estimated memory | Without stored keys | With stored keys |
|---|---:|---:|
| File index | 2.3 GB | 19.6 GB |
| Read cache and its block list | 0.2 GB | 0.2 GB |
| `bruteStackMemory` (stack at 8,032 bytes a bin, plus working buffers) | 4.1 GB | 4.1 GB |
| Page tables | 0.8 GB | 0.8 GB |
| **Total** | **About 7.4 GB** | **About 24.7 GB** |

With stored keys, the 400 GB estimate exceeds the RAM on a 16 GB machine. The estimate
without stored keys is below 16 GB. Try the job on your file before relying on either estimate.

### Outside what was measured: try it on your file first

- Traces of changing length. The index can grow while the reader builds it.
- Larger chunks or more workers than in the table. The reader holds the blocks used by each
  worker's chunk alongside cached blocks.
- A local file mapped by plain `openSeismic(path)`. Resident memory includes the mapped pages
  as they are brought into memory.
- Traces longer than 256 samples, and flows with long filters.
- A container memory limit, which also counts page tables.
- Memory on Windows. The test checks sample bits and cancellation there.
- Several files or views open at once.
- A cold or slow disk, and a network share.
- A survey-size file with stored keys, and a stack of many bins.

### Cancel

Pass a `progress` callback to `openSeismic` and return false while it walks the headers to raise
`SegCancelledError`. `bruteStack` reports after chunks and raises the same error if the callback
returns false while `done < total`. The final report (`done == total`) ignores the return value.
The test stops an open, and stops a stack at its first report and halfway with 1 and 8 workers.
It allows 2 seconds from the request to the exception. A worker finishes the chunk it is on
first, so a read that hangs delays the stop.
