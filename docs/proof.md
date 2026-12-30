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

The synthetic check writes 3,072 traces of 2,048 float32
samples to one SEG-Y, 26,647,184 bytes on disk. With 1, 3 and 8 workers,
`bruteStack` uses 16 traces per chunk and adds less than 6 MiB of RSS above the
post-open baseline. The check also bounds the added peak by `bruteStackMemory`
plus 2 MiB for the allocator, worker stacks and RSS accounting. On Linux it
resets the high-water mark via `/proc/self/clear_refs` before each call and uses
`VmRSS` and `VmHWM` from `/proc/self/status`. Windows leaves the RSS assertion
out because it uses a different process counter. AddressSanitizer leaves it
out because the sanitizer adds allocations and retains freed blocks.
[Synthetic regression test](../tests/tbigfile.nim)

The baseline includes the keyed trace index and pages held by the unmapped
reader's cache at open. The 6 MiB is a budget for additional RSS during
`bruteStack`. The whole-file reference reads all samples into a tensor and
applies datum statics, a Butterworth band-pass, RMS AGC and cubic NMO with a
stretch mute before adding traces in file order. Its float32 sample bits and
sample folds agree with all three worker counts and with two files accumulated
in order through `bruteStackInto`.

| Worker threads | Added peak RSS (KiB) | `bruteStackMemory` (KiB, rounded up) |
|---:|---:|---:|
| 1 | 1,572 | 2,593 |
| 3 | 1,304 | 7,009 |
| 8 | 2,968 | 18,050 |

The Linux debug run took 7.11 seconds including generation, the whole-file
reference and the multi-file check. Its RSS baseline before the first call
was 35,260 KiB. The same test passed with the process pinned to two logical
CPUs, taking 10.08 seconds.

On the two half-files, the progress callback declines at trace 768 out of 1,536
with 1 and 8 workers. The observed return times were 0.175 ms and 6.479 ms.
The test allows 2 seconds from the request to catching
`SegCancelledError`. Linux also checks that the process returns to its original
thread count. The file is closed and deleted. On Windows the test asks for an
exclusive read open before deletion to check that shared handles were released.
Cancellation can wait for a transform already running to finish its chunk, and
also depends on I/O completion and scheduling. On a stalled filesystem,
parseSEG can return from its close timeout while a worker blocked in a read
still holds the file.

```sh
XDG_CACHE_HOME="$PWD/.nimcache" nim c -r --hints:off --warnings:off tests/tester.nim tbigfile
taskset -c 0,1 bin/alltests tbigfile
```

### Large file and the process limit

The benchmark writes 65,060 traces of 16,384 samples, or 4,295,007,760 bytes
on disk. With a 1 GiB address-space limit from `prlimit --as`, it fails in
parseSEG's `openReadCache` before stacking, with `OSError: cannot reserve
4295032832 bytes of memory`. Even when
`OpenOptions(access: faUnmapped)` uses positional reads, parseSEG reserves a
file-sized virtual range for its cache. RSS can stay substantially below that
reservation. A cgroup memory limit can impose a kernel-enforced memory cap
including charged file-cache pages. This machine exposes a read-only cgroup
filesystem. [Benchmark commands](../bench/README.md#seg-y-larger-than-4-gib)

The throughput runs used a 6 GiB address-space cap, and a parent process
sampled the child's RSS high-water mark every 100 ms with a 1 GiB stop
threshold. The highest recorded process RSS was 168,704 KiB. The watchdog can
react only after a breach. The test machine ran Linux
7.3.10 on an AMD Ryzen 9 3950X with 16 cores, 32 logical CPUs and 31 GiB of
RAM. The build used Nim 2.4.4, GCC 12.2.0, `-d:release` and x86-64-v3.

| Workers | Index open (s) | Open and stack (s) | Input MB/s | Process peak RSS (KiB) | Stack added RSS (KiB) | Stack estimate (KiB) | Load (1, 5, 15 min) |
|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 4.619 | 39.979 | 107.43 | 100,364 | 20,744 | 13,569 | 87.50, 92.75, 90.46 |
| 4 | 5.545 | 25.878 | 165.97 | 119,276 | 39,712 | 45,057 | 83.10, 90.71, 89.85 |
| 8 | 11.747 | 33.752 | 127.25 | 132,180 | 52,512 | 87,042 | 90.96, 91.90, 90.27 |
| 16 | 6.152 | 16.337 | 262.89 | 168,704 | 89,100 | 171,011 | 109.01, 96.51, 91.88 |

At one worker the added peak RSS exceeded the estimate by 7,175 KiB.
`bruteStackMemory` models the stack, prefetch ring and worker storage. Process
RSS also reflects the reader's cache as pages are loaded and evicted.

These are single passes on a busy host with the OS page cache left in place.
Performance on cold or slow disks and network folders remains unmeasured.

At survey scale, the file's keyed trace index adds another cost before the
stack. At roughly 208 bytes per trace, 400 GB of SEG-Y with 1,001 float32 samples
and a 240-byte header per trace needs about 19.6 GB for the index alone. At a
16 GB machine budget, file partitioning and the number of keyed traces held at
once matter separately from the stack's chunk size.
