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

A Linux x86-64 release build produced the following excerpt. Ellipses omit
repeated warnings, trace flags, record lines and bins.

```text
warning unsupportedRevision [exampleFiles/line001/Line_001.SPS]: no SPS revision in H00; read as 1.0 from the column layout (set SpsOptions.revision to choose)
warning unsupportedRevision [exampleFiles/line001/Line_001.RPS]: no SPS revision in H00; read as 1.0 from the column layout (set SpsOptions.revision to choose)
warning unsupportedRevision [exampleFiles/line001/Line_001.XPS]: no SPS revision in H00; read as 1.0 from the column layout (set SpsOptions.revision to choose)
XPS 231 (by FFID 231, traces by channel): 282 expected, 282 present (282 live), 0 missing in 0 ranges, 0 unlisted, 0 duplicated; traces 284: 282 live, 0 dead, 2 aux, 0 failed
  record 231 channel 138 {noisy}
…
  first breaks confident=161 line-chosen=24 moved=24 verdict=lvEarlier SNR=10.41 dB rows=185
…
Records=251 matched=251 traces=71284 present=70782 expected-in-matched=70782 unknown negative-channel auxiliary=502
Missing records: @[]
Header source points unlike the survey's, joined by record and channel: 251 of 251 records, all of them, as in record 231: header 32, survey 701
…
Station joins by record number=70782
…
First breaks confident=42095 line-chosen=4442 moved=3974
  Confidence is not accuracy: the default picker runs without a guide here. Check picks by eye; SNR and the worst records rest on them.
…
dead traces=0
…
weak traces=5
noisy traces=2401
Header positions: none to compare (absent, or given as angles)
…
Bin 2/1218 planned=1 live=1 delta=0
…
Fold planned=70782 live=70782 differing bins=0 outside=0/0 no position=0/0 grid=25x1281 along/across=12.506098512337/25.151789200815 azimuth=81.514429236919 origin=(686263.284682472236, 3838588.754972676281) unit not stated (metres assumed, as the other file states)
Worst records by measurable SNR
  record 456 SNR=1.07 dB
  record 280 SNR=4.77 dB
  record 385 SNR=5.62 dB
  record 277 SNR=5.70 dB
  record 334 SNR=5.94 dB
Elapsed 15953 ms
```

On an AMD Ryzen 9 3950X with Nim 2.4.4 and `-d:release`, the Linux process took
15.978 s wall time and peaked at 458,864 KiB RSS, measured with the operating
system's child-process resource usage. The machine was busy with other work:
five runs took between 13.4 and 27.3 s. All 2,401
high-RMS flags fell within 12 channels of nominal source channel 141.
Near-source energy can raise whole-trace RMS. There were five weak flags and
no dead traces. The record line gave 4,442 doubtful picks a choice, moving
3,974 times, and found competing fits on 80 records. The SNR compares the
windows around the resulting positive-confidence picks. Its lowest five
records are starting points for review. Both rest on the picks, which the
[eye check](#first-breaks-by-eye) below found poor.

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
are zero throughout the SEG-Y. The survey files state no length unit; the
binary header of the SEG-Y says metres, which the report assumes for the grid.
The zero positions give no way to compare grid units, detect
a common translation, or validate the survey positions independently. The
two channel −1 rows at the start of each shot have unknown status in
`TraceKeys`. Its channel key also comes back missing. The example reads the
original trace header field to count them as auxiliary. The three geometry
files omit H00, so the parser identifies SPS 1.0 from its columns and reports
the assumption. The survey uses the literal name `LINE_001`, mapped through
its numeric suffix.

## First breaks by eye

Five records spaced across the line were examined as grey-scale shot panels,
with receivers in channel order and the first 1.5 seconds on the vertical
axis. Fifty seismic channels were sampled in each shot, at
`1 + round(i × 281 / 49)` for `i = 0..49`.
The default energy-ratio picks were overlaid after inspecting the unmarked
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

The first arrival forms a split-spread event. The default picker missed it
often, especially near the outside channels with strong coherent energy
and on some traces near the shot. It landed on the judged first arrival
on 121 of 250 traces. Of the 143 positive-confidence picks, 28 missed it.
These are coarse visual judgements on selected shots. The exercise leaves
pick accuracy over the rest of the line, the line-choice accuracy, polarity,
physical amplitude, and deployment on other surveys unverified.
