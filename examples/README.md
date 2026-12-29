# Field QC for a SEG-Y line

`lineqc.nim` reads one field record at a time and reports completeness, station
and position checks, live fold, amplitude flags, first breaks, and record SNR.
It accepts your SEG-Y and three SPS files. See the
[public Line 001 run](../docs/proof.md) for a checked download and a worked report.

From the checkout root, install the pinned dependencies with
`atlas rep atlas.lock` if this is a fresh checkout. See the
[development guide](../docs/guide/development.md) for Nim and Atlas setup.

On Linux, build and run from the checkout root:

```sh
nim c -d:release --path:src --out:bin/lineqc examples/lineqc.nim
./bin/lineqc "survey/line.sgy" "survey/line.sps" "survey/line.rps" "survey/line.xps"
```

On Windows, run these commands in PowerShell:

```powershell
nim c -d:release --path:src --out:bin/lineqc.exe examples/lineqc.nim
.\bin\lineqc.exe "survey\line.sgy" "survey\line.sps" "survey\line.rps" "survey\line.xps"
```

Use the S file for sources, R for receivers, and X for the field-record and
channel assignments. Each record needs a common sample interval. SPS line
names can be numeric or have distinct numeric suffixes. The fold is based on
midpoints from joined survey stations and excludes auxiliary, dead, and
failed traces. A negative raw channel with unclassified trace status and a missing channel
key is treated as auxiliary and counted explicitly.

**Source points.** Each record is found by its field record number first, then by
its header source station. If a trace's header source point differs from the
survey's, the trace is joined by record and channel. Its record is listed as
`WRONG SOURCE POINT` with both numbers: check it for a mix-up of shot and record
numbers. When every record differs, the headers usually number the points another
way, and one line with the first record as the example replaces the list.
Points are compared as whole numbers.

**Positions.** Each station position in the headers is compared with the survey's.
The report names both length units. If one file states no unit, the other file's
is assumed; if neither does, metres are. Only metres and feet are known. A ratio
of feet to metres is reported once as `FEET/METRES MIX-UP`, and stations are not
compared until you correct the unit. Otherwise the common shift comes first, then
the stations more than 5 m off it. A common shift needs at least five positions,
with more than 80% of them agreeing. If more than half are off, one line says so
and no station is named. Positions given as angles are not compared.

**First breaks.** Confidence is not accuracy. The default picker is called without
a guide velocity, so check picks by eye. The SNR and the list of worst records
rest on them.

The amplitude flags use the samples in their recorded units. A noisy flag
means the RMS is high for the record. Check the offset before editing a trace.
SNR compares the summed window powers around positive-confidence picks.
NaN means the record had no usable window-power estimate. Such records are listed
after the five worst. See the
[survey QC](../docs/guide/survey-qc.md) and [first-break and SNR](../docs/guide/qc.md)
guides for the methods.
