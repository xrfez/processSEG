# Field QC for a SEG-Y line

lineqc reads one SEG-Y file of shot records and the S, R and X files of its survey, and takes
the SEG-Y as the whole survey. For each check it prints what it counted, or one line
`not checked: <reason>`. It names a fault only where it measured one. It exits 1 when a file
cannot be read and 2 for bad usage.

See the [public Line 001 run](../docs/proof.md) for a checked download and a worked report.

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
names can be numeric or have distinct numeric suffixes. The report counts survey
records without a matching shot and lists them as ranges. A negative raw channel
with unclassified trace status and a missing channel key is treated as auxiliary
and counted explicitly.

**Source points.** Each record is found by its field record number first, then by
its header source station. If a trace's header source point differs from the
survey's, the trace is joined by record and channel. Its record is listed as
`WRONG SOURCE POINT` with both numbers: check it for a mix-up of shot and record
numbers. When every record differs, the headers usually number the points another
way, and one line with the first record as the example replaces the list.
Points are compared as whole numbers.

**Fold.** Live fold uses midpoints from joined survey stations and excludes
auxiliary, dead, and failed traces. The report lists bins where live and planned
fold differ and gives the survey's stated grid unit if available. If the grid
cannot be made, the other checks still run and fold reports `not checked`.
The bracket is the library's reason; an option it names is `surveyGrid`'s. lineqc takes none.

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
