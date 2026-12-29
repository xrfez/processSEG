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
failed traces. Header positions are compared when both files specify length
units. The report gives the common translation before flagging residuals.
A negative raw channel with unclassified trace status and a missing channel
key is treated as auxiliary and counted explicitly.

The amplitude flags use the samples in their recorded units. A noisy flag
means the RMS is high for the record. Check the offset before editing a trace.
SNR compares the summed window powers around positive-confidence picks.
NaN means the record had no usable window-power estimate. See the
[survey QC](../docs/guide/survey-qc.md) and [first-break and SNR](../docs/guide/qc.md)
guides for the methods.
