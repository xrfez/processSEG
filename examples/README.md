# Field QC for a SEG-Y line

lineqc is for one SEG-Y file of shot records, one record number per shot, and the S, R and X
files of its survey; it takes the SEG-Y as the whole survey. It tests that first, from the
headers alone: for another kind of file it prints one sentence that says which, and exits 3.
For each check it then prints what it counted, or one line `not checked: <reason>`. Where two
numbers disagree it prints both and calls neither wrong. It exits 1 when a file cannot be read
and 2 for bad usage.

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
channel assignments. SPS line names can be numeric or have distinct numeric
suffixes. The report counts survey records without a matching shot and lists
them as ranges. A negative raw channel
with unclassified trace status and a missing channel key is treated as auxiliary
and counted explicitly.

**Which files.** A file of another kind gets one of these sentences on standard
error, after `lineqc: not for this file: `, and no report. Traces are counted
from 1, and a source is written as line/point.

- `traces <a>-<b> are not one shot (<n> sources under record number <r>)`, or
  `the file is sorted as <kind> gathers`: write the shots one after another, each
  with a record number of its own, and correct any trace whose header names another
  source than its shot. A file sorted by midpoint, receiver or offset, or a stack,
  has to go back to shot order first.
- `record number <r> comes twice (traces <a>-<b> and <c>-<d>)`: the numbers start
  again or a shot is split. Run each part with its own survey files, or renumber
  the records in both the SEG-Y and the X file.
- `the X file lists record <r> for two sources (<l/p> and <l/p>)`: correct the
  record number of one of them in the X file, or split the survey as above.
- `record <r> is source <l/p> by its number and <l/p> by its header, both shots of
  this survey (<n> of <m> records so); nothing says which is right`: compare a few
  records with the observer's log, then correct the record numbers or the header
  stations. If most records are listed, the numbers may be shifted.
- `record <r> states no sample interval, nor does the binary header`, or `record <r>
  states two sample intervals (<x> and <y> µs)`: write the true interval into the
  headers, or resample or take out the traces that differ.

The exit code is 0 for a report, 1 when a file cannot be read, 2 for bad usage and
3 for a file of another kind.

**Sample interval.** It comes from the trace headers. For a record whose traces all
state none, lineqc takes the binary header's, and the first line of the report says so.

**Source points.** Each record is found by its field record number first, then by
its header source station. If its header source differs from the X file's and is no
shot of the survey, or is a point without a line, the traces are joined by record
and channel. The record is listed as `source differs` with both sources: check it
for a mix-up of shot and record numbers. When every record differs, the headers
usually number the points another way, and one line with the first record as the
example replaces the list. A line and point are compared as a station. A point
without a line is compared as a whole number.

**Fold.** Live fold uses midpoints from joined survey stations and excludes
auxiliary, dead, and failed traces. The report lists bins where live and planned
fold differ and gives the survey's stated grid unit if available. If the grid
cannot be made, the other checks still run and fold reports `not checked`.
The bracket is the library's reason; an option it names is `surveyGrid`'s. lineqc takes none.

**First breaks.** STA/LTA picks the record, `fitShot` fits the confident picks,
and STA/LTA picks again within 60 ms of the line. The report gives the number
of picks with confidence at least 0.5 in each round. The first picks stand when the
fit has no finite positive velocity, and on a trace without a model time.
Confidence measures the local SNR. A later arrival can score high. Check the arrival times
and line by eye.

The amplitude flags use the samples in their recorded units. `noiseQc` uses the
shot's fit and picks to judge high RMS outside the source's exclusion area. Under the
noisy count, the report gives the number of traces judged and the number left out for
each reason. "No usable samples" includes auxiliary and dead rows. "Node incomplete"
means fewer than two usable motion components, so a missing third component alone
need not explain a skip. Nearby source energy can raise RMS, and the area is skipped,
so a quiet or faulty trace inside also gets no noisy verdict.
SNR compares the summed window powers around picks with confidence at least 0.5.
A record with no eligible window, or with zero noise power after the mean is removed,
is listed after the five worst with that reason, and its SNR is not a number. See the
[survey QC](../docs/guide/survey-qc.md) and [first-break and SNR](../docs/guide/qc.md)
guides for the methods.

# Stack a 2D land line

linestack takes one correlated land SEG-Y of shot records with a common zero-start
sample axis, its S (source), R (receiver) and X (record/channel relation) files in
metres, and your velocities. It writes one zero-offset trace per midpoint bin, a
grayscale PNG of that section and a PNG of the semblance at three places on the line.
The [field-stack guide](../docs/guide/field-stack.md) explains the steps and links to
the public Line 001 result.

Prepare a fresh checkout using the [development guide](../docs/guide/development.md).
Run from the checkout root on Linux:

```sh
nim c -d:release --path:src --out:bin/linestack examples/linestack.nim
./bin/linestack survey/line.sgy survey/line.sps survey/line.rps survey/line.xps survey/stack 2200m/s
```

On Windows in PowerShell:

```powershell
nim c -d:release --path:src --out:bin/linestack.exe examples/linestack.nim
.\bin\linestack.exe survey\line.sgy survey\line.sps survey\line.rps survey\line.xps survey\stack 2200m/s
```

Use an output prefix in an existing directory. The run adds `.sgy`, `.png` and
`-velocity.png` to it. Shots are processed in the order of their field record
numbers, whatever their order in the file.

## The velocities are yours

The sixth argument is required. Start with one velocity and its unit, as above; a
number without `m/s` is refused. The program prints the velocities it used in the
form of a velocity file, so the first run prints

```csv
cdp,tMs,vrms
1,0,2200
```

with more digits. For a better section, save such a file, edit it, and give its path in
place of the number. Each line is a CDP number as the program prints them, a two-way
time in ms and an RMS velocity in m/s. Times increase within a CDP. With several CDPs
the program interpolates along the line.

To find velocities, look at `survey/stack-velocity.png`. At the fullest bin of each
third of the line the program takes every live trace of that bin and of two bins each
side, muted, gained and moved to the datum as for the stack, and draws their semblance:
trial velocity across, 1,200 to 4,200 m/s, and two-way time down over the whole record.
Darker is a larger semblance, and hatching marks times where fewer than 8 traces have
samples, the library's default for a value that can be judged. Under the line
"Largest semblance per 200 ms: where to look, not picks." the report gives, for each
place, the trial velocity with the largest value in each 200 ms and that value. Noise
has a largest value too, and a strong one can be ground roll or a multiple. The program
takes none of these numbers into the stack: read the picture, decide, and type.

## What the report says about the line

The bins lie on the least-squares straight line through the midpoints of all live
traces, with CDP 1 at the end nearest the first trace of the lowest field record. The
report gives the median and the largest distance of a midpoint from that line, in
metres and in bins. The stack mixes the ground over that width, so judge from these
two numbers whether one straight line suits your survey. The program stops for a
distance only when you give a limit: with `--off-line=<m>` a largest distance above
that many metres prints both numbers and exits 3. The CDP X and Y written to the
SEG-Y are the mean midpoint of the traces stacked into each bin.

Read the report also for the bin size, the input and edit counts, and the
source-point differences, which compare the SEG-Y numbers with the SPS numbers.
Verify the assignments against the observer's records if the numbering is unexpected.

## Options

- `--datum=<m>` and `--replacement=<m/s>` set the elevation statics. Without them the
  program uses the median, over the live traces, of the mean of source and receiver
  elevation, and 2,000 m/s, and prints each as an assumption.
- `--off-line=<m>` is the limit described above.
- `--no-statics` and `--no-gain` disable that step, to compare the output with it.

Use another output prefix to preserve an earlier result. The top mute follows the
first breaks: one pick for each trace, a line fitted through the shot's picks, and a
second pick within 60 ms of that line. A trace without a usable pick is left
without a top mute and counted. The program exits 3 for another kind of input, 2 for
bad usage, and 1 for read or processing errors. A SEG-Y header that says feet, when
the SPS files do not, is refused. The section's PNG averages the samples that fall in
each pixel. Each PNG is replaced only after the whole file is written.
