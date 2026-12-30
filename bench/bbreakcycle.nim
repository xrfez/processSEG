## Steady-state cycle agreement, wave steps and jump ranking on a receiver line.
## Build with `nim c -d:danger -d:benchFlags=-d:danger bench/bbreakcycle.nim`.

import processSEG
import processSEG/qc/breakstep
import ../tests/utils/synth
import ./benchutil

const
  Cols = 1501
  Dt = 2.0

proc measure[T: SampleType](rows: static int) =
  var samples = zeros[T](rows, Cols)
  let b = rowBlock(samples)
  var keys: array[rows, TraceKeys]
  var counts, order: array[rows, int]
  var picks: array[rows, FirstBreakPick]
  var model: array[rows, float64]
  var mask: array[rows, bool]
  for r in 0..<rows:
    let onset = 200.0 + float64(r mod 1000) * Dt
    let time = onset + (if r mod 20 < 4: 18.0 else: 0.0)
    b.row(r).addOnset(Dt, onset, 27)
    keys[r] = stationKeys(0, 100 + 20 * r.float64, 0, 0, Dt)
    counts[r] = Cols
    order[r] = r
    picks[r] = FirstBreakPick(timeMs: time, col: int(time / Dt), confidence: 0.9)
    model[r] = onset
    mask[r] = true
  let meta = initChunkMeta(rowsOf(keys, counts), Dt)
  let shape = " " & $T & " " & $rows & "x" & $Cols
  var cycles: CycleCheck
  var steps: seq[WaveStep]
  var jumps: seq[StepJump]
  let cycleRun = bench("checkCycles" & shape, 0):
    checkCycles(b, meta, picks, model, order, mask, CycleParams(), cycles)
  cycleRun.report()
  let waveRun = bench("waveSteps" & shape, 0):
    waveSteps(b, meta, model, order, mask, WaveStepParams(), steps)
  waveRun.report()
  let jumpRun = bench("stepJumps" & shape, 0):
    stepJumps(picks, model, steps, dst = jumps)
  jumpRun.report()

when isMainModule:
  printHeader("Cycle agreement, wave steps and pick jumps on a receiver line")
  measure[float32](282)
  measure[float64](282)
  measure[float32](4000)
  measure[float64](4000)
