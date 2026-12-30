## Cycle agreement, wave steps, jump ranking and carrying a pick on a receiver line.
## Build with `nim c -d:danger -d:benchFlags=-d:danger bench/bbreakcycle.nim`.

import processSEG
import processSEG/qc/[breakcarry, breakstep]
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
  when rows != 201:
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

  when rows in [201, 4000]:
    const places = if rows == 201: 100 else: rows
    var given: array[rows, float64]
    for time in given.mitems: time = NaN
    given[rows div 2] = model[rows div 2] + 8
    var carried: seq[CarriedPick]
    var runs: seq[CarryRun]
    let carryRun = bench("carryPicks" & shape, 0):
      carryPicks(b, meta, given, model, order, mask, CarryParams(places: places), carried, runs)
    for pick in carried:
      doAssert pick.outcome in {coGiven, coCarried}
    carryRun.report()

when isMainModule:
  printHeader("Cycle agreement, wave steps, pick jumps and carried picks on a receiver line")
  measure[float32](201)
  measure[float64](201)
  measure[float32](282)
  measure[float64](282)
  measure[float32](4000)
  measure[float64](4000)
