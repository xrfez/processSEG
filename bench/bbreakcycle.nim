## Steady-state cycle agreement on a synthetic 400-trace receiver line.
## Build with `nim c -d:release -d:benchFlags=-d:release bench/bbreakcycle.nim`.
##
## Ryzen 9 3950X (32 threads), Linux x86-64-v3, Nim 2.4.4, GCC 12.2.0.
## 15 timed batches per width. Load averages were 54.39, 59.86 and 59.51.
## Float32 median 6.04 ms, minimum 5.88 ms.
## Float64 median 4.50 ms, minimum 4.43 ms.

import processSEG
import ../tests/utils/synth
import ./benchutil

const
  Rows = 400
  Cols = 1000
  Dt = 2.0

proc measure[T: SampleType]() =
  var samples = zeros[T](Rows, Cols)
  let b = rowBlock(samples)
  var keys: array[Rows, TraceKeys]
  var counts, order: array[Rows, int]
  var picks: array[Rows, FirstBreakPick]
  var model: array[Rows, float64]
  var mask: array[Rows, bool]
  for r in 0..<Rows:
    let onset = 200.0 + r.float64 * Dt
    let time = onset + (if r mod 20 < 4: 18.0 else: 0.0)
    b.row(r).addOnset(Dt, onset, 27)
    keys[r] = stationKeys(0, 100 + 20 * r.float64, 0, 0, Dt)
    counts[r] = Cols
    order[r] = r
    picks[r] = FirstBreakPick(timeMs: time, col: int(time / Dt), confidence: 0.9)
    model[r] = onset
    mask[r] = true
  let meta = initChunkMeta(rowsOf(keys, counts), Dt)
  var dst: CycleCheck
  let run = bench("checkCycles " & $T & " 400x1000", 0):
    checkCycles(b, meta, picks, model, order, mask, CycleParams(), dst)
  run.report()

when isMainModule:
  printHeader("Cycle agreement on a receiver line")
  measure[float32]()
  measure[float64]()
