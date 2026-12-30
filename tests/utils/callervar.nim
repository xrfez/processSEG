## A program with a top-level `var s` of its own that stacks a file: a name
## `bruteStack` must not pick up in place of its own. Here, not in a test
## file, because a test file holds no top-level `var` (tests/tonesuite.nim).

import parseSEG
import processSEG

var s: int

proc stackBesideOwnS*(f: SeismicFile, bins: Binning,
    velocity: VelocityFunction): StackResult[float32] =
  inc s
  bruteStack(f, float32, bins, velocity)
