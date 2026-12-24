## Fuzz target: the velocity file parsers (VELF, HANDVEL, CSV, auto-detect)
## on arbitrary text, then a field from the picks and its lookups. Bad text
## must raise `ValueError`; anything else is a finding.

import std/math
import processSEG
import fuzzutil

fuzzTarget:
  var text = newString(len)
  if len > 0: copyMem(addr text[0], data, len)
  for parse in [parseVelf, parseHandvel, parseVelocityCsv, parseVelocities]:
    try:
      let picks = parse(text)
      for p in picks:
        # A pick has one finite place, by CDP, inline and crossline or map
        # position, and plausible velocities.
        let cdp = not p.cdp.isNaN
        let grid = not (p.inline.isNaN and p.crossline.isNaN)
        let map = not (p.x.isNaN and p.y.isNaN)
        doAssert ord(cdp) + ord(grid) + ord(map) == 1
        let place = if cdp: @[p.cdp] elif grid: @[p.inline, p.crossline] else: @[p.x, p.y]
        for v in place: doAssert v.classify notin {fcNan, fcInf, fcNegInf}
        for k in p.velocity.knots:
          doAssert not k.tMs.isNaN and k.vrms >= MinPickVelocity
        discard p.velocity.vrmsAt(1000)
        discard p.velocity.vintAt(1000)
      let field = initVelocityField(picks, dtMs = 4, tMaxMs = 2000)
      if field.kind == fk2D:
        var v = newSeq[float64](50)
        field.vrmsInto(field.locations[0] + 0.5, 0, 4, v)
    except ValueError:
      discard
