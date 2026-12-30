## Weathering statics (statics/weathering) against closed forms worked by hand, for
## v1 = 800, v2 = 2400 m/s and 20 m of weathering:
## - delay = 20·√(1/800² − 1/2400²)·1000 = 20·√8/2400·1000 = 23.5702 ms;
## - vReplacement = 2400: static = −(20/800 − 20/2400) s = −25 + 8.3333 = −16.6667 ms;
## - vReplacement = 2000: static = −(20/800 − 20/2000) s = −25 + 10 = −15 ms;
## - a source 10 m deep: delay 11.7851 ms, uphole 10/800 = 12.5 ms, predicted
##   difference 12.5·√8/3 = 11.7851 ms; static −12.5 + 4.1667 = −8.3333 ms at
##   vReplacement = 2400 and −12.5 + 5 = −7.5 ms at vReplacement = 2000.
##
## - a delay of −0.2 ms: static +0.2·√(1600/3200) = 0.141421 ms at vReplacement = 2400, and
##   0.2·0.6·3/√8 = 0.127279 ms at vReplacement = 2000.
##
## Seen fail: each condition of the three functions removed alone, and `finiteOrNaN`
## taken from each of them alone, failed the block `cannot_judge`; the module's `export`
## removed, this file no longer compiles (`datumStatics` is undeclared); delays held to 0
## and above, as depths are, failed `negative_delay`; the term `- depth` removed from
## `stationStaticMs` failed `source_in_a_hole`; `v1 / vReplacement` replaced by `v1 / v2`
## failed `replacement_velocity`, and `base_changes_level` too.
## Allowing negative amounts failed `cannot_judge` on the negative depth.

import std/[assertions, math]
# The datum comes from the module under test, as for a caller who imports it alone.
import processSEG except DatumStatics, datumStatics, datumZ, vReplacement
import processSEG/statics/weathering
import utils/synth

const
  V1 = 800.0
  V2 = 2400.0
  Full = 20 * sqrt(8.0) / 2400 * 1000 # delay of 20 m
  Half = Full / 2                     # delay of 10 m
  Uphole = 12.5                       # 10 m at 800 m/s

func near(a, b: float64): bool = abs(a - b) <= 1e-9

proc main*() =
  let
    d = datumStatics(datumZ = 100, vReplacement = 2000)
    atV2 = datumStatics(datumZ = 100, vReplacement = V2)
    slower = datumStatics(datumZ = 100, vReplacement = 500)

  block the_datum_of_the_module:
    doAssert d.datumZ == 100 and d.vReplacement == 2000
    # Its datum elevation is not used without a move to it.
    doAssert weatheringStaticMs(datumStatics(-7000, 2000), Full, V1, V2) ==
      weatheringStaticMs(d, Full, V1, V2)

  block delay_to_static:
    doAssert abs(Full - 23.5702) < 1e-4
    doAssert near(weatheringStaticMs(atV2, Full, V1, V2), -50.0 / 3)
    doAssert near(weatheringStaticMs(atV2, Full, V1, V2),
                  -Full * sqrt((V2 - V1) / (V2 + V1)))
    doAssert weatheringStaticMs(d, 0, V1, V2) == 0

  block replacement_velocity:
    doAssert near(weatheringStaticMs(d, Full, V1, V2), -15)
    doAssert near(weatheringStaticMs(d, Half, V1, V2), -7.5)
    # A replacement slower than the weathering delays instead: −25 + 40 ms.
    doAssert near(weatheringStaticMs(slower, Full, V1, V2), 15)

  block source_in_a_hole:
    doAssert near(weatheringStaticMs(atV2, Half, V1, V2), -25.0 / 3)
    # Below the weathering there is no delay: only the move to the datum is left.
    doAssert near(stationStaticMs(d, 0, V1, V2, 150, depth = 30), -10)

  block to_the_datum:
    # Receiver: −15 ms of weathering, then 50 m, 0 m and −20 m at 2000 m/s.
    doAssert near(stationStaticMs(d, Full, V1, V2, 150), -40)
    doAssert near(stationStaticMs(d, Full, V1, V2, 100), -15)
    doAssert near(stationStaticMs(d, Full, V1, V2, 80), -5)
    # Source 10 m deep: −7.5 ms, then from 140 m, 100 m and 90 m.
    doAssert near(stationStaticMs(d, Half, V1, V2, 150, depth = 10), -27.5)
    doAssert near(stationStaticMs(d, Half, V1, V2, 110, depth = 10), -7.5)
    doAssert near(stationStaticMs(d, Half, V1, V2, 100, depth = 10), -2.5)
    # A depth of 0 is the surface.
    doAssert stationStaticMs(d, Full, V1, V2, 150, depth = 0) ==
      stationStaticMs(d, Full, V1, V2, 150)

  block base_changes_level:
    # Vertical times from a flat reflector at 0 m up through the refractor and the
    # weathering to a surface at 150 m, for a base at 130 m and one 10 m lower.
    func eventMs(d: DatumStatics; base: float64): float64 =
      let z = 150 - base
      result = (base / V2 + z / V1) * 1000 +
        stationStaticMs(d, z / 20 * Full, V1, V2, 150)
    # 10·(1/2000 − 1/2400)·1000 = 10/12 ms later, and nothing at v2.
    doAssert near(eventMs(d, 120) - eventMs(d, 130), 10.0 / 12)
    doAssert near(eventMs(atV2, 120) - eventMs(atV2, 130), 0)

  block no_delay_is_the_elevation_static:
    let slow = datumStatics(datumZ = 100, vReplacement = 1800)
    var k = initTraceKeys()
    for z in [37.3, 100.0, 512.7]:
      k.srcZ = z
      k.rcvZ = z + 11.1
      doAssert stationStaticMs(slow, 0, V1, V2, k.srcZ) +
        stationStaticMs(slow, 0, V1, V2, k.rcvZ) == slow.staticMs(k)

  block feet:
    const ft = 1 / 0.3048
    let dFt = datumStatics(100 * ft, 2000 * ft)
    doAssert near(weatheringStaticMs(dFt, Full, V1 * ft, V2 * ft), -15)
    doAssert near(stationStaticMs(dFt, Half, V1 * ft,
                                  V2 * ft, 150 * ft, depth = 10 * ft), -27.5)
    doAssert near(upholeCheckMs(Half, Full, Uphole, V1 * ft, V2 * ft), 0)

  block uphole_check:
    doAssert abs(Uphole * sqrt(1 - (V1 / V2) ^ 2) - 11.79) < 0.005
    doAssert near(upholeCheckMs(Half, Full, Uphole, V1, V2), 0)
    doAssert near(upholeCheckMs(Half, Full + 2, Uphole, V1, V2), 2)
    doAssert near(upholeCheckMs(Half + 2, Full, Uphole, V1, V2), -2)
    # A source on the surface: equal delays and no uphole time.
    doAssert upholeCheckMs(Full, Full, 0, V1, V2) == 0
    # A hole 10 m into the refractor: 20/800 + 10/2400 s up it.
    doAssert upholeCheckMs(0, Full, 25 + 25.0 / 6, V1, V2) < 0

  block negative_delay:
    doAssert near(weatheringStaticMs(atV2, -0.2, V1, V2), 0.2 * sqrt(0.5))
    doAssert near(weatheringStaticMs(d, -0.2, V1, V2), 0.36 / sqrt(8.0))
    doAssert near(stationStaticMs(d, -0.2, V1, V2, 80), 0.36 / sqrt(8.0) + 10)
    doAssert near(upholeCheckMs(-0.2, Half - 0.2, Uphole, V1, V2), 0)
    doAssert upholeCheckMs(-0.2, -0.2, 0, V1, V2) == 0

  block constant_between_sources_and_receivers:
    func source(c: float64): float64 =
      stationStaticMs(d, Half + c, V1, V2, 150, depth = 10)
    func receiver(c: float64): float64 =
      stationStaticMs(d, Full - c, V1, V2, 80)
    for c in [0.7, -3.0, 40.0]: # 40 makes the receiver's delay negative
      doAssert near(source(c) + receiver(c), source(0) + receiver(0)), $c
      doAssert abs(source(c) - source(0)) > 0.1, $c
      doAssert near(upholeCheckMs(Half + c, Full - c, Uphole, V1, V2), -2 * c), $c

  block cannot_judge:
    const notDelays = [Inf, -Inf, NaN]
    const notAmounts = [-1.0, Inf, NaN]
    const notVelocities = [0.0, -800.0, Inf, NaN]
    for x in notDelays:
      doAssert weatheringStaticMs(d, x, V1, V2).isNaN, $x
      doAssert stationStaticMs(d, x, V1, V2, 150).isNaN, $x
      doAssert upholeCheckMs(x, Full, Uphole, V1, V2).isNaN, $x
      doAssert upholeCheckMs(Half, x, Uphole, V1, V2).isNaN, $x
    for x in notAmounts:
      doAssert stationStaticMs(d, Full, V1, V2, 150, depth = x).isNaN, "depth " & $x
      doAssert upholeCheckMs(Half, Full, x, V1, V2).isNaN, "uphole " & $x
    for v in notVelocities:
      doAssert weatheringStaticMs(d, Full, v, V2).isNaN, $v
      doAssert weatheringStaticMs(d, Full, V1, v).isNaN, $v
      doAssert upholeCheckMs(Half, Full, Uphole, v, V2).isNaN, $v
      doAssert upholeCheckMs(Half, Full, Uphole, V1, v).isNaN, $v
    # Weathering as fast as the refractor, or faster.
    for v1 in [V2, 3000.0]:
      doAssert weatheringStaticMs(d, Full, v1, V2).isNaN, $v1
      doAssert upholeCheckMs(Half, Full, Uphole, v1, V2).isNaN, $v1
    for z in [Inf, -Inf, NaN]:
      doAssert stationStaticMs(d, Full, V1, V2, z).isNaN, $z
    # Finite absurd values whose result is not finite.
    let crawl = datumStatics(datumZ = 100, vReplacement = 1e-320)
    doAssert weatheringStaticMs(crawl, Full, V1, V2).isNaN
    doAssert stationStaticMs(crawl, Full, V1, V2, 150).isNaN
    doAssert stationStaticMs(d, Full, V1, V2, 1e308).isNaN
    doAssert stationStaticMs(d, Full, V1, V2, -1e308).isNaN
    doAssert upholeCheckMs(-1e308, 1e308, Uphole, V1, V2).isNaN
    # Not from datumStatics: a replacement velocity of 0.
    doAssert weatheringStaticMs(DatumStatics(), Full, V1, V2).isNaN
    for z in [-150.0, 0, 150]:
      doAssert stationStaticMs(DatumStatics(), Full, V1, V2, z).isNaN, $z

  block handed_on_as_ms:
    # A trace with a delay at both ends, and one whose receiver has none.
    let source = stationStaticMs(d, Half, V1, V2, 150, depth = 10)
    let receiver = stationStaticMs(d, Full, V1, V2, 80)
    let st = [source + receiver,
              source + stationStaticMs(d, NaN, V1, V2, 80)]
    doAssert near(st[0], -32.5) and st[1].isNaN
    var keys = newSeq[TraceKeys](2)
    for k in keys.mitems:
      k = initTraceKeys()
      k.t0Ms = 0
      k.intervalUs = 500
      k.status = tsLive
    let meta = initChunkMeta(rowsOf(keys, @[400, 400]), dtMs = 0.5)
    var samples = zeros[float32](2, 400)
    for r in 0 ..< 2: samples[r, 200] = 1
    samples.applyStatics(meta, st)
    doAssert samples[0, 200 - 65] == 1 # 32.5 ms earlier at 0.5 ms
    doAssert samples[1, 200] == 1 # a NaN static leaves its row alone

when isMainModule: main()
