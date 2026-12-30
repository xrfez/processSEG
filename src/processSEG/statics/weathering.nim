## Weathering statics of one station: from its first-break delay (time term) to
## the static that takes the slow surface layer out, and the check of that delay
## against a logged uphole time.
##
## A head wave meets the refractor at the critical angle ic (sin ic = v1/v2), so a layer of
## thickness z delays it by t = z·cos ic/v1 = z·√(1/v1² − 1/v2²) at that end. A source h deep
## in the layer has z − h above the refractor: z = h + t/√(1/v1² − 1/v2²), and t/√(…) is left
## under it. Its uphole time h/v1 is the receiver's t less the source's, divided by cos ic.
##
## `v1` is the weathering velocity, `v2` the refractor's and `vReplacement` the
## replacement velocity, all in one length unit per second; elevations, datum and depth
## are in that unit, and times in ms. A static is the time **added** to every event of a
## trace (the sign of `statics/elevation`), so a slow layer gives a negative one.
##
## The formulas are exact for flat layers and were tried on synthetic numbers only. Where
## the base of the weathering changes level, that change times `1/vReplacement − 1/v2` is
## left in the event times at each end, added where the base is lower; with
## `vReplacement == v2` nothing is left.
##
## **Delays solved from first breaks** are known only up to a constant in each connected
## part of a survey: c can be added to every source delay and taken from every receiver
## delay. A trace's static, its source's plus its receiver's with the same `v1`, `v2`
## and `vReplacement`, does not depend on c; one station's static alone does.
##
## **Negative delays** are taken as they are: with that constant and picking noise a sound
## station can have one, and the formulas are linear in the delay.
##
## **NaN.** A NaN argument gives NaN, and so does a case that cannot be judged: `v1`
## not below `v2`, a velocity not positive and finite, an uphole time or depth that is
## negative or infinite, an infinite delay or elevation, or a `DatumStatics` that was
## not built with `datumStatics`. A result that is not finite, as finite absurd values
## can give, is NaN too.
##
## `DatumStatics`, `datumStatics`, `datumZ` and `vReplacement` of `statics/elevation` are
## exported, so this module can be imported alone.

import std/math
import elevation

export DatumStatics, datumStatics, datumZ, vReplacement

func finiteOrNaN(x: float64): float64 {.inline, raises: [].} =
  if abs(x) < Inf: x else: NaN

func isAmount(x: float64): bool {.inline, raises: [].} =
  x >= 0 # The result check handles infinity.

func isLayer(v1, v2: float64): bool {.inline, raises: [].} =
  v1 > 0 and v1 < v2 and v2 < Inf

func cosCritical(v1, v2: float64): float64 {.inline, raises: [].} =
  # Through v1/v2, so that no velocity is squared.
  let r = v1 / v2
  sqrt((1 - r) * (1 + r))

func weatheringStaticMs*(d: DatumStatics; termMs, v1, v2: float64): float64 {.raises: [].} =
  ## The static in ms that replaces the weathering left under a station by the same
  ## thickness at the replacement velocity of `d`: `termMs` is the station's delay. The
  ## datum elevation of `d` is not used. With `vReplacement == v2` it is
  ## `−termMs·√((v2 − v1)/(v2 + v1))`. The delay of a source in a hole comes only from
  ## the layer under it, so no depth is needed.
  ##
  ## It holds no move to a datum: see `stationStaticMs` for the two ways into a stack.
  if isLayer(v1, v2):
    finiteOrNaN(termMs * (v1 / d.vReplacement - 1) / cosCritical(v1, v2))
  else:
    NaN

func stationStaticMs*(d: DatumStatics; termMs, v1, v2, elevation: float64;
    depth = 0.0): float64 {.raises: [].} =
  ## `weatheringStaticMs`, plus the move of the station from its own level,
  ## `elevation - depth`, to the datum of `d` at its replacement velocity. `elevation`
  ## is the surface at the station and `depth` that of a source in a hole. An unknown
  ## depth is NaN and gives NaN: pass 0 for a source on the surface. With `termMs == 0`
  ## it is the datum static of `statics/elevation` for one station. A source below the
  ## weathering has a measured delay of 0, so its static is only the move from its own
  ## level to the datum.
  ##
  ## There are two ways into a stack (`bruteStackInto`). Do not mix them: the datum would
  ## be counted twice, and nothing reports it.
  ## - `stationStaticMs` for both ends, their sum in `TraceCorrection.staticMs`, and
  ##   `BruteStackOptions.statics` left at `none`: the sum holds the datum already. This
  ##   is the way for sources in holes.
  ## - `weatheringStaticMs` for both ends, their sum in `TraceCorrection.staticMs`, and
  ##   `BruteStackOptions.statics` set to the same `d`. This is right only for sources on
  ##   the surface, since the datum static of the stack does not know the depth of a hole.
  ##
  ## On samples the sum of `stationStaticMs` goes into `applyStatics` alone, without
  ## `staticsInto` or the datum form beside it.
  if isAmount(depth):
    finiteOrNaN(weatheringStaticMs(d, termMs, v1, v2) -
      (elevation - depth - d.datumZ) * 1000 / d.vReplacement)
  else:
    NaN

func upholeCheckMs*(sourceTermMs, receiverTermMs, upholeMs, v1,
    v2: float64): float64 {.raises: [].} =
  ## The delay of a receiver at a shot hole less that of the source in it, less what
  ## the logged uphole time predicts, `upholeMs·√(1 − v1²/v2²)`, in ms: 0 when the
  ## measured delays and the uphole time agree. It only measures; nothing is corrected.
  ##
  ## Delays solved from first breaks shift the value by the same amount for every hole
  ## of a connected part, so compare the holes with each other (one that stands out),
  ## not with 0.
  ##
  ## The prediction holds for a hole that ends inside the weathering. A deeper one
  ## also times some refractor rock, which lowers the value.
  if isLayer(v1, v2) and isAmount(upholeMs):
    finiteOrNaN(receiverTermMs - sourceTermMs - upholeMs * cosCritical(v1, v2))
  else:
    NaN
