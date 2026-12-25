## Weathering statics of one station: from its first-break delay (time term) to
## the static that takes the slow surface layer out, and the check of that delay
## against a logged uphole time.
##
## A head wave meets the refractor at the critical angle ic (sin ic = v1/v2), so a layer of
## thickness z delays it by t = z·cos ic/v1 = z·√(1/v1² − 1/v2²) at that end. A source h deep
## in the layer has z − h above the refractor: z = h + t/√(1/v1² − 1/v2²), and t/√(…) is left
## under it. Its uphole time h/v1 is the receiver's t less the source's, divided by cos ic.
##
## `v1` is the weathering velocity, `v2` the refractor's and `v0` the replacement
## velocity, all in one length unit per second; elevations, datum and depth are in
## that unit, and times in ms. A static is the time **added** to every event of a
## trace (the sign of `statics/elevation`), so a slow layer gives a negative one.
##
## The formulas are exact for flat layers and were tried on synthetic numbers only.
##
## **NaN.** A NaN argument gives NaN, and so does a case that cannot be judged: `v1`
## not below `v2`, a velocity not positive and finite, and a delay, uphole time or
## depth that is negative or infinite, or an infinite elevation or datum.

import std/math

func isAmount(x: float64): bool {.inline, raises: [].} =
  x >= 0 and x < Inf

func isLayer(v1, v2: float64): bool {.inline, raises: [].} =
  v1 > 0 and v1 < v2 and v2 < Inf

func isVelocity(v: float64): bool {.inline, raises: [].} =
  v > 0 and v < Inf

func cosCritical(v1, v2: float64): float64 {.inline, raises: [].} =
  # Through v1/v2, so that no velocity is squared.
  let r = v1 / v2
  sqrt((1 - r) * (1 + r))

func weatheringStaticMs*(termMs, v1, v2, v0: float64;
    depth = 0.0): float64 {.raises: [].} =
  ## The static in ms that replaces the weathering left under a station by the same
  ## thickness at `v0`: `termMs` is the station's delay. With `v0 == v2` it is
  ## `−termMs·√((v2 − v1)/(v2 + v1))`.
  ##
  ## `depth` is that of a source in a hole (0 on the surface). The delay of a buried
  ## source comes only from the layer under it, so `depth` is checked but does not
  ## change the value. A source below the weathering has a delay of 0.
  if isLayer(v1, v2) and isVelocity(v0) and isAmount(termMs) and isAmount(depth):
    termMs * (v1 / v0 - 1) / cosCritical(v1, v2)
  else:
    NaN

func stationStaticMs*(termMs, v1, v2, elevation, datumZ, v0: float64;
    depth = 0.0): float64 {.raises: [].} =
  ## `weatheringStaticMs` plus the move of the station from its own level,
  ## `elevation - depth`, to the datum `datumZ` at `v0`. `elevation` is the surface
  ## at the station. With `termMs == 0` it is the datum static of
  ## `statics/elevation` for one station.
  if abs(elevation) < Inf and abs(datumZ) < Inf:
    weatheringStaticMs(termMs, v1, v2, v0, depth) -
      (elevation - depth - datumZ) * 1000 / v0
  else:
    NaN

func upholeCheckMs*(sourceTermMs, receiverTermMs, upholeMs, v1,
    v2: float64): float64 {.raises: [].} =
  ## The delay of a receiver at a shot hole less that of the source in it, less what
  ## the logged uphole time predicts, `upholeMs·√(1 − v1²/v2²)`, in ms: 0 when the
  ## delays and the uphole time agree. It only measures; nothing is corrected.
  ##
  ## The prediction holds for a hole that ends inside the weathering. A deeper one
  ## also times some refractor rock, and gives a negative value.
  if isLayer(v1, v2) and isAmount(sourceTermMs) and isAmount(receiverTermMs) and
      isAmount(upholeMs):
    receiverTermMs - sourceTermMs - upholeMs * cosCritical(v1, v2)
  else:
    NaN
