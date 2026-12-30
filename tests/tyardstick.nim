## Compares five operations on synthetic records with committed reference answers.
##
## Fail-first in isolated source copies: FFT upper edge of the low ramp +1%,
## Butterworth low-cut order +1, deconvolution application lag +1 sample,
## pilot-correlation scale +1%, and requested AGC window +1%.

import std/[assertions, json, math]
import parseSEG, processSEG

const answers = staticRead("yardstick/answers.json")

proc samples[T: SampleType](node: JsonNode): seq[T] =
  result = newSeq[T](node.len)
  for i in 0..<result.len:
    result[i] = T(node[i].getFloat)

proc compare[T: SampleType](name: string; dtMs: float64; actual: openArray[T];
    expected: seq[float64]; tolerance: float64; margin = 0) =
  doAssert actual.len == expected.len and actual.len > 2 * margin, name & " comparison shape"
  var peak, difference = 0.0
  var worst = margin
  for i in margin ..< actual.len - margin:
    peak = max(peak, abs(expected[i]))
    let error = abs(float64(actual[i]) - expected[i])
    doAssert not error.isNaN, name & " nonfinite sample " & $i
    if error > difference:
      difference = error
      worst = i
  let label = name & " " & $T & " " & $dtMs & " ms"
  let relative = difference / peak
  echo label, " difference/peak ", relative, " at ", worst
  doAssert relative <= tolerance,
    label & " sample " & $worst & " difference/peak " & $relative & " exceeds " & $tolerance

proc check[T: SampleType](fixture: JsonNode) =
  let
    dtMs = fixture["dtMs"].getFloat
    trace = fixture["trace"]
    n = trace.len
  var ws = initWorkspace()

  block fft:
    let f = samples[float64](fixture["corners"])
    let plan = initFilterPlan(T, bandPass(Corners(f1: f[0], f2: f[1], f3: f[2], f4: f[3])), dtMs, n)
    var data = samples[T](trace)
    ws.reserve(plan.workspaceSize)
    plan.applyFilter(data, ws)
    # Compare beyond the FFT filter's documented impulse length.
    let margin = plan.requiredMargin
    compare("FFT band-pass", dtMs, data, samples[float64](fixture["fft"]), 1e-5, margin)

  block butterworth:
    let spec = butterBandPass(fixture["lowHz"].getFloat, fixture["highHz"].getFloat, 24, 36)
    let plan = initIirPlan(T, spec, dtMs, n)
    var data = samples[T](trace)
    ws.reserve(plan.workspaceSize)
    plan.applyFilter(data, ws)
    # SciPy uses odd reflection. Skip both edges while the slowest pole can still ring.
    compare("Butterworth", dtMs, data, samples[float64](fixture["butter"]), 1e-5,
      max(plan.requiredMargin, fixture["butterMargin"].getInt))

  block decon:
    let spec = predictiveSpec(wpMinimum, fixture["gapMs"].getFloat, fixture["lengthMs"].getFloat,
      timeMute(0), prewhitenPercent = fixture["prewhitenPercent"].getFloat)
    let plan = initDeconPlan(T, spec, dtMs, n)
    var key = initTraceKeys()
    key.status = tsLive
    key.t0Ms = 0
    let meta = initChunkMeta(rowsOf([key], [n]), dtMs)
    var data = samples[T](trace)
    ws.reserve(plan.workspaceSize)
    plan.deconvolve(rowBlock(data, 1, n), meta, ws)
    # The causal reference uses zero history, so the comparison includes startup.
    compare("Predictive deconvolution", dtMs, data, samples[float64](fixture["decon"]), 1e-4)

  block correlate:
    let pilot = initPilot(samples[T](fixture["pilot"]), dtMs)
    let plan = initCorrelationPlan(T, pilot, dtMs, n)
    var data = newSeq[T](plan.outSamples)
    ws.reserve(plan.workspaceSize)
    plan.correlateInto(samples[T](trace), data, ws)
    # Compare every lag in the default listen time.
    compare("Pilot correlation", dtMs, data, samples[float64](fixture["correlate"]), 1e-5)

  block gain:
    let plan = initAgcPlan(fixture["windowMs"].getFloat, dtMs, n,
      target = fixture["target"].getFloat, epsilon = fixture["epsilon"].getFloat)
    var data = samples[T](trace)
    ws.reserve(plan.workspaceSize)
    plan.agc(data, ws)
    # The RMS window clips to live samples at both ends in both implementations.
    compare("RMS AGC", dtMs, data, samples[float64](fixture["agc"]), 1e-5)

proc main*() =
  for fixture in parseJson(answers):
    check[float32](fixture)
    check[float64](fixture)

when isMainModule: main()
