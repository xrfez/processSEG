## The Hilbert transform and envelope: H[cos] = sin and
## H[sin] = −cos on and between bins (Bedrosian: a smooth envelope slower
## than the carrier passes through), the envelope of an amplitude-modulated
## sinusoid and of a tapered sweep, float32 and float64, short inputs, NaN,
## refusals and no allocation.
##
## Fail-first: `analytic_sinusoid` failed while the central difference was
## scaled as one sample instead of two, so the frequency read about twice
## the carrier (19.8 Hz).
## `gated_sweep` failed with the original two-step estimator on the noisy tail.
## It also failed with either window boundary check, either gate, or the
## windowed dispatch removed. `frequency_short_window` failed without the
## positive-weight check. Removing the agreement test admitted noisy tail readings.
## 'frequency_step_storage' failed when the steps overlapped the float32 Hilbert output.
## 'frequency_options' failed to compile with the unitless field. Removing each
## option check admitted its bad inputs. 'frequency_window_off' stopped with an
## AssertionDefect while an agreement set with the window turned off was refused.
## 'frequency_floor_off' stopped with an AssertionDefect while the default call
## refused a floor of -Inf, NaN or above 0 dB. 'frequency_exact_agreement'
## read NaN for a single step and a float32 tone at minAgreement = 1.0.

import std/[assertions, math]
import processSEG
import utils/allocs

proc main*() =
  const dt = 0.002 # s

  proc gauss(j, n: int): float64 =
    ## A smooth envelope, exp(−36) at both ends of `n` samples: its
    ## spectrum is far below any carrier tested, so H passes it through.
    let u = (float64(j) - float64(n - 1) / 2) / (float64(n) / 12)
    exp(-u * u)

  proc worstOver[T](a: openArray[T], b: openArray[float64]): float64 =
    for j in 0 ..< a.len: result = max(result, abs(float64(a[j]) - b[j]))

  block cos_to_sin:
    # A Gaussian-tapered cosine at frequencies on a bin of the FFT and between
    # bins: H is the same envelope times the sine, to rounding.
    let n = 3001
    let hp = initHilbertPlan(float64, n)
    doAssert hp.samples == n and hp.nfft >= 2 * n
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    for f in [1000 / (float64(hp.nfft) * 2) * 70, 37.3, 61.0, 123.45]: # Hz; the first on a bin
      var x, wantH, wantNeg = newSeq[float64](n)
      var xs = newSeq[float64](n)
      for j in 0 ..< n:
        let g = gauss(j, n)
        let p = 2 * PI * f * float64(j) * dt + 0.3
        x[j] = g * cos(p)
        xs[j] = g * sin(p)
        wantH[j] = g * sin(p)
        wantNeg[j] = -g * cos(p)
      var h = newSeq[float64](n)
      hp.hilbertInto(x, h, ws)
      doAssert worstOver(h, wantH) < 1e-12, $f & ": " & $worstOver(h, wantH)
      hp.hilbertInto(xs, h, ws)
      doAssert worstOver(h, wantNeg) < 1e-12, $f & ": " & $worstOver(h, wantNeg)
      var env = newSeq[float64](n)
      hp.envelopeInto(x, env, ws)
      var g = newSeq[float64](n)
      for j in 0 ..< n: g[j] = gauss(j, n)
      doAssert worstOver(env, g) < 1e-12, $f & ": " & $worstOver(env, g)

  block float32_form:
    let n = 2000
    let hp = initHilbertPlan(float32, n)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var x = newSeq[float32](n)
    var want = newSeq[float64](n)
    for j in 0 ..< n:
      let g = gauss(j, n)
      x[j] = float32(g * cos(2 * PI * 41.7 * float64(j) * dt))
      want[j] = g * sin(2 * PI * 41.7 * float64(j) * dt)
    var h = newSeq[float32](n)
    hp.hilbertInto(x, h, ws)
    doAssert worstOver(h, want) < 2e-5, $worstOver(h, want)
    var env = newSeq[float32](n)
    var g = newSeq[float64](n)
    for j in 0 ..< n: g[j] = gauss(j, n)
    hp.envelopeInto(x, env, ws)
    doAssert worstOver(env, g) < 2e-5, $worstOver(env, g)

  block amplitude_modulation:
    # (1 + 0.5·cos Ωt)·cos ωt with Ω < ω: the envelope is the modulation.
    let n = 4001
    let hp = initHilbertPlan(float64, n)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var x, want = newSeq[float64](n)
    for j in 0 ..< n:
      let t = float64(j) * dt
      let a = gauss(j, n) * (1 + 0.5 * cos(2 * PI * 3 * t))
      x[j] = a * cos(2 * PI * 45 * t)
      want[j] = a
    var env = newSeq[float64](n)
    hp.envelopeInto(x, env, ws)
    doAssert worstOver(env, want) < 1e-10, $worstOver(env, want)

  block tapered_sweep_envelope:
    # A tapered sweep: inside, the envelope is the taper (to 1e-3, the sweep's
    # own spectral leakage near its start); its peak is 1.
    let spec = linearSweep(8, 80, 6000, 2, initSweepTaper(500, 500, tpCos2))
    let x = spec.sweepSamples(float64)
    let hp = initHilbertPlan(float64, x.len)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var env = newSeq[float64](x.len)
    hp.envelopeInto(x, env, ws)
    var worst = 0.0
    for j in 0 ..< x.len:
      let t = float64(j) * 2
      if t > 250 and t < 5750:
        let w = (if t < 500: taperWeight(tpCos2, t / 500) elif t > 5500:
          taperWeight(tpCos2, (6000 - t) / 500) else: 1.0)
        worst = max(worst, abs(env[j] - w))
    doAssert worst < 1e-3, $worst

  block short_inputs_and_nan:
    # A trace shorter than the plan: zeros after it. An empty one: nothing.
    let hp = initHilbertPlan(float64, 1000)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    let n = 600
    var x, want = newSeq[float64](n)
    for j in 0 ..< n:
      x[j] = gauss(j, n) * cos(2 * PI * 50 * float64(j) * dt)
      want[j] = gauss(j, n) * sin(2 * PI * 50 * float64(j) * dt)
    var h = newSeq[float64](n)
    hp.hilbertInto(x, h, ws)
    doAssert worstOver(h, want) < 1e-12
    var none: seq[float64]
    hp.hilbertInto(none, none, ws)
    hp.envelopeInto(none, none, ws)
    x[10] = NaN
    hp.hilbertInto(x, h, ws)
    doAssert h[0].isNaN and h[^1].isNaN

  block refusals_and_defects:
    doAssertRaises(ValueError): discard initHilbertPlan(float64, 0)
    doAssertRaises(ValueError): discard initHilbertPlan(float64, 100, nfft = 150)
    doAssertRaises(ValueError): discard initHilbertPlan(float64, 100, nfft = 202) # 2·101
    doAssert initHilbertPlan(float64, 100, nfft = 240).nfft == 240
    let hp = initHilbertPlan(float64, 10)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var x = newSeq[float64](11)
    var h = newSeq[float64](11)
    doAssertRaises(AssertionDefect): hp.hilbertInto(x, h, ws) # longer than the plan
    var y = newSeq[float64](10)
    doAssertRaises(AssertionDefect): hp.envelopeInto(y, h, ws) # output length
    var small = initWorkspace()
    doAssertRaises(AssertionDefect): hp.hilbertInto(y, y, small)

  block no_allocation:
    let hp = initHilbertPlan(float32, 4000)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var x, h = newSeq[float32](4000)
    for j in 0 ..< x.len: x[j] = float32(sin(float64(j) * 0.3))
    hp.hilbertInto(x, h, ws)
    let n = allocsIn:
      hp.hilbertInto(x, h, ws)
      hp.envelopeInto(x, h, ws)
    doAssert n == 0, $n & " allocations"

  block analytic_sinusoid:
    # A sinusoid on a bin, Gaussian-tapered so the ends are quiet: envelope,
    # phase and instantaneous frequency from one Hilbert. The middle of an
    # untapered sinusoid still reads the carrier frequency.
    let n = 2001
    let dtMs = 2.0
    let hp = initHilbertPlan(float64, n)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    let f = 1000 / (float64(hp.nfft) * dtMs) * 80 # on a bin, Hz
    var x = newSeq[float64](n)
    for j in 0 ..< n:
      x[j] = gauss(j, n) * cos(2 * PI * f * float64(j) * dtMs / 1000)
    var env, phase, hz = newSeq[float64](n)
    let alloc = allocsIn:
      hp.analyticInto(x, dtMs, env, phase, hz, ws)
    doAssert alloc == 0, $alloc & " allocations"
    doAssert hz[0].isNaN and hz[^1].isNaN
    doAssert hz[10].isNaN, "a tail 60 dB down is not a frequency"
    for j in n div 3 ..< 2 * n div 3:
      doAssert abs(env[j] - gauss(j, n)) < 1e-9, $j
      doAssert abs(hz[j] - f) < 1e-4, $j & " " & $hz[j]
      let p = 2 * PI * f * float64(j) * dtMs / 1000
      var want = arctan2(sin(p), cos(p)) * 180 / PI
      if want <= -180: want += 360
      var got = phase[j]
      if got <= -180: got += 360
      doAssert abs(got - want) < 1e-6, $j & " " & $got & " " & $want
    var bare = newSeq[float64](n)
    for j in 0 ..< n: bare[j] = cos(2 * PI * f * float64(j) * dtMs / 1000)
    hp.analyticInto(bare, dtMs, env, phase, hz, ws)
    var worstF = 0.0
    for j in n div 3 ..< 2 * n div 3: worstF = max(worstF, abs(hz[j] - f))
    doAssert worstF < 0.01, $worstF
    for j in 0 ..< n: bare[j] = 0
    hp.analyticInto(bare, dtMs, env, phase, hz, ws)
    doAssert phase[n div 2].isNaN and hz[n div 2].isNaN and env[n div 2] == 0

  block instantaneous_frequency_to_nyquist:
    # Fail-first: the phase over two samples was wrapped to ±π, so a tone
    # above a quarter of the sampling rate read as its frequency minus fs/2.
    let n = 2001
    let dtMs = 4.0
    let fs = 1000 / dtMs
    var ws = initWorkspace()
    let hp = initHilbertPlan(float64, n)
    ws.reserve(hp.workspaceSize)
    var env, phase, hz = newSeq[float64](n)
    for frac in [0.1, 0.24, 0.26, 0.4, 0.49]:
      let f = frac * fs
      var x = newSeq[float64](n)
      for j in 0 ..< n: x[j] = cos(2 * PI * f * float64(j) * dtMs / 1000 + 0.4)
      hp.analyticInto(x, dtMs, env, phase, hz, ws)
      for j in n div 4 ..< 3 * n div 4:
        doAssert abs(hz[j] - f) < 0.005 * f, $frac & " " & $j & " " & $hz[j]
    block float32_tone:
      let hp32 = initHilbertPlan(float32, n)
      var ws32 = initWorkspace()
      ws32.reserve(hp32.workspaceSize)
      let f = 0.4 * fs
      var x = newSeq[float32](n)
      for j in 0 ..< n: x[j] = float32(cos(2 * PI * f * float64(j) * dtMs / 1000))
      hp32.analyticInto(x, dtMs, env, phase, hz, ws32)
      for j in n div 4 ..< 3 * n div 4:
        doAssert abs(hz[j] - f) < 0.005 * f, $j & " " & $hz[j]
    block sweep:
      # 10 -> 100 Hz in 4 s, Gaussian-tapered ends: f(t) = 10 + 22.5·t.
      let t1 = 4.0
      var x = newSeq[float64](n)
      for j in 0 ..< n:
        let t = float64(j) * dtMs / 1000
        x[j] = 0.0
        if t <= t1:
          let tp = 2 * PI * (10 * t + 22.5 * t * t / 2)
          x[j] = sin(tp) * (0.5 - 0.5 * cos(2 * PI * min(min(t, t1 - t), 0.4) / 0.8))
      hp.analyticInto(x, dtMs, env, phase, hz, ws)
      var checked = 0
      for j in 0 ..< n:
        let t = float64(j) * dtMs / 1000
        if t > 0.3 and t < t1 - 0.3:
          doAssert abs(hz[j] - (10 + 22.5 * t)) < 1.0, $t & " " & $hz[j]
          inc checked
      doAssert checked > 800
    block zero_input:
      let x = newSeq[float64](n)
      hp.analyticInto(x, dtMs, env, phase, hz, ws)
      for j in 0 ..< n: doAssert hz[j].isNaN and env[j] == 0

  block frequency_near_nyquist_with_noise:
    # Fail-first: the plain mean of two steps on opposite sides of the wrap
    # read about 0 Hz for most samples of a 0.49 fs tone with noise.
    let n = 2001
    let dtMs = 4.0
    let fs = 1000 / dtMs
    var ws = initWorkspace()
    let hp = initHilbertPlan(float64, n)
    ws.reserve(hp.workspaceSize)
    var env, phase, hz = newSeq[float64](n)
    var seed = 12345'u32
    proc rnd(): float64 =
      seed = seed * 1664525'u32 + 1013904223'u32
      float64(seed shr 8) / float64(1'u32 shl 24) - 0.5
    var x = newSeq[float64](n)
    for j in 0 ..< n:
      x[j] = gauss(j, n) * cos(2 * PI * 0.49 * fs * float64(j) * dtMs / 1000) +
        0.05 * gauss(j, n) * rnd()
    hp.analyticInto(x, dtMs, env, phase, hz, ws)
    var seen = 0
    for j in n div 3 ..< 2 * n div 3:
      doAssert hz[j] > fs / 4, $j & " " & $hz[j]
      inc seen
    doAssert seen > 600
    for frac in [0.25, 0.5]:
      for j in 0 ..< n:
        x[j] = gauss(j, n) * cos(2 * PI * frac * fs * float64(j) * dtMs / 1000)
      hp.analyticInto(x, dtMs, env, phase, hz, ws)
      if frac == 0.25:
        for j in n div 3 ..< 2 * n div 3: doAssert abs(hz[j] - fs / 4) < 0.005 * fs / 4
    # Exactly Nyquist: H is zero there, so the analytic signal is real and the
    # phase flips 0, 180: the step is +180 either way (reads +fs/2).
    for j in 0 ..< n: x[j] = (if j mod 2 == 0: 1.0 else: -1.0)
    hp.analyticInto(x, dtMs, env, phase, hz, ws)
    for j in n div 3 ..< 2 * n div 3: doAssert abs(hz[j] - fs / 2) < 0.01 * fs, $hz[j]
    # Two tones, 5 Hz at 1 and 10 Hz at 0.7: the phase runs backwards where
    # the beat is at its minimum (true frequency -6.7 Hz there). The reading
    # follows the exact value (a1²f1 + a2²f2 + a1a2(f1+f2)cos Δ) / |z|².
    for j in 0 ..< n:
      let t = float64(j) * dtMs / 1000
      x[j] = cos(2 * PI * 5 * t) + 0.7 * cos(2 * PI * 10 * t)
    hp.analyticInto(x, dtMs, env, phase, hz, ws)
    var lowest = 0.0
    for j in n div 3 ..< 2 * n div 3:
      let t = float64(j) * dtMs / 1000
      let d = 2 * PI * 5 * t
      let want = (5 + 0.49 * 10 + 0.7 * 15 * cos(d)) /
        (1 + 0.49 + 1.4 * cos(d))
      doAssert abs(hz[j] - want) < 1.0, $j & " " & $hz[j] & " " & $want
      lowest = min(lowest, hz[j])
    doAssert lowest < -5, $lowest

  block frequency_options:
    let hp = initHilbertPlan(float64, 1)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var env, phase, hz: array[0, float64]
    var accepted: seq[string] = @[]
    template reject(label: string, options: untyped) =
      try:
        hp.analyticInto([], 2, env, phase, hz, ws, options)
        accepted.add label
      except AssertionDefect:
        discard
    reject("width", FrequencyOptions(halfWidthSamples: -1))
    for floorDb in [NaN, Inf, 1.0]:
      reject("floor " & $floorDb, FrequencyOptions(floorDb: floorDb))
    for a in [NaN, -0.1, 1.1]:
      reject("agreement " & $a, FrequencyOptions(halfWidthSamples: 1, minAgreement: a))
    doAssert accepted.len == 0, "accepted " & $accepted
    doAssert FrequencyOptions(halfWidthSamples: 1).minAgreement == 0.95
    hp.analyticInto([], 2, env, phase, hz, ws, FrequencyOptions(floorDb: 0))
    for a in [0.0, 1.0]:
      hp.analyticInto([], 2, env, phase, hz, ws,
        FrequencyOptions(halfWidthSamples: 1, minAgreement: a))

  block frequency_floor_off:
    # floorDb = -Inf is no floor in both calls, and the default call takes
    # any floorDb without an exception, as in 0.17.0: NaN gates nothing and a
    # positive floor gates every sample.
    const n = 256
    let hp = initHilbertPlan(float64, n)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var x = newSeq[float64](n)
    for j in 0 ..< n:
      let u = (float64(j) - 64) / 12 # a burst over a tone 100 dB down
      x[j] = sin(2 * PI * 40 * 0.002 * float64(j)) * (exp(-0.5 * u * u) + 1e-5)
    var env, phase, hz, noFloor, floored = newSeq[float64](n)
    hp.analyticInto(x, 2, env, phase, floored, ws)
    hp.analyticInto(x, 2, env, phase, noFloor, ws, floorDb = -Inf)
    doAssert floored[200].isNaN and not noFloor[200].isNaN, "-Inf turns the floor off"
    hp.analyticInto(x, 2, env, phase, hz, ws, FrequencyOptions(floorDb: -Inf))
    for j in 0 ..< n:
      doAssert cast[uint64](hz[j]) == cast[uint64](noFloor[j]), "no floor bits at " & $j
    hp.analyticInto(x, 2, env, phase, hz, ws, floorDb = NaN)
    for j in 0 ..< n:
      doAssert cast[uint64](hz[j]) == cast[uint64](noFloor[j]), "NaN floor bits at " & $j
    for floorDb in [Inf, 1.0]:
      hp.analyticInto(x, 2, env, phase, hz, ws, floorDb)
      for f in hz: doAssert f.isNaN, "a floor above the peak gates every sample"
    hp.analyticInto(x, 2, env, phase, hz, ws,
      FrequencyOptions(halfWidthSamples: 4, floorDb: -Inf, minAgreement: 0))
    doAssert not hz[200].isNaN, "-Inf turns the window's floor off"

  block frequency_exact_agreement:
    # A single step agrees with itself, but rounding can put the computed
    # ratio just below 1.0 on some builds. Leave room for that rounding.
    const agreement = 1 - 1e-9
    let hp = initHilbertPlan(float64, 2)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var env, phase, hz: array[2, float64]
    let frequency = FrequencyOptions(halfWidthSamples: 16, floorDb: 0, minAgreement: agreement)
    for (x, want) in [([0.12433965750840059, 0.3489715942369833], 89.76034537915967),
        ([-0.20482761693849927, -0.6647523348869493], 93.21493401878267),
        ([-0.44549206020417076, -0.8289436271140134], 80.52062247170021),
        ([0.5638458397253658, -0.8601069202009981], 172.94273858530318),
        ([0.11608818811408472, 0.8386460494846197], 109.0064583800424)]:
      hp.analyticInto(x, 2, env, phase, hz, ws, frequency)
      doAssert abs(hz[1] - want) < 1e-10, $x & " read " & $hz[1]

    # These windows on a 62.5 Hz tone also straddle the cut at 1.0.
    const
      t = 0.70710677'f32
      cycle = [1'f32, t, 0, -t, -1, -t, 0, t]
      n = 500 * cycle.len
    let tonePlan = initHilbertPlan(float32, n)
    ws.reserve(tonePlan.workspaceSize)
    var tone = newSeq[float32](n)
    for j in 0..<n: tone[j] = cycle[j mod cycle.len]
    var toneEnv, tonePhase, toneHz = newSeq[float64](n)
    tonePlan.analyticInto(tone, 2, toneEnv, tonePhase, toneHz, ws,
      FrequencyOptions(halfWidthSamples: 1, floorDb: -40, minAgreement: agreement))
    for j in [454, 470, 3526]:
      doAssert abs(toneHz[j] - 62.5) < 0.1, "tone at " & $j & " read " & $toneHz[j]

  block frequency_window_off:
    # A half-width of 0 selects the two-step estimate whatever `minAgreement`
    # holds: the viewer's settings with the window turned off read as the
    # default call does.
    const n = 256
    let hp = initHilbertPlan(float64, n)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var x = newSeq[float64](n)
    for j in 0 ..< n:
      x[j] = sin(2 * PI * 40 * 0.002 * float64(j)) * (1 + 0.3 * cos(0.05 * float64(j)))
    var env, phase, hz, twoStep = newSeq[float64](n)
    hp.analyticInto(x, 2, env, phase, twoStep, ws, floorDb = -40)
    var frequency = FrequencyOptions(halfWidthSamples: 16, floorDb: -40, minAgreement: 0.5)
    frequency.halfWidthSamples = 0
    hp.analyticInto(x, 2, env, phase, hz, ws, frequency)
    for j in 0 ..< n:
      doAssert cast[uint64](hz[j]) == cast[uint64](twoStep[j]), "window off bits at " & $j
    doAssert FrequencyOptions(halfWidthSamples: 16) ==
      FrequencyOptions(halfWidthSamples: 16, minAgreement: 0.95)
    let agreement = 0.75'f32
    doAssert FrequencyOptions(minAgreement: agreement).minAgreement == 0.75

  block gated_sweep:
    const
      dtMs = 2.0
      sweepLen = 1500
      traceLen = 2048
      halfWidthSamples = 16
      frequency = FrequencyOptions(halfWidthSamples: halfWidthSamples, floorDb: -40,
          minAgreement: 0.95)
    let hp = initHilbertPlan(float64, traceLen)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var clean, env, phase, hz = newSeq[float64](traceLen)
    for j in 0 ..< sweepLen:
      let t = float64(j) * dtMs / 1000
      let edge = min(float64(j) / 24, float64(sweepLen - 1 - j) / 48)
      let taper = 0.5 - 0.5 * cos(PI * min(edge, 1.0))
      clean[j] = taper * sin(2 * PI * (8 * t + 17 * t * t) - PI / 4)
    var tail = 0
    for seed in [11'i64, 23, 37, 53, 67]:
      var x = clean
      x.toOpenArray(sweepLen, traceLen - 1).addNoise(pow(10.0, -47.0 / 20), seed)
      hp.analyticInto(x, dtMs, env, phase, hz, ws, frequency)
      for j in sweepLen + halfWidthSamples ..< traceLen:
        if not hz[j].isNaN: inc tail
    doAssert tail == 0, $tail & " frequency readings after the sweep plus 16 samples"
    let allocations = allocsIn:
      hp.analyticInto(clean, dtMs, env, phase, hz, ws, frequency)
    doAssert allocations == 0, $allocations & " allocations for windowed frequency"
    var low = Inf
    var high = -Inf
    var seen = 0
    for j in 0 ..< sweepLen:
      if not hz[j].isNaN:
        low = min(low, hz[j])
        high = max(high, hz[j])
        inc seen
    doAssert seen > 1450 and abs(low - 8) < 0.3 and abs(high - 108.6) < 0.3,
      "clean sweep range " & $low & " to " & $high & " Hz over " & $seen & " readings"

    var noisy = clean
    noisy.toOpenArray(sweepLen, traceLen - 1).addNoise(pow(10.0, -30.0 / 20), seed = 11)
    var h, oldEnv, oldPhase, oldHz = newSeq[float64](traceLen)
    hp.hilbertInto(noisy, h, ws)
    hp.analyticInto(noisy, dtMs, oldEnv, oldPhase, oldHz, ws)
    hp.analyticInto(noisy, dtMs, env, phase, hz, ws, FrequencyOptions())
    func wrap(d: float64): float64 =
      result = d - 2 * PI * floor((d + PI) / (2 * PI))
      if result <= -PI: result += 2 * PI
      elif result > PI: result -= 2 * PI
    let oldThr = max(oldEnv) * pow(10.0, -60.0 / 20.0)
    let oldScale = 1000 / (4 * PI * dtMs)
    for j in 0 ..< traceLen:
      doAssert cast[uint64](hz[j]) == cast[uint64](oldHz[j]), "default frequency bits at " & $j
      var expected = NaN
      if j > 0 and j < traceLen - 1 and
          min(oldEnv[j - 1], min(oldEnv[j], oldEnv[j + 1])) >= oldThr:
        let back = wrap((oldPhase[j] - oldPhase[j - 1]) * PI / 180)
        let fwd = wrap((oldPhase[j + 1] - oldPhase[j]) * PI / 180)
        expected = wrap(back + 0.5 * wrap(fwd - back)) * (2 * oldScale)
      doAssert cast[uint64](oldHz[j]) == cast[uint64](expected), "two-step frequency bits at " & $j

    hp.analyticInto(noisy, dtMs, env, phase, hz, ws, frequency)
    let thr = max(env) * pow(10.0, frequency.floorDb / 20)
    var amplitudeOnly, agreementOnly = 0
    for j in 0 ..< traceLen:
      doAssert cast[uint64](env[j]) == cast[uint64](oldEnv[j]), "envelope bits at " & $j
      doAssert cast[uint64](phase[j]) == cast[uint64](oldPhase[j]), "phase bits at " & $j
      var re, im, weight = 0.0
      for k in max(0, j - halfWidthSamples) ..< min(traceLen - 1, j + halfWidthSamples):
        let realStep = noisy[k + 1] * noisy[k] + h[k + 1] * h[k]
        let imagStep = h[k + 1] * noisy[k] - noisy[k + 1] * h[k]
        re += realStep
        im += imagStep
        weight += hypot(realStep, imagStep)
      let loud = env[j] >= thr
      let agrees = hypot(re, im) / weight >= frequency.minAgreement
      if loud and agrees:
        let expected = arctan2(im, re) * 1000 / (2 * PI * dtMs)
        doAssert abs(hz[j] - expected) < 1e-8, "window angle at " & $j
      else:
        if agrees: inc amplitudeOnly
        if loud: inc agreementOnly
        doAssert hz[j].isNaN, (if loud: "agreement gate at " else: "envelope gate at ") & $j
    doAssert amplitudeOnly > 0 and agreementOnly > 0, "exercise both gates independently"

  block frequency_step_storage:
    # At the end of a long float32 trace the stored float64 steps need the
    # space formerly occupied by both arrays of spectrum bins.
    const n = 4096
    let hp = initHilbertPlan(float32, n)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var x = newSeq[float32](n)
    var env, phase, hz = newSeq[float64](n)
    for j in 0..<n:
      x[j] = float32(cos(2 * PI * 50 * 0.002 * float64(j)))
    hp.analyticInto(x, 2, env, phase, hz, ws, FrequencyOptions(halfWidthSamples: 16))
    for j in 3500..<4000:
      doAssert abs(hz[j] - 50) < 0.1, "float32 window at " & $j & " read " & $hz[j]

  block frequency_short_window:
    let hp = initHilbertPlan(float32, 4)
    let frequency = FrequencyOptions(halfWidthSamples: high(int), floorDb: -40)
    var ws = initWorkspace()
    ws.reserve(hp.workspaceSize)
    var env, phase, hz: array[4, float64]
    hp.analyticInto([1.0'f32, 0, -1, 0], 2, env, phase, hz, ws, frequency)
    doAssert not hz[0].isNaN and hz[0] == hz[2], "wide windows clip to the full trace"
    hp.analyticInto([0.0'f32, 0, 0, 0], 2, env, phase, hz, ws, frequency)
    for f in hz: doAssert f.isNaN, "a zero trace has no frequency"
    var oneEnv, onePhase, oneHz: array[1, float64]
    hp.analyticInto([1.0'f32], 2, oneEnv, onePhase, oneHz, ws, frequency)
    doAssert oneHz[0].isNaN, "a single sample has no phase step"

when isMainModule: main()
