## The hot kernel loops compile to packed SIMD: builds `utils/veckernels.nim`
## in `-d:release` (bound and overflow checks on outside the kernels, the CPU
## target from config.nims) and in `-d:danger` (the benchmarks' mode: GCC
## vectorized a fused float sum + max in release and not in danger), and
## checks every instance of each kernel in each build's disassembly. Runs on x86-64 Linux with gcc and binutils, in the debug suite
## only (the sub-build has its own flags); skipped elsewhere. To check the
## check, `PROCESSSEG_VEC_FLAGS="--passC:-fno-tree-vectorize
## --passC:-fno-tree-slp-vectorize"` builds the kernels scalar: every kernel
## must then fail. `laneMagnitude` failed while a noinline call sat in the
## loop (`sinkMag(sqrt(...))`): that instance had no packed instruction.
## `extremeFloat64` failed while the modulus squared in float64: an f-k panel
## of uniform(-1e155, 1e155) was 40 infinities, and a constant 1e200
## spectrogram read Inf at bin 0.
## With vectorization disabled, the predictive deconvolution kernels failed
## the packed-instruction check for float32 and float64. `autocorrelationInto`
## also failed with bound checks on in `accumulateLags`, and with that loop in
## a call of its own (`noinline`), which made 40 lags 1.4 times slower.

import std/[math, os, osproc, random, strutils, tables]
import processSEG
import utils/synth

const
  # Kernel instance symbols (`<name>_u<n>__veckernels`) that must hold packed
  # instructions. The mutes are not here: their zero fill is a memset call
  # whether or not GCC vectorizes, and their short taper calls `sin`. Nor are
  # the scalar loops beside the listed kernels:
  # - filter: the unpack stores to eight rows, and a mixed batch packs row by
  #   row with a stride;
  # - stacking: GCC branches on a fold of 0 or 1 in `normalize`;
  # - amplitude QC: the clip runs and the spike window's block sums are serial;
  # - vibroseis record stacks: the diversity window powers are serial;
  # - semblance: the block sums over the window are serial.
  # In amplitude QC, `sumAndSquares` has eight accumulators per sum, and
  # `extremes` (with the constant test) is integer reductions on the bits.
  kernels = ["sum64", "sumIndexed64", "demean", "detrend", "scale", "clip",
    "reversePolarity", "taperPads",
    # Calibration: a row times its factor into another buffer (in place it
      # is `scale`).
    "scaleInto",
    # FFT (instances of the lanes path only: the one-trace path, L = 1, is
      # scalar by design). The butterflies are inlined into the passes, the
      # split kernels into forwardImpl/inverseImpl.
    "pass2", "pass3", "pass4", "pass5", "forwardImpl", "inverseImpl",
    # Filter: the gain multiply and the pack of a batch of rows of one length.
    "gainRun", "packLanes",
    # Gain statistics: Σx² (eight accumulators), max |x| (integer max).
    "sumSq64", "maxAbs",
    # AGC: the gain loops (the block sums are serial add chains, scalar).
    "agcImpl",
    # Gain curves: the table multiply, on and off the grid.
    "mulTable", "mulTableLerp",
    # Stacking: the sum and fold update, the finite check before it (ORs exponent-bit flags).
    "accumulate", "allFinite",
    # The merge of two accumulators (another worker's share).
    "mergeInto",
    # Statics shifts: the interior of a linear and a cubic interpolation.
    "lerpInto", "cubicInto",
    # Amplitude QC: Σx and Σx², the extremes, samples beyond the clip levels, interior spikes.
    "sumAndSquares", "extremes", "countBeyond", "spikeCount",
    # Vibroseis record stacks: vertical and diversity.
    "addVertical", "addWeighted",
    # Semblance: Σx and Σx² of the corrected traces.
    "addTrace",
    # Bottom-node rotation: three rows through one 3 x 3 matrix.
    "rotateKernel"]
  # Non-generic kernels: their symbols carry their own module (and GCC clones
  # such as `.constprop.0` count too).
  moduleKernels = [
    # Predictive deconvolution: the inlined float64 lag sums, sample-type subtracts.
    ("autocorrelationInto", "__veckernels"),
    ("subtractPrediction", "__veckernels"),
    # IIR: the recursion across 24 lanes (`mostlyPacked` below).
    ("sosKernel", "ZfilterZiir"),
    # NMO: the input columns (sqrt; -fno-math-errno there), the sloths, the
      # interior test, and the whole and fractional parts of the columns
      # (floor: -fno-trapping-math there). The tap loads are scalar.
    ("moveoutCols", "ZstackZnmo"), ("slothCols", "ZstackZnmo"),
    ("insideCount", "ZstackZnmo"), ("splitCols", "ZstackZnmo"),
    # Semblance: (Σx)² / N of each column.
    ("coherentEnergy", "ZvelocityZsemblance"),
    # The shot fit's normal-equation sums.
    ("l1Fit", "ZqcZshotfit"),
    # Vibroseis, instantiated in `utils/veccorrelate` (away from the lanes
    # FFT instances above): a bin of the lanes' spectra times the pilot's
    # (correlation), the resampling filter's dot product (pilots).
    ("mulKernel", "__veccorrelate"), ("dot", "__veccorrelate"),
    # Vibrator signatures, instantiated in `utils/vecsignature` (their plans
    # use the one-trace FFT, scalar by design): the envelope's square roots
    # (there, with -fno-math-errno); the tracking's running sums, every
    # harmonic in one lane group (vibroseis/sweeptrack: its phasor powers
    # are serial).
    # The Hilbert transform's spectrum times −i (fft/hilbert) is instantiated
    # in the vibroseis modules that call it: `matchpeak` and `sweepedge`.
    ("rotateBins", "ZvibroseisZmatchpeak"), ("rotateBins", "ZvibroseisZsweepedge"),
    ("envelopeKernel", "ZfftZhilbert"),
    # Spectrogram: unit-stride magnitudes (sqrt; -fno-math-errno there),
    # and one exponent-bit finite check per averaged row.
    ("laneMagnitude", "ZfftZspectrogram"),
    ("amplitudesFinite", "ZfftZspectrogram"),
    # f-k modulus: packed sqrt, hypot only on a block that leaves range.
    ("modulusInto", "ZfftZfk"),
    ("addSample", "__vecsignature"),
    # A signal's spectrum times the reference's conjugate (crosscorrelate).
    ("crossKernel", "__vecsignature"),
    # The ground force from mass and baseplate (vibqc).
    ("weightedSumKernel", "__vecsignature")]

const mostlyPacked = ["sosKernel"]
const sqrtPd = ["laneMagnitude", "modulusInto"]
  # Kernels whose loop must be packed as a whole: over all their instances,
  # more packed than scalar floating-point arithmetic. "Some packed
  # instruction" is not enough for these: the IIR kernel at 8 lanes had 8
  # packed instructions in its start-up loop and 48 scalar ones in the
  # recursion, and passed for vectorized while it ran at a third of the
  # speed. (Its one-trace instances are scalar by design: a few
  # instructions against the lane instances' hundreds.)

proc isScalarFp(insn: string): bool =
  ## Scalar floating-point arithmetic (`vmulsd`, `vfmadd231sd`, `addss`, ...);
  ## not moves, compares or conversions.
  if "%xmm" notin insn: return false
  var m = insn.splitWhitespace()[0]
  if m.startsWith("v"): m = m[1 .. ^1]
  if not (m.endsWith("sd") or m.endsWith("ss")): return false
  for op in ["add", "sub", "mul", "div", "fmadd", "fmsub", "fnmadd", "fnmsub", "sqrt"]:
    if m.startsWith(op): return true
  false

proc isPacked(insn: string): bool =
  ## Packed arithmetic, compares or conversions on vector registers; not
  ## moves, shuffles or broadcasts. Logic ops (`xor`, `and`, `or`) count only
  ## on 256-bit registers: a scalar float negation or abs is an `xorps`/`andps`
  ## with a constant on an `xmm` register.
  if "%xmm" notin insn and "%ymm" notin insn and "%zmm" notin insn:
    return false
  var m = insn.splitWhitespace()[0]
  if m.startsWith("v"): m = m[1 .. ^1]
  if not (m.startsWith("p") or m.endsWith("ps") or m.endsWith("pd")):
    return false
  for skip in ["mov", "shuf", "unpck", "broadcast", "perm", "insr", "extr",
      "blend"]:
    if skip in m: return false
  for logic in ["xor", "and", "or"]:
    if logic in m:
      return "%ymm" in insn or "%zmm" in insn
  true

proc checkBuild(mode: string)

proc extremeFloat64*() =
  ## Squares of these inputs overflow or flush. Fails before the hypot fallback.
  var rng = initRand(1)
  var g = cmpGather[float64](0, newSeq[float64](4), 8, 2.0)
  for r in 0 ..< 4:
    for j in 0 ..< 8: g.data[r, j] = 1e155 * (rng.rand(2.0) - 1.0)
  let plan = initFkPlan(float64, 2.0, traces = 4, samples = 8, taperFraction = 0.1)
  var ws = initWorkspace()
  ws.reserve(plan)
  var amp = newSeq[float64](plan.nK * plan.nFreq)
  discard plan.fkAmplitudeInto(g.data, initChunkMeta(g.rows, 2.0), 0, amp, ws)
  var nInf = 0
  for a in amp:
    if a.classify in {fcInf, fcNegInf}: inc nInf
  doAssert nInf == 0, "f-k 1e155 has " & $nInf & " infinities"
  let sg = initSpectrogramPlan(float64, windowLen = 16, hop = 16, dtMs = 1.0,
    samples = 16, nfft = 16)
  var y = newSeq[float64](16)
  for j in 0 ..< 16: y[j] = 1e200
  var wsSg = initWorkspace()
  wsSg.reserve(sg.averageWorkspace)
  var frame = newSeq[float64](sg.bins)
  sg.spectrogramInto(y, frame, wsSg)
  doAssert frame[0].classify == fcNormal and abs(frame[0] - 1e200) < 1e194,
    "spectrogram 1e200 amp[0] " & $frame[0]
  for j in 0 ..< 16: y[j] = 1e-200
  sg.spectrogramInto(y, frame, wsSg)
  doAssert frame[0].classify == fcNormal and abs(frame[0] - 1e-200) < 1e-206,
    "spectrogram 1e-200 amp[0] " & $frame[0]

proc main*() =
  extremeFloat64()
  when not (defined(amd64) and defined(linux)) or defined(release) or
      defined(addressSanitizer):
    echo "  skipped (needs a debug run on x86-64 Linux)"
    return
  if findExe("objdump").len == 0 or findExe("nm").len == 0:
    echo "  skipped (objdump or nm missing)"
    return
  for mode in ["-d:release", "-d:danger"]:
    echo "  ", mode
    checkBuild(mode)

proc checkBuild(mode: string) =
  let
    here = currentSourcePath().parentDir
    dir = getTempDir() / "processSEG_vectorized" / mode[3 .. ^1]
    bin = dir / "veckernels.bin"
  createDir(dir)
  let build = execCmdEx(quoteShell(getCurrentCompilerExe()) &
    " c -f --hints:off " & mode & " " & getEnv("PROCESSSEG_VEC_FLAGS") &
        " --path:" & quoteShell(here / ".." / "src") &
    " --nimcache:" & quoteShell(dir / "nc") & " -o:" & quoteShell(bin) & " " &
    quoteShell(here / "utils" / "veckernels.nim"))
  doAssert build.exitCode == 0, build.output
  let dipBin = dir / "dipfilter.bin"
  let dipBuild = execCmdEx(quoteShell(getCurrentCompilerExe()) &
    " c --parallelBuild:4 --hints:off " & mode & " " & getEnv("PROCESSSEG_VEC_FLAGS") &
    " --nimcache:" & quoteShell(dir / "dip-nc") & " -o:" & quoteShell(dipBin) & " " &
    quoteShell(here / "tdipfilter.nim"))
  doAssert dipBuild.exitCode == 0, dipBuild.output
  let syms = execCmdEx("nm " & quoteShell(bin))
  doAssert syms.exitCode == 0, syms.output
  let dipSyms = execCmdEx("nm " & quoteShell(dipBin))
  doAssert dipSyms.exitCode == 0, dipSyms.output
  var all: seq[(string, string)]
  for k in kernels: all.add (k, "__veckernels")
  for (k, m) in moduleKernels: all.add (k, m)
  all.add ("dipGain", "__tdipfilter")
  for (k, suffix) in all:
    # An instance and its GCC parts and clones (`name.part.0`,
    # `name.constprop.0`) count as one: a split function keeps its loops in
    # the part, and its outer symbol is a thin wrapper.
    var packedOf, scalarOf = initOrderedTable[string, int]()
    var sqrtOf = initOrderedTable[string, bool]()
    let symbols = if k == "dipGain": dipSyms.output else: syms.output
    for line in symbols.splitLines:
      let sym = line.splitWhitespace()
      if sym.len < 3: continue
      let name = sym[^1]
      let base = name.split('.')[0]
      if not (name.startsWith(k & "_u") and base.endsWith(suffix)):
        continue
      let dis = execCmdEx("objdump -d --no-show-raw-insn --disassemble=" &
        name & " " & quoteShell(if k == "dipGain": dipBin else: bin))
      doAssert dis.exitCode == 0, dis.output
      var packed, scalar = 0
      var sawSqrt = false
      for l in dis.output.splitLines:
        let cols = l.split('\t')
        if cols.len >= 2:
          let insn = cols[1 .. ^1].join(" ").strip()
          if "vsqrtpd" in insn: sawSqrt = true
          if insn.isPacked: inc packed
          elif insn.isScalarFp: inc scalar
      packedOf[base] = packedOf.getOrDefault(base) + packed
      scalarOf[base] = scalarOf.getOrDefault(base) + scalar
      sqrtOf[base] = sqrtOf.getOrDefault(base) or sawSqrt
    if k in mostlyPacked:
      var packed, scalar = 0
      for base, n in packedOf: packed += n
      for base, n in scalarOf: scalar += n
      doAssert packed > 2 * scalar, k & " is not packed: " & $packed & " packed and " &
        $scalar & " scalar floating-point instructions"
    else:
      for base, packed in packedOf:
        doAssert packed > 0, base & " has no packed SIMD instructions"
        if k in sqrtPd:
          doAssert sqrtOf.getOrDefault(base), base & " has no vsqrtpd"
    doAssert packedOf.len > 0, "no instance of " & k & " in the kernel build"
    if k == "dipGain":
      doAssert packedOf.len == 2, "need float32 and float64 dip gain kernels"
    echo "  ", k, ": ", packedOf.len, " instance(s) vectorized"

when isMainModule: main()
