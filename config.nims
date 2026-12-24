# Strict build configuration and task orchestrator for processSEG
import std/[os, strutils]

switch("outdir", "bin")

# parseSEG is compiled into this program, so these flags decide its decode
# speed (parseSEG README, "Build flags"). x86-64-v3 (AVX2: Intel 2013+ / AMD
# Zen 2017+) runs its sample decoders up to 2x faster than baseline x86-64; a
# v3 binary crashes with an illegal instruction on CPUs without AVX2, so the
# portable tasks pass -d:baselineCpu. Other CPUs (arm64) keep the default.
# zig cc rejects gcc's CPU names, so the zig tasks pass -d:zigcc for its own.
# -d:release is passed per task: a global define would make `nim test` and
# `nim nimDebug` release builds.
# MinGW's gcc on Windows does not keep the stack aligned for AVX code (GCC bug
# 54412): a build for x86-64-v3 or for the host with it can crash in unrelated
# places, so it takes the baseline too, and nimRelease (-d:nativeCpu) only tunes
# for the host. Every other compiler there (zig cc, clang, vcc) keeps v3.
proc usesGcc(): bool =
  ## Nim applies `--cc` from the command line after this file, so `defined(gcc)`
  ## alone would only tell the configured default.
  result = defined(gcc)
  for i in 1 .. paramCount():
    let option = paramStr(i).toLowerAscii
    if option.startsWith("--cc:") or option.startsWith("--cc="):
      result = option.substr("--cc:".len) == "gcc"

let mingwGcc = defined(windows) and usesGcc()

if defined(nativeCpu):
  if mingwGcc:
    switch("passC", "-mtune=native")
  else:
    switch("passC", "-march=native -mtune=native")
    switch("define", "cpuTarget=native") # printed by the benchmarks
elif defined(amd64) and not defined(baselineCpu) and not mingwGcc:
  if defined(zigcc):
    switch("passC", "-mcpu=x86_64_v3")
  else:
    switch("passC", "-march=x86-64-v3")
  switch("define", "cpuTarget=x86-64-v3")

const baseTarget = when defined(amd64): " --passC:-march=x86-64 " else: " "

let zigccExe =
  if findExe("zigcc").len > 0:
    "zigcc"
  elif defined(windows):
    "tools/zigcc.cmd"
  else:
    "./tools/zigcc"

task nimRelease, "Build native host-optimized binary (aggressive speed, march=native)":
  ## Compiles high-performance binary optimized strictly for the current host CPU
  ## (baseline instructions with MinGW's gcc, see above).
  selfExec "c -d:release -d:danger --opt:speed -d:nativeCpu src/processSEG.nim"

task nimPortable, "Build portable binary for generic CPUs (stripped, baseline instructions)":
  ## Compiles stripped, portable binary targeting generic CPU baseline compatibility.
  selfExec "c -d:release -d:baselineCpu --opt:size --passC:\"-mtune=generic\" --passL:\"-s\"" & baseTarget & "src/processSEG.nim"

task nimDebug, "Build debug binary with stack traces and assertions":
  ## Compiles debug binary with full assertions, line tracing, and symbols.
  selfExec "c --debuginfo:on --assertions:on --lineTrace:on --stackTrace:on src/processSEG.nim"

task zigRelease, "Build native host-optimized binary using Zig CC (O3, march=native)":
  ## Compiles native binary using Zig toolchain with -O3 optimization for host CPU.
  selfExec "c -d:zigcc --cc:clang --clang.exe:\"" & zigccExe & "\" --clang.linkerexe:\"" & zigccExe & "\" -d:release -d:danger --opt:speed --passC:\"-O3 -march=native\" src/processSEG.nim"

task zigPortable, "Build portable binary for generic CPUs using Zig CC (stripped, baseline instructions)":
  ## Compiles stripped binary using Zig toolchain targeting generic baseline CPUs and size reduction.
  selfExec "c -d:zigcc --cc:clang --clang.exe:\"" & zigccExe & "\" --clang.linkerexe:\"" & zigccExe & "\" -d:release -d:baselineCpu --opt:size --passC:\"-Oz\" --passC:\"-mcpu=baseline\" --passL:\"-s\" src/processSEG.nim"

task zigDebug, "Build debug binary using Zig CC with debug symbols":
  ## Compiles debug binary using Zig toolchain preserving debug symbols.
  selfExec "c -d:zigcc --cc:clang --clang.exe:\"" & zigccExe & "\" --clang.linkerexe:\"" & zigccExe & "\" --debuginfo:on src/processSEG.nim"

# Every test task builds the runner tests/tester.nim once, in debug; the runner
# compiles the joined tests once (or each tests/t*.nim, with --separate) with
# the flags given after it, then runs each test in its own process.
const tester = "c -r --hints:off tests/tester.nim"

task test, "Run test suite":
  ## Runs every tests/t*.nim in a debug build.
  selfExec tester

task testRelease, "Run the test suite in -d:release and -d:danger builds":
  ## Runs the suite with the optimization levels the release builds use.
  selfExec tester & " -d:release"
  selfExec tester & " -d:danger"

task asan, "Run the test suite under AddressSanitizer (-d:useMalloc)":
  ## tests/config.nims turns -d:addressSanitizer into the ASan switches.
  selfExec tester & " -d:addressSanitizer"

# Benchmarks: bench/b*.nim, built with these flags plus the CPU target above
# (`cpuTarget`); each benchmark prints both with its machine line.
const benchFlags = "-d:danger --opt:speed --debuginfo:on --linedir:on"

task bench, "Run the benchmarks in bench/ (danger build, flags and machine printed)":
  ## Builds and runs every bench/b*.nim. To change the sampling, build one by
  ## hand with the same flags plus e.g. -d:benchSamples=30.
  for f in listFiles("bench"):
    if f.lastPathPart.startsWith("b") and f.endsWith(".nim") and
        f.lastPathPart != "benchutil.nim":
      selfExec "c -r --hints:off " & benchFlags & " " &
        quoteShell("-d:benchFlags=" & benchFlags) & " " & quoteShell(f)

# Fuzzing (libFuzzer + ASan + UBSan; clang with its compiler-rt, e.g. Debian's
# libclang-rt-dev): tests/fuzz/f*.nim, each run for $FUZZ_SECONDS (default 60)
# from tests/fuzz/seeds/<target> into tests/fuzz/corpus/<target>. Findings
# land in tests/fuzz/corpus as crash-*/leak-*/timeout-* files; replay one with
# `nim c -d:fuzzStandalone tests/fuzz/<target>.nim` and the file as argument.
task fuzz, "Run every libFuzzer target in tests/fuzz (FUZZ_SECONDS=N each, default 60)":
  let seconds = if existsEnv("FUZZ_SECONDS"): getEnv("FUZZ_SECONDS") else: "60"
  for f in listFiles("tests/fuzz"):
    let name = f.lastPathPart
    if name.startsWith("f") and name.endsWith(".nim") and name != "fuzzutil.nim":
      let target = name[0 .. ^5]
      let corpus = "tests/fuzz/corpus/" & target
      mkDir corpus
      for s in listFiles("tests/fuzz/seeds/" & target):
        cpFile s, corpus / s.lastPathPart
      selfExec "c --hints:off -o:tests/fuzz/bin/" & target & " " & quoteShell(f)
      exec "tests/fuzz/bin/" & target & " -max_total_time=" & seconds &
        " -max_len=8192 -artifact_prefix=" & corpus & "/ " & corpus

proc nimSources(dir: string): seq[string] =
  ## Every .nim file under `dir`, recursively (NimScript has no walkDirRec).
  for f in listFiles(dir):
    if f.endsWith(".nim"):
      result.add f
  for d in listDirs(dir):
    result.add nimSources(d)

task fmt, "Format codebase via nimpretty":
  ## Formats every source, test and bench file in place.
  for dir in ["src", "tests", "bench"]:
    if dirExists(dir):
      for f in nimSources(dir):
        exec "nimpretty --indent:2 --maxLineLen:100 " & quoteShell(f)

task apidoc, "Generate the Markdown API reference":
  mkDir ".scratch"
  selfExec "r --hints:off --out:.scratch/apidoc tools/apidoc.nim"

task docs, "Generate HTML documentation":
  ## Emits HTML documentation into htmldocs directory.
  selfExec "doc --project --outdir:htmldocs src/processSEG.nim"

# ---------------------------------------------------------------- parseSEG --
# deps/parseSEG is the real parseSEG repository, bind-mounted by the
# devcontainer over Atlas's clone, so processSEG builds against its working
# tree. Never run Atlas commands with the mount in place: they would act on
# that repository. Use `git -C deps/parseSEG` for it.
const parseSEGDir = "deps/parseSEG"

task parseSEGTest, "Run parseSEG's own test suite in deps/parseSEG":
  ## parseSEG's nim.cfg expects its dependencies in its own deps/: link
  ## processSEG's Atlas checkouts there (deps/* is gitignored in parseSEG),
  ## then run its `test` task without this project's config (--skipParentCfg).
  ## Its other suites run the same way from deps/parseSEG:
  ## `nim --skipParentCfg testRelease` (testV3, asan, docs).
  for dir in listDirs("deps"):
    let name = dir.lastPathPart
    if name != "parseSEG" and not name.startsWith("."):
      exec "ln -sfn ../../" & name & " " & parseSEGDir & "/deps/" & name
  withDir parseSEGDir:
    exec quoteShell(getCurrentCompilerExe()) & " --skipParentCfg test"
