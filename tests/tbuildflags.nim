## The CPU flags config.nims gives the C compiler, for each system and compiler.
## MinGW's gcc on Windows must not build AVX code (GCC bug 54412), whether for x86-64-v3 or for
## the host. The flags are read from the commands of a `--compileOnly` build, so no compiler
## for the other system is needed.
##
## Seen to fail, one at a time: `mingwGcc` true for every compiler but zig cc (clang loses v3);
## without the reading of `--cc` from the command line (the same); `mingwGcc` false (gcc gets
## v3); without the `mingwGcc` test for `nativeCpu` (gcc gets -march=native); nimRelease passing
## -march=native itself.

import std/[json, os, osproc, strutils]

const Cases = [
  # options, the CPU flags expected
  ("--os:windows", ""),
  ("--os:windows --cc:gcc", ""),
  ("--os:windows --cc:clang", "-march=x86-64-v3"),
  ("--os:windows --cc=clang", "-march=x86-64-v3"),
  ("--os:windows --cc:vcc", "-march=x86-64-v3"),
  ("--os:windows --cc:clang -d:zigcc", "-mcpu=x86_64_v3"),
  ("--os:windows --cc:gcc -d:nativeCpu", "-mtune=native"),
  ("--os:windows --cc:clang -d:nativeCpu", "-march=native -mtune=native"),
  ("--os:linux --cc:gcc", "-march=x86-64-v3"),
  ("--os:linux --cc:gcc -d:nativeCpu", "-march=native -mtune=native"),
  ("--os:linux --cc:gcc -d:baselineCpu", ""),
]

proc cpuFlags(dir, options: string): string =
  ## The -march, -mcpu and -mtune flags of a build of `dir`/probe.nim with `options`.
  let cache = dir / "cache"
  let command = quoteShell(getCurrentCompilerExe()) &
    " c --compileOnly --cpu:amd64 --hints:off --warnings:off --nimcache:" & quoteShell(cache) &
    " " & options & " " & quoteShell(dir / "probe.nim")
  let (output, code) = execCmdEx(command)
  doAssert code == 0, command & "\n" & output
  let compiles = parseFile(cache / "probe.json")["compile"]
  doAssert compiles.len > 0, "no C compiler command with " & options
  for word in compiles[0][1].getStr.splitWhitespace:
    if word.startsWith("-march=") or word.startsWith("-mcpu=") or word.startsWith("-mtune="):
      if result.len > 0:
        result.add ' '
      result.add word

proc main*() =
  let root = currentSourcePath().parentDir.parentDir
  # Inside the project, so that its config.nims applies.
  let dir = root / ".scratch" / ("buildflags-" & $getCurrentProcessId())
  createDir(dir)
  defer:
    removeDir(dir)
  writeFile(dir / "probe.nim", "echo 1\n")
  for (options, expected) in Cases:
    let flags = cpuFlags(dir, options)
    doAssert flags == expected,
      options & " gives the C compiler \"" & flags & "\", not \"" & expected & "\""

  var release = ""
  for line in lines(root / "config.nims"):
    if line.startsWith("task "):
      release = line
    elif release.startsWith("task nimRelease,") and "selfExec" in line:
      doAssert "-d:nativeCpu" in line and "-march" notin line,
        "nimRelease must leave the CPU flags to -d:nativeCpu"
      release = "checked"
      break
  doAssert release == "checked", "config.nims has no nimRelease command"

when isMainModule:
  main()
