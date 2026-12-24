## The CPU flags config.nims selects for each target system and build mode.
## The flags are read from `--compileOnly` commands that skip the user configuration.
##
## Seen to fail, one at a time: `windowsBaseline` false, no `windowsBaseline` check in the
## `nativeCpu` branch, and no `windowsBaseline` check on the x86-64-v3 default.

import std/[json, os, osproc, strutils]

const Cases = [
  # options, the CPU flags expected
  ("--os:windows", ""),
  ("--os:windows -d:zigcc", "-mcpu=x86_64_v3"),
  ("--os:windows -d:nativeCpu", "-mtune=native"),
  ("--os:linux", "-march=x86-64-v3"),
  ("--os:linux -d:nativeCpu", "-march=native -mtune=native"),
  ("--os:linux -d:baselineCpu", ""),
]

proc cpuFlags(dir, options: string): string =
  ## The -march, -mcpu and -mtune flags of a build of `dir`/probe.nim with `options`.
  let cache = dir / "cache"
  let command = quoteShell(getCurrentCompilerExe()) &
    " c --compileOnly --skipUserCfg --cpu:amd64 --hints:off --warnings:off --nimcache:" &
    quoteShell(cache) &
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
