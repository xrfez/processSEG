## Guard test: contrib/devcontainer, the container for people who use this repository, keeps up
## with CI. It fails when the Dockerfile's Nim differs from a `nim-version` of ci.yml, when ci.yml
## installs a system package the Dockerfile lacks (a line of ci.yml that ends in
## `# container: not needed` is left out: a job the container does not do), when a README no
## longer names what is there, or when ci.yml no longer builds the image. CI's job `container`
## proves that the image builds and that the suite passes in it.
##
## Seen to fail, one at a time: another `NIM_VERSION` in the Dockerfile; an added
## `apt-get install` line in ci.yml (also with CRLF line endings, a package on a continuation
## line); "Nim 2.4.0" taken out of contrib/devcontainer/README.md; "contrib/devcontainer" taken
## out of README.md; the `docker build` line taken out of ci.yml.

import std/[os, strutils]

proc unixLines(path: string): string =
  ## The file's text with "\n" line ends, so a Windows checkout reads the same.
  readFile(path).replace("\r\n", "\n")

proc installed(text: string): seq[string] =
  ## The packages of every `apt-get install` in `text`, continuation lines included.
  for line in text.replace("\\\n", " ").splitLines:
    if "# container: not needed" notin line:
      for command in line.split("&&"):
        let at = command.find("apt-get install")
        if at >= 0:
          for word in command[at + "apt-get install".len .. ^1].splitWhitespace:
            if not word.startsWith("-"):
              result.add word

proc main*() =
  let root = currentSourcePath().parentDir.parentDir
  let folder = root / "contrib" / "devcontainer"
  let dockerfile = unixLines(folder / "Dockerfile")
  let ci = unixLines(root / ".github" / "workflows" / "ci.yml")

  var nim = ""
  for line in dockerfile.splitLines:
    if line.startsWith("ARG NIM_VERSION="):
      nim = line.split('=')[1].strip
  doAssert nim.len > 0, "the Dockerfile has no ARG NIM_VERSION"

  var seen = 0
  var builds = false
  for line in ci.splitLines:
    let code = line.split('#')[0]
    let at = code.find("nim-version:")
    if at >= 0:
      let version = code[at + "nim-version:".len .. ^1].strip(chars = {' ', '\'', '"', '}'})
      doAssert version == nim, "ci.yml uses Nim " & version & ", the Dockerfile " & nim
      inc seen
    if "docker build" in code and "contrib/devcontainer" in code:
      builds = true
  doAssert seen > 0, "ci.yml names no nim-version"
  doAssert builds, "CI does not build contrib/devcontainer"

  let there = dockerfile.installed
  for package in ci.installed:
    doAssert package in there, "CI installs " & package & ", the Dockerfile does not"

  doAssert "Nim " & nim in unixLines(folder / "README.md"),
    "contrib/devcontainer/README.md does not name Nim " & nim
  doAssert "contrib/devcontainer" in unixLines(root / "README.md"),
    "README.md does not tell of contrib/devcontainer"

when isMainModule:
  main()
