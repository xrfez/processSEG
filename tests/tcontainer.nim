## Guard test: contrib/devcontainer, the container for people who use this repository, keeps up
## with CI. It fails when the Dockerfile's Nim (version, release, addresses, checksums) differs from
## ci.yml's, when ci.yml uses `setup-nim-action`, when ci.yml installs a system package the
## Dockerfile lacks (a line of ci.yml that ends in `# container: not needed` is left out: a job the
## container does not do), when a README no longer names what is there, or when ci.yml no longer
## builds the image. CI's job `container` proves that the image builds and that the suite passes in
## it. That a checksum is that of the file at either address, only the download itself proves.
## CI also tests documentation changes. The image sets Git's system trust before switching
## users so that Git can use repositories mounted from a Windows drive.
##
## Seen to fail, one at a time: another `NIM_VERSION` in one of the two files; one digit of each of
## the three checksums changed; another `NIM_NIGHTLY`; a changed address; a digit taken off a
## checksum in both files; a `setup-nim-action` step back in ci.yml; an added
## `apt-get install` line in ci.yml (also with CRLF line endings, a package on a continuation
## line); the Nim version taken out of contrib/devcontainer/README.md; "contrib/devcontainer" taken
## out of README.md; the `docker build` line taken out of ci.yml. The checks also failed with
## the old CI path filters, without the Git configuration, and with the container link pointing
## to its directory instead of its README.

import std/[os, strutils]

const commandBreaks = [("&&", ";"), ("|", ";")]

proc unixLines(path: string): string =
  ## The file's text with "\n" line ends, so a Windows checkout reads the same.
  readFile(path).replace("\r\n", "\n")

proc installed(text: string): seq[string] =
  ## The packages installed by `apt-get` or `apt` in `text`, with options before or after
  ## `install`, continuation lines included and comments left out.
  for line in text.replace("\\\n", " ").splitLines:
    if "# container: not needed" notin line:
      block commands:
        for command in line.multiReplace(commandBreaks).split(';'):
          var manager, install = false
          for word in command.splitWhitespace:
            if word.startsWith("#"):
              break commands
            elif install and not word.startsWith("-"):
              result.add word
            elif word in ["apt", "apt-get"]:
              manager = true
            elif manager and word == "install":
              install = true

proc buildsContainer(text: string): bool =
  ## Looks for a `docker build` with `contrib/devcontainer` as its context argument.
  for line in text.replace("\\\n", " ").splitLines:
    var code = line.split('#', 1)[0].strip
    code.removePrefix("run:")
    for command in code.multiReplace(commandBreaks).split(';'):
      let words = command.splitWhitespace
      if words.len >= 3 and words[0] == "docker" and words[1] == "build":
        var context = words[^1].strip(chars = {'\'', '"'})
        context.removePrefix("./")
        if context == "contrib/devcontainer":
          return true

proc names(text, name: string): bool =
  ## Matches a whole name in Markdown prose, including before a sentence-ending period.
  const boundaries = Whitespace + {'`', '\'', '"', '(', ')', '[', ']', '<', '>', ',', ':',
    ';', '!', '?', '*'}
  var at = text.find(name)
  while at >= 0:
    let stop = at + name.len
    let after = if stop < text.len and text[stop] == '.': stop + 1 else: stop
    if (at == 0 or text[at - 1] in boundaries) and
        (after == text.len or text[after] in boundaries):
      return true
    at = text.find(name, at + 1)

proc setting(text, start: string): string =
  ## What follows `start` on the first line that begins with it, without quotes; else "".
  result = ""
  for line in text.splitLines:
    if line.startsWith(start):
      result = line[start.len .. ^1].strip(chars = {' ', '\'', '"'})
      break

proc addresses(text: string): seq[string] =
  ## The quoted addresses `text` gets an archive of Nim from, in their order.
  result = @[]
  for part in text.split('"'):
    if part.startsWith("https://") and "/nim-${NIM_VERSION}" in part:
      result.add part

proc wrongSize(text: string): seq[string] =
  ## The lines of `text` that set a `NIM_..SHA256..` value which is not 64 hexadecimal digits.
  result = @[]
  for line in text.splitLines:
    let words = line.strip.multiReplace(("ARG ", ""), (": ", "=")).split('=')
    if words[0].startsWith("NIM_") and "SHA256" in words[0] and words.len == 2:
      if words[1].len != 64 or not words[1].allCharsInSet(HexDigits):
        result.add line.strip

proc main*() =
  ## Checks the development container and its documentation against CI.
  doAssert installed("sudo apt-get -y install libfoo-dev") == @["libfoo-dev"],
    "apt-get options before install hide the package"
  doAssert installed("sudo apt install -y libfoo-dev") == @["libfoo-dev"],
    "apt or options after install hide the package"
  doAssert installed("apt-get install git # libfoo-dev && apt install libbar-dev") == @["git"],
    "a trailing comment contributes packages"
  doAssert installed("# sudo apt-get install libfoo-dev").len == 0,
    "a commented-out install contributes packages"
  doAssert installed("apt update; install -m 755 foo bar | apt-get install git") == @["git"],
    "commands outside apt install contribute packages"
  doAssert installed("apt install libfoo-dev # container: not needed").len == 0,
    "a container exemption was ignored"
  doAssert buildsContainer("run: docker build -t dev \\\n  './contrib/devcontainer'"),
    "a continued docker build was missed"
  doAssert not buildsContainer("run: docker build -t dev contrib/devcontainer-old"),
    "a Docker context with a suffix was accepted"
  doAssert not buildsContainer("run: echo docker build contrib/devcontainer") and
    not buildsContainer("run: docker run contrib/devcontainer") and
    not buildsContainer("run: docker"), "a different command was accepted as docker build"
  doAssert names("Use Nim 2.4.0.", "Nim 2.4.0"), "a full version before a period was missed"
  doAssert not names("Nim 2.4.0-rc1 or Nim 2.4.0.1", "Nim 2.4.0"),
    "a longer version was accepted"
  doAssert not names("contrib/devcontainer-old or other/contrib/devcontainer",
      "contrib/devcontainer"),
    "a different README folder was accepted"

  let root = currentSourcePath().parentDir.parentDir
  let folder = root / "contrib" / "devcontainer"
  let dockerfile = unixLines(folder / "Dockerfile")
  let ci = unixLines(root / ".github" / "workflows" / "ci.yml")

  let triggers = ci.split("\njobs:", 1)[0]
  doAssert triggers.count("paths: ['**', '!CHANGELOG.md']") == 2,
    "push and pull request must both test changes to documentation pages"
  let trust = dockerfile.find("\nRUN git config --system --add safe.directory '*'\n")
  doAssert trust >= 0 and trust < dockerfile.find("\nUSER "),
    "the image must set Git's system trust before switching users"

  for text in [dockerfile, ci]:
    doAssert text.wrongSize.len == 0, "not a SHA-256: " & text.wrongSize.join(", ")
  for name in [
    "NIM_VERSION", "NIM_NIGHTLY", "NIM_SHA256_LINUX_X64", "NIM_SHA256_LINUX_ARM64",
    "NIM_SHA256_WINDOWS_X64",
  ]:
    let
      here = dockerfile.setting("ARG " & name & "=")
      used = ci.setting("  " & name & ": ")
    doAssert here.len > 0, "the Dockerfile has no ARG " & name
    doAssert used == here, name & ": ci.yml has " & used & ", the Dockerfile " & here
  # Windows takes its archive from the same two places, under a name of its own at each.
  let linux = dockerfile.addresses
  doAssert linux.len == 2, "the Dockerfile does not name two places for Nim"
  let expected =
    linux &
    @[
      linux[0].replace("-${a}.tar.xz", "_x64.zip"),
      linux[1].replace("-${a}.tar.xz", "-windows_x64.zip"),
    ]
  doAssert ci.addresses == expected,
    "ci.yml gets Nim from " & $ci.addresses & ", the Dockerfile from " & $linux
  for line in ci.splitLines:
    doAssert "setup-nim-action" notin line.split('#')[0],
      "ci.yml takes Nim from setup-nim-action, not from the addresses the Dockerfile has"
  let nim = dockerfile.setting("ARG NIM_VERSION=")
  doAssert ci.buildsContainer, "CI does not build contrib/devcontainer"

  let there = dockerfile.installed
  for package in ci.installed:
    doAssert package in there, "CI installs " & package & ", the Dockerfile does not"

  doAssert unixLines(folder / "README.md").names("Nim " & nim),
    "contrib/devcontainer/README.md does not name Nim " & nim
  let readme = unixLines(root / "README.md")
  doAssert "](contrib/devcontainer/README.md)" in readme,
    "README.md does not link to contrib/devcontainer/README.md"
  doAssert readme.names("contrib/devcontainer"),
    "README.md does not tell of contrib/devcontainer"

when isMainModule: main()
