## The documentation's runnable examples compile and run.
## Seen to fail with the README example's fence changed to `nim fragment`, its band-pass or its
## `plan.apply` taken out, `st1` changed to `stKeep`, its loop started at 1000 and every trace
## written with the headers of trace 0.
## The bad-input cases fail without the README example's log or either early exit.
## The file-based lineqc command is compiled without its field data.
##
## Every fenced code block in the guides, README, index and limits whose info
## string is `nim` is a complete program and is
## compiled and run here, so the guides cannot go stale. Conventions for the pages:
##
## - ```` ```nim ```` blocks run; ```` ```nim skip ```` blocks (any info
##   string with a label after `nim`) are shown but not compiled; other
##   languages (`sh`, `text`) are ignored;
## - a block imports what it uses (`import parseSEG, processSEG`) and must
##   not import the test utilities: it builds its own data (synthetic
##   `TraceKeys` and `rowsOf(keys, numSamples)`, or a small SEG-Y written
##   with parseSEG's `openSeismicWriter`). The README's reads the reader's own file: the
##   `line.sgy` written here, and what it makes of it is checked here;
## - guide blocks can check their results with `doAssert`. The README has one runnable example.
##
## Each block becomes one module, `doc_<page>_<line>.nim` (`line`: the
## block's opening fence), imported in page order by one generated main
## program, so all the examples cost a single compile (about as long as one
## test file), and each block keeps its own module scope. Their top-level
## code runs at start-up, in that order, in one fresh scratch directory:
## blocks that write files use their own names. A compile error or a failed
## `doAssert` names the generated module, `doc_<page>_<fence line>.nim`, at
## the line of the page (the module is padded with blank lines to match). The program is built with the project's search paths (`src`,
## `tests`, and the Atlas paths of `nim.cfg`, made absolute) and with this
## test's own `-d:release`, `-d:danger` or `-d:addressSanitizer`, so
## `nim test`, `nim testRelease` and `nim asan` run the examples in each
## mode.
##
import std/[algorithm, assertions, math, os, osproc, strutils]
import parseSEG

const
  LineTraces = 1200 ## More than one block of the README example.
  LineSamples = 1001

proc writeLine(path: string) =
  ## A Rev 0 SEG-Y of 16-bit whole numbers at 2 ms: 30 Hz under a 2 Hz swell 30 times as strong.
  var w = openSeismicWriter(path,
    SegyOutputOptions(revision: SegyRevision(major: 0, minor: 0), format: st3))
  var x = newSeq[float32](LineSamples)
  for j in 0 ..< x.len:
    let t = float64(j) * 0.002
    x[j] = float32(round(3000 * sin(2 * PI * 2 * t) + 100 * sin(2 * PI * 30 * t)))
  for i in 0 ..< LineTraces:
    var k = initTraceKeys()
    (k.offset, k.t0Ms, k.intervalUs, k.status) = (float64(i + 1), 0.0, 2000.0, tsLive)
    w.writeTrace(k, x)
  discard w.close()

proc checkFiltered(path: string) =
  ## The README example keeps the headers, removes the swell and brings the 30 Hz to an RMS of 1.
  var f = openSeismic(path, keys = true)
  doAssert f.len == LineTraces and f.maxSamples == LineSamples, "the README example lost traces"
  let x = f.readTraces(0 ..< f.len)
  for r in [0, LineTraces - 1]:
    doAssert f.traceKeys(r).offset == float64(r + 1), "the README example lost a header"
    var energy = 0.0
    var crossings = 0
    for j in 250 ..< 750: # one second
      energy += float64(x[r, j]) ^ 2
      if x[r, j] * x[r, j - 1] < 0: inc crossings
    doAssert abs(sqrt(energy / 500) - 1) < 0.05, "the README example's gain is off"
    doAssert crossings in 58 .. 62, "the README example's filter let the swell through"
  f.close()

proc main*() =
  const
    root = currentSourcePath().parentDir.parentDir
    guideDir = root / "docs" / "guide"

  type
    Snippet = object
      page: string ## Page name without `.md`.
      line: int    ## 1-based line of the opening fence.
      code: string

  proc fail(msg: string) {.noreturn.} =
    ## Stops with `msg`, keeping the scratch directory (the generated modules)
    ## for a look.
    quit "tdocs: " & msg

  proc run(cmd, what: string, dir = ""): string =
    ## Runs `cmd` in `dir`; fails with its output when it does not exit with 0.
    let (o, code) = execCmdEx(cmd, workingDir = dir)
    if code != 0:
      echo o
      fail what & " failed (exit code " & $code & "): " & cmd
    o

  proc snippets(path: string): seq[Snippet] =
    ## The runnable `nim` blocks of the Markdown file `path`, without the
    ## indentation of their fence (blocks inside list items).
    let page = path.splitFile.name
    var inBlock, keep = false
    var indent = 0
    var cur: Snippet
    let lines = readFile(path).splitLines
    for i, line in lines:
      let s = line.strip
      if not inBlock and s.startsWith("```"):
        inBlock = true
        indent = line.len - line.strip(trailing = false).len
        let info = s[3 .. ^1].splitWhitespace
        keep = info == @["nim"]
        cur = Snippet(page: page, line: i + 1)
      elif inBlock and s == "```":
        inBlock = false
        if keep: result.add cur
      elif inBlock and keep:
        let cut = min(indent, line.len - line.strip(trailing = false).len)
        cur.code.add line[cut .. ^1] & "\n"
    if inBlock: fail path & ": a code block is not closed"

  proc ident(s: string): string =
    for c in s: result.add(if c in IdentChars: c else: '_')

  proc nimPaths(): string =
    ## The project's search paths, absolute, for a program outside the tree.
    result = " --path:" & quoteShell(root / "src") & " --path:" & quoteShell(root / "tests")
    for line in readFile(root / "nim.cfg").splitLines:
      let s = line.strip
      if s == "--noNimblePath":
        result.add " --noNimblePath"
      elif s.startsWith("--path:"):
        result.add " --path:" & quoteShell(root / s["--path:".len .. ^1].strip(chars = {'"'}))

  proc modeFlags(): string =
    ## This test's build mode, passed on to the examples.
    when defined(danger): result.add " -d:danger"
    elif defined(release): result.add " -d:release"
    when defined(addressSanitizer):
      result.add " -d:addressSanitizer --debugger:native -d:noSignalHandler -d:useMalloc" &
        " --passC:-fsanitize=address --passC:-fno-omit-frame-pointer" &
        " --passL:-fsanitize=address --passL:-fno-omit-frame-pointer"

  let tmp = root / ".scratch" / ("processseg_tdocs_" & $getCurrentProcessId())
  removeDir(tmp)
  createDir(tmp)

  # ------------------------------------------------------------- examples --

  block guide_examples:
    var pages: seq[string]
    for f in walkFiles(guideDir / "*.md"): pages.add f
    pages.sort()
    let readme = root / "README.md"
    pages.add [readme, root / "docs" / "index.md", root / "docs" / "limits.md"]
    var all: seq[Snippet]
    for f in pages:
      let examples = snippets(f)
      if f == readme:
        doAssert examples.len == 1, "README.md must have one runnable Nim example"
      all.add examples
    doAssert all.len > 0, "no examples found in " & guideDir
    let gen = tmp / "nim"
    createDir(gen)
    var main = "## Generated by tests/tdocs.nim: runs the documentation examples.\n"
    for s in all:
      let name = "doc_" & ident(s.page) & "_" & $s.line
      # Padded so that a line of the module is the same line of the page.
      writeFile(gen / name & ".nim", "# " & s.page & ".md, the block at line " &
        $s.line & repeat('\n', s.line) & s.code)
      main.add "import " & name & "\n"
    writeFile(gen / "docs_main.nim", main)
    let exe = gen / "docs_main".addFileExt(ExeExt)
    discard run(getCurrentCompilerExe().quoteShell & " c --hints:off --warnings:off" &
      nimPaths() & modeFlags() & " -d:nimAllocStats --nimcache:" & quoteShell(tmp / "nimcache") &
      " -o:" & quoteShell(exe) & " " & quoteShell(gen / "docs_main.nim"),
      "compiling the guide examples (module doc_<page>_<fence line>)")
    let runDir = tmp / "run"
    createDir(runDir)
    writeLine(runDir / "line.sgy")
    discard run(quoteShell(exe), "running the guide examples (module doc_<page>_<fence line>)",
      runDir)
    checkFiltered(runDir / "line-filtered.sgy")
    let input = runDir / "line.sgy"
    let output = runDir / "line-filtered.sgy"
    let line = readFile(input)
    removeFile(output)
    # Cut the last trace short or leave only the SEG-Y file headers.
    for (size, reason) in [(line.len - 32, "fatal truncated"),
        (3600, "No traces in line.sgy.")]:
      writeFile(input, line[0..<size])
      let (message, code) = execCmdEx(quoteShell(exe), workingDir = runDir)
      doAssert not fileExists(output), "the README example wrote output for " & reason
      doAssert reason in message, "the README example did not report " & reason
      doAssert code != 0, "the README example succeeded despite " & reason
    echo "tdocs: ", all.len, " examples of ", pages.len, " documentation pages ok"

  discard run(getCurrentCompilerExe().quoteShell & " c --compileOnly --hints:off --warnings:off" &
    nimPaths() & modeFlags() & " --nimcache:" & quoteShell(tmp / "lineqc") & " " &
    quoteShell(root / "examples" / "lineqc.nim"), "compiling examples/lineqc.nim")

  removeDir(tmp)

when isMainModule: main()
