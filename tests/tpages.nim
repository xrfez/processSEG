## Checks local documentation links, page reachability, README length and the generated reference.
## tests/tdocs.nim compiles and runs the examples.
##
## Seen to fail with a missing file or heading, an unlinked page, an overlong README,
## an absent index link and a doc comment changed without regeneration. The original
## generator template also failed the transitive single-name export fixture.
## Without the final LF adjustment, a 120-line README failed the length check.
## The reference also goes stale when a module's opening sentence changes. The fixture checks
## a wrapped lent signature without JSON documentation, a module description with two sentences,
## and a heading with an uppercase accented letter. A page citing "D14" fails too.
##
## The fixture also failed without the comment from a template body, with the compiler's
## "`gensym" names left in, with Inf and NaN printed as bits, and with the text of `std/options`
## in the page.
## A missing public comment, a disabled source fallback, and HTML in place of raw comments
## each fail the API checks.
##
## The module sentence holds a quote and an `&lt;`: the contents must show them as written,
## not as HTML entities. A routine whose only `##` is on a parameter, and a const whose
## string holds "## ", both lack a doc comment, so both must be listed as undocumented.

import std/[algorithm, os, sets, strutils, tables, uri]
from std/unicode import Rune, `$`, runes, size, toLower
import ../tools/apidoc

const ReadmeLines = 120

iterator prose(page: string): string =
  ## Yield lines outside fenced code blocks.
  var open = ""
  for line in readFile(page).splitLines:
    let bare = line.strip
    var mark = ""
    if bare.startsWith("```") or bare.startsWith("~~~"):
      mark = bare[0].repeat(bare.len - bare.strip(trailing = false, chars = {bare[0]}).len)
    if open.len == 0 and mark.len > 0:
      open = mark
    elif open.len > 0 and mark.startsWith(open) and bare == mark:
      open = ""
    elif open.len == 0:
      yield line

proc links(page: string): seq[tuple[path, anchor: string]] =
  ## Collect local inline links, including links to headings on the same page.
  for line in page.prose:
    var at = line.find("](")
    while at >= 0:
      let stop = line.find(')', at)
      if stop < 0:
        break
      let target = line[at + 2 ..< stop]
      if target.len > 0 and ':' notin target and not target.startsWith("//"):
        let parts = target.split('#', 1)
        result.add (decodeUrl(parts[0], decodePlus = false),
          if parts.len == 2: decodeUrl(parts[1], decodePlus = false) else: "")
      at = line.find("](", stop)

proc anchors(page: string): HashSet[string] =
  ## Heading anchors used by the repository's Markdown pages.
  var counts: CountTable[string]
  for line in page.prose:
    if line.startsWith("#"):
      let heading = line.strip(chars = {'#', ' '})
      var slug = ""
      for letter in heading.runes:
        if letter.size > 1:
          slug.add $letter.toLower
        else:
          let c = char(int(letter)).toLowerAscii
          case c
          of ' ': slug.add '-'
          of 'a'..'z', '0'..'9', '-', '_': slug.add c
          else: discard
      let n = counts[slug]
      result.incl (if n == 0: slug else: slug & "-" & $n)
      counts.inc slug

proc citesDecision(line: string): bool =
  ## Whether `line` cites an entry (a D and its number) of a file that is not in the repository.
  for word in line.split(AllChars - Letters - Digits):
    if word.len > 1 and word[0] == 'D' and word.allCharsInSet({'D'} + Digits):
      return true

proc checkExports(root: string) =
  let fixture = root / ".scratch" / ("apidoc-exports-" & $getCurrentProcessId())
  let src = fixture / "src"
  createDir(src)
  defer:
    removeDir(fixture)
  let page = fixture / "headings.md"
  writeFile(page, "# Échelle 2\n")
  doAssert "échelle-2" in page.anchors, "a Unicode heading anchor must be lowercase"
  writeFile(src / "processSEG.nim", """
import std/options
import a as renamed, b
export options
export renamed except privateProc,
  alsoPrivate
{.push raises: [].}
export b.single
{.pop.}

proc undocumented*(): int = 0
proc last*(): int =
  ## The umbrella can declare names too.
  1
""")
  writeFile(src / "a.nim", """
## The first sentence has a "quote" and an &lt; sign. The rest stays in the module.

import c
export transitive

proc exposed*(): int =
  ## A name from the aliased module.
  ##
  ## | Unit | Meaning |
  ## | --- | --- |
  ## | ms | [Time](https://example.org/time) |
  1
proc privateProc*(): int = 2
proc alsoPrivate*(): int = 3
proc parameterOnly*(first: int, ## The first row.
    last: int): int =
  last - first
const Heading* = "## Usage"

type Window* = object
  ## A time window.
  first*: float64 = -Inf
  last*: float64 = Inf
  guide*: float64 = NaN

type Bounds* = object
  upper*: int ## The upper bound.

template accessors(name, field: untyped, T: typedesc,
    what: string) =
  func name*(w: Window): lent T {.inline.} =
    ## Reads the bound.
    w.field

  func name*(w: var Window): var T {.inline.} =
    ## Edits the bound in place.
    w.field

accessors(opening, first, float64, "start")
accessors(closing, last, float64,
  "end")
""")
  writeFile(src / "b.nim", """
proc single*(): int =
  ## The explicitly re-exported name.
  1
proc single*(rows: seq[int];
    row: int): lent int = # The comment belongs to this overload.
  ## Borrows an element from the sequence.
  rows[row]
proc spare*(): int = 2
""")
  writeFile(src / "c.nim", """
proc transitive*(): int =
  ## Re-exported by the aliased module.
  1
proc unused*(): int = 2
""")
  var bare: seq[string]
  let api = apiText(fixture, bare)
  doAssert "### `exposed`" in api, "an export through an import alias is missing"
  when (NimMajor, NimMinor) >= (2, 4):
    doAssert "| ms | [Time](https://example.org/time) |" in api,
      "a table or link was lost from a doc comment"
  doAssert "### `privateProc`" notin api and "### `alsoPrivate`" notin api,
    "an export exclusion was ignored"
  doAssert "### `single`" in api and "### `spare`" notin api,
    "a qualified export must select only the requested name"
  doAssert "Borrows an element from the sequence." in api,
    "a lent return type hides its doc comment"
  doAssert "- [a](#a) The first sentence has a \"quote\" and an &lt; sign.\n" in api,
    "a module's first sentence is missing from the contents or is HTML-escaped"
  for name in ["opening", "closing"]:
    doAssert "func " & name & "(w: Window): lent float64\n```\n\nReads the bound.\n" in api,
      "a template-made reader lacks its plain signature or comment: " & name
    doAssert "func " & name & "(w: var Window): var float64\n```\n\nEdits the bound in place.\n" in
      api, "a template-made editor lacks its plain signature or comment: " & name
  doAssert "gensym" notin api, "a compiler-made name is in a signature"
  doAssert "first*: float64 = -Inf" in api and "last*: float64 = Inf" in api and
    "guide*: float64 = NaN" in api, "an Inf or NaN default is printed as bits"
  doAssert "\n- `isSome`\n" in api and
    "[std/options](https://nim-lang.org/docs/options.html)" in api,
    "the names of a standard module must be listed with a link to its page"
  doAssert "### `isSome`" notin api and "optional value" notin api,
    "the text of Nim's own library must stay out of the page"
  doAssert "### `last`" in api, "a name declared in the umbrella is missing"
  doAssert "### `transitive`" in api and "### `unused`" notin api,
    "a transitive single-name export must select only the requested name"
  doAssert bare == @["parameterOnly", "Heading", "undocumented"],
    "wrong list of undocumented symbols: " & $bare

proc main*() =
  let root = currentSourcePath().parentDir.parentDir
  checkExports(root)
  let index = root / "docs" / "index.md"
  var pages = @[root / "README.md"]
  for page in walkDirRec(root / "docs"):
    if page.endsWith(".md"):
      pages.add page

  pages.sort()
  var byPage: Table[string, seq[tuple[path, anchor: string]]]
  var headings: Table[string, HashSet[string]]
  for page in pages:
    for line in lines(page):
      doAssert not line.citesDecision,
        page.relativePath(root) & " cites a decision the reader cannot look up: " & line
    byPage[page] = page.links
    for link in byPage[page]:
      let target = if link.path.len == 0: page else: normalizedPath(page.parentDir / link.path)
      doAssert fileExists(target) or dirExists(target),
        page.relativePath(root) & " links to " & link.path & ", which is not there"
      if link.anchor.len > 0 and target.endsWith(".md"):
        if target notin headings:
          headings[target] = target.anchors
        doAssert link.anchor in headings[target],
          page.relativePath(root) & " links to missing heading #" & link.anchor &
            " in " & target.relativePath(root)

  var reached = [index].toHashSet
  var next = @[index]
  while next.len > 0:
    let page = next.pop
    for link in byPage[page]:
      let target = normalizedPath(page.parentDir / link.path)
      if target in byPage and not reached.containsOrIncl(target):
        next.add target
  let readmePath = root / "README.md"
  for page in pages:
    if page != readmePath:
      doAssert page in reached,
        page.relativePath(root) & " cannot be reached from docs/index.md"

  let readme = readFile(readmePath)
  let lineCount = readme.countLines - ord(readme.endsWith('\n'))
  doAssert lineCount <= ReadmeLines,
    "README.md has over " & $ReadmeLines & " lines: move detail to docs/"
  var linksToIndex = false
  for link in byPage[readmePath]:
    if normalizedPath(root / link.path) == index:
      linksToIndex = true
  doAssert linksToIndex, "README.md does not lead to docs/index.md"

  when (NimMajor, NimMinor) >= (2, 4):
    var bare: seq[string]
    let api = apiText(root, bare)
    doAssert bare.len == 0, "public symbols without a doc comment: " & bare.join(", ")
    when not defined(windows): # the compiler words some effects by platform
      doAssert readFile(root / "docs" / "api.md").replace("\r\n", "\n") == api,
        "docs/api.md is out of date: run `nim apidoc`"

when isMainModule: main()
