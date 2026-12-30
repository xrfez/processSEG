## Writes docs/api.md: every symbol `import processSEG` brings in, with its signature and its doc comment,
## as plain text for an editor, a repository page or a coding agent. The source is the doc comments:
## change those, then run `nim apidoc`. tests/tpages.nim fails when the page is out of date.
##
##   nim apidoc          # or: nim r tools/apidoc.nim
##
## Follows the umbrella's exports through modules, aliases, exclusions and single names. Names from
## Nim's own library are listed with a link to its page: their text changes with the compiler.
## Reports public names with no doc comment. A type documented through its fields or values counts.

import std/[algorithm, compilesettings, json, os, osproc, sequtils, strutils, tables]

const
  Main = "processSEG"
  NimDocs = "https://nim-lang.org/docs/"
  NimLib = querySetting(libPath)
  Literals = [("0x7FF0000000000000'f64", "Inf"), ("0x7FF7FFFFFFFFFFFF'f64", "NaN"),
    ("= -inf", "= -Inf")] ## What the compiler prints for them in a declaration.
  Routines = ["proc", "func", "iterator", "template", "macro", "converter"]
  RawComments = (NimMajor, NimMinor) >= (2, 4)

iterator statements(source, keyword: string): string =
  ## Join top-level statements across commas and import brackets.
  var statement = ""
  var brackets = 0
  for raw in source.splitLines:
    let line = raw.split('#', 1)[0].strip(leading = false)
    if line.startsWith(keyword & " "):
      statement = line.substr(keyword.len + 1).strip
      brackets = statement.count('[') - statement.count(']')
    elif statement.len > 0 and line.startsWith(" "):
      let part = line.strip
      statement.add " " & part
      brackets += part.count('[') - part.count(']')
    if statement.len > 0 and brackets == 0 and not statement.endsWith(","):
      yield statement
      statement.setLen(0)

proc imported(source: string): OrderedTable[string, string] =
  ## Map each local module name to its import path.
  for text in source.statements("import"):
    var folder = ""
    for part in text.replace("[", "[,").split(','):
      let item = part.strip
      if item.endsWith("["):
        folder = item[0 .. ^2]
      else:
        let words = item.strip(chars = {']', ' '}).split(" as ")
        let path = folder & words[0].strip
        result[words[^1].strip.split('/')[^1]] = path
        if item.endsWith("]"):
          folder = ""
  for text in source.statements("from"):
    let path = text.split(" import ", 1)[0]
    result[path.split('/')[^1]] = path

proc plain(html: string): string =
  ## The doc comment of `nim jsondoc`, back from HTML to Markdown.
  var text = html.multiReplace(
    ("<tt class=\"docutils literal\">", "`"),
    ("<tt>", "`"),
    ("</tt>", "`"),
    ("<li>", "\n- "),
    ("</p>", "\n\n"),
    ("<strong>", "**"),
    ("</strong>", "**"),
    ("<em>", "*"),
    ("</em>", "*"),
    ("<pre", "\n```\n<pre"),
    ("</pre>", "\n```\n"),
  )
  while true:
    let first = text.find('<')
    let last = text.find('>', first + 1)
    if first < 0 or last < 0:
      break
    text.delete(first .. last)
  text = text.multiReplace(
    ("&lt;", "<"), ("&gt;", ">"), ("&quot;", "\""), ("&#39;", "'"), ("&amp;", "&")
  )
  while "\n\n\n" in text:
    text = text.replace("\n\n\n", "\n\n")
  text.strip

proc withoutGensym(code: string): string =
  ## Parameters of a template-made declaration by their written names.
  const mark = "`gensym"
  result = code
  var at = result.find(mark)
  while at >= 0:
    var stop = at + mark.len
    while stop < result.len and result[stop] in Digits:
      inc stop
    result.delete(at ..< stop)
    at = result.find(mark, at)

proc signature(entry: JsonNode): (string, string) =
  ## The declaration without the compiler's notes on effects, and what it raises, in words.
  var code = entry["code"].getStr.strip
  if entry["type"].getStr notin ["skType", "skConst", "skVar", "skLet"]:
    for pragma in entry{"signature"}{"pragmas"}.getElems:
      let effect = pragma.getStr
      if effect.startsWith("raises: ["):
        let what = effect["raises: [".len .. ^2]
        result[1] = if what.len == 0: "Raises nothing." else: "Raises " & what & "."
    let inferred = code.rfind("{.")
    if inferred >= 0:
      code = code[0..<inferred].strip
  result[0] = code.withoutGensym.multiReplace(Literals)

proc sourceComment(lines: seq[string]; line: int): string =
  ## Nim can omit the doc comment of a one-expression `lent` or `var` routine.
  ## Scan its signature and stop before the next declaration at the same indentation.
  let first = line - 1
  let indent = lines[first].indentation
  for i in first..<lines.high:
    let header = lines[i].strip
    if i > first and lines[i].indentation <= indent:
      break
    let code = header.split(" #", 1)[0].strip(trailing = true)
    if code.endsWith("="):
      for j in i + 1..lines.high:
        let comment = lines[j].strip(trailing = false)
        if lines[j].indentation <= indent or not comment.startsWith("##"):
          break
        result.add comment.substr(if comment.startsWith("## "): 3 else: 2) & "\n"
      break
  result = result.strip

proc arguments(lines: seq[string]; first: int): seq[string] =
  ## The top-level arguments between the first parentheses from line index `first`.
  var depth = 0
  var item = ""
  for i in first ..< lines.len:
    for c in lines[i]:
      if c in {')', ']', '}'}:
        dec depth
        if depth == 0:
          result.add item.strip
          return
      if depth == 1 and c == ',':
        result.add item.strip
        item.setLen(0)
      elif depth > 0:
        item.add c
      if c in {'(', '[', '{'}:
        inc depth
    item.add ' '

proc templateComment(lines: seq[string]; line: int; code: string): string =
  ## The comment in a template body for the declaration `code`, which the template call at `line`
  ## (from 1) makes. Empty when `line` holds no such call.
  let call = lines[line - 1]
  let paren = call.find('(')
  if paren > 0:
    let header = "template " & call.substr(0, paren - 1) & "("
    var first = 0
    while first < lines.len and not lines[first].startsWith(header):
      inc first
    if first < lines.len:
      var names: seq[(string, string)]
      let values = lines.arguments(line - 1)
      for i, parameter in lines.arguments(first):
        if i < values.len:
          names.add (parameter.split(':', 1)[0], values[i])
      var i = first + 1
      while i < lines.len and (lines[i].len == 0 or lines[i].startsWith(" ")):
        var declared = lines[i].strip
        if declared.split(' ', 1)[0] in Routines:
          let start = i
          while not declared.endsWith("=") and i + 1 < lines.len:
            inc i
            declared.add " " & lines[i].strip
          declared = declared.split("{.", 1)[0].strip(chars = {' ', '='}).replace("*", "")
          for (name, value) in names:
            declared = declared.replaceWord(name, value)
          if declared.splitWhitespace == code.splitWhitespace:
            return sourceComment(lines, start + 1)
        inc i

proc description(htmlOrRaw: JsonNode): string =
  when RawComments:
    htmlOrRaw.getStr.strip
  else:
    htmlOrRaw.getStr.plain

proc unescaped(description: string): string =
  ## Decodes the entities that `nim jsondoc --raw` still writes into a module description.
  ## One pass, so `&amp;lt;` reads back as `&lt;`, as the author wrote it.
  description.multiReplace(("&lt;", "<"), ("&gt;", ">"), ("&quot;", "\""), ("&#39;", "'"),
    ("&amp;", "&"))

proc firstSentence(description: string): string =
  let paragraph = description.split("\n\n", 1)[0].splitWhitespace.join(" ")
  let stop = paragraph.find(". ")
  result = if stop >= 0: paragraph.substr(0, stop) else: paragraph

proc section(title: string; entries: seq[JsonNode]; lines: seq[string];
    bare: var seq[string]): string =
  if entries.len == 0:
    return
  result = "\n## " & title & "\n"
  if title == Main or title.startsWith(Main & "/"):
    result.add "\n[Module doc comments](../src/" & title & ".nim)\n"
  for entry in entries:
    let (code, raises) = entry.signature
    let name = entry["name"].getStr.strip(chars = {'`'})
    result.add "\n### `" & name & "`\n\n```nim fragment\n" & code & "\n```\n"
    var comment = entry{"description"}.description
    if comment.len == 0:
      let line = entry["line"].getInt
      comment = sourceComment(lines, line)
      if comment.len == 0:
        comment = templateComment(lines, line, code)
    if comment.len > 0:
      result.add "\n" & comment & "\n"
    elif entry["type"].getStr != "skType" or "## " notin code:
      bare.add name
    if raises.len > 0:
      result.add "\n" & raises & "\n"

proc nimSection(title: string; entries: seq[JsonNode]): string =
  ## The names of a module of Nim's own library, with a link to its page.
  result = "\n## " & title & "\n\nRe-exported from Nim's standard library, which documents " &
    "them: [" & title & "](" & NimDocs & title.substr("std/".len) & ".html).\n\n"
  var names: seq[string]
  for entry in entries:
    let name = entry["name"].getStr.strip(chars = {'`'})
    if name notin names:
      names.add name
      result.add "- `" & name & "`\n"

proc jsonDoc(root, scratch, source: string; project = false): string =
  result = scratch / source.splitFile.name
  var args = @[getCurrentCompilerExe(), "jsondoc", "--docCmd:skip", "--hints:off",
    "--warnings:off", "--nimcache:" & scratch / "cache", "--outdir:" & result]
  when RawComments: # Nim 2.2 does not recognize --raw.
    args.add "--raw"
  if project:
    args.add "--project"
  args.add source
  let (output, code) = execCmdEx(quoteShellCommand(args), workingDir = root)
  doAssert code == 0, "nim jsondoc failed for " & source & ":\n" & output

proc apiText*(root: string; bare: var seq[string]): string =
  ## Generates the reference for the umbrella module at `root`.
  ## Adds the names of undocumented declarations to `bare`.
  let src = root / "src"
  let main = src / Main.addFileExt("nim")
  let scratch = root / ".scratch" / (Main & "-apidoc-" & $getCurrentProcessId())
  defer:
    removeDir(scratch)
  let json = jsonDoc(root, scratch, main, project = true)
  var docs: Table[string, JsonNode]
  for path in walkDirRec(json):
    if path.endsWith(".json") and path.extractFilename != "theindex.json":
      let doc = parseFile(path)
      docs[normalizedPath(doc["orig"].getStr)] = doc

  var sections: Table[string, seq[JsonNode]]
  var sources: Table[string, string]
  var visited: seq[(string, string, seq[string])]
  proc resolve(path, source: string): seq[string] =
    # jsondoc --project omits dependencies outside the project.
    case path
    of "parseSEG":
      let deps = root / "deps" / "parseSEG" / "src" / "parseSEG"
      result = @[deps / "common" / "leapseconds.nim", deps / "segy" / "samples.nim"]
    of "std/options":
      result = @[NimLib / "pure" / "options.nim"]
    else:
      let local = normalizedPath(source.parentDir / path.addFileExt("nim"))
      let global = normalizedPath(src / path.addFileExt("nim"))
      if local in docs:
        result = @[local]
      elif global in docs:
        result = @[global]

  proc entries(source: string): seq[JsonNode] =
    if source notin docs:
      let dir = jsonDoc(root, scratch, source)
      docs[source] = parseFile(dir / source.extractFilename.changeFileExt("json"))
    result = docs[source]{"entries"}.getElems

  proc collect(source, only: string; excluded: seq[string]) =
    let key = (source, only, excluded)
    if key notin visited:
      visited.add key
      let title =
        if source.isRelativeTo(src):
          source.relativePath(src).changeFileExt("").replace(DirSep, '/')
        elif source.isRelativeTo(NimLib):
          "std/" & source.splitFile.name
        else:
          source.relativePath(root / "deps" / "parseSEG" / "src").changeFileExt("")
            .replace(DirSep, '/')
      var found = false
      for entry in entries(source):
        let name = entry["name"].getStr.strip(chars = {'`'})
        if (only.len == 0 or only == name) and name notin excluded:
          found = true
          if entry notin sections.mgetOrPut(title, @[]):
            sections[title].add entry
            sources[title] = source
      # The external modules above own the entries we use from them.
      if source.isRelativeTo(src) and (only.len == 0 or not found):
        let code = readFile(source)
        let imports = code.imported
        for statement in code.statements("export"):
          let parts = statement.split(" except ", 1)
          let hidden = if parts.len == 2: parts[1].split(',').mapIt(it.strip) else: @[]
          for item in parts[0].split(','):
            let name = item.strip(chars = {' ', '`'})
            let names = name.split('.', 1)
            if names[0] in imports:
              let symbol = if names.len == 2: names[1].strip(chars = {'`'}) else: only
              if only.len == 0 or symbol == only:
                for path in resolve(imports[names[0]], source):
                  collect(path, symbol, excluded & hidden)
            elif (only.len == 0 or name == only) and name notin excluded:
              for path in imports.values:
                for candidate in resolve(path, source):
                  for entry in entries(candidate):
                    if entry["name"].getStr.strip(chars = {'`'}) == name:
                      collect(candidate, name, excluded)
                      break

  collect(main, "", @[])
  result = "# " & Main & " API reference\n\n" &
    "The public names from `import " & Main & "`. Generated by `nim apidoc` " &
    "from doc comments. For tasks and examples, see the [documentation index](index.md).\n\n" &
    "## Contents\n\n"
  var titles = toSeq(sections.keys)
  titles.sort()
  for title in titles:
    let anchor = title.toLowerAscii.replace("/", "")
    let summary =
      if title.startsWith("std/"): "Names from Nim's standard library."
      else: docs[sources[title]]{"moduleDescription"}.description.unescaped.firstSentence
    result.add "- [" & title & "](#" & anchor & ")"
    if summary.len > 0:
      result.add " " & summary
    result.add "\n"
  for title in titles:
    if title.startsWith("std/"):
      result.add nimSection(title, sections[title])
    else:
      result.add section(title, sections[title], readFile(sources[title]).splitLines, bare)

proc apiText*(root: string): string =
  ## Generates the reference for the umbrella module at `root`.
  var bare: seq[string]
  apiText(root, bare)

when isMainModule:
  let root = currentSourcePath().parentDir.parentDir
  var bare: seq[string]
  writeFile(root / "docs" / "api.md", apiText(root, bare))
  echo "docs/api.md written"
  if bare.len > 0:
    echo "public symbols without a doc comment: ", bare.deduplicate.join(", ")
