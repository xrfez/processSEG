## Reading and writing velocity picks: VELF cards, HANDVEL blocks and CSV, as
## `VelocityPick`s (`velocity/model`), ready for `initVelocityField`.
##
## ```nim
## let picks = readVelocities("line12.velf")     # detects the format
## let field = initVelocityField(picks, dtMs = 4, tMaxMs = 6000)
## ```
##
## Every pick's pairs are RMS knots `(tMs, vrms)` (see `rmsVelocity`); a
## time that does not increase is reported with its line and location.
## Errors raise `ValueError` naming the line (1-based). Lines starting with
## `*` or `#`, and blank lines, are comments everywhere.
##
## **Refused values.** A file uses one kind of location. A location value
## that is NaN or infinite is refused in every format. So is a velocity below
## `MinPickVelocity` (100 distance units per second, under any medium's in
## m/s or ft/s): it means a misread file, not a slow rock. The usual cause
## is a CSV written with decimal commas (`100,0,1500,5` is CDP 100, 0 ms,
## 1500.5 m/s, and reads as a 3D pick of 5 m/s at 1500 ms); others are a
## time and a velocity swapped, or velocities in km/s (convert them: the
## library works in the file's coordinate units per second). Velocity
## functions built in code (`rmsVelocity`) have no such bound.
##
## **HANDVEL** (ProMAX-style export): a `HANDVEL` card with the location,
## one number (a CDP) or two (inline, crossline), followed by lines of
## `t v` pairs, until the next `HANDVEL` or any other card:
##
##     HANDVEL     1001
##             0     1500      500     1800
##          1000     2100
##
## **VELF** (Western cards): `VELF` cards of whitespace-separated numbers.
## A card with an odd count starts a new function, its first number the
## CDP; a card with an even count continues the previous one. CDPs must
## increase through the file. That catches a continuation card that lost a
## number (its first time reads as a CDP) when a function with a smaller
## CDP follows it. It cannot catch one that no function follows (the
## file's last card) or whose first time is below the next CDP: the card
## then reads as one more function, at a "CDP" that is a time. The count of
## picks and their CDPs show it; compare them with the line's. Other cards
## (`SPNT`, `LINE`, …) are skipped. Fixed-column cards whose fields touch
## (a 5-digit time next to a 5-digit velocity) and card sequence numbers in
## columns 73–80 are not supported:
##
##     VELF       101       0   1500    500   1800   1000   2100
##     VELF                2000   2500
##
## **CSV** files use `cdp,tMs,vrms`, `inline,crossline,tMs,vrms` or
## `x,y,tMs,vrms`, with one knot per line. Rows of one location may be
## anywhere in the file, and their times must increase in file order. The
## columns are read in these orders whatever the header says. Map positions
## need a header with `x` and `y` as the first two of four columns, in any
## case, each with or without a unit in brackets (`x (m),y (m),tMs,vrms`); a
## header that names `x` or `y` in another way is refused. Otherwise the
## header is optional and its names are free: four columns under names that
## are not known (`Easting,Northing,t,v`) are read as inline and crossline.

import std/[algorithm, math, os, sets, strutils, tables]
from std/unicode import runeOffset
import parseSEG/common/outputfile
import model

type
  VelocityFormat* = enum
    ## The text format used to write velocity picks.
    vfHandvel ## HANDVEL blocks by CDP or inline/crossline.
    vfVelf    ## VELF cards by CDP.
    vfCsv     ## CSV by CDP, inline/crossline or map position.

  PlaceKind = enum
    pkCdp = "CDP"
    pkGrid = "inline/crossline"
    pkMap = "x/y"

const
  MinPickVelocity* = 100.0
    ## The least velocity a pick file may hold, in distance units per second.
    ## Readers and writers refuse smaller velocities (see the module
    ## documentation).
  ColumnWidth = 8 # of every number and card name in a written HANDVEL or VELF file
  HandvelPairs = 4 # a line
  VelfPairs = 3 # a card: a fourth would reach columns 73-80, the sequence number's

proc parseError(line: int, msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, "line " & $line & ": " & msg)

func isComment(s: string): bool =
  s.len == 0 or s[0] in {'*', '#'}

func isNumber(t: string): bool =
  try:
    discard parseFloat(t)
    true
  except ValueError:
    false

func isCard(t: string): bool =
  ## A card name (`LINE`, `END`): a word that is not a number, so `nan` and
  ## `inf` are not cards.
  t.len > 0 and t[0] in Letters and not t.isNumber

func quoted(t: string): string =
  ## `t` in quotes for a message, cut to its first 40 characters.
  let cut = if t.len <= 40: -1 else: t.runeOffset(40)       # which fails on an empty string
  if cut < 0: "'" & t & "'" else: "'" & t.substr(0, cut - 1) & "…'"

proc numbers(tokens: openArray[string], line: int): seq[float64] =
  for t in tokens:
    try:
      result.add parseFloat(t)
    except ValueError:
      parseError(line, t.quoted & " is not a number")

func num(x: float64): string =
  ## `x` as written in a CSV file and in messages: the shortest digits that
  ## read back as `x`, and 1001, not 1001.0.
  if x == floor(x) and abs(x) < 1e15: $int64(x) else: $x

type Builder = object
  ## The pick being read: its location, its knots and its first line.
  cdp, il, xl, x, y: float64
  line: int
  knots: seq[VelocityKnot]
  open: bool
  csv: bool ## From a CSV: a too small velocity is most likely a decimal comma.

func where(b: Builder): string =
  if not b.x.isNaN: "x " & num(b.x) & ", y " & num(b.y)
  elif b.il.isNaN: "cdp " & num(b.cdp)
  else: "inline " & num(b.il) & ", crossline " & num(b.xl)

proc addKnot(b: var Builder, tMs, vrms: float64, line: int) =
  ## Checks the knot here, so that an error names its own line.
  let at = b.where
  if tMs.classify in {fcNan, fcInf, fcNegInf} or tMs < 0:
    parseError(line, at & ": a time must be finite and ≥ 0, got " & $tMs)
  if b.knots.len > 0 and not (tMs > b.knots[^1].tMs):
    parseError(line, at & ": time " & num(tMs) & " after " & num(b.knots[
        ^1].tMs) &
      " (times must increase)")
  if vrms.classify in {fcNan, fcInf, fcNegInf} or vrms <= 0:
    parseError(line, at & ": a velocity must be finite and positive, got " & $vrms)
  if vrms < MinPickVelocity:
    parseError(line, at & ": a velocity of " & num(vrms) & " is below " &
      num(MinPickVelocity) & ": " & (if b.csv: "a decimal comma (fields are " &
      "separated by commas, decimals written with a point), " else: "") &
      "a time and a velocity swapped, or velocities not in distance units " &
      "per second?")
  b.knots.add VelocityKnot(tMs: tMs, vrms: vrms)

proc addPairs(b: var Builder, xs: openArray[float64], line: int) =
  if xs.len mod 2 != 0:
    parseError(line, "an odd count of numbers (" & $xs.len &
      "): times and velocities come in pairs")
  for i in countup(0, xs.len - 2, 2):
    b.addKnot(xs[i], xs[i + 1], line)

proc finish(b: var Builder, picks: var seq[VelocityPick]) =
  if not b.open: return
  b.open = false
  let at = b.where
  if b.knots.len == 0:
    parseError(b.line, at & " has no time-velocity pairs")
  try:
    picks.add VelocityPick(cdp: b.cdp, inline: b.il, crossline: b.xl, x: b.x, y: b.y,
      velocity: rmsVelocity(b.knots))
  except ValueError as e:
    parseError(b.line, at & ": " & e.msg)
  b.knots.setLen 0

proc start(b: var Builder, loc: openArray[float64], line: int, mapPosition = false) =
  # A NaN or infinite location is not a place: `nan` and `1e400` parse as
  # numbers, and would only fail later, in the field, without a line.
  for x in loc:
    if x.isNaN: parseError(line, "a NaN location")
    if x.classify in {fcInf, fcNegInf}: parseError(line, "an infinite location")
  b.open = true
  b.line = line
  b.cdp = NaN
  b.il = NaN
  b.xl = NaN
  b.x = NaN
  b.y = NaN
  case loc.len
  of 1: b.cdp = loc[0]
  of 2:
    if mapPosition:
      b.x = loc[0]
      b.y = loc[1]
    else:
      b.il = loc[0]
      b.xl = loc[1]
  else: parseError(line, "a location is one number (cdp) or two (inline, " &
      "crossline), got " & $loc.len)

func withoutBom(text: string): string =
  ## `text` without a leading UTF-8 byte-order mark (editors on Windows write
  ## one).
  if text.startsWith("\xEF\xBB\xBF"): text[3 .. ^1] else: text

proc parseHandvel*(text: string): seq[VelocityPick] =
  ## Reads picks from HANDVEL blocks. Each card gives a CDP or inline and
  ## crossline, followed by pairs of time in ms and RMS velocity in distance
  ## units per second. Raises `ValueError` for malformed blocks or numbers, a
  ## mix of CDP and inline/crossline blocks, non-finite locations, invalid or
  ## non-increasing times, and invalid velocities, including values below
  ## `MinPickVelocity`.
  let text = text.withoutBom
  var b: Builder
  var locationColumns = 0
  var lineNo = 0
  for raw in text.splitLines:
    inc lineNo
    let s = raw.strip
    if s.isComment: continue
    let tokens = s.splitWhitespace
    if tokens[0].cmpIgnoreCase("HANDVEL") == 0:
      b.finish(result)
      b.start(numbers(tokens.toOpenArray(1, tokens.high), lineNo), lineNo)
      if locationColumns notin [0, tokens.len - 1]:
        parseError(lineNo, "HANDVEL uses one place kind per file (CDP or inline/crossline)")
      locationColumns = tokens.len - 1
    elif tokens[0].isCard:
      b.finish(result)
    elif not b.open:
      parseError(lineNo, "numbers outside a HANDVEL block")
    else:
      b.addPairs(numbers(tokens, lineNo), lineNo)
  b.finish(result)

proc parseVelf*(text: string): seq[VelocityPick] =
  ## Reads picks from VELF cards with whitespace-separated numbers. An odd
  ## count starts a function with its CDP, followed by time and RMS velocity
  ## pairs. An even count continues it. Raises `ValueError` naming the line
  ## for malformed cards or numbers, non-finite or non-increasing CDPs,
  ## invalid or non-increasing times, and invalid velocities, including
  ## values below `MinPickVelocity`. Times are in ms.
  let text = text.withoutBom
  var b: Builder
  var lineNo = 0
  for raw in text.splitLines:
    inc lineNo
    let s = raw.strip
    if s.isComment: continue
    let tokens = s.splitWhitespace
    if tokens[0].cmpIgnoreCase("VELF") != 0: continue
    let xs = numbers(tokens.toOpenArray(1, tokens.high), lineNo)
    if xs.len == 0: continue # a bare card
    if xs.len mod 2 == 1:
      if b.open and xs[0] <= b.cdp: # a NaN cdp: reported by `start`
        parseError(lineNo, "cdp " & num(xs[0]) & " after cdp " & num(b.cdp) &
          ": VELF cdps must increase (or is this a continuation card with an " &
          "odd count of numbers?)")
      b.finish(result)
      b.start(xs.toOpenArray(0, 0), lineNo)
      b.addPairs(xs.toOpenArray(1, xs.high), lineNo)
    elif not b.open:
      parseError(lineNo, "a VELF continuation card (an even count of " &
        "numbers) before the first function")
    else:
      b.addPairs(xs, lineNo)
  b.finish(result)

func isMapName(field, name: string): bool =
  ## Whether a header field is `name`, alone or before a unit in brackets:
  ## `x`, `X (m)`, `x[ft]`.
  let bracket = field.find({'(', '['})
  let bare = if bracket < 0: field else: field.substr(0, bracket - 1).strip
  bare.cmpIgnoreCase(name) == 0

proc parseVelocityCsv*(text: string): seq[VelocityPick] =
  ## Reads RMS velocity knots from `cdp,tMs,vrms`, `inline,crossline,tMs,vrms`
  ## or, with that header, `x,y,tMs,vrms` CSV. Other headers are optional.
  ## Raises `ValueError` for mixed kinds of place, a header that names `x` or
  ## `y` other than as the first two of four columns, wrong column counts, bad
  ## numbers, non-finite locations, invalid or non-increasing times at a
  ## location, and invalid velocities, including values below `MinPickVelocity`.
  let text = text.withoutBom
  var builders: seq[Builder]
  var index = initTable[(float64, float64), int]()
  var cols = 0
  var lineNo = 0
  var mapPosition = false
  for raw in text.splitLines:
    inc lineNo
    let s = raw.strip
    if s.isComment: continue
    var fields = s.split(',')
    for f in fields.mitems: f = f.strip
    if cols == 0:
      if fields.len notin [3, 4]:
        parseError(lineNo, "a velocity CSV has 3 columns (cdp,tMs,vrms) or 4 " &
          "(inline,crossline,tMs,vrms or x,y,tMs,vrms), got " & $fields.len &
          ". Use one place kind per file")
      cols = fields.len
      var header = false
      for f in fields:
        if f.isCard: header = true # a name, not a number or an empty field
      if header:
        var kinds: set[PlaceKind]
        for f in fields:
          case f.toLowerAscii
          of "cdp": kinds.incl pkCdp
          of "inline", "crossline": kinds.incl pkGrid
          elif f.isMapName("x") or f.isMapName("y"): kinds.incl pkMap
        if kinds.card > 1:
          parseError(lineNo, "CSV uses one place kind per file (CDP, inline/crossline or x/y)")
        mapPosition = pkMap in kinds
        if mapPosition and not (cols == 4 and fields[0].isMapName("x") and
            fields[1].isMapName("y")):
          parseError(lineNo, "map positions need the header x,y,tMs,vrms (a unit in " &
            "brackets may follow x and y)")
        continue
    if fields.len != cols:
      parseError(lineNo, $fields.len & " columns, the file has " & $cols &
        ". Use one place kind per file")
    let xs = numbers(fields, lineNo)
    let key = if cols == 3: (xs[0], 0.0) else: (xs[0], xs[1])
    var i = -1
    if not (key[0].isNaN or key[1].isNaN): # NaN ≠ NaN as a key: `start` reports it
      i = index.getOrDefault(key, -1)
    if i < 0:
      i = builders.len
      builders.add Builder(csv: true)
      builders[i].start(xs.toOpenArray(0, cols - 3), lineNo, mapPosition)
      index[key] = i
    builders[i].addKnot(xs[cols - 2], xs[cols - 1], lineNo)
  for b in builders.mitems:
    b.finish(result)

proc parseVelocities*(text: string): seq[VelocityPick] =
  ## Picks in any of the three formats: HANDVEL when a `HANDVEL` card comes
  ## first, VELF when a `VELF` card does, CSV otherwise. Raises `ValueError`
  ## as the format's parser.
  let text = text.withoutBom
  for raw in text.splitLines:
    let s = raw.strip
    if s.isComment: continue
    let first = s.splitWhitespace[0]
    if first.cmpIgnoreCase("HANDVEL") == 0: return parseHandvel(text)
    if first.cmpIgnoreCase("VELF") == 0: return parseVelf(text)
    if first.isCard and ',' notin s: continue # another card (LINE, SPNT)
    break
  parseVelocityCsv(text)

proc readVelocities*(path: string): seq[VelocityPick] =
  ## `parseVelocities` on the file at `path`. Raises `IOError` when it
  ## cannot be read, and `ValueError` as the parsers.
  parseVelocities(readFile(path))

proc pickError(pickNo: int, msg: string) {.noinline, noreturn.} =
  raise newException(ValueError, "pick " & $pickNo & ": " & msg)

proc placeKind(p: VelocityPick, pickNo: int): PlaceKind =
  let cdp = not p.cdp.isNaN
  let grid = not (p.inline.isNaN and p.crossline.isNaN)
  let mapPosition = not (p.x.isNaN and p.y.isNaN)
  if ord(cdp) + ord(grid) + ord(mapPosition) != 1:
    pickError(pickNo, "needs one place kind (CDP, inline/crossline or x/y)")
  if cdp: result = pkCdp
  elif grid: result = pkGrid
  else: result = pkMap

func cardNumber(x: float64, what: string, pickNo: int, room = ColumnWidth - 1): string =
  ## The whole number `x` right-aligned in a column of a HANDVEL or VELF
  ## file. More than `room` characters are refused: they would touch the
  ## number before.
  let limit = float64(10 ^ room)
  if x >= limit or x <= -limit / 10: # a minus sign takes one of the characters
    pickError(pickNo, what & " " & num(x) & " does not fit the " & $ColumnWidth &
      "-character columns of HANDVEL and VELF. Write CSV")
  align($int64(x), ColumnWidth)

func cardLocation(p: VelocityPick, kind: PlaceKind, pickNo: int): string =
  ## The location's columns in a HANDVEL or VELF file.
  let names = if kind == pkCdp: @["CDP"] else: @["inline", "crossline"]
  let values = if kind == pkCdp: @[p.cdp] else: @[p.inline, p.crossline]
  for i, x in values:
    if x != round(x):
      pickError(pickNo, names[i] & " " & num(x) &
        " is not whole. HANDVEL and VELF hold whole numbers. Write CSV")
    # A card name shorter than its column stands before the first number.
    result.add cardNumber(x, names[i], pickNo, if i == 0: ColumnWidth else: ColumnWidth - 1)

func cards(location: string, knots: openArray[VelocityKnot], format: VelocityFormat,
    pickNo: int): string =
  ## One function as HANDVEL lines or VELF cards, rounded to whole numbers.
  let perLine = if format == vfHandvel: HandvelPairs else: VelfPairs
  if format == vfHandvel: result = "HANDVEL".alignLeft(ColumnWidth) & location & "\n"
  for i, k in knots:
    if format == vfVelf and i mod perLine == 0:
      result.add "VELF".alignLeft(ColumnWidth)
      result.add(if i == 0: location else: spaces(ColumnWidth))
    let tMs = round(k.tMs)
    if i > 0 and tMs == round(knots[i - 1].tMs):
      pickError(pickNo, "the times " & num(knots[i - 1].tMs) & " and " & num(k.tMs) &
        " ms both round to " & num(tMs) & " ms. HANDVEL and VELF hold whole milliseconds. " &
        "Write CSV")
    result.add cardNumber(tMs, "time", pickNo)
    result.add cardNumber(round(k.vrms), "velocity", pickNo)
    if i mod perLine == perLine - 1 or i == knots.high: result.add "\n"

proc writeVelocities*(picks: openArray[VelocityPick], format: VelocityFormat): string =
  ## Writes picks as text: locations, times in ms and velocities in distance
  ## units per second.
  ##
  ## CSV takes any location kind and writes the shortest digits that read back
  ## as the same number. HANDVEL (CDP or inline/crossline) and VELF (CDP, in
  ## increasing order) hold whole numbers right-aligned in 8-character columns,
  ## as other programs read them, with up to 4 pairs a line in HANDVEL and 3 a
  ## card in VELF. There a time is rounded to the nearest ms and a velocity to
  ## the nearest unit, so each changes by at most 0.5.
  ##
  ## An empty list gives empty text. Constants give one knot at 0 ms. Raises
  ## `ValueError` for a gradient, a velocity below `MinPickVelocity`, or a
  ## missing, non-finite, mixed, unsupported or duplicate location (HANDVEL
  ## permits repeated blocks at the same location). In HANDVEL and VELF also
  ## for a location that is not whole, two times of one function that round to
  ## the same ms, and a number too wide for its column: more than 7 characters,
  ## or 8 for the CDP or inline.
  var kind = pkCdp
  var seen: HashSet[(float64, float64)]
  var sorted: seq[(float64, string)] = @[]
  for i, p in picks:
    let pickNo = i + 1
    let here = p.placeKind(pickNo)
    if i == 0: kind = here
    elif here != kind:
      pickError(pickNo, "uses " & $here & ". Use one place kind per file (" & $kind & ")")
    if (format == vfVelf and here != pkCdp) or (format == vfHandvel and here == pkMap):
      let name = if format == vfVelf: "VELF" else: "HANDVEL"
      raise newException(ValueError, name & " cannot write " & $here & " locations")
    let (first, second) = case here
      of pkCdp: (p.cdp, 0.0)
      of pkGrid: (p.inline, p.crossline)
      of pkMap: (p.x, p.y)
    if first.classify in {fcNan, fcInf, fcNegInf} or
        second.classify in {fcNan, fcInf, fcNegInf}:
      pickError(pickNo, "needs finite " & $here & " coordinates")
    if format != vfHandvel and seen.containsOrIncl((first, second)):
      pickError(pickNo, "repeats a " & $here & " location")
    let knots = case p.velocity.kind
      of vkKnots: p.velocity.knots
      of vkConstant: @[VelocityKnot(tMs: 0, vrms: p.velocity.vrmsAt(0))]
      of vkGradient: pickError(pickNo, "is a gradient. A file needs RMS knots")
    for k in knots:
      if not (k.vrms >= MinPickVelocity):
        pickError(pickNo, "needs a finite velocity of at least " & num(MinPickVelocity) &
          " distance units per second, got " & num(k.vrms))
    case format
    of vfHandvel: result.add cards(p.cardLocation(here, pickNo), knots, format, pickNo)
    of vfVelf: sorted.add (first, cards(p.cardLocation(here, pickNo), knots, format, pickNo))
    of vfCsv:
      if i == 0:
        result = case here
          of pkCdp: "cdp,tMs,vrms\n"
          of pkGrid: "inline,crossline,tMs,vrms\n"
          of pkMap: "x,y,tMs,vrms\n"
      var location = num(first) & ","
      if here != pkCdp: location.add num(second) & ","
      for k in knots:
        result.add location & num(k.tMs) & "," & num(k.vrms) & "\n"
  sorted.sort()
  for (_, lines) in sorted: result.add lines

proc linkTarget(path: string): string =
  ## The file behind `path` when that is a symbolic link, or a chain of them:
  ## the last name, which need not exist yet. Windows: `path` (`expandSymlink`
  ## does nothing there).
  result = path
  when not defined(windows):
    var links = 0
    while result.symlinkExists:
      inc links
      if links > 40: # as Linux: more is a loop
        raise newException(IOError, "too many symbolic links: " & path)
      let next = result.expandSymlink
      if next.isAbsolute:
        result = next
      else:
        # Joined as text: `/` would drop a `..` after a linked folder.
        result = result.parentDir & "/" & next

proc writeVelocities*(path: string, picks: openArray[VelocityPick], format: VelocityFormat) =
  ## Writes the same text as the string overload to a new file next to
  ## `path`, which takes the name `path` once it is complete: after an error
  ## an existing file is as it was. The file keeps the permissions of the one
  ## it replaces. When `path` is a symbolic link, the file it points to is
  ## replaced (on Windows, the link itself). Raises `ValueError` for invalid
  ## picks, and `IOError` or `OSError` when the file cannot be written.
  let text = writeVelocities(picks, format)
  let target = path.linkTarget
  let part = createTempFor(target)
  try:
    let file = open(part, fmWrite)
    try:
      # Before the text: a private file's content is never readable by others.
      if fileExists(target): setFilePermissions(part, getFilePermissions(target))
      file.write(text)
    finally:
      file.closeChecked(target)
    moveFile(part, target)
  finally:
    discard tryRemoveFile(part)
