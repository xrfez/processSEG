## Velocity readers and writers by CDP, inline/crossline and map coordinates.
## The old CSV reader stored x and y as inline and crossline. Removing the
## format checks, numeric precision, rename, or cleanup breaks the corresponding
## round trips and refusal checks below.
## The old writer made every file private (0600), replaced a symbolic link by a
## file, and with `close` in place of `closeChecked` put a file cut short by a
## full disk over the old one.
## The reader took `y,x,…`, `x,tMs,vrms` and `x (m),y (m),…` for other kinds of
## place.

import std/[assertions, math, os, strutils, tempfiles]
when defined(posix):
  import std/posix
import processSEG/velocity/[formats, model]

template raisesWith(want: string, body: untyped) =
  try:
    body
    doAssert false, "expected a ValueError with " & want
  except ValueError as e:
    doAssert want in e.msg, "'" & e.msg & "' lacks '" & want & "'"

func knot(tMs, vrms: float64): VelocityKnot =
  VelocityKnot(tMs: tMs, vrms: vrms)

func same(a, b: float64): bool =
  a == b or (a.isNaN and b.isNaN)

proc checkPicks(actual, expected: openArray[VelocityPick]) =
  doAssert actual.len == expected.len, "the number of places changed"
  for i, a in actual:
    let b = expected[i]
    doAssert same(a.cdp, b.cdp) and same(a.inline, b.inline) and
      same(a.crossline, b.crossline) and same(a.x, b.x) and same(a.y, b.y),
      "the place changed at pick " & $i
    doAssert a.velocity.knots == b.velocity.knots,
      "the times or velocities changed at pick " & $i

when defined(posix):
  var rlimitFsize {.importc: "RLIMIT_FSIZE", header: "<sys/resource.h>".}: cint

  template withFullDisk(body: untyped) =
    ## Every write to a file fails in `body` (a file size limit of 0).
    var old: RLimit
    doAssert getrlimit(rlimitFsize, old) == 0
    var none = old
    none.rlim_cur = 0
    signal(SIGXFSZ, SIG_IGN) # a failed write, not a signal
    doAssert setrlimit(rlimitFsize, none) == 0
    try:
      body
    finally:
      doAssert setrlimit(rlimitFsize, old) == 0
      signal(SIGXFSZ, SIG_DFL)

proc filesIn(dir: string): int =
  for _ in walkDir(dir): inc result

proc main*() =
  block map_csv:
    let picks = parseVelocityCsv("# velocities in m/s\r\n X , Y , tMs , vrms\r\n" &
      "0,-25.125,0,1500\r\n-10,75,0,1700\r\n0,-25.125,12.5,1750\r\n")
    doAssert picks.len == 2
    doAssert picks[0].inline.isNaN and picks[0].crossline.isNaN,
      "an x,y header must select map coordinates"
    doAssert picks[0].cdp.isNaN and picks[1].cdp.isNaN
    doAssert picks[0].x == 0 and picks[0].y == -25.125
    doAssert picks[1].x == -10 and picks[1].y == 75
    doAssert picks[0].velocity.knots == @[knot(0, 1500), knot(12.5, 1750)]
    doAssert picks[1].velocity.knots == @[knot(0, 1700)]
    raisesWith("no cdp"): discard initVelocityField(picks, dtMs = 4, tMaxMs = 1000)

  block clients_files:
    let hv = parseVelocities("LINE Generic West\nHANDVEL 17\n0 1500 50 1800\nEND\n")
    let vf = parseVelocities("LINE Generic West\nVELF 17 0 1500\nVELF 50 1800\n")
    let csv = parseVelocities("Position,Time (ms),RMS speed (m/s)\n17,0,1500\n17,50,1800\n")
    let expected = [VelocityPick(cdp: 17, inline: NaN, crossline: NaN,
      velocity: rmsVelocity([knot(0, 1500), knot(50, 1800)]))]
    for picks in [hv, vf, csv]:
      doAssert picks[0].x.isNaN and picks[0].y.isNaN
      checkPicks(picks, expected)
    let grid = parseVelocityCsv("Line,Station,Time (ms),RMS speed (ft/s)\n17,2,0,6000\n")
    doAssert grid[0].inline == 17 and grid[0].crossline == 2 and grid[0].x.isNaN
    doAssert grid[0].velocity.knots == @[knot(0, 6000)]

  block map_header:
    for header in ["x (m),y (m),tMs,vrms", "X[ft], Y [ft] ,Time (ms),RMS (ft/s)", "x(m),y,t,v"]:
      let picks = parseVelocities(header & "\n450000,5500000,0,1500\n")
      doAssert picks[0].x == 450000 and picks[0].y == 5500000 and picks[0].inline.isNaN,
        "not read as a map position: " & header
    for header in ["y,x,tMs,vrms", "x,tMs,vrms", "y,tMs,vrms", "x,y,vrms", "x,station,tMs,vrms",
        "line,y,tMs,vrms", "y (m),x (m),tMs,vrms", "tMs,vrms,x,y", "x,x,tMs,vrms"]:
      let row = if header.count(',') == 2: "1,0,1500\n" else: "1,2,0,1500\n"
      raisesWith("line 1: map positions need the header x,y,tMs,vrms"):
        discard parseVelocities(header & "\n" & row)
    # Names of no known kind: inline and crossline by their columns, as documented.
    for header in ["Easting,Northing,t,v", "cdp_x,cdp_y,t,v", "In-line,X-line,t,v"]:
      let picks = parseVelocities(header & "\n1,2,0,1500\n")
      doAssert picks[0].inline == 1 and picks[0].crossline == 2 and picks[0].x.isNaN

  block long_field:
    # Cut in characters, never inside one.
    raisesWith("line 1: '" & "é".repeat(40) & "…' is not a number"):
      discard parseVelocityCsv("1,0," & "é".repeat(1000) & "\n")
    raisesWith("line 1: '" & "é".repeat(40) & "' is not a number"):
      discard parseVelocityCsv("1,0," & "é".repeat(40) & "\n")

    raisesWith("line 1: '' is not a number"): discard parseVelocityCsv("1,0,\n")
    raisesWith("…' is not a number"): # not UTF-8, and cut inside a character
      discard parseVelocityCsv("1,0," & "\xF0".repeat(161) & "\n")
    raisesWith("' is not a number"):
      discard parseVelocityCsv("1,0," & "\xF0".repeat(157) & "\n")

  block mixed_read:
    raisesWith("line 3: HANDVEL uses one place kind"):
      discard parseVelocities("HANDVEL 1\n0 1500\nHANDVEL 2 3\n0 1700\n")
    raisesWith("line 1: CSV uses one place kind"):
      discard parseVelocityCsv("cdp,x,tMs,vrms\n1,2,0,1500\n")
    raisesWith("one place kind per file"):
      discard parseVelocityCsv("inline,crossline,x,y,tMs,vrms\n1,2,3,4,0,1500\n")
    raisesWith("line 3: 3 columns"):
      discard parseVelocities("x,y,tMs,vrms\n1,2,0,1500\n3,0,1700\n")
    raisesWith("line 2: a NaN location"):
      discard parseVelocityCsv("x,y,tMs,vrms\n1,nan,0,1500\n")
    raisesWith("line 3: x 1, y 2: time 0 after 10"):
      discard parseVelocityCsv("x,y,tMs,vrms\n1,2,10,1500\n1,2,0,1400\n")

  let f = rmsVelocity([knot(0, 100), knot(1.0000000000000002, 1500.125),
    knot(1.0000000000000004, 1500.0000000000002)])
  let cdp = VelocityPick(cdp: 17.000000000000004, inline: NaN, crossline: NaN, velocity: f)
  let grid = VelocityPick(cdp: NaN, inline: 17, crossline: 2, velocity: f)
  let map = VelocityPick(cdp: NaN, inline: NaN, crossline: NaN,
    x: -12345678.123456789, y: 0, velocity: f)
  let cases = [(vfHandvel, cdp), (vfHandvel, grid), (vfVelf, cdp),
    (vfCsv, cdp), (vfCsv, grid), (vfCsv, map)]

  block round_trips:
    for (format, pick) in cases:
      checkPicks(parseVelocities(writeVelocities([pick], format)), [pick])
    var earlier = cdp
    earlier.cdp = -1
    checkPicks(parseVelf(writeVelocities([cdp, earlier], vfVelf)), [earlier, cdp])
    checkPicks(parseHandvel(writeVelocities([cdp, cdp], vfHandvel)), [cdp, cdp])
    var constant = map
    constant.velocity = constantVelocity(2100.25)
    let loaded = parseVelocityCsv(writeVelocities([constant], vfCsv))
    doAssert loaded[0].velocity.knots == @[knot(0, 2100.25)]
    for format in VelocityFormat:
      doAssert parseVelocities(writeVelocities([], format)).len == 0

  block refused_writes:
    raisesWith("needs one place kind"):
      discard writeVelocities([VelocityPick(cdp: NaN, inline: NaN, crossline: NaN,
        velocity: f)], vfCsv)
    var mixed = map
    mixed.cdp = 0
    raisesWith("needs one place kind"):
      discard writeVelocities([mixed], vfCsv)
    raisesWith("Use one place kind per file"):
      discard writeVelocities([cdp, grid], vfHandvel)
    raisesWith("Use one place kind per file"):
      discard writeVelocities([grid, map], vfCsv)
    raisesWith("VELF cannot write inline/crossline"):
      discard writeVelocities([grid], vfVelf)
    raisesWith("VELF cannot write x/y"):
      discard writeVelocities([map], vfVelf)
    raisesWith("HANDVEL cannot write x/y"):
      discard writeVelocities([map], vfHandvel)
    var incomplete = map
    incomplete.y = NaN
    raisesWith("needs finite x/y coordinates"):
      discard writeVelocities([incomplete], vfCsv)
    var infinite = cdp
    infinite.cdp = Inf
    raisesWith("needs finite CDP coordinates"):
      discard writeVelocities([infinite], vfVelf)
    for format in [vfCsv, vfVelf]:
      raisesWith("repeats a CDP location"):
        discard writeVelocities([cdp, cdp], format)
    var gradient = cdp
    gradient.velocity = gradientVelocity(1500, 10)
    raisesWith("A file needs RMS knots"):
      discard writeVelocities([gradient], vfCsv)
    var slow = cdp
    slow.velocity = rmsVelocity([knot(0, 99.5)])
    for format in VelocityFormat:
      raisesWith("at least 100"):
        discard writeVelocities([slow], format)
    var missingVelocity = cdp
    missingVelocity.velocity = VelocityFunction()
    raisesWith("a finite velocity"):
      discard writeVelocities([missingVelocity], vfCsv)

  block paths:
    let dir = createTempDir("velocityformats-", "")
    try:
      let path = dir / "Line 3, west.vel"
      for (format, pick) in cases:
        writeVelocities(path, [pick], format)
        doAssert fileExists(path), "the file with a comma in its name was not renamed into place"
        checkPicks(readVelocities(path), [pick])
        doAssert readFile(path) == writeVelocities([pick], format)
      var slow = map
      slow.velocity = constantVelocity(99.5)
      raisesWith("at least 100"):
        writeVelocities(path, [slow], vfCsv)
      checkPicks(readVelocities(path), [map])
      let blocked = dir / "blocked"
      createDir(blocked)
      writeFile(blocked / "keep", "original")
      doAssertRaises IOError:
        writeVelocities(blocked, [map], vfCsv)
      doAssert readFile(blocked / "keep") == "original"
      doAssert filesIn(dir) == 2, "a refused path left a part file"
      writeVelocities(path, [], vfCsv)
      doAssert readVelocities(path).len == 0
    finally:
      removeDir(dir)

  when defined(posix):
    block full_disk:
      let dir = createTempDir("velocityformats-", "")
      try:
        let path = dir / "a.csv"
        writeVelocities(path, [map], vfCsv)
        # Short text fails when it is flushed at the close, long text when written.
        var many = newSeq[VelocityPick](20_000)
        for i, p in many.mpairs:
          p = map
          p.y = float64(i)
        var raised = [false, false]
        withFullDisk:
          for i, picks in [@[grid], many]:
            try: writeVelocities(path, picks, vfCsv)
            except IOError: raised[i] = true
        doAssert raised == [true, true], "a write that failed was not reported: " & $raised
        checkPicks(readVelocities(path), [map])
        doAssert filesIn(dir) == 1, "a failed write left a part file"
      finally:
        removeDir(dir)

    block permissions:
      let dir = createTempDir("velocityformats-", "")
      let oldMask = umask(0o022)
      try:
        let path = dir / "a.csv"
        writeVelocities(path, [map], vfCsv)
        doAssert getFilePermissions(path) == {fpUserRead, fpUserWrite, fpGroupRead, fpOthersRead},
          "a new file has the permissions of any other: " & $getFilePermissions(path)
        for kept in [{fpUserRead, fpUserWrite, fpGroupRead, fpGroupWrite},
            {fpUserRead, fpUserWrite}]:
          setFilePermissions(path, kept)
          writeVelocities(path, [grid], vfCsv)
          doAssert getFilePermissions(path) == kept, "the old file's permissions were lost: " &
            $getFilePermissions(path)
      finally:
        discard umask(oldMask)
        removeDir(dir)

    block symbolic_link:
      let dir = createTempDir("velocityformats-", "")
      try:
        createDir(dir / "a")
        createDir(dir / "b")
        let target = dir / "b" / "real.csv"
        let link = dir / "a" / "link.csv"
        let second = dir / "second.csv"
        createSymlink("../b/real.csv", link)
        createSymlink(link, second)
        for pick in [map, grid]: # a target that is not there yet, then one that is
          writeVelocities(second, [pick], vfCsv)
          doAssert symlinkExists(second) and symlinkExists(link), "a link was replaced by a file"
          checkPicks(readVelocities(target), [pick])
        doAssert filesIn(dir / "a") == 1 and filesIn(dir / "b") == 1
        # Relative to the working directory, from inside the link's own folder.
        let start = getCurrentDir()
        setCurrentDir(dir / "a")
        try: writeVelocities("link.csv", [map], vfCsv)
        finally: setCurrentDir(start)
        checkPicks(readVelocities(target), [map])
        # `..` counts from the folder behind a linked folder, as the system counts it.
        createDir(dir / "b" / "deep")
        createSymlink(dir / "b" / "deep", dir / "folder")
        createSymlink("../other.csv", dir / "b" / "deep" / "link.csv")
        writeVelocities(dir / "folder" / "link.csv", [grid], vfCsv)
        checkPicks(readVelocities(dir / "b" / "other.csv"), [grid])
        createSymlink("loop.csv", dir / "loop.csv")
        doAssertRaises IOError:
          writeVelocities(dir / "loop.csv", [map], vfCsv)
      finally:
        removeDir(dir)

when isMainModule: main()
