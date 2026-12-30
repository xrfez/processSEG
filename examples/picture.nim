## Draws grayscale PNGs of a stacked section and of semblance panels, with numbered axes and
## their units.
import std/[algorithm, math, os]
import parseSEG, processSEG

const
  Width = 704
  Height = 384
  Left = 40
  Top = 20
  PlotWidth = Width - Left - 18
  PlotHeight = Height - Top - 12
  Gap = 24 # between semblance panels: the end labels of two velocity axes fit in it
  Glyphs = "0123456789CDPms/"
  Bits = [0o75557, 0o26227, 0o71747, 0o71717, 0o55711, 0o74717, 0o74757,
    0o71111, 0o75757, 0o75717, 0o34443, 0o65556, 0o65644, 0o00775, 0o03636, 0o11244]

proc be32(dst: var string; x: uint32) =
  for shift in [24, 16, 8, 0]: dst.add char((x shr shift) and 255)

proc chunk(png: var string; kind, data: string) =
  png.be32(uint32(data.len))
  png.add kind
  png.add data
  var crc = 0xffffffff'u32
  for i in (png.len - data.len - 4)..<png.len:
    crc = crc xor uint32(png[i])
    for bit in 0..<8:
      crc = (crc shr 1) xor (if (crc and 1) == 1: 0xedb88320'u32 else: 0'u32)
  png.be32(not crc)

proc storedZlib(raw: string): string =
  result = "\x78\x01"
  var first = 0
  var a = 1'u32
  var b = 0'u32
  while first < raw.len:
    let count = min(65535, raw.len - first)
    result.add char(int(first + count == raw.len))
    for v in [count, 65535 - count]:
      result.add char(v and 255)
      result.add char(v shr 8)
    result.add raw[first..<first + count]
    first += count
  for c in raw:
    a = (a + uint32(c)) mod 65521
    b = (b + a) mod 65521
  result.be32((b shl 16) or a)

proc label(raw: var string; x, y: int; text: string) =
  ## Draws the characters of `text` that `Glyphs` holds; any other leaves a gap.
  for i, c in text:
    let glyph = Glyphs.find(c)
    if glyph >= 0:
      for dy in 0..<5:
        for dx in 0..<3:
          if ((Bits[glyph] shr ((4 - dy) * 3 + 2 - dx)) and 1) != 0:
            raw[(y + dy) * (Width + 1) + 1 + x + 4 * i + dx] = '\0'

proc timeAxis(raw: var string; count: int; startMs, stepMs: float64) =
  ## Ticks and their times in ms down the left side for `count` rows `stepMs` apart: at most
  ## seven, 1, 2 or 5 times a power of ten apart.
  raw.label(4, Top - 2, "ms")
  let last = max(1e-9, (count - 1).float64 * stepMs)
  var (every, n) = (1.0, 0)
  while last / every > 6:
    every *= [2.0, 2.5, 2.0][n mod 3]
    inc n
  for tick in 0..int(last / every):
    let y = Top + int(round(tick.float64 * every / last * (PlotHeight - 1).float64))
    let ms = $int(round(startMs + tick.float64 * every))
    for x in (Left - 4)..<Left: raw[y * (Width + 1) + 1 + x] = '\0'
    raw.label(Left - 7 - 4 * ms.len, y - 2, ms)

proc writePng(path, raw: string) =
  ## Writes the rows of `raw`, each a filter byte and `Width` grey values, through a `.part` file.
  var png = "\x89PNG\r\n\x1a\n"
  var header = ""
  header.be32(Width)
  header.be32(Height)
  header.add "\x08\0\0\0\0" # 8-bit grayscale, no interlace.
  png.chunk("IHDR", header)
  png.chunk("IDAT", storedZlib(raw))
  png.chunk("IEND", "")
  let part = path & ".part"
  try:
    writeFile(part, png)
    moveFile(part, path)
  except CatchableError:
    if fileExists(part): removeFile(part)
    raise

proc cellAverage(section: StackResult[float32]; x, y, bins, samples: int): float32 =
  let i0 = x * (bins - 1) div max(1, PlotWidth - 1)
  let j0 = y * (samples - 1) div max(1, PlotHeight - 1)
  let i1 = min(bins, (x + 1) * (bins - 1) div max(1, PlotWidth - 1))
  let j1 = min(samples, (y + 1) * (samples - 1) div max(1, PlotHeight - 1))
  var (sum, n) = (0.0, 0)
  for i in i0..<max(i0 + 1, i1):
    for j in j0..<max(j0 + 1, j1):
      let v = section.data[i, j]
      if section.fold[i, j] > 0 and abs(v) < Inf:
        sum += v.float64
        inc n
  if n == 0: NaN else: (sum / n.float64).float32

proc writePicture*(path: string; section: StackResult[float32]): float32 =
  ## Writes the PNG, CDP numbers across and time in ms down, and returns its symmetric
  ## 99th-percentile display clip.
  ## Each pixel is the mean of the samples it covers, which reduces aliasing without removing it.
  let (bins, samples) = (section.data.shape[0], section.data.shape[1])
  var raw = newString(Height * (Width + 1))
  template pixel(x, y: int): untyped = raw[(y) * (Width + 1) + 1 + (x)]
  var shown = newSeq[float32](PlotWidth * PlotHeight)
  var amplitudes = newSeqOfCap[float32](shown.len)
  for y in 0..<Height:
    for x in 0..<Width: pixel(x, y) = '\xff'
  for y in 0..<PlotHeight:
    for x in 0..<PlotWidth:
      let v = cellAverage(section, x, y, bins, samples)
      shown[y * PlotWidth + x] = v
      if abs(v) < Inf: amplitudes.add abs(v)
  amplitudes.sort()
  result = if amplitudes.len == 0: 1'f32 else: max(1e-30'f32,
    amplitudes[amplitudes.high * 99 div 100])
  for y in 0..<PlotHeight:
    for x in 0..<PlotWidth:
      let v = shown[y * PlotWidth + x]
      pixel(Left + x, Top + y) = if not (abs(v) < Inf): '\xe8'
        else: char(int(127.5 * (1 - clamp(v / result, -1'f32, 1'f32))))
  raw.label(4, Top - 12, "CDP")
  for tick in 0..min(bins - 1, 8):
    let i = tick * (bins - 1) div max(1, min(bins - 1, 8))
    let x = Left + i * (PlotWidth - 1) div max(1, bins - 1)
    let cdp = int(section.binning.location(i).cdp)
    for y in (Top - 4)..<Top: pixel(x, y) = '\0'
    raw.label(x - 2 * ($cdp).len, Top - 12, $cdp)
  raw.timeAxis(samples, 0, section.dtMs)
  writePng(path, raw)

proc writeSemblancePicture*(path: string; panels: openArray[seq[float32]]; cdps: openArray[int];
    velocities: openArray[float64]; axis: SemblanceAxis): float32 =
  ## Writes the panels of `semblanceInto` side by side, one per CDP of `cdps` (named below it),
  ## trial velocity in m/s across in the order given and time in ms down. Returns the largest
  ## semblance of all panels, drawn black; 0 is white, the grey follows the square root in
  ## between so that weak maxima show, and a hatched cell was not judged (NaN).
  let width = (PlotWidth - Gap * (panels.len - 1)) div max(1, panels.len)
  var raw = newString(Height * (Width + 1))
  template pixel(x, y: int): untyped = raw[(y) * (Width + 1) + 1 + (x)]
  for y in 0..<Height:
    for x in 0..<Width: pixel(x, y) = '\xff'
  for panel in panels:
    for v in panel:
      if v > result: result = v
  raw.label(4, Top - 12, "m/s")
  raw.timeAxis(axis.count, axis.startMs, axis.intervalMs)
  for p, panel in panels:
    let left = Left + p * (width + Gap)
    for y in 0..<PlotHeight:
      let k = (2 * y * (axis.count - 1) + PlotHeight - 1) div (2 * max(1, PlotHeight - 1))
      for x in 0..<width:
        let i = (2 * x * velocities.high + width - 1) div (2 * max(1, width - 1))
        let v = panel[i * axis.count + k]
        pixel(left + x, Top + y) = if v.isNaN: (if (x + y) mod 4 == 0: '\x90' else: '\xff')
          else: char(int(255 * (1 - sqrt(v / max(result, 1e-30'f32)))))
    for tick in 0..min(velocities.high, 3):
      let i = tick * velocities.high div max(1, min(velocities.high, 3))
      let x = left + i * (width - 1) div max(1, velocities.high)
      let v = $int(round(velocities[i]))
      for y in (Top - 4)..<Top: pixel(x, y) = '\0'
      raw.label(x - 2 * v.len, Top - 12, v)
    let name = "CDP " & $cdps[p]
    raw.label(left + width div 2 - 2 * name.len, Top + PlotHeight + 4, name)
  writePng(path, raw)
