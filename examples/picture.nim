## Draws a grayscale PNG of a stacked section, with CDP numbers and time in ms.
import std/[algorithm, math, os]
import parseSEG, processSEG

const
  Width = 704
  Height = 384
  Left = 40
  Top = 20
  PlotWidth = Width - Left - 18
  PlotHeight = Height - Top - 12
  Digits = [0o75557, 0o26227, 0o71747, 0o71717, 0o55711, 0o74717, 0o74757,
    0o71111, 0o75757, 0o75717]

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

proc label(raw: var string; x, y: int; number: int) =
  for i, c in ($number):
    for dy in 0..<5:
      for dx in 0..<3:
        if ((Digits[ord(c) - ord('0')] shr ((4 - dy) * 3 + 2 - dx)) and 1) != 0:
          raw[(y + dy) * (Width + 1) + 1 + x + 4 * i + dx] = '\0'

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
  ## Writes the PNG and returns its symmetric 99th-percentile display clip.
  ## Each pixel is the mean of the samples it covers, so a long trace does not alias.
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
  for tick in 0..min(bins - 1, 8):
    let i = tick * (bins - 1) div max(1, min(bins - 1, 8))
    let x = Left + i * (PlotWidth - 1) div max(1, bins - 1)
    let cdp = int(section.binning.location(i).cdp)
    for y in (Top - 4)..<Top: pixel(x, y) = '\0'
    raw.label(x - 2 * ($cdp).len, Top - 12, cdp)
  for tick in 0..min(samples - 1, 6):
    let j = tick * (samples - 1) div max(1, min(samples - 1, 6))
    let y = Top + j * (PlotHeight - 1) div max(1, samples - 1)
    let ms = int(round(j.float64 * section.dtMs))
    for x in (Left - 4)..<Left: pixel(x, y) = '\0'
    raw.label(Left - 7 - 4 * ($ms).len, y - 2, ms)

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
