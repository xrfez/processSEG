## Smoke test: the umbrella module compiles and imports cleanly.
## Seen fail: removing the breakrule export made RuleGeometry undeclared.
## Without the measuregrid export, LonLat was undeclared.
## Without the whitening export, WhitenPlan was undeclared.
## Without the heading export, ShotMotion was undeclared.
## Without the wave-step export, WaveStepParams was undeclared.
## Without the carried-pick export, CarryParams was undeclared.
## With the correlation kernel exposed, the lagPeaks exclusion assertion failed.
## Without the dip filter export, DipPlan was undeclared.
## The old dip filter rejected the named places argument.
## Without the trimmed line's cutoff field, minConfidence was undeclared.

import std/[assertions, math]
{.warning[UnusedImport]: off.}
import processSEG

proc main*() =
  block umbrella_imports:
    doAssert declared(processSEG), "the umbrella module should be importable"

  block midpoint_fit:
    let fit: LineFit = fitLineBinning([0.0, 1], [0.0, 0], 1)
    let kind: LineFitKind = fit.kind
    doAssert kind == lfFitted and fit.binning.len == 2

  block first_break_rule:
    let geometry = RuleGeometry(guideWindowMs: guideWindowMs(2.0))
    let rule: BreakRule = applyRule([100.0], [1.0], [100.0], geometry)
    doAssert rule.comparable == @[true] and rule.guideWindowMs == GuideMinMs

  block trimmed_line_cutoff:
    doAssert Trimmed().minConfidence.isNaN

  block measuring_grid:
    let p = LonLat(lon: 12.0, lat: 32.0)
    let d: GridDef = centredOn([p], 6378137.0, 298.257223563)
    let g: MeasureGrid = initMeasureGrid(d)
    var x, y: array[1, float64]
    g.toGridInto([p.lon], [p.lat], x, y)
    doAssert (x[0], y[0]) == (0.0, 0.0) and g.toGrid(p) == (x[0], y[0])
    doAssert g.convergence(p) == 0.0
    doAssert abs(g.toLonLat(x[0], y[0]).lat - p.lat) < 1e-10

  block node_rotation:
    var x, y, z = [1.0'f32]
    initRotation(180).rotate(x, y, z)
    doAssert x[0] < -0.99 and rotationFromAngles(0, 0, 0, aoXYZ).matrix == Rotation().matrix
    doAssert declared(groupComponents) and declared(rotateInto)
  block whitening:
    let band = Corners(f1: 6, f2: 12, f3: 68, f4: 76)
    let plan: WhitenPlan[float32] = initWhitenPlan(float32, band, 2, 2001)
    let flow = initPipeline([whitenOp(band)])
    doAssert plan.requiredMargin == flow.requiredMargin(2)
    doAssert plan.workspaceSize == flow.compile(float32, 2, 2001).workspaceSize

  block node_heading:
    let motion: ShotMotion = motionOf([0.0], [0.0], [0.0], [], 2, 0, 0)
    let fit: HeadingFit = fitHeading([motion], [0.0], [100.0], depthM = 100, tiltDeg = 0,
      positionM = 0, sensitivityRatio = 1)
    let frame: FrameHeading = fit.frames[hdLeft]
    doAssert motion.why == smWindowOutside and fit.why == {hfTooFew} and
      fit.hand == hwOpen and frame.why == {hfTooFew}
  block wave_steps:
    doAssert WaveStepParams().places == 2
    doAssert declared(waveSteps) and declared(stepJumps)
    doAssert not declared(lagSums), "correlation sums stay in the QC modules"

  block carried_picks:
    doAssert CarryParams().places == 50
    doAssert declared(carryPicks) and declared(CarriedPick) and declared(CarryRun)
    doAssert not declared(lagPeaks), "the correlation kernel stays in the QC modules"
  block dip_filter:
    let cut: DipCut = fanCut(1500, 2250)
    let p: DipPlan[float32] = initDipPlan(float32, cut, 2, 5, 1001, 120)
    var ws = initWorkspace()
    ws.reserve(p)
    doAssert ws.fits(p.workspaceSize) and aliasHz(300, 25) == 6
    doAssert declared(filterDips) and declared(DipEvidence)
    doAssert compiles(p.filterDips(RowBlock[float32](), ChunkMeta(), places = [1.0],
      gatherTraces = 1, ws = ws))

when isMainModule: main()
