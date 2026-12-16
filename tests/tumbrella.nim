## Smoke test: the umbrella module compiles and imports cleanly.
## Seen fail: removing the breakrule export made RuleGeometry undeclared.

import std/assertions
{.warning[UnusedImport]: off.}
import processSEG

proc main*() =
  block umbrella_imports:
    doAssert declared(processSEG), "the umbrella module should be importable"

  block first_break_rule:
    let geometry = RuleGeometry(guideWindowMs: guideWindowMs(2.0))
    let rule: BreakRule = applyRule([100.0], [1.0], [100.0], geometry)
    doAssert rule.comparable == @[true] and rule.guideWindowMs == GuideMinMs

when isMainModule: main()
