# A debug build keeps its runtime checks, but stacks the large file in seconds: C optimizer
# on, line tracing off.
switch("opt", "speed")
switch("lineTrace", "off")
