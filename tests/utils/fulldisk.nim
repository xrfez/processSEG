## A full disk for a test, on POSIX systems: a file size limit of 0 for a while.

import std/posix

export posix

var rlimitFsize* {.importc: "RLIMIT_FSIZE", header: "<sys/resource.h>".}: cint

template withFullDisk*(body: untyped) =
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
