# Building and developing processSEG

## Checkout setup

Requires Nim 2.4.0 or later; CI tests with 2.4.4. Dependencies are managed by
[Atlas](https://github.com/nim-lang/atlas) and pinned in `atlas.lock`; they are checked out into
`deps/`, and `nim.cfg` holds the search paths Atlas generates for them.

```sh
atlas rep atlas.lock    # fresh clone: check out the pinned dependencies
```

Without a local Nim, use the container in [`contrib/devcontainer`](../../contrib/devcontainer/README.md),
with an editor or with Docker alone (then run `atlas rep atlas.lock` inside).
Run the Docker command in a Unix shell (WSL on Windows).

```sh
docker build -t processseg-dev --build-arg USER_UID=$(id -u) --build-arg USER_GID=$(id -g) \
  contrib/devcontainer && docker run --rm -it -v "$PWD":/src -w /src processseg-dev bash
```

To add or change a dependency, edit the `requires` lines in `processSEG.nimble` (or run
`atlas use <url>`), run `atlas install`, then `atlas pin` to update `atlas.lock`. Do not
edit the Atlas section of `nim.cfg` by hand: Atlas rewrites it.

## Directory Layout

- `src/processSEG.nim`: the umbrella module; `src/processSEG/<area>/<module>.nim`: the
  library (core, fft, filter, gain, velocity, statics, stack, qc, pipeline, batch).
- `tests/`: test suites. `tester.nim` compiles them once and runs each `t*.nim` in its
  own process. A test's body is `proc main*()` and the file ends with
  `when isMainModule: main()`, so `nim c -r tests/tfoo.nim` still runs that test alone.
  A test that cannot join the one compile is marked `# nimtest: separate: <reason>`.
  Helpers go in `tests/utils/`; `tests/reject/` holds programs that must not compile;
  `tests/fuzz/` the fuzz targets.
- `bench/`: benchmarks and their recorded results.
- `docs/`: guides, API reference and the integration contract.
- `contrib/devcontainer/`: a container with what building and testing need.
- `tools/`: `apidoc.nim`, which writes the API reference, and the build helper wrappers
  (`tools/zigcc` for Zig CC invocations).
- `deps/`: Atlas dependency checkouts (only `deps/atlas.config` is committed).
- `bin/`: compiled binaries.
- `.github/workflows/`: GitHub Actions CI pipeline.

## Build Tasks

Build modes are defined in `config.nims` and output to `./bin/`:

| Task | Toolchain | Profile Description | Key Flags |
|---|---|---|---|
| `nim nimRelease` | GCC/Default | Native Host Optimized | `-d:release -d:danger --opt:speed -march=native -mtune=native` (on Windows: `-mtune=native` only) |
| `nim nimPortable` | GCC/Default | Generic Portable Size | `-d:release --opt:size -march=x86-64 -mtune=generic -s` |
| `nim nimDebug` | GCC/Default | Full Debug & Diagnostics | `--debuginfo:on --assertions:on --stackTrace:on` |
| `nim zigRelease` | Zig CC | Native Host Optimized | `-d:release -d:danger --opt:speed -O3 -march=native` |
| `nim zigPortable` | Zig CC | Generic Portable Size | `-d:release --opt:size -Oz -mcpu=baseline -s` |
| `nim zigDebug` | Zig CC | Full Debug & Diagnostics | `--debuginfo:on` |

**CPU target.** parseSEG is compiled into this program, so the build flags decide its decode
speed. On x86-64, every build that does not choose its own CPU target (`nim test`, the debug
builds) targets x86-64-v3 (AVX2: Intel 2013+ / AMD Zen 2017+), which runs parseSEG's sample
decoders up to 2x faster than baseline x86-64. The exception is Windows: MinGW's gcc does not
keep the stack aligned for AVX code ([bug 54412](https://gcc.gnu.org/bugzilla/show_bug.cgi?id=54412)),
and `config.nims` cannot see which C compiler a build ends with, so every build there targets
the baseline and `nim nimRelease` only tunes for the host (`-mtune=native`). Zig builds
are not affected: they keep v3 unless the task chooses its own target.
A v3 binary crashes on CPUs without AVX2: use the portable builds there (they pass `-d:baselineCpu`).
Other CPUs (arm64) keep the compiler's default.

## Development Commands

- Run test suite: `nim test`
- Run one test: `nim c -r tests/tfoo.nim`
- Run the suite, compiling each file alone: `nim c -r tests/tester.nim --separate`
- Run test suite in release and danger builds: `nim testRelease`
- Run test suite under AddressSanitizer: `nim asan`
- Run the fuzz targets (libFuzzer, ASan, UBSan; clang with compiler-rt):
  `nim fuzz` (`FUZZ_SECONDS=N` per target, default 60)
- Run the benchmarks: `nim bench` (see the [benchmark results](../../bench/README.md))
- Format codebase: `nim fmt`
- Generate the [API reference](../api.md) from the doc comments: `nim apidoc`
- Generate HTML documentation in `htmldocs/`: `nim docs`

CI (`.github/workflows/ci.yml`) replays `atlas.lock`, checks formatting, and runs the tests in
debug, release and danger builds and the docs build on Linux, and the tests on Windows. It also
builds the image of `contrib/devcontainer` and runs the tests inside it.
Linux and Windows are the supported platforms.

## Acknowledgements

- **[parseSEG](https://github.com/xrfez/parseSEG)**: SEG-Y / SEG-D reading, writing and indexing.
- **[nimlangserver](https://github.com/nim-lang/langserver)**: Official Nim Language Server with MCP support.
- **[planetis-m/skills](https://github.com/planetis-m/skills)**: Nim development skills maintained by [planetis-m](https://github.com/planetis-m).
- **[setup-nim-action](https://github.com/jiro4989/setup-nim-action)**: Nim GitHub Actions runner by [jiro4989](https://github.com/jiro4989).
