# A minimal container for building and testing processSEG

This folder holds a small, self-contained build environment: what the library's CI uses, and
nothing more. Put it where you need it; here only CI builds it, to run the tests inside.

- `Dockerfile`: Ubuntu 24.04, gcc and clang, and Nim 2.4.4 (the version CI uses) with atlas,
  nimble and nimpretty. The library needs no other system packages.
- `devcontainer.json`: opens the repository in that container (VS Code, Cursor, or any editor
  that reads devcontainer files) and fetches the dependencies.

## With an editor that supports dev containers

1. Copy this folder to `.devcontainer/` at the repository's root:
   `cp -r contrib/devcontainer .devcontainer`
2. Open the repository and choose "Reopen in Container"; the dependencies are fetched once it
   starts.

## With Docker alone

Run these commands in a Unix shell (WSL on Windows).

    docker build -t processseg-dev --build-arg USER_UID=$(id -u) --build-arg USER_GID=$(id -g) \
      contrib/devcontainer
    docker run --rm -it -v "$PWD":/src -w /src processseg-dev bash
    atlas rep atlas.lock        # the dependencies, at the commits atlas.lock names

## Inside the container

    nim test                    # the test suite
    nim testRelease             # the suite in -d:release and -d:danger builds
    nim asan                    # under AddressSanitizer
    nim parseSEGTest            # parseSEG's own suite, in deps/parseSEG
    nim docs                    # the HTML documentation

The image is built and tested on x86-64; it has not been tried on arm64.

To build with a different Nim version, give `--build-arg` for `NIM_VERSION`, for the SHA-256 of
that version's archive (`NIM_SHA256_LINUX_X64`, on arm64 `NIM_SHA256_LINUX_ARM64`) and for
`NIM_NIGHTLY`, the release of the Nim project's build archive on GitHub that is used when
nim-lang.org fails; the Dockerfile says where to find them. Not included: zig (the `zig*` build
tasks need it) and clang's compiler-rt (`nim fuzz` needs it).
