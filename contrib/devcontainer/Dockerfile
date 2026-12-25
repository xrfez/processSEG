# A minimal build-and-test environment for processSEG: what its CI uses, nothing more.
# Ubuntu 24.04, gcc and clang, and Nim with its bundled atlas, nimble and
# nimpretty. See README.md in this folder.
FROM ubuntu:24.04

# The compiler, from nim-lang.org, and when that does not answer, or answers with another file, from
# the Nim project's build archive on GitHub. .github/workflows/ci.yml holds the same values, also
# those only one of the two uses: tests/tcontainer.nim compares them all.
# For the next version:
#   NIM_NIGHTLY: of github.com/nim-lang/nightlies/releases the one <date>-version-<x>-<y>-<commit>,
#     where <commit> is the one the Nim tag v<version> names. nim-lang.org serves the very files of
#     that release, so one checksum holds for both places. Not the `devel` release of the same
#     commit: it is another build, with other checksums.
#   NIM_SHA256_*: the SHA-256 GitHub states beside nim-<version>-linux_x64.tar.xz,
#     -linux_arm64.tar.xz and -windows_x64.zip of that release.
ARG NIM_VERSION=2.4.4
ARG NIM_NIGHTLY=2026-12-14-version-2-4-fb70e19b9ad56e973408e95ddbf90eced9c41ce9
ARG NIM_SHA256_LINUX_X64=8b6b8f7c633d2dd90051dbf22ab3b7cbac24a59d33dcf9a6426dceac2ac4ecd2
ARG NIM_SHA256_LINUX_ARM64=b951de829180147c75f53cc253b0e10129a538d986de26d11096412612df879b
ARG NIM_SHA256_WINDOWS_X64=72e44ea4d7e8f93211aa5e4e3f339eda1404f0d557691cf1934aac89e99909ea
ARG USERNAME=dev
ARG USER_UID=1000
ARG USER_GID=1000
ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update -qq \
 && apt-get install -y -qq --no-install-recommends \
      build-essential ca-certificates curl git xz-utils clang python3 \
 && rm -rf /var/lib/apt/lists/*

# Nim for x86-64 or arm64. `get` succeeds only with a whole file of the right checksum, so nothing
# else is unpacked: a failure at nim-lang.org goes on to GitHub, one there ends the build.
# A download slower than 100 kB/s for 30 s is given up, so three tries at a place that stalls take
# about two minutes.
RUN arch=$(dpkg --print-architecture) \
 && case "$arch" in \
      amd64) a=linux_x64 sum=$NIM_SHA256_LINUX_X64 ;; \
      arm64) a=linux_arm64 sum=$NIM_SHA256_LINUX_ARM64 ;; \
      *) echo "no Nim archive for $arch" >&2; exit 1 ;; \
    esac \
 && f=/tmp/nim.tar.xz \
 && get() { \
      for try in 1 2 3; do \
        if curl -fsSL --connect-timeout 20 --speed-limit 100000 --speed-time 30 --max-time 300 -o "$f" "$1"; then \
          echo "$sum  $f" | sha256sum --check --strict - && return 0; \
          echo "warning: wrong checksum: $1" >&2; \
          return 1; \
        fi; \
        sleep 5; \
      done; \
      return 1; \
    } \
 && { get "https://nim-lang.org/download/nim-${NIM_VERSION}-${a}.tar.xz" \
      || get "https://github.com/nim-lang/nightlies/releases/download/${NIM_NIGHTLY}/nim-${NIM_VERSION}-${a}.tar.xz"; } \
 && mkdir -p /opt/nim && tar -xJf "$f" -C /opt/nim --no-same-owner --strip-components=1 && rm "$f"
ENV PATH=/opt/nim/bin:$PATH

# A user of its own (Ubuntu 24.04's image has `ubuntu` at 1000: replaced).
RUN (userdel -r ubuntu 2>/dev/null || true) \
 && groupadd -o --gid "${USER_GID}" "${USERNAME}" \
 && useradd -o --uid "${USER_UID}" --gid "${USER_GID}" -m -s /bin/bash "${USERNAME}"
# A repository on a Windows drive shows up in here as root's: without this git refuses
# it and the dependencies it has just fetched ("dubious ownership").
RUN git config --system --add safe.directory '*'
USER ${USERNAME}

RUN nim --version && atlas --version && nimpretty --version && clang --version
