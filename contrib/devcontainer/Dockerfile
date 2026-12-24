# A minimal build-and-test environment for processSEG: what its CI uses, nothing more.
# Ubuntu 24.04, gcc and clang, and Nim with its bundled atlas, nimble and
# nimpretty. See README.md in this folder.
FROM ubuntu:24.04

ARG NIM_VERSION=2.4.0
ARG USERNAME=dev
ARG USER_UID=1000
ARG USER_GID=1000
ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update -qq \
 && apt-get install -y -qq --no-install-recommends \
      build-essential ca-certificates curl git xz-utils clang python3 \
 && rm -rf /var/lib/apt/lists/*

# Nim from nim-lang.org's release archive (x86-64 or arm64).
RUN arch=$(dpkg --print-architecture) \
 && case "$arch" in amd64) a=linux_x64 ;; arm64) a=linux_arm64 ;; *) echo "no Nim archive for $arch" >&2; exit 1 ;; esac \
 && curl -fsSL -o /tmp/nim.tar.xz "https://nim-lang.org/download/nim-${NIM_VERSION}-${a}.tar.xz" \
 && mkdir -p /opt/nim && tar -xJf /tmp/nim.tar.xz -C /opt/nim --strip-components=1 && rm /tmp/nim.tar.xz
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
