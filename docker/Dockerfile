# syntax=docker/dockerfile:1
FROM python:3.12-slim-bookworm

# libcurl (and curl) come from bookworm-backports (8.14) rather than bookworm (7.88.1): with HTTP/2, libcurl 7.88.1
# keeps ~10-14 MB for every seek htslib makes in a gs:// file and never frees it, so seeking mode ran out of memory.
# Measured 2026-12-18 on CNBP with its off-target regions (316 seeks): 4.75 GB peak RSS with 7.88.1, 154 MB with 8.14.1.
RUN echo 'deb http://deb.debian.org/debian bookworm-backports main' > /etc/apt/sources.list.d/bookworm-backports.list \
    && apt update && apt-get install --no-install-recommends -y \
    ca-certificates \
    pkg-config \
    dpkg-dev \
    build-essential \
    libssl-dev \
    libncurses5-dev \
    libbz2-dev \
    liblzma-dev \
    zlib1g-dev \
    gcc \
    g++ \
    autoconf \
    make \
    unzip \
    bzip2 \
    procps \
    wget \
    git \
    jq \
    time \
    && apt-get install --no-install-recommends -y -t bookworm-backports libcurl4-openssl-dev curl \
    && rm -rf /var/lib/apt/lists/*

ENV SAMTOOLS_VERSION="1.21"
RUN wget https://github.com/samtools/htslib/releases/download/${SAMTOOLS_VERSION}/htslib-${SAMTOOLS_VERSION}.tar.bz2 \
    && tar xjf htslib-${SAMTOOLS_VERSION}.tar.bz2 \
    && rm htslib-${SAMTOOLS_VERSION}.tar.bz2 \
    && cd htslib-${SAMTOOLS_VERSION} \
    && ./configure --enable-gcs \
    && make \
    && make install \
    && cd / \
    && rm -rf htslib-${SAMTOOLS_VERSION}

RUN wget -q https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2 \
    && tar xjf samtools-${SAMTOOLS_VERSION}.tar.bz2 \
    && rm samtools-${SAMTOOLS_VERSION}.tar.bz2 \
    && cd samtools-${SAMTOOLS_VERSION} \
    && ./configure \
    && make \
    && make install \
    && cd / \
    && rm -rf samtools-${SAMTOOLS_VERSION}

RUN python3 -m pip install --upgrade cmake pip --no-cache-dir

# install gcloud
ENV GCLOUD_SDK_VERSION="512.0.0"
RUN wget https://dl.google.com/dl/cloudsdk/channels/rapid/downloads/google-cloud-sdk-${GCLOUD_SDK_VERSION}-linux-x86_64.tar.gz \
    && tar xzf google-cloud-sdk-${GCLOUD_SDK_VERSION}-linux-x86_64.tar.gz \
    && rm google-cloud-sdk-${GCLOUD_SDK_VERSION}-linux-x86_64.tar.gz \
    && /google-cloud-sdk/install.sh -q \
    && /google-cloud-sdk/bin/gcloud components update --quiet

ENV PATH=/google-cloud-sdk/bin:$PATH

# install mimalloc (faster allocator; ~30% faster genotyping with lower peak RSS, byte-identical output).
# Built from source so its CMake config is installed and ExpansionHunter's find_package(mimalloc) links it.
ENV MIMALLOC_VERSION="2.1.7"
RUN wget -q https://github.com/microsoft/mimalloc/archive/refs/tags/v${MIMALLOC_VERSION}.tar.gz \
    && tar xzf v${MIMALLOC_VERSION}.tar.gz \
    && rm v${MIMALLOC_VERSION}.tar.gz \
    && cd mimalloc-${MIMALLOC_VERSION} \
    && mkdir build \
    && cd build \
    && cmake .. -DCMAKE_BUILD_TYPE=Release -DMI_BUILD_TESTS=OFF \
    && make -j$(nproc) \
    && make install \
    && cd / \
    && rm -r mimalloc-${MIMALLOC_VERSION}

# Bind-mount the sources instead of COPYing them, so they never reach an image layer (rw lets the build and its unit
# tests write into them as into a copy; the writes are discarded). Also bind-mount the host .git (read-only,
# BuildKit-only, never baked into an image layer) so cmake's
# `git rev-parse`/`git log` calls (ehunter/CMakeLists.txt) can embed the real commit SHA/date into the
# "Version" field of the output JSON, instead of falling back to "unknown". Requires BuildKit (the
# default builder since Docker 23+). The bind-mounted .git keeps the host user's UID while this RUN
# executes as root, which trips git's "dubious ownership" check (CVE-2022-24765) unless it's told to
# trust it, so add safe.directory before running cmake. The git calls run in the bind-mounted /ehunter, a separate
# filesystem from /, where git stops looking for /.git unless GIT_DISCOVERY_ACROSS_FILESYSTEM is set. `make` also runs
# the unit tests (the ehunter ExternalProject's TEST_COMMAND), so a failing test fails the image build. /build (~1.4 GB
# of Boost sources, tarballs and build files) is deleted in the same layer so it never reaches the image.
RUN --mount=type=bind,source=ehunter,target=/ehunter,rw \
    --mount=type=bind,source=CMakeLists.txt,target=/CMakeLists.txt \
    --mount=type=bind,source=.git,target=/.git,ro \
    export GIT_DISCOVERY_ACROSS_FILESYSTEM=1 \
    && git config --global --add safe.directory '*' \
    && mkdir build \
    && cd build \
    && cmake .. \
    && make \
    && cp /build/install/bin/ExpansionHunter /usr/bin/ \
    && cd / \
    && rm -rf /build

ARG CACHEBUST=1 
RUN git clone https://github.com/broadinstitute/str-analysis.git \
    && cd str-analysis \
    && python3 -m pip install . --no-cache-dir

ENTRYPOINT ["/bin/bash"]