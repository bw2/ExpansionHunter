# syntax=docker/dockerfile:1

# Build stage: compiles ExpansionHunter, the merging and QC utils and samtools/htslib. The final image gets only their
# installed files, so the sources, the Rust toolchain and the compilers never reach it. The Rust version matches
# rust-toolchain.toml (rustup would install the version named there if they differed).
FROM rust:1.87.0-bookworm AS builder

# cmake builds zlib-ng (libz-ng-sys) and libclang-dev lets bindgen generate the htslib bindings (hts-sys).
# libcurl (from bookworm-backports, for the reason given in the final stage) and libdeflate are for samtools/htslib.
RUN echo 'deb http://deb.debian.org/debian bookworm-backports main' > /etc/apt/sources.list.d/bookworm-backports.list \
    && apt-get update \
    && apt-get install --no-install-recommends -y cmake libclang-dev libdeflate-dev \
    && apt-get install --no-install-recommends -y -t bookworm-backports libcurl4-openssl-dev \
    && rm -rf /var/lib/apt/lists/*

# samtools and htslib, at the htslib version ExpansionHunter is built with (hts-sys, pinned in Cargo.toml). samtools
# builds against the copy of htslib in its release tarball, configured with the options given here; that htslib is
# installed too, for bgzip, tabix and htsfile. Both install into /samtools-install, which the final stage copies.
ARG SAMTOOLS_VERSION=1.23
RUN wget -q https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2 \
    && tar xjf samtools-${SAMTOOLS_VERSION}.tar.bz2 \
    && cd samtools-${SAMTOOLS_VERSION} \
    && ./configure --enable-libcurl --enable-gcs --enable-s3 --with-libdeflate \
    && make -j"$(nproc)" \
    && make install DESTDIR=/samtools-install \
    && make -C htslib-${SAMTOOLS_VERSION} -j"$(nproc)" install DESTDIR=/samtools-install

# The sources are bind-mounted rather than copied, so they never reach an image layer. EH_GIT_COMMIT_SHA and
# EH_GIT_COMMIT_DATE (docker/Makefile passes the short commit SHA and its date) become the Commit written in the
# output's RunInfo and the commit shown in the startup line. Cargo downloads the crates and the
# hts-sys git revision pinned in Cargo.toml, so this step needs network access. The cargo registry, the git checkouts
# and the target directory are cache mounts, which speed up local rebuilds; the binaries are copied out of the target
# cache within this step, since a cache mount is not part of the image.
ARG EH_GIT_COMMIT_SHA
ARG EH_GIT_COMMIT_DATE
WORKDIR /src
RUN --mount=type=bind,source=Cargo.toml,target=/src/Cargo.toml \
    --mount=type=bind,source=Cargo.lock,target=/src/Cargo.lock \
    --mount=type=bind,source=rust-toolchain.toml,target=/src/rust-toolchain.toml \
    --mount=type=bind,source=crates,target=/src/crates \
    --mount=type=cache,target=/usr/local/cargo/registry \
    --mount=type=cache,target=/usr/local/cargo/git \
    --mount=type=cache,target=/src/target \
    : "${EH_GIT_COMMIT_SHA:?set it with --build-arg EH_GIT_COMMIT_SHA=<commit>, as docker/Makefile does}" \
    && : "${EH_GIT_COMMIT_DATE:?set it with --build-arg EH_GIT_COMMIT_DATE=<YYYY-MM-DD>, as docker/Makefile does}" \
    && cargo build --release --locked --bins \
    && cp target/release/ExpansionHunter target/release/generate_multisample_tsv \
        target/release/generate_multisample_qc_stats target/release/check_for_pathogenic_RFC1_expansions \
        /usr/local/bin/


# Python is for Modal, which runs its functions with the image's Python, and for the checks in docker.yml. Nothing
# installed here needs it.
FROM python:3.12-slim-bookworm

# libcurl (and curl) come from bookworm-backports (8.14) rather than bookworm (7.88.1): with HTTP/2, libcurl 7.88.1
# keeps ~10-14 MB for every seek htslib makes in a gs:// file and never frees it (measured with the C++ ExpansionHunter
# on 2026-12-18: 4.75 GB peak RSS with 7.88.1, 154 MB with 8.14.1). samtools and htslib link this libcurl.
# ExpansionHunter does not: hts-sys links it statically to the libcurl that curl-sys builds (8.22, HTTP/1.1 only).
# The other libraries are the ones samtools and htslib link.
RUN echo 'deb http://deb.debian.org/debian bookworm-backports main' > /etc/apt/sources.list.d/bookworm-backports.list \
    && apt-get update && apt-get install --no-install-recommends -y \
    ca-certificates \
    procps \
    time \
    jq \
    libbz2-1.0 \
    libdeflate0 \
    liblzma5 \
    libncursesw6 \
    libssl3 \
    zlib1g \
    && apt-get install --no-install-recommends -y -t bookworm-backports libcurl4 curl \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /samtools-install/usr/local/ /usr/local/
RUN ldconfig

# The same path as in the C++ image, so existing pipelines run it unchanged
COPY --from=builder /usr/local/bin/ExpansionHunter /usr/bin/ExpansionHunter
COPY --from=builder /usr/local/bin/generate_multisample_tsv /usr/local/bin/generate_multisample_qc_stats \
    /usr/local/bin/check_for_pathogenic_RFC1_expansions /usr/local/bin/

# The known disease-associated loci, for hg38, hg19 and CHM13
COPY catalogs/known_disease_loci.*.json /catalogs/

# No ENTRYPOINT, so a command given to the container runs as is (platforms such as Modal fail to start a container
# whose ENTRYPOINT is a shell); without a command, it starts a shell instead of the base image's python3
CMD ["/bin/bash"]
