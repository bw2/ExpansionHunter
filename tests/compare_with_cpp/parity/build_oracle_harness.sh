# Sourced by the parity run scripts, which set $oracle to the patched oracle build directory (oracle/build_oracle.sh,
# built with -ffp-contract=off) and $repo to the repository root.

parityDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# buildOracleHarness <source.cpp> <output> [compiler arguments or objects...]: compiles a harness (which may include
# parity_common.hh or parity_dump.hh) as C++17 and links it against the oracle library and the Homebrew libraries the
# oracle build uses. A later -std argument overrides the standard.
buildOracleHarness() {
    local source="$1" output="$2"
    shift 2
    /usr/bin/c++ -std=gnu++17 -O2 -ffp-contract=off -arch arm64 \
        -DSPDLOG_COMPILED_LIB -DSPDLOG_FMT_EXTERNAL -DSPDLOG_SHARED_LIB -DFMT_SHARED \
        -I"$parityDir" -I"$oracle/src/ehunter" -I"$oracle/src/ehunter/thirdparty/graph-tools-master-0cd9399/include" \
        -isystem /opt/homebrew/include \
        "$source" "$@" -o "$output" \
        -L/opt/homebrew/lib -L/opt/homebrew/opt/icu4c/lib \
        "$oracle/ehunter/libExpansionHunterLib.a" \
        "$oracle/ehunter/thirdparty/graph-tools-master-0cd9399/libgraphtools.a" \
        /opt/homebrew/lib/libhts.a /opt/homebrew/lib/libboost_program_options.a \
        /opt/homebrew/lib/libboost_filesystem.a \
        /opt/homebrew/lib/libboost_atomic.a /opt/homebrew/lib/libboost_iostreams.a -lbz2 -llzma -lz -lzstd \
        /opt/homebrew/lib/libboost_random.a /opt/homebrew/lib/libboost_system.a /opt/homebrew/lib/libboost_regex.a \
        -licudata -licui18n -licuuc /opt/homebrew/lib/liblzma.dylib -lcurl /opt/homebrew/lib/libdeflate.a \
        /opt/homebrew/lib/libspdlog.1.17.0.dylib /opt/homebrew/lib/libfmt.12.1.0.dylib
}

# htslibSource: the htslib source directory of the hts-sys package the Rust build uses (fetched if needed)
htslibSource() {
    (cd "$repo" && cargo metadata --format-version 1) | python3 -I -c 'import json, os, sys
print(next(os.path.join(os.path.dirname(package["manifest_path"]), "htslib")
           for package in json.load(sys.stdin)["packages"] if package["name"] == "hts-sys"))'
}

# buildUnfusedKfunc <dir>: compiles htslib's kfunc.c (htslibSource) with -Os and without floating-point contraction to
# <dir>/kfunc_nofma.o, for linking ahead of libhts.a. Homebrew's kfunc.o fuses multiply-adds in kf_betai and
# kf_lgamma, the port does not (see locus_helpers/run_locus_helpers_parity.sh).
buildUnfusedKfunc() {
    local dir="$1" htslibSrc
    htslibSrc="$(htslibSource)"
    printf '#define HAVE_CONFIG_H 1\n' > "$dir/config.h"
    /usr/bin/cc -Os -ffp-contract=off -I"$dir" -I"$htslibSrc" -c "$htslibSrc/kfunc.c" -o "$dir/kfunc_nofma.o"
}

# countFusedOps <object or binary>: the number of fused multiply-adds in the functions kf_betai uses (kf_lgamma,
# kf_betai and kf_betai_aux), 0 where the unfused kfunc_nofma.o is linked
countFusedOps() {
    otool -tv "$1" | awk '/^_kf_lgamma:|^_kf_betai:|^_kf_betai_aux:/ { inside = 1; next } /^_/ { inside = 0 }
        inside && /fmadd|fmsub|fnmadd|fnmsub/ { n++ } END { print n + 0 }'
}
