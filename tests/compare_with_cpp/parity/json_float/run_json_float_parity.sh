#!/bin/bash
# Differential check of the JSON float formatting (crates/ehunter/src/output/json_format.rs) against nlohmann::json 3.9
# (the C++ snapshot's thirdparty/json/json.hpp): both print the same doubles, given as bit patterns, and the outputs
# must be identical. The doubles: every k/100 and k/1000 for k < 10^7 (the rounded JSON metrics), short decimals with
# 1 to 17 significant digits at exponents -330..310, powers of 10 and 2 and their neighbors, subnormals, and random
# bit patterns (finite and not).
#
# Usage: tests/compare_with_cpp/parity/json_float/run_json_float_parity.sh [work_dir]
#   ORACLE_BUILD overrides the oracle build directory (default: <repo>/tests/compare_with_cpp/oracle/build), whose C++
#   sources hold json.hpp.
set -euo pipefail
scriptDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
repo="$(cd "$scriptDir/../../../.." && pwd)"
workDir="${1:-/tmp/json_float_parity}"
cppSource="${ORACLE_BUILD:-$repo/tests/compare_with_cpp/oracle/build}/src/ehunter"
mkdir -p "$workDir"

/usr/bin/c++ -std=gnu++17 -O2 -ffp-contract=off -I"$cppSource" "$scriptDir/json_float_harness.cpp" -o "$workDir/harness"
(cd "$repo" && cargo build --quiet --release -p ehunter --example json_float_parity)

python3 - "$workDir/values.txt" <<'PY'
import random, struct, sys
rng = random.Random(20261220)
def bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]
with open(sys.argv[1], "w") as out:
    def put(b):
        out.write(f"{b:016x}\n")
    for k in range(10_000_000):
        put(bits(k / 100))
        put(bits(k / 1000))
    for _ in range(3_000_000):
        digits = rng.randint(1, 17)
        mantissa = rng.randrange(10 ** (digits - 1), 10 ** digits)
        value = float(f"{mantissa}e{rng.randint(-330, 310)}")
        put(bits(value))
        put(bits(-value))
    for e in range(-340, 310):
        for value in (float(f"1e{e}"), 2.0 ** max(-1074, min(1023, e * 3))):
            b = bits(value)
            for delta in (-1, 0, 1):
                if 0 <= b + delta < 0x7FF0000000000000:
                    put(b + delta)
    for b in range(1, 100_000):
        put(b)
    for _ in range(3_000_000):
        put(rng.getrandbits(64))
PY
"$workDir/harness" < "$workDir/values.txt" > "$workDir/cpp.txt"
"$repo/build/release/examples/json_float_parity" < "$workDir/values.txt" > "$workDir/rust.txt"
echo "values: $(wc -l < "$workDir/values.txt")"
if cmp -s "$workDir/cpp.txt" "$workDir/rust.txt"; then
    echo "identical"
else
    echo "DIFFERENT"; diff "$workDir/cpp.txt" "$workDir/rust.txt" | head -20
    exit 1
fi
