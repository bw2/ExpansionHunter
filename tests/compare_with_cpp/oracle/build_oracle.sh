#!/bin/bash
# Builds the C++ ExpansionHunter "oracle": the commit in BASELINE plus patches/P*.patch (applied in name order), which
# remove hash-order and platform nondeterminism so that its output can be compared exactly with the Rust port.
#
# Usage:
#   tests/compare_with_cpp/oracle/build_oracle.sh               patched build   -> build/bin/ExpansionHunter-oracle
#   tests/compare_with_cpp/oracle/build_oracle.sh --unpatched   unpatched build -> build/bin/ExpansionHunter-unpatched
# The build directory is next to this script.
#
# The source is read with `git archive` from this repository's history, which holds the C++ version up to v6.0.0 and
# the few commits after it ($EH_CPP_REPO names another clone). Re-running is safe: the source tree is
# re-extracted (and the patches re-applied) only when the commit or a patch changed; that recompiles every file, and any
# other run of the CMake build is incremental. Only the ehunter CMake subproject is built, against the Homebrew
# dependencies.
set -euo pipefail

oracleDir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cppRepo="${EH_CPP_REPO:-$oracleDir/../../..}"
commit="$(tr -d '[:space:]' < "$oracleDir/BASELINE")"
buildRoot="$oracleDir/build"

case "${1:-}" in
    "")
        variant=oracle
        srcDir="$buildRoot/src"
        cmakeBuildDir="$buildRoot/ehunter"
        LC_COLLATE=C
        shopt -s nullglob
        patches=("$oracleDir"/patches/P*.patch)
        if [ ${#patches[@]} -eq 0 ]; then
            echo "ERROR: no patches found in $oracleDir/patches" >&2
            exit 1
        fi
        ;;
    --unpatched)
        variant=unpatched
        srcDir="$buildRoot/src-unpatched"
        cmakeBuildDir="$buildRoot/ehunter-unpatched"
        patches=()
        ;;
    *)
        echo "Usage: $0 [--unpatched]" >&2
        exit 2
        ;;
esac

git -C "$cppRepo" rev-parse --verify --quiet "$commit^{commit}" > /dev/null \
    || { echo "ERROR: commit $commit not found in $cppRepo. It needs a full clone (git fetch --unshallow)" >&2; exit 1; }

# (a)+(b) Extract the commit and apply the patches, unless the source tree already holds exactly this commit and
# these patches. A failed run leaves no stamp, so the next run starts again from a fresh extraction.
stamp="commit $commit"
for patchFile in ${patches[@]+"${patches[@]}"}; do
    stamp="$stamp
$(basename "$patchFile") $(shasum -a 256 < "$patchFile" | cut -d' ' -f1)"
done
stampFile="$srcDir/.oracle_source_stamp"
if [ -f "$stampFile" ] && [ "$(cat "$stampFile")" = "$stamp" ]; then
    echo "Source tree $srcDir is up to date ($commit + ${#patches[@]} patches)"
else
    echo "Extracting $commit from $cppRepo into $srcDir"
    rm -rf "$srcDir"
    mkdir -p "$srcDir"
    # -m gives the files the current time instead of the commit's, which can be older than the object files of the last
    # build; make would then keep the outdated objects
    git -C "$cppRepo" archive "$commit" | tar -x -m -C "$srcDir"
    for patchFile in ${patches[@]+"${patches[@]}"}; do
        echo "Applying $(basename "$patchFile")"
        # --fuzz=0: every context line must match exactly; patch exits nonzero (stopping the script) if any hunk fails
        patch -p1 --forward --batch --fuzz=0 -d "$srcDir" < "$patchFile"
    done
    printf '%s\n' "$stamp" > "$stampFile"
fi

# (c) Configure and build the ehunter subproject
cmake -S "$srcDir/ehunter" -B "$cmakeBuildDir" -DCMAKE_BUILD_TYPE=Release \
    "-DCMAKE_PREFIX_PATH=/opt/homebrew;/opt/homebrew/opt/icu4c" \
    "-DCMAKE_CXX_FLAGS=-Wno-deprecated-literal-operator -ffp-contract=off" \
    -DCMAKE_CXX_COMPILER=/usr/bin/c++ \
    -DCMAKE_EXE_LINKER_FLAGS=-L/opt/homebrew/opt/icu4c/lib
cmake --build "$cmakeBuildDir" --target ExpansionHunter UnitTests -j 12

# (d) Copy the binary. Copying to a temporary name and renaming gives the copy a new inode, since on macOS overwriting
# a signed binary in place can get later runs of it killed.
mkdir -p "$buildRoot/bin"
cp "$cmakeBuildDir/ExpansionHunter" "$buildRoot/bin/ExpansionHunter-$variant.tmp"
mv -f "$buildRoot/bin/ExpansionHunter-$variant.tmp" "$buildRoot/bin/ExpansionHunter-$variant"
echo "Built $buildRoot/bin/ExpansionHunter-$variant"
echo "Unit tests: $cmakeBuildDir/UnitTests"
