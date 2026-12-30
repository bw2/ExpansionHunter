# Sourced by the parity run scripts, which set $repo to the repository root and, before they call the functions that
# write files, $workDir to their work directory: the option parsing, the input sets, the build of the Rust example, the
# dump and comparison steps, and the counts and the verdict.

numRuns=0       # the comparisons made
numDifferent=0  # those that differ, and the input sets whose dump failed

# fixtureSets: the example and e2e fixture sets of fixture_sets.tsv (which the Python runners read too), one per line as
# "<set name> TAB <reads> TAB <reference> TAB <catalog>" with absolute paths. A run script reads them with
#   while IFS=$'\t' read -r -u 3 name reads reference catalog; do ...; done 3< <(fixtureSets)
# The functions below print further input sets in the same format.
fixtureSets() {
    awk -F'\t' -v OFS='\t' -v repo="$repo" '!/^#/ && NF { print $1, repo "/" $2, repo "/" $3, repo "/" $4 }' \
        "$repo/tests/compare_with_cpp/parity/fixture_sets.tsv"
}

if [ -z "$(fixtureSets)" ]; then
    echo "tests/compare_with_cpp/parity/fixture_sets.tsv lists no fixture set" >&2
    exit 1
fi

# switchedDiscoverySets: the fixture sets with the opposite setting of off-target region discovery, one per line as
# fixtureSets prints them with the harness's option as a fifth field: "<set name>_discover" with --discover, or, where
# the catalog turns discovery on, "<set name>_no_discovery" with a copy of the catalog that turns it off and an empty
# option. The example is left out: its only locus has two variants, and --discover adds discovery only at loci with one,
# so it would only repeat the example.
switchedDiscoverySets() {
    local name reads reference catalog
    while IFS=$'\t' read -r name reads reference catalog; do
        if grep -q '"DiscoverOfftargetRegions": true' "$catalog"; then
            sed 's/"DiscoverOfftargetRegions": true/"DiscoverOfftargetRegions": false/' "$catalog" \
                > "$workDir/${name}_no_discovery_catalog.json"
            printf '%s\t%s\t%s\t%s\t\n' "${name}_no_discovery" "$reads" "$reference" \
                "$workDir/${name}_no_discovery_catalog.json"
        elif [ "$name" != example ]; then
            printf '%s\t%s\t%s\t%s\t--discover\n' "${name}_discover" "$reads" "$reference" "$catalog"
        fi
    done < <(fixtureSets)
}

# rfc1FixtureSets: the RFC1 fixture samples, one per line as fixtureSets prints them
rfc1FixtureSets() {
    local fixtures="$repo/tests/e2e/data/rfc1_fixtures" bam
    for bam in "$fixtures"/*.bam; do
        printf 'rfc1_fixture_%s\t%s\t%s\t%s\n' "$(basename "$bam" .bam)" "$bam" "$fixtures/reference.fa.gz" \
            "$fixtures/variant_catalog.json"
    done
}

# minicramSets: the minicrams of --minicrams (none without it), one per line as fixtureSets prints them. They are
# private data: the sets are numbered, minicram_1, minicram_2, ... in glob order.
minicramSets() {
    local cram number=0
    if [ -n "$minicrams" ]; then
        for cram in "$minicrams"/*.cram; do
            number=$((number + 1))
            printf 'minicram_%s\t%s\t%s\t%s\n' "$number" "$cram" "$minicramReference" "$minicramCatalog"
        done
    fi
}

# checkMinicramOptions: exits with an error if the minicram directory $minicrams is set, but $minicramReference or
# $minicramCatalog is not, or the directory has no .cram file
checkMinicramOptions() {
    if [ -z "$minicrams" ]; then
        return
    fi
    if [ -z "$minicramReference" ] || [ -z "$minicramCatalog" ]; then
        echo "the minicrams need a reference and a catalog" >&2
        exit 2
    fi
    if ! compgen -G "$minicrams/*.cram" > /dev/null; then
        echo "no .cram file in the minicram directory $minicrams" >&2
        exit 2
    fi
}

# buildRustExample <example> [package]: builds an example of the package (default: ehunter) in the release and
# release-checked profiles and sets rustRelease and rustChecked to the two programs
buildRustExample() {
    local example="$1" package="${2:-ehunter}" profile
    for profile in release release-checked; do
        (cd "$repo" && cargo build --quiet --profile "$profile" -p "$package" --example "$example")
    done
    rustRelease="$repo/build/release/examples/$example"
    rustChecked="$repo/build/release-checked/examples/$example"
}

# dumpInput <name> <harness command...>: writes the command's output, the dump of an input set, to
# $workDir/dumps/<name>.txt and its messages to <name>.err there, and prints its summary line. If the command fails,
# says so, counts that once in numDifferent, removes the incomplete dump, moves the messages (which can hold private
# data) to $workDir/<name>.dump.err and returns 1, so that the caller goes on with the next input set:
#   if dumpInput "$name" "$harness" dump ...; then checkDump ...; fi
dumpInput() {
    local name="$1" base="$workDir/dumps/$1"
    shift
    rm -f "$workDir/$name.dump.err"
    if ! "$@" > "$base.txt" 2> "$base.err"; then
        numDifferent=$((numDifferent + 1))
        rm -f "$base.txt"
        mv "$base.err" "$workDir/$name.dump.err"
        echo "$name: DUMP FAILED, messages in $workDir/$name.dump.err"
        return 1
    fi
    echo "$name: $(grep -E '^(dump|random):' "$base.err" || echo dumped)"
}

# hashOutput: the SHA-1 of the standard input
hashOutput() {
    shasum | cut -d' ' -f1
}

# comparedOutput: passes through the part of either side's output that is compared, which is all of it unless a run
# script defines its own comparedOutput to leave out what the Rust version computes differently on purpose
comparedOutput() {
    cat
}

# compareOutputs <label> <oracle command...> -- <Rust arguments...>: runs the oracle command, whose output passes
# through the run script's countOutput (which writes its counts to the file it is given, here $counts), and $rustRelease
# and $rustChecked with the arguments, and compares what comparedOutput keeps of the outputs by SHA-1 as they stream.
# Counts the run and sets result to "identical", or to "DIFFERENT (...)" if an output differs, a program fails or the
# oracle prints nothing. The programs' messages go to $workDir/<label>.err and, unless the outputs are identical, the
# differing lines to $workDir/<label>.diff. A run script that reads the oracle's or the release-checked output
# afterwards sets oracleOutput or checkedOutput to a file for it. The run script prints the result with reportRun.
oracleOutput=/dev/null
checkedOutput=/dev/null
compareOutputs() {
    local label="$1" messages="$workDir/$1.err" oracleCommand cppHash releaseHash checkedHash differingRust
    oracleCommand=()
    shift
    while [ "$1" != -- ]; do
        oracleCommand+=("$1")
        shift
    done
    shift
    counts="$workDir/counts.txt"
    rm -f "$counts" "$messages" "$workDir/$label.diff"
    # With pipefail, each pipeline fails if any of its programs does
    cppHash=$("${oracleCommand[@]}" 2>> "$messages" | tee "$oracleOutput" | countOutput "$counts" | comparedOutput \
        | hashOutput) || cppHash=failed
    releaseHash=$("$rustRelease" "$@" 2>> "$messages" | comparedOutput | hashOutput) || releaseHash=failed
    checkedHash=$("$rustChecked" "$@" 2>> "$messages" | tee "$checkedOutput" | comparedOutput | hashOutput) \
        || checkedHash=failed

    numRuns=$((numRuns + 1))
    result=identical
    if [ "$cppHash" = failed ]; then
        markDifferent "oracle failed"
    elif [ "$cppHash" = "$(hashOutput < /dev/null)" ]; then
        markDifferent "nothing to compare, the oracle printed nothing"
    fi
    if [ "$releaseHash" != "$cppHash" ] || [ "$checkedHash" != "$cppHash" ]; then
        markDifferent "$(printf 'release %s, release-checked %s' "$(describeHash "$releaseHash" "$cppHash")" \
            "$(describeHash "$checkedHash" "$cppHash")")"
    fi
    if [ "$result" != identical ]; then
        # One after the other, as the programs of some runners write and remove the same files
        differingRust="$rustRelease"
        if [ "$releaseHash" = "$cppHash" ]; then
            differingRust="$rustChecked"
        fi
        "${oracleCommand[@]}" 2> /dev/null | comparedOutput > "$workDir/cpp_output.txt" || true
        "$differingRust" "$@" 2> /dev/null | comparedOutput > "$workDir/rust_output.txt" || true
        diff "$workDir/cpp_output.txt" "$workDir/rust_output.txt" > "$workDir/$label.diff" || true
        rm -f "$workDir/cpp_output.txt" "$workDir/rust_output.txt"
    fi
}

# describeHash <Rust hash> <oracle hash>: failed, same or differs
describeHash() {
    if [ "$1" = failed ]; then
        echo failed
    elif [ "$1" = "$2" ]; then
        echo same
    else
        echo differs
    fi
}

# markDifferent <reason>: makes the result of the current run DIFFERENT and counts it, or adds a reason to a result that
# already is
markDifferent() {
    if [ "$result" = identical ]; then
        numDifferent=$((numDifferent + 1))
        result="DIFFERENT ($1)"
    else
        result="$result ($1)"
    fi
}

# reportRun <label> <text>: prints the text and the result of a run and, unless it is identical, where its differing
# lines and messages are. They are not printed, since those of a private input set hold read data.
reportRun() {
    echo "$2 result=$result"
    if [ "$result" = identical ]; then
        rm -f "$workDir/$1.err"
    else
        echo "$1: differing lines and messages in $workDir/$1.*"
    fi
}

# reportVerdict: prints the number of comparisons and of differences; fails if there is a difference or no comparison
reportVerdict() {
    echo "runs: $numRuns, different or failed: $numDifferent"
    [ "$numRuns" -gt 0 ] && [ "$numDifferent" -eq 0 ]
}

# describeCounts <count names> <counts file>: the tab-separated counts line of the file as name=value pairs
describeCounts() {
    awk -F'\t' -v names="$1" 'BEGIN { split(names, name, " ") }
        { for (i = 1; i <= NF; i++) printf "%s%s=%s", (i > 1 ? " " : ""), name[i], $i; print "" }' "$2"
}

# summarizeRun <input group> <configuration>: adds the counts and the result of the last comparison to $summaryFile, for
# summarizeCounts
summarizeRun() {
    printf '%s\t%s\t%s\t%s\n' "$1" "$2" "$(cat "$counts")" "$([ "$result" = identical ] && echo 1 || echo 0)" \
        >> "$summaryFile"
}

# summarizeCounts <count names> <summary file> <key columns>: the run and identical-run counts and the totals of the
# counts of a summary file of "<input group> TAB <configuration> TAB <counts, in the order of the names> TAB <1 if
# identical, else 0>" lines, by input group and configuration (key columns 2), by input group (1) or overall (0)
summarizeCounts() {
    awk -F'\t' -v names="$1" -v keyColumns="$3" '
        BEGIN { numNames = split(names, name, " ") }
        {
            key = keyColumns == 2 ? $1 " [" $2 "]" : (keyColumns == 1 ? $1 : "all")
            if (!(key in runs)) order[++numKeys] = key
            runs[key]++; identical[key] += $NF
            for (i = 3; i < NF; i++) total[key, i - 2] += $i
        }
        END {
            for (k = 1; k <= numKeys; k++) {
                key = order[k]
                printf "%s: runs=%d identical=%d", key, runs[key], identical[key]
                for (i = 1; i <= numNames; i++) printf " %s=%d", name[i], total[key, i]
                print ""
            }
        }' "$2"
}

# parseRunnerOptions [--option=variable ...] -- "$@": sets variables from a run script's options, each of which takes
# one value: those all these scripts take, --work-dir (workDir), --minicrams (minicrams), --minicram-reference
# (minicramReference) and --minicram-catalog (minicramCatalog), and the script's own ones, listed before "--" with the
# variables they set. An option not given leaves the default the script set (the minicram ones are empty by default).
# --minicrams needs --minicram-reference and --minicram-catalog, and a directory with .cram files.
parseRunnerOptions() {
    local knownOptions="--work-dir=workDir --minicrams=minicrams --minicram-reference=minicramReference"
    knownOptions="$knownOptions --minicram-catalog=minicramCatalog"
    local knownOption optionVariable
    while [ "$1" != -- ]; do
        knownOptions="$knownOptions $1"
        shift
    done
    shift
    minicrams=""
    minicramReference=""
    minicramCatalog=""
    while [ $# -gt 0 ]; do
        optionVariable=""
        for knownOption in $knownOptions; do
            if [ "${knownOption%%=*}" = "$1" ]; then
                optionVariable="${knownOption#*=}"
            fi
        done
        if [ -z "$optionVariable" ]; then
            echo "unknown option $1" >&2
            exit 2
        fi
        if [ -z "${2:-}" ]; then
            echo "option $1 needs a value" >&2
            exit 2
        fi
        printf -v "$optionVariable" '%s' "$2"
        shift 2
    done
    checkMinicramOptions
}
