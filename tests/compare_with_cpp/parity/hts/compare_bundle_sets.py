"""Compares the C++ and Rust outputs of a route or route-random run line by line, ignoring the order of the loci in
each bundle list. Used by run_hts_parity.sh when the outputs differ: the interval tree of AnalyzerFinder sorts by start
with std::sort, whose order of equal starts is left to the standard library, while the port keeps them in insertion
order. The outputs hold no window starts, so a reordering is accepted without checking that the reordered loci have
equal starts. Exits with status 1 if any line differs by more than the order, or the line counts differ.

Usage: python3 compare_bundle_sets.py <cpp_output> <rs_output>
"""
import itertools
import sys


def bundle_sets(line):
    return [sorted(field.split(",")) for field in line.rstrip("\n").replace("|", "\t").split("\t")]


def main():
    num_lines = num_reordered = num_set_differences = 0
    with open(sys.argv[1]) as cpp, open(sys.argv[2]) as rs:
        for cpp_line, rs_line in itertools.zip_longest(cpp, rs):
            num_lines += 1
            if cpp_line is None or rs_line is None:
                num_set_differences += 1
                print("DIFFERENT NUMBER OF LINES")
                break
            if cpp_line == rs_line:
                continue
            if bundle_sets(cpp_line) == bundle_sets(rs_line):
                num_reordered += 1
            else:
                num_set_differences += 1
                print("SET DIFFERENCE\n" + cpp_line + rs_line, end="")
    print(f"lines={num_lines} identical={num_lines - num_reordered - num_set_differences} "
          f"reordered_only={num_reordered} set_differences={num_set_differences}")
    sys.exit(1 if num_set_differences else 0)


if __name__ == "__main__":
    main()
