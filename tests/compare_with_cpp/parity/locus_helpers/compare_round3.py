"""Compares two strand-bias outputs of locus_helpers_harness.cpp (lines "<g|r> <forward> <reverse> <hex double>", joined
with '|' by paste) after rounding each value as the JSON writer and the genotype-quality features do (round3:
std::round(value * 1000) / 1000). Prints how many values differ before and after rounding. Exits with status 1 if any
differ after rounding, a program failed (the runner then ends its output with a PROGRAM FAILED line) or there are none.
"""
import math
import struct
import sys


def to_double(bits_hex):
    return struct.unpack('>d', bytes.fromhex(bits_hex))[0]


def round3(value):
    scaled = value * 1000.0
    floor = math.floor(scaled)
    return (floor + 1 if scaled - floor >= 0.5 else floor) / 1000.0


lines = differing = differing_after_rounding = 0
for line in sys.stdin:
    first, second = line.rstrip('\n').split('|')
    lines += 1
    if "PROGRAM FAILED" in line:
        sys.exit(line)
    if first == second:
        continue
    differing += 1
    first_value, second_value = to_double(first.split()[3]), to_double(second.split()[3])
    if round3(first_value) != round3(second_value):
        differing_after_rounding += 1
        print(f"differs after rounding: {first} {second}")
print(f"lines={lines} differing={differing} differing_after_round3={differing_after_rounding}")
sys.exit(1 if differing_after_rounding or not lines else 0)
