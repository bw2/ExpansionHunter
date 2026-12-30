"""Writes one line per graph of a differential-driver output: graph index, line count and FNV-1a 64 hash of its block.

This is the format of crates/graphtools/tests/data/gapped_aligner_cpp_seed7_100x5.txt (see
run_gapped_aligner_parity.sh --write-test-data).

Usage: fingerprint.py <driver output> <seed> <num_graphs> <reads_per_graph> > fingerprint.txt
"""
import sys


def fnv1a64(data):
    """Returns the 64-bit FNV-1a hash of the given bytes."""
    value = 0xCBF29CE484222325
    for byte in data:
        value ^= byte
        value = (value * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return value


def blocks(text):
    """Yields the lines of each graph's block, each starting at its 'G<i> shape' line."""
    current = []
    for line in text.splitlines(keepends=True):
        if line.startswith('G') and ' shape ' in line and current:
            yield current
            current = []
        current.append(line)
    if current:
        yield current


path, seed, num_graphs, reads_per_graph = sys.argv[1:]
print(f'# C++ graph-tools gapped_aligner_diff_driver {seed} {num_graphs} {reads_per_graph}: graph, lines, '
      'FNV-1a 64 of its output')
for index, block in enumerate(blocks(open(path, 'rb').read().decode())):
    print(f'G{index} {len(block)} {fnv1a64("".join(block).encode()):016x}')
