#!/usr/bin/env bash
# Runs the Python end-to-end tests (every tests/e2e/*_tests.py) against a built ExpansionHunter binary, then the
# CompressedReadViz decoder tests (tests/e2e/compressed_read_viz_tests.js, which need node), whose end-to-end test checks
# the binary's CompressedReadViz against its SVG images. The QC dashboard's tests need numpy and plotly.
# EH_BINARY is made absolute, since the Python tests run in tests/e2e. unittest reports a run in which it found no tests
# or skipped some as OK; here it fails.
set -euo pipefail
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export EH_BINARY="$(cd "$(dirname "${EH_BINARY:-$REPO_DIR/build/release/ExpansionHunter}")" && pwd)/$(basename "${EH_BINARY:-ExpansionHunter}")"
cd "$REPO_DIR/tests/e2e"
python3 - << 'EOF'
import sys
import unittest

result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.discover(".", pattern="*_tests.py"))
if not result.testsRun or result.skipped:
    sys.exit("FAILED: no end-to-end tests were found, or some were skipped")
sys.exit(not result.wasSuccessful())
EOF
node "$REPO_DIR/tests/e2e/compressed_read_viz_tests.js"
