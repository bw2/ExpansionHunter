#!/usr/bin/env node
/**
 * Decodes every CompressedReadViz that the Rust REViewer port wrote (the output of the reviewer_parity example) with
 * utils/compressed_read_viz.js, and checks it against the port's own REViewer SVG of the same case (see checkCase in
 * tests/e2e/compressed_read_viz_checks.js).
 *
 * Usage: node tests/compare_with_cpp/parity/reviewer/check_crv_with_js.js <reviewer_parity output>
 */

'use strict';

const fs = require('fs');
const { checkCase } = require('../../../e2e/compressed_read_viz_checks.js');

const output = fs.readFileSync(process.argv[2]);
let pos = 0;
let caseId = '';
let svg = null;
let checked = 0;
let failed = 0;
const readLine = () => {
  const end = output.indexOf(0x0a, pos);
  const line = output.toString('latin1', pos, end < 0 ? output.length : end);
  pos = end < 0 ? output.length : end + 1;
  return line;
};
while (pos < output.length) {
  const fields = readLine().split('\t');
  if (fields[0] === 'C') {
    caseId = fields[1];
    svg = null;
  } else if (fields[0] === 'SVG' && fields[1] !== 'ERR') {
    const length = parseInt(fields[1], 10);
    svg = output.toString('latin1', pos, pos + length);
    pos += length;
  } else if (fields[0] === 'CRV' && fields[1] !== 'ERR' && fields[1] !== 'none' && svg !== null) {
    try {
      checkCase(caseId, svg, fields[1]);
      checked++;
    } catch (error) {
      failed++;
      console.error(`${caseId}: ${error.message}`);
    }
  }
}
console.log(`${checked} checked, ${failed} failed`);
process.exit(failed === 0 ? 0 : 1);
