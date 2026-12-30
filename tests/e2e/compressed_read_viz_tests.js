#!/usr/bin/env node
/**
 * Unit and end-to-end SVG parity tests for utils/compressed_read_viz.js.
 *
 * Run from the repo root:
 *   node tests/e2e/compressed_read_viz_tests.js
 */

'use strict';

const assert = require('assert');
const cp = require('child_process');
const fs = require('fs');
const os = require('os');
const path = require('path');
const vizApi = require('../../utils/compressed_read_viz.js');
const { checkCase } = require('./compressed_read_viz_checks.js');

const REPO_DIR = path.resolve(__dirname, '..', '..');

function findExpansionHunterBinary() {
  if (process.env.EH_BINARY) return path.resolve(process.env.EH_BINARY);
  const releaseBinary = path.join(REPO_DIR, 'build', 'release', 'ExpansionHunter');
  return fs.existsSync(releaseBinary) ? releaseBinary : null;
}

let passed = 0;
function test(name, fn) {
  fn();
  passed++;
  console.log('  ok - ' + name);
}

console.log('Running CompressedReadViz JS tests...');

test('base64UrlDecode handles unpadded/padded URL-safe & standard alphabets', () => {
  assert.deepStrictEqual(Array.from(vizApi.base64UrlDecode('')), []);
  assert.deepStrictEqual(Array.from(vizApi.base64UrlDecode('AA')), [0]);
  assert.deepStrictEqual(Array.from(vizApi.base64UrlDecode('AA==')), [0]);
  assert.deepStrictEqual(Array.from(vizApi.base64UrlDecode('-_8')), [0xfb, 0xff]);
  assert.deepStrictEqual(Array.from(vizApi.base64UrlDecode('+/8=')), [0xfb, 0xff]);
  assert.throws(() => vizApi.base64UrlDecode('A'), /invalid Base64 length/);
  assert.throws(() => vizApi.base64UrlDecode('AB!D'), /invalid Base64 character/);
});

test('decodeCompressedReadViz rejects malformed, wrong-version, and deflated payloads', () => {
  assert.throws(() => vizApi.decodeCompressedReadViz(''), /unexpected end/);
  // Version 2 header (0x24)
  assert.throws(() => vizApi.decodeCompressedReadViz('JA'), /unsupported format version 2/);
  // Version 1 + deflated flag (0x15)
  assert.throws(() => vizApi.decodeCompressedReadViz('FQ'), /deflated payloads are not supported/);
});

const ascii = (s) => Array.from(s, (c) => c.charCodeAt(0));

test('decodes the isOfftarget read flag and a read without edits, and draws off-target reads in light teal', () => {
  const bytes = [
    (1 << 4) | 0x04, // version 1, has strand bits
    3, // nodes: left flank, CAG repeat, right flank (ASCII)
    0x02, 4, ...ascii('ACGT'),
    0x03, 3, ...ascii('CAG'),
    0x02, 4, ...ascii('TTGC'),
    1, // panels
    3, 0, 1, 1, 4, 2, 1, // path runs: flank, 4 x CAG, flank (20 bp)
    1, // reads
    0x08, // flags: isOfftarget, forward, unambiguous, does not end at the path end
    4, // start
    6, 0, // modeSpan 6, span - modeSpan = 0
    0, // numOps
  ];
  const encoded = Buffer.from(bytes).toString('base64url');
  const decoded = vizApi.decodeCompressedReadViz(encoded);
  const read = decoded.panels[0].reads[0];
  assert.strictEqual(read.isOfftarget, true);
  assert.deepStrictEqual([read.start, read.end, read.ops.length], [4, 10, 0]);
  assert(vizApi.renderSvg(decoded, { strictReviewerSvg: true }).includes('fill="#9edae5"'));
});

test('escapeXml escapes the text of a string that can come from a shared link', () => {
  assert.strictEqual(vizApi.escapeXml('<img src=x onerror="a&b">'), '&lt;img src=x onerror=&quot;a&amp;b&quot;&gt;');
});

test('decodes a panel without reads', () => {
  const bytes = [
    (1 << 4) | 0x04 | 0x08, // version 1, has strand bits, has consensus edits
    1, // nodes: one flank (ASCII)
    0x02, 4, ...ascii('ACGT'),
    1, // panels
    1, 0, 1, // path runs: the flank
    1, 2, // consensus mismatches: one, at position 2
    0, // reads
    0, // bases other than A, C, G and T
    1, // bases: C, the consensus mismatch
  ];
  const [panel] = vizApi.decodeCompressedReadViz(Buffer.from(bytes).toString('base64url')).panels;
  assert.deepStrictEqual(panel.consensusMismatches, [{ pos: 2, base: 'C' }]);
  assert.deepStrictEqual(panel.reads, []);
});

test("end-to-end parity vs the ExpansionHunter binary's REViewer SVGs on bundled fixtures", () => {
  const binary = findExpansionHunterBinary();
  assert(binary, 'ExpansionHunter binary not found: set EH_BINARY or run cargo build --release');

  // parallel_processing draws two homozygous loci (CHR1_CAG, CHR2_CCG) as collapsed images; offtarget_discovery draws
  // the heterozygous RFC1 twice, without and with its off-target reads, as images that are not collapsed
  const vizFields = [['CompressedReadViz', ''], ['CompressedReadVizWithOfftargetReads', '.with_offtarget_reads']];
  const tmpDir = fs.mkdtempSync(path.join(os.tmpdir(), 'eh_viz_js_test_'));
  try {
    let collapsed = 0;
    let notCollapsed = 0;
    for (const fixture of ['parallel_processing', 'offtarget_discovery']) {
      const fixtureDir = path.join(REPO_DIR, 'tests', 'e2e', 'data', `${fixture}_fixtures`);
      // Both runs use --plot-all, which writes the SVG files to compare with. It also has the repeats of
      // parallel_processing genotyped by the full genotyper; without it they take the fast path, which gives no
      // visualizations.
      const runEh = (outPrefix, extraArgs) => cp.execFileSync(binary, [
        '--reads', path.join(fixtureDir, 'reads.bam'),
        '--reference', path.join(fixtureDir, 'reference.fa'),
        '--catalog', path.join(fixtureDir, 'variant_catalog.json'),
        '--output-prefix', outPrefix,
        '--analysis-mode', 'optimized-streaming',
        '--plot-all',
        '--log-level', 'error',
        ...extraArgs,
      ]);
      const outPrefix = path.join(tmpDir, `${fixture}_with_viz`);
      const disabledPrefix = path.join(tmpDir, `${fixture}_no_viz`);
      runEh(outPrefix, []);
      runEh(disabledPrefix, ['--disable-compressed-readviz-output']);

      const withViz = JSON.parse(fs.readFileSync(outPrefix + '.json', 'utf8'));
      const noViz = JSON.parse(fs.readFileSync(disabledPrefix + '.json', 'utf8'));

      assert.deepStrictEqual(Object.keys(noViz.LocusResults), Object.keys(withViz.LocusResults));
      for (const [locusId, rec] of Object.entries(noViz.LocusResults)) {
        for (const [field] of vizFields) {
          assert.strictEqual(field in rec, false, `${locusId} should not have ${field} when disabled`);
        }
      }

      for (const [locusId, rec] of Object.entries(withViz.LocusResults)) {
        for (const [field, svgSuffix] of vizFields) {
          const label = locusId + svgSuffix;
          const svgPath = `${outPrefix}.${label}.svg`;
          const encoded = rec[field];
          if (!fs.existsSync(svgPath)) {
            assert.strictEqual(encoded, undefined, `${label} unexpectedly had ${field} without REViewer SVG`);
            continue;
          }
          assert(typeof encoded === 'string' && encoded.length > 0, `${label} missing ${field}`);
          if (checkCase(label, fs.readFileSync(svgPath, 'utf8'), encoded).isCollapsedIdenticalPaths) {
            collapsed++;
          } else {
            notCollapsed++;
          }
        }
      }
    }
    assert(collapsed >= 1 && notCollapsed >= 1,
      `Expected collapsed and non-collapsed images, got ${collapsed} collapsed and ${notCollapsed} not collapsed`);
  } finally {
    fs.rmSync(tmpDir, { recursive: true, force: true });
  }
});

console.log(`All ${passed} tests passed.`);
