#!/usr/bin/env node
/**
 * Unit and end-to-end SVG parity tests for utils/compressed_read_viz.js.
 *
 * Run from the repo root:
 *   node utils/compressed_read_viz_tests.js
 */

'use strict';

const assert = require('assert');
const cp = require('child_process');
const fs = require('fs');
const os = require('os');
const path = require('path');
const vizApi = require('./compressed_read_viz.js');

const REPO_DIR = path.resolve(__dirname, '..');

function findExpansionHunterBinary() {
  const candidates = [
    path.join(REPO_DIR, 'build', 'ehunter-prefix', 'src', 'ehunter-build', 'ExpansionHunter'),
    path.join(REPO_DIR, 'build', 'install', 'bin', 'ExpansionHunter'),
    path.join(REPO_DIR, 'build', 'ExpansionHunter'),
  ];
  for (const p of candidates) {
    if (fs.existsSync(p)) return p;
  }
  return null;
}

function parseSvgPrimitives(svgStr) {
  const mDim = svgStr.match(/<svg width="(\d+)" height="(\d+)"/);
  assert(mDim, 'SVG missing width/height header');
  const width = parseInt(mDim[1], 10);
  const height = parseInt(mDim[2], 10);
  const body = svgStr.slice(svgStr.indexOf('</defs>') + 7);

  const rects = [];
  const paths = [];
  const lines = [];
  const texts = [];

  for (const m of body.matchAll(/<rect x="(\d+)" y="(\d+)" width="(\d+)" height="(\d+)" stroke="([^"]*)" fill="([^"]*)" opacity="([^"]*)" \/>/g)) {
    rects.push({ x: +m[1], y: +m[2], w: +m[3], h: +m[4], stroke: m[5], fill: m[6], opacity: +m[7] });
  }
  for (const m of body.matchAll(/<path d="([^"]*)" fill="([^"]*)" stroke="([^"]*)"\/>/g)) {
    paths.push({ d: m[1], fill: m[2], stroke: m[3] });
  }
  for (const m of body.matchAll(/<line\s+x1="(\d+)" y1="(\d+)" x2="(\d+)" y2="(\d+)"([^>]*)\/>/g)) {
    const attrs = m[5];
    const kind = attrs.includes('marker-start') ? 'arrows' : (attrs.includes('stroke-width:3px') ? 'vert' : 'horiz');
    lines.push({ x1: +m[1], y1: +m[2], x2: +m[3], y2: +m[4], kind });
  }
  for (const m of body.matchAll(/<text x="(\d+)" y="(\d+)"[^>]*stroke="([^"]*)"[^>]*>([^<]*)<\/text>/g)) {
    texts.push({ x: +m[1], y: +m[2], stroke: m[3], text: m[4] });
  }
  return { width, height, rects, paths, lines, texts };
}

function rasterizeSvg(parsed) {
  const cells = new Map();
  for (const r of parsed.rects) {
    if (r.stroke !== 'none') {
      cells.set(`box:${r.y},${r.x},${r.w},${r.h}`, `${r.fill}|${r.stroke}|${r.opacity}`);
    } else {
      for (let x = r.x; x < r.x + r.w; x += 10) {
        cells.set(`read:${r.y},${x}`, `${r.fill}|${r.opacity}|${r.h}`);
      }
    }
  }
  for (const l of parsed.lines) {
    if (l.kind === 'horiz') {
      for (let x = l.x1; x < l.x2; x += 10) {
        cells.set(`del:${l.y1},${x}`, 'black');
      }
    } else if (l.kind === 'vert') {
      const k = `ins:${l.y1},${l.x1},${l.y2}`;
      cells.set(k, (cells.get(k) || 0) + 1);
    } else if (l.kind === 'arrows') {
      cells.set(`arr:${l.y1},${l.x1},${l.x2}`, 'black');
    }
  }
  for (const p of parsed.paths) {
    cells.set(`path:${p.d}`, `${p.fill}|${p.stroke}`);
  }
  for (const t of parsed.texts) {
    const k = `txt:${t.y},${t.x},${t.stroke},${t.text}`;
    cells.set(k, (cells.get(k) || 0) + 1);
  }
  return cells;
}

function assertCollapsedUnionParity(locusId, cppParsed, jsParsed) {
  assert.strictEqual(cppParsed.width, jsParsed.width, `${locusId}: collapsed width mismatch`);
  const summarize = (parsed) => {
    let baseCols = 0, greyCols = 0, delCols = 0, insTicks = 0;
    const letters = new Map();
    for (const r of parsed.rects) {
      if (r.h === 10 && r.stroke === 'none') {
        baseCols += r.w / 10;
        if (r.fill === '#cdcdcd') greyCols += r.w / 10;
      }
    }
    for (const l of parsed.lines) {
      if (l.kind === 'horiz') delCols += (l.x2 - l.x1) / 10;
      if (l.kind === 'vert') insTicks++;
    }
    const readYs = new Set(parsed.rects.filter((r) => r.h === 10).map((r) => r.y + 5));
    for (const t of parsed.texts) {
      if (readYs.has(t.y)) {
        const k = `${t.x}:${t.text}`;
        letters.set(k, (letters.get(k) || 0) + 1);
      }
    }
    return { baseCols, greyCols, delCols, insTicks, letters };
  };
  const cs = summarize(cppParsed);
  const js = summarize(jsParsed);
  assert.strictEqual(cs.baseCols, js.baseCols, `${locusId}: baseCols mismatch`);
  assert.strictEqual(cs.greyCols, js.greyCols, `${locusId}: greyCols mismatch`);
  assert.strictEqual(cs.delCols, js.delCols, `${locusId}: delCols mismatch`);
  assert.strictEqual(cs.insTicks, js.insTicks, `${locusId}: insTicks mismatch`);
  assert.strictEqual(cs.letters.size, js.letters.size, `${locusId}: letter map size mismatch`);
  for (const [k, v] of cs.letters) {
    assert.strictEqual(js.letters.get(k), v, `${locusId}: letter mismatch at ${k}`);
  }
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

test('decodes the isOfftarget read flag and a read without edits, and draws off-target reads in light teal', () => {
  const ascii = (s) => Array.from(s, (c) => c.charCodeAt(0));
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
  const encoded = Buffer.from(bytes).toString('base64').replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
  const decoded = vizApi.decodeCompressedReadViz(encoded);
  const read = decoded.panels[0].reads[0];
  assert.strictEqual(read.isOfftarget, true);
  assert.deepStrictEqual([read.start, read.end, read.ops.length], [4, 10, 0]);
  assert(vizApi.renderSvg(decoded, { strictReviewerSvg: true }).includes('fill="#9edae5"'));
});

test('end-to-end parity vs C++ ExpansionHunter REViewer SVGs on bundled fixture', () => {
  const binary = findExpansionHunterBinary();
  assert(binary, 'ExpansionHunter binary not found in build/');

  const fixtureDir = path.join(REPO_DIR, 'ehunter', 'tests', 'data', 'parallel_processing_fixtures');
  const tmpDir = fs.mkdtempSync(path.join(os.tmpdir(), 'eh_viz_js_test_'));
  try {
    const outPrefix = path.join(tmpDir, 'with_viz');
    const disabledPrefix = path.join(tmpDir, 'no_viz');

    cp.execFileSync(binary, [
      '--reads', path.join(fixtureDir, 'reads.bam'),
      '--reference', path.join(fixtureDir, 'reference.fa'),
      '--catalog', path.join(fixtureDir, 'variant_catalog.json'),
      '--output-prefix', outPrefix,
      '--analysis-mode', 'optimized-streaming',
      '--plot-all',
      '--log-level', 'error',
    ]);

    cp.execFileSync(binary, [
      '--reads', path.join(fixtureDir, 'reads.bam'),
      '--reference', path.join(fixtureDir, 'reference.fa'),
      '--catalog', path.join(fixtureDir, 'variant_catalog.json'),
      '--output-prefix', disabledPrefix,
      '--analysis-mode', 'optimized-streaming',
      '--disable-compressed-readviz-output',
      '--log-level', 'error',
    ]);

    const withViz = JSON.parse(fs.readFileSync(outPrefix + '.json', 'utf8'));
    const noViz = JSON.parse(fs.readFileSync(disabledPrefix + '.json', 'utf8'));

    for (const [locusId, rec] of Object.entries(noViz.LocusResults)) {
      assert.strictEqual('CompressedReadViz' in rec, false, `${locusId} should not have CompressedReadViz when disabled`);
    }

    let checked = 0;
    for (const [locusId, rec] of Object.entries(withViz.LocusResults)) {
      const svgPath = `${outPrefix}.${locusId}.svg`;
      const hasSvg = fs.existsSync(svgPath);
      const encoded = rec.CompressedReadViz;
      if (!hasSvg) {
        assert.strictEqual(encoded, undefined, `${locusId} unexpectedly had CompressedReadViz without REViewer SVG`);
        continue;
      }
      assert(typeof encoded === 'string' && encoded.length > 0, `${locusId} missing CompressedReadViz`);
      const decoded = vizApi.decodeCompressedReadViz(encoded);
      assert.strictEqual(decoded.version, 1);
      assert.strictEqual(decoded.hasStrand, true);

      // Verify all rendering modes succeed and produce valid SVG
      for (const colorMode of ['reviewer', 'reviewer+strand', 'strand']) {
        const svg = vizApi.renderSvg(decoded, { colorMode, dimSoftclips: true, splitCollapsedHomozygous: true, idPrefix: 'p_' });
        assert(svg.startsWith('<svg ') && svg.trim().endsWith('</svg>'));
      }

      // Verify exact visual parity against C++ REViewer SVG
      const cppSvg = fs.readFileSync(svgPath, 'utf8');
      const jsSvg = vizApi.renderSvg(decoded, { strictReviewerSvg: true });
      const cppParsed = parseSvgPrimitives(cppSvg);
      const jsParsed = parseSvgPrimitives(jsSvg);

      if (!decoded.isCollapsedIdenticalPaths) {
        assert.strictEqual(cppParsed.width, jsParsed.width, `${locusId}: width mismatch`);
        assert.strictEqual(cppParsed.height, jsParsed.height, `${locusId}: height mismatch`);
        const cppMap = rasterizeSvg(cppParsed);
        const jsMap = rasterizeSvg(jsParsed);
        assert.strictEqual(cppMap.size, jsMap.size, `${locusId}: SVG cell count mismatch`);
        for (const [k, v] of cppMap) {
          assert.strictEqual(jsMap.get(k), v, `${locusId}: SVG cell mismatch at ${k}`);
        }
      } else {
        assertCollapsedUnionParity(locusId, cppParsed, jsParsed);
      }

      // Truncating every byte prefix must throw cleanly
      const raw = vizApi.base64UrlDecode(encoded);
      for (let cut = 0; cut < Math.min(raw.length, 40); cut++) {
        const b64 = Buffer.from(raw.subarray(0, cut)).toString('base64').replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
        assert.throws(() => vizApi.decodeCompressedReadViz(b64));
      }
      checked++;
    }
    assert(checked >= 2, `Expected >=2 loci checked, got ${checked}`);
  } finally {
    fs.rmSync(tmpDir, { recursive: true, force: true });
  }
});

console.log(`All ${passed} tests passed.`);
