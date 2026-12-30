/**
 * The checks of an encoded CompressedReadViz against the REViewer SVG of the same reads, used by
 * tests/e2e/compressed_read_viz_tests.js and tests/compare_with_cpp/parity/reviewer/check_crv_with_js.js.
 */

'use strict';

const assert = require('assert');
const vizApi = require('../../utils/compressed_read_viz.js');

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

function assertCollapsedUnionParity(label, expectedParsed, jsParsed) {
  assert.strictEqual(expectedParsed.width, jsParsed.width, `${label}: collapsed width mismatch`);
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
  const es = summarize(expectedParsed);
  const js = summarize(jsParsed);
  for (const key of ['baseCols', 'greyCols', 'delCols', 'insTicks']) {
    assert.strictEqual(es[key], js[key], `${label}: ${key} mismatch`);
  }
  assert.strictEqual(es.letters.size, js.letters.size, `${label}: letter map size mismatch`);
  for (const [k, v] of es.letters) {
    assert.strictEqual(js.letters.get(k), v, `${label}: letter mismatch at ${k}`);
  }
}

/**
 * Checks that an encoded CompressedReadViz decodes, that every rendering mode gives an SVG, that its strict REViewer
 * rendering draws the same primitives as `expectedSvg` (or, for a collapsed homozygous payload, the same union of read
 * primitives), and that every truncated prefix (up to 40 bytes) is rejected. `label` starts the assertion messages.
 * Returns the decoded visualization.
 */
function checkCase(label, expectedSvg, encoded) {
  const decoded = vizApi.decodeCompressedReadViz(encoded);
  assert.strictEqual(decoded.version, 1);
  assert.strictEqual(decoded.hasStrand, true);

  for (const colorMode of ['reviewer', 'reviewer+strand', 'strand']) {
    const svg = vizApi.renderSvg(decoded, { colorMode, dimSoftclips: true, splitCollapsedHomozygous: true, idPrefix: 'p_' });
    assert(svg.startsWith('<svg ') && svg.trim().endsWith('</svg>'));
  }

  const expectedParsed = parseSvgPrimitives(expectedSvg);
  const jsParsed = parseSvgPrimitives(vizApi.renderSvg(decoded, { strictReviewerSvg: true }));
  if (decoded.isCollapsedIdenticalPaths) {
    assertCollapsedUnionParity(label, expectedParsed, jsParsed);
  } else {
    assert.strictEqual(expectedParsed.width, jsParsed.width, `${label}: width mismatch`);
    assert.strictEqual(expectedParsed.height, jsParsed.height, `${label}: height mismatch`);
    const expectedMap = rasterizeSvg(expectedParsed);
    const jsMap = rasterizeSvg(jsParsed);
    assert.strictEqual(expectedMap.size, jsMap.size, `${label}: SVG cell count mismatch`);
    for (const [k, v] of expectedMap) {
      assert.strictEqual(jsMap.get(k), v, `${label}: SVG cell mismatch at ${k}`);
    }
  }

  const raw = vizApi.base64UrlDecode(encoded);
  for (let cut = 0; cut < Math.min(raw.length, 40); cut++) {
    const truncated = Buffer.from(raw.subarray(0, cut)).toString('base64url');
    assert.throws(() => vizApi.decodeCompressedReadViz(truncated));
  }
  return decoded;
}

module.exports = { checkCase };
