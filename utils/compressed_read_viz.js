/**
 * Zero-dependency browser & Node.js decoder and SVG renderer for ExpansionHunter
 * "CompressedReadViz" (v1) strings.
 *
 * Wire format v1 (URL-safe Base64 without '=' padding, synchronous decode):
 *   Byte 0:   (version << 4) | flags
 *             version = 1
 *             flags:
 *               0x01 = deflated (reserved; 0 in v1)
 *               0x02 = collapsedIdenticalPaths (diploid identical paths merged into 1 panel)
 *               0x04 = hasStrand (1 reverse-strand bit per read)
 *               0x08 = hasConsensusEdits (per-panel majority-consensus mismatch table present)
 *   Section 1 (Graph nodes):
 *     varint numNodes
 *     for each node: u8 nodeFlags (0x01=isLoop, 0x02=isAscii), varint seqLen, packed 2-bit or ASCII seq
 *   Section 2 (Panels):
 *     varint numPanels (1 or 2)
 *     for each panel:
 *       varint numRuns; repeat (varint nodeId, varint count)
 *       [if hasConsensusEdits] varint numConsensus; repeat varint posDelta
 *       varint numReads
 *       if numReads > 0:
 *         ceil(numReads/2) bytes of 4-bit read flags (0x1=isReversed, 0x2=isAmbiguous, 0x4=endAtHapLen, 0x8=isOfftarget)
 *         numReads varints of delta-coded read starts
 *         [if any endAtHapLen==0] varint modeSpan + svarint (span - modeSpan) for each open-ended read
 *         for each read:
 *           varint numOps (0 for a read without edits); repeat (u8 (opType<<5)|inlineLen, varint deltaPos, [varint len-31])
 *       base stream (consensus bases + per-read X/S bases + matched non-ATCG IUPAC query bases):
 *         [if totalBases > 0] varint numNonAcgt, repeat (varint idxDelta, u8 ascii), ceil(totalBases/4) 2-bit bytes
 */

(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory();
  } else {
    root.CompressedReadViz = factory();
  }
})(typeof globalThis !== 'undefined' ? globalThis : this, function () {
  'use strict';

  const FORMAT_VERSION = 1;
  const FLAG_DEFLATED = 0x01;
  const FLAG_COLLAPSED_IDENTICAL_PATHS = 0x02;
  const FLAG_HAS_STRAND = 0x04;
  const FLAG_HAS_CONSENSUS_EDITS = 0x08;

  const NODE_FLAG_IS_LOOP = 0x01;
  const NODE_FLAG_IS_ASCII = 0x02;

  const READ_FLAG_IS_REVERSED = 0x01;
  const READ_FLAG_IS_AMBIGUOUS = 0x02;
  const READ_FLAG_END_AT_HAP_LEN = 0x04;
  const READ_FLAG_IS_OFFTARGET = 0x08;

  // Fill of the matched bases of reads from off-target in-repeat read pairs (kOfftargetReadColor in LanePlot.hh)
  const OFFTARGET_READ_COLOR = '#9edae5';

  const OP_MISMATCH = 0;
  const OP_DELETION = 1;
  const OP_INSERTION = 2;
  const OP_SOFTCLIP = 3;
  const OP_REVERT = 4;

  const INLINE_LEN_ESCAPE = 31;
  const ACGT_DECODE = ['A', 'C', 'G', 'T'];

  const B64_TABLE = new Int8Array(256).fill(-1);
  for (let i = 0; i < 26; i++) {
    B64_TABLE[65 + i] = i;       // A-Z
    B64_TABLE[97 + i] = 26 + i;  // a-z
  }
  for (let i = 0; i < 10; i++) {
    B64_TABLE[48 + i] = 52 + i;  // 0-9
  }
  B64_TABLE[45] = 62; // -
  B64_TABLE[43] = 62; // +
  B64_TABLE[95] = 63; // _
  B64_TABLE[47] = 63; // /

  function isStandardAcgt(ch) {
    return ch === 'A' || ch === 'C' || ch === 'G' || ch === 'T';
  }

  function base64UrlDecode(str) {
    if (typeof str !== 'string') {
      throw new Error('CompressedReadViz: expected string input');
    }
    let len = str.length;
    while (len > 0 && str.charCodeAt(len - 1) === 61) {
      len--;
    }
    if (len % 4 === 1) {
      throw new Error('CompressedReadViz: invalid Base64 length');
    }
    const outLen = Math.floor((len * 3) / 4);
    const out = new Uint8Array(outLen);
    let outPos = 0;
    let i = 0;
    while (i + 4 <= len) {
      const c0 = str.charCodeAt(i);
      const c1 = str.charCodeAt(i + 1);
      const c2 = str.charCodeAt(i + 2);
      const c3 = str.charCodeAt(i + 3);
      const v0 = c0 < 256 ? B64_TABLE[c0] : -1;
      const v1 = c1 < 256 ? B64_TABLE[c1] : -1;
      const v2 = c2 < 256 ? B64_TABLE[c2] : -1;
      const v3 = c3 < 256 ? B64_TABLE[c3] : -1;
      if (v0 < 0 || v1 < 0 || v2 < 0 || v3 < 0) {
        throw new Error('CompressedReadViz: invalid Base64 character');
      }
      const triple = (v0 << 18) | (v1 << 12) | (v2 << 6) | v3;
      out[outPos++] = (triple >>> 16) & 0xff;
      out[outPos++] = (triple >>> 8) & 0xff;
      out[outPos++] = triple & 0xff;
      i += 4;
    }
    const rem = len - i;
    if (rem === 2) {
      const c0 = str.charCodeAt(i);
      const c1 = str.charCodeAt(i + 1);
      const v0 = c0 < 256 ? B64_TABLE[c0] : -1;
      const v1 = c1 < 256 ? B64_TABLE[c1] : -1;
      if (v0 < 0 || v1 < 0) {
        throw new Error('CompressedReadViz: invalid Base64 character');
      }
      out[outPos++] = ((v0 << 2) | (v1 >>> 4)) & 0xff;
    } else if (rem === 3) {
      const c0 = str.charCodeAt(i);
      const c1 = str.charCodeAt(i + 1);
      const c2 = str.charCodeAt(i + 2);
      const v0 = c0 < 256 ? B64_TABLE[c0] : -1;
      const v1 = c1 < 256 ? B64_TABLE[c1] : -1;
      const v2 = c2 < 256 ? B64_TABLE[c2] : -1;
      if (v0 < 0 || v1 < 0 || v2 < 0) {
        throw new Error('CompressedReadViz: invalid Base64 character');
      }
      out[outPos++] = ((v0 << 2) | (v1 >>> 4)) & 0xff;
      out[outPos++] = (((v1 & 0x0f) << 4) | (v2 >>> 2)) & 0xff;
    }
    return out;
  }

  class ByteReader {
    constructor(bytes) {
      this.bytes = bytes;
      this.pos = 0;
    }

    get remaining() {
      return this.bytes.length - this.pos;
    }

    get eof() {
      return this.pos >= this.bytes.length;
    }

    readU8() {
      if (this.pos >= this.bytes.length) {
        throw new Error('CompressedReadViz: unexpected end of buffer');
      }
      return this.bytes[this.pos++];
    }

    readVarint() {
      let result = 0;
      let shift = 0;
      while (true) {
        if (shift >= 35) {
          throw new Error('CompressedReadViz: varint overflow');
        }
        const byte = this.readU8();
        if (shift === 28 && (byte & 0xf0) !== 0) {
          throw new Error('CompressedReadViz: varint exceeds uint32 range');
        }
        result = (result | ((byte & 0x7f) << shift)) >>> 0;
        if ((byte & 0x80) === 0) {
          return result;
        }
        shift += 7;
      }
    }

    readSVarint() {
      const u = this.readVarint();
      return (u >>> 1) ^ -(u & 1);
    }

    readAscii(len) {
      if (len > this.remaining) {
        throw new Error('CompressedReadViz: truncated ASCII string');
      }
      let out = '';
      for (let i = 0; i < len; i++) {
        out += String.fromCharCode(this.bytes[this.pos++]);
      }
      return out;
    }

    readPacked2Bit(numBases) {
      const numBytes = (numBases + 3) >>> 2;
      if (numBytes > this.remaining) {
        throw new Error('CompressedReadViz: truncated 2-bit base stream');
      }
      const chars = new Array(numBases);
      for (let i = 0; i < numBases; i++) {
        const byte = this.bytes[this.pos + (i >>> 2)];
        chars[i] = ACGT_DECODE[(byte >>> ((i & 3) * 2)) & 0x03];
      }
      this.pos += numBytes;
      return chars;
    }

    readBaseStream(totalBases) {
      if (totalBases === 0) {
        return '';
      }
      const numNonAcgt = this.readVarint();
      if (numNonAcgt > totalBases || numNonAcgt > Math.floor(this.remaining / 2)) {
        throw new Error('CompressedReadViz: invalid non-ACGT base count');
      }
      const overrides = [];
      let idx = 0;
      for (let i = 0; i < numNonAcgt; i++) {
        const delta = this.readVarint();
        const ch = this.readU8();
        idx = i === 0 ? delta : idx + 1 + delta;
        if (idx >= totalBases) {
          throw new Error('CompressedReadViz: non-ACGT index out of bounds');
        }
        overrides.push([idx, String.fromCharCode(ch)]);
      }
      const chars = this.readPacked2Bit(totalBases);
      for (let i = 0; i < overrides.length; i++) {
        chars[overrides[i][0]] = overrides[i][1];
      }
      return chars.join('');
    }
  }

  function expandHaplotypeSeq(nodes, runs) {
    const parts = [];
    for (let r = 0; r < runs.length; r++) {
      const seq = nodes[runs[r].nodeId].seq;
      for (let c = 0; c < runs[r].count; c++) {
        parts.push(seq);
      }
    }
    return parts.join('');
  }

  function decodeCompressedReadViz(encoded) {
    const raw = base64UrlDecode(encoded.trim());
    const reader = new ByteReader(raw);

    const header = reader.readU8();
    const version = header >>> 4;
    const flags = header & 0x0f;
    if (version !== FORMAT_VERSION) {
      throw new Error('CompressedReadViz: unsupported format version ' + version);
    }
    if ((flags & FLAG_DEFLATED) !== 0) {
      throw new Error('CompressedReadViz: deflated payloads are not supported in synchronous v1 decoder');
    }

    const numNodes = reader.readVarint();
    if (numNodes === 0 || numNodes > Math.floor(reader.remaining / 2)) {
      throw new Error('CompressedReadViz: invalid node count');
    }
    const nodes = new Array(numNodes);
    for (let i = 0; i < numNodes; i++) {
      const nodeFlags = reader.readU8();
      const seqLen = reader.readVarint();
      const isLoop = (nodeFlags & NODE_FLAG_IS_LOOP) !== 0;
      const seq = (nodeFlags & NODE_FLAG_IS_ASCII) !== 0
        ? reader.readAscii(seqLen)
        : reader.readPacked2Bit(seqLen).join('');
      nodes[i] = { isLoop, seq };
    }

    const numPanels = reader.readVarint();
    if (numPanels === 0 || numPanels > 2) {
      throw new Error('CompressedReadViz: invalid panel count');
    }
    const hasConsensusSection = (flags & FLAG_HAS_CONSENSUS_EDITS) !== 0;
    const panels = new Array(numPanels);

    for (let p = 0; p < numPanels; p++) {
      const numRuns = reader.readVarint();
      if (numRuns === 0 || numRuns > Math.floor(reader.remaining / 2)) {
        throw new Error('CompressedReadViz: invalid path run count');
      }
      const runs = new Array(numRuns);
      let checkedHapLen = 0;
      for (let r = 0; r < numRuns; r++) {
        const nodeId = reader.readVarint();
        const count = reader.readVarint();
        if (nodeId >= numNodes || count === 0) {
          throw new Error('CompressedReadViz: invalid path run');
        }
        const nodeLen = nodes[nodeId].seq.length;
        if (nodeLen > 0 && count > Math.floor((10000000 - checkedHapLen) / nodeLen)) {
          throw new Error('CompressedReadViz: haplotype length exceeds limit');
        }
        checkedHapLen += nodeLen * count;
        runs[r] = { nodeId, count };
      }
      if (checkedHapLen === 0) {
        throw new Error('CompressedReadViz: empty haplotype sequence');
      }

      const hapSeq = expandHaplotypeSeq(nodes, runs);
      const hapLen = hapSeq.length;

      const consensusMismatches = [];
      if (hasConsensusSection) {
        const numConsensus = reader.readVarint();
        if (numConsensus > reader.remaining) {
          throw new Error('CompressedReadViz: invalid consensus mismatch count');
        }
        let pos = 0;
        for (let i = 0; i < numConsensus; i++) {
          const delta = reader.readVarint();
          pos = i === 0 ? delta : pos + 1 + delta;
          if (pos < 0 || pos >= hapLen || !isStandardAcgt(hapSeq[pos])) {
            throw new Error('CompressedReadViz: consensus mismatch position out of range');
          }
          consensusMismatches.push({ pos, base: 'N' });
        }
      }

      const numReads = reader.readVarint();
      if (numReads === 0) {
        const bases = reader.readBaseStream(consensusMismatches.length);
        for (let i = 0; i < consensusMismatches.length; i++) {
          consensusMismatches[i].base = bases[i];
        }
        panels[p] = { runs, hapSeq, hapLen, consensusMismatches, reads: [] };
        continue;
      }
      if (numReads > reader.remaining) {
        throw new Error('CompressedReadViz: read count exceeds payload size');
      }

      const reads = new Array(numReads);
      const readFlags = new Uint8Array(numReads);
      let numOpenSpans = 0;
      const flagBytes = (numReads + 1) >>> 1;
      for (let b = 0; b < flagBytes; b++) {
        const packed = reader.readU8();
        for (let half = 0; half < 2; half++) {
          const idx = b * 2 + half;
          if (idx >= numReads) break;
          const nibble = (packed >>> (half * 4)) & 0x0f;
          readFlags[idx] = nibble;
          if ((nibble & READ_FLAG_END_AT_HAP_LEN) === 0) {
            numOpenSpans++;
          }
          reads[idx] = {
            start: 0,
            end: 0,
            isReversed: (nibble & READ_FLAG_IS_REVERSED) !== 0,
            isAmbiguous: (nibble & READ_FLAG_IS_AMBIGUOUS) !== 0,
            isOfftarget: (nibble & READ_FLAG_IS_OFFTARGET) !== 0,
            ops: [],
            iupacMatchBases: '',
          };
        }
      }

      let start = 0;
      for (let i = 0; i < numReads; i++) {
        const delta = reader.readVarint();
        start = i === 0 ? delta : start + delta;
        if (start < 0 || start >= hapLen) {
          throw new Error('CompressedReadViz: read start out of range');
        }
        reads[i].start = start;
      }

      let modeSpan = 0;
      if (numOpenSpans > 0) {
        modeSpan = reader.readVarint();
      }
      for (let i = 0; i < numReads; i++) {
        if ((readFlags[i] & READ_FLAG_END_AT_HAP_LEN) !== 0) {
          reads[i].end = hapLen;
        } else {
          const span = modeSpan + reader.readSVarint();
          if (span <= 0 || reads[i].start + span > hapLen) {
            throw new Error('CompressedReadViz: read span out of range');
          }
          reads[i].end = reads[i].start + span;
        }
      }

      let totalBases = consensusMismatches.length;
      const iupacCounts = new Uint32Array(numReads);
      for (let i = 0; i < numReads; i++) {
        const read = reads[i];
        const span = read.end - read.start;
        const numOps = reader.readVarint();
        if (numOps > Math.floor(reader.remaining / 2)) {
          throw new Error('CompressedReadViz: invalid edit op count');
        }
        let cursor = 0;
        for (let k = 0; k < numOps; k++) {
          const tag = reader.readU8();
          const opType = tag >>> 5;
          const inlineLen = tag & 0x1f;
          if (opType > OP_REVERT) {
            throw new Error('CompressedReadViz: unknown edit op type ' + opType);
          }
          const deltaPos = reader.readVarint();
          const relPos = cursor + deltaPos;
          let opLen = 0;
          if (opType !== OP_INSERTION) {
            if (inlineLen === 0) {
              throw new Error('CompressedReadViz: non-insertion op has zero length');
            }
            opLen = inlineLen === INLINE_LEN_ESCAPE
              ? INLINE_LEN_ESCAPE + reader.readVarint()
              : inlineLen;
          }
          if (relPos < 0 || relPos + opLen > span) {
            throw new Error('CompressedReadViz: edit op out of read bounds');
          }
          read.ops.push({ type: opType, relPos, length: opLen, bases: '' });
          cursor = relPos + opLen;
          if (opType === OP_MISMATCH || opType === OP_SOFTCLIP) {
            totalBases += opLen;
          }
        }

        let opCursor = 0;
        for (let rel = 0; rel < span; rel++) {
          while (
            opCursor < read.ops.length &&
            (read.ops[opCursor].type === OP_INSERTION ||
              read.ops[opCursor].relPos + read.ops[opCursor].length <= rel)
          ) {
            opCursor++;
          }
          const coveredByNonMatch =
            opCursor < read.ops.length &&
            read.ops[opCursor].relPos <= rel &&
            (read.ops[opCursor].type === OP_MISMATCH ||
              read.ops[opCursor].type === OP_DELETION ||
              read.ops[opCursor].type === OP_SOFTCLIP);
          if (!coveredByNonMatch && !isStandardAcgt(hapSeq[read.start + rel])) {
            iupacCounts[i]++;
          }
        }
        totalBases += iupacCounts[i];
      }

      const bases = reader.readBaseStream(totalBases);
      let baseOffset = 0;
      for (let i = 0; i < consensusMismatches.length; i++) {
        consensusMismatches[i].base = bases[baseOffset++];
      }
      for (let i = 0; i < numReads; i++) {
        const read = reads[i];
        for (let k = 0; k < read.ops.length; k++) {
          const op = read.ops[k];
          if (op.type === OP_MISMATCH || op.type === OP_SOFTCLIP) {
            op.bases = bases.slice(baseOffset, baseOffset + op.length);
            baseOffset += op.length;
          }
        }
        if (iupacCounts[i] > 0) {
          read.iupacMatchBases = bases.slice(baseOffset, baseOffset + iupacCounts[i]);
          baseOffset += iupacCounts[i];
        }
      }

      panels[p] = { runs, hapSeq, hapLen, consensusMismatches, reads };
    }

    if (!reader.eof) {
      throw new Error('CompressedReadViz: trailing unread bytes in payload');
    }

    return {
      version,
      flags,
      isCollapsedIdenticalPaths: (flags & FLAG_COLLAPSED_IDENTICAL_PATHS) !== 0,
      hasStrand: (flags & FLAG_HAS_STRAND) !== 0,
      hasConsensusEdits: hasConsensusSection,
      nodes,
      panels,
    };
  }

  function segmentsOverlap(a, b) {
    const leftBound = a.start > b.start ? a.start : b.start;
    const rightBound = a.end < b.end ? a.end : b.end;
    return leftBound <= rightBound;
  }

  function buildNodeColors(nodes, idPrefix) {
    const readLoopColors = ['#fc8d62', '#66c2a5'];
    const pathLoopGradients = ['OrangeWhiteOrange', 'GreenWhiteGreen'];
    const readColorByNode = new Array(nodes.length);
    const pathColorByNode = new Array(nodes.length);
    let loopIdx = 0;
    for (let i = 0; i < nodes.length; i++) {
      if (nodes[i].isLoop) {
        readColorByNode[i] = readLoopColors[loopIdx % 2];
        pathColorByNode[i] = 'url(#' + idPrefix + pathLoopGradients[loopIdx % 2] + ')';
        loopIdx++;
      } else {
        readColorByNode[i] = '#8da0cb';
        pathColorByNode[i] = 'url(#' + idPrefix + 'BlueWhiteBlue)';
      }
    }
    return { readColorByNode, pathColorByNode };
  }

  function hydratePanel(viz, panel, colors, options) {
    const colorMode = options.colorMode || 'reviewer';
    const dimSoftclips = options.dimSoftclips === true;
    const hapSeq = panel.hapSeq;
    const hapLen = panel.hapLen;

    const nodeAtPos = new Uint32Array(hapLen);
    const loopTotalUnits = new Int32Array(viz.nodes.length);
    const loopFirstPos = new Int32Array(viz.nodes.length).fill(-1);
    let totalNodeOccurrences = 0;
    let cursorPos = 0;

    for (let r = 0; r < panel.runs.length; r++) {
      const run = panel.runs[r];
      const node = viz.nodes[run.nodeId];
      totalNodeOccurrences += run.count;
      if (node.isLoop) {
        if (loopFirstPos[run.nodeId] < 0) {
          loopFirstPos[run.nodeId] = cursorPos;
        }
        loopTotalUnits[run.nodeId] += run.count;
      }
      const seqLen = node.seq.length;
      for (let c = 0; c < run.count; c++) {
        nodeAtPos.fill(run.nodeId, cursorPos, cursorPos + seqLen);
        cursorPos += seqLen;
      }
    }

    const lanes = [];

    // Lane 0: repeat unit arrows
    const labelSegments = [];
    for (let nodeId = 0; nodeId < viz.nodes.length; nodeId++) {
      if (viz.nodes[nodeId].isLoop && loopTotalUnits[nodeId] > 0) {
        const motifLen = viz.nodes[nodeId].seq.length;
        const len = motifLen * loopTotalUnits[nodeId];
        labelSegments.push({
          start: loopFirstPos[nodeId],
          end: loopFirstPos[nodeId] + len,
          opacity: 1.0,
          features: [
            {
              type: 'arrows',
              length: len,
              fill: 'black',
              stroke: 'black',
              label: loopTotalUnits[nodeId] + ' units',
            },
          ],
        });
      }
    }
    lanes.push({ height: 12, segments: labelSegments });

    // Lane 1: haplotype path boxes
    const pathFeatures = [];
    let occIdx = 0;
    for (let r = 0; r < panel.runs.length; r++) {
      const run = panel.runs[r];
      const seq = viz.nodes[run.nodeId].seq;
      const fill = colors.pathColorByNode[run.nodeId];
      for (let c = 0; c < run.count; c++) {
        let type = 'rect';
        if (occIdx === 0) type = 'rectWithLeftBreak';
        else if (occIdx + 1 === totalNodeOccurrences) type = 'rectWithRightBreak';
        pathFeatures.push({
          type,
          length: seq.length,
          fill,
          stroke: 'black',
          label: seq,
        });
        occIdx++;
      }
    }
    lanes.push({
      height: 18,
      segments: [{ start: 0, end: hapLen, opacity: 1.0, features: pathFeatures }],
    });

    // Consensus mismatch lookup
    const consensusByPos = new Array(hapLen).fill(null);
    for (let i = 0; i < panel.consensusMismatches.length; i++) {
      const cm = panel.consensusMismatches[i];
      consensusByPos[cm.pos] = cm.base;
    }

    // Reconstruct read segments
    const readSegments = [];
    for (let ri = 0; ri < panel.reads.length; ri++) {
      const read = panel.reads[ri];
      const span = read.end - read.start;
      // 0=match, 1=mismatch, 2=deletion, 3=softclip
      const states = new Uint8Array(span);
      const labels = new Array(span).fill(' ');
      const insertions = [];

      for (let rel = 0; rel < span; rel++) {
        const cons = consensusByPos[read.start + rel];
        if (cons !== null) {
          states[rel] = 1;
          labels[rel] = cons;
        }
      }

      for (let k = 0; k < read.ops.length; k++) {
        const op = read.ops[k];
        if (op.type === OP_MISMATCH) {
          for (let j = 0; j < op.length; j++) {
            states[op.relPos + j] = 1;
            labels[op.relPos + j] = op.bases[j];
          }
        } else if (op.type === OP_SOFTCLIP) {
          for (let j = 0; j < op.length; j++) {
            states[op.relPos + j] = 3;
            labels[op.relPos + j] = op.bases[j];
          }
        } else if (op.type === OP_DELETION) {
          for (let j = 0; j < op.length; j++) {
            states[op.relPos + j] = 2;
            labels[op.relPos + j] = '';
          }
        } else if (op.type === OP_REVERT) {
          for (let j = 0; j < op.length; j++) {
            states[op.relPos + j] = 0;
            labels[op.relPos + j] = ' ';
          }
        } else if (op.type === OP_INSERTION) {
          insertions.push(op.relPos);
        }
      }

      let iupacIdx = 0;
      for (let rel = 0; rel < span; rel++) {
        if (states[rel] === 0 && !isStandardAcgt(hapSeq[read.start + rel])) {
          labels[rel] = read.iupacMatchBases[iupacIdx++];
        }
      }

      const features = [];
      let insIdx = 0;
      const emitInsertionsAt = (rel) => {
        while (insIdx < insertions.length && insertions[insIdx] === rel) {
          features.push({ type: 'verticalLine', length: 0, fill: 'none', stroke: 'black' });
          insIdx++;
        }
      };

      const strandFill = read.isReversed ? '#e07a7a' : '#6c9bd2';
      let rel = 0;
      while (rel < span) {
        emitInsertionsAt(rel);
        const st = states[rel];
        if (st === 2) {
          let runEnd = rel + 1;
          while (runEnd < span && states[runEnd] === 2 && (insIdx >= insertions.length || insertions[insIdx] !== runEnd)) {
            runEnd++;
          }
          features.push({ type: 'line', length: runEnd - rel, fill: 'none', stroke: 'black' });
          rel = runEnd;
        } else if (st === 1 || st === 3) {
          const isSoft = st === 3;
          let runEnd = rel + 1;
          while (
            runEnd < span &&
            (dimSoftclips ? states[runEnd] === st : (states[runEnd] === 1 || states[runEnd] === 3)) &&
            (insIdx >= insertions.length || insertions[insIdx] !== runEnd)
          ) {
            runEnd++;
          }
          features.push({
            type: 'rect',
            length: runEnd - rel,
            fill: isSoft && dimSoftclips ? '#e9e9e9' : '#cdcdcd',
            stroke: 'none',
            label: labels.slice(rel, runEnd).join(''),
            isSoftclip: isSoft,
          });
          rel = runEnd;
        } else {
          const matchColorAt = (pos) => {
            if (colorMode === 'strand') return strandFill;
            return read.isOfftarget ? OFFTARGET_READ_COLOR : colors.readColorByNode[nodeAtPos[read.start + pos]];
          };
          const color = matchColorAt(rel);
          let runEnd = rel + 1;
          while (
            runEnd < span &&
            states[runEnd] === 0 &&
            matchColorAt(runEnd) === color &&
            (insIdx >= insertions.length || insertions[insIdx] !== runEnd)
          ) {
            runEnd++;
          }
          features.push({
            type: 'rect',
            length: runEnd - rel,
            fill: color,
            stroke: 'none',
            label: labels.slice(rel, runEnd).join(''),
          });
          rel = runEnd;
        }
      }
      emitInsertionsAt(span);

      readSegments.push({
        start: read.start,
        end: read.end,
        opacity: read.isAmbiguous ? 0.7 : 1.0,
        isReversed: read.isReversed,
        isAmbiguous: read.isAmbiguous,
        isOfftarget: read.isOfftarget,
        ops: read.ops,
        features,
      });
    }

    // Exact REViewer greedy lane packing (stable sort by end, then start)
    readSegments.sort((a, b) => (a.end - b.end) || (a.start - b.start));
    const remaining = readSegments.slice();
    while (remaining.length > 0) {
      const laneSegments = [];
      let i = 0;
      while (i < remaining.length) {
        if (laneSegments.length === 0 || !segmentsOverlap(laneSegments[laneSegments.length - 1], remaining[i])) {
          laneSegments.push(remaining[i]);
          remaining.splice(i, 1);
        } else {
          i++;
        }
      }
      lanes.push({ height: 10, segments: laneSegments });
    }

    return lanes;
  }

  function hydrateToLanePlots(vizOrEncoded, options) {
    const opts = options || {};
    const viz = typeof vizOrEncoded === 'string' ? decodeCompressedReadViz(vizOrEncoded) : vizOrEncoded;
    const idPrefix = opts.idPrefix || '';
    const colors = buildNodeColors(viz.nodes, idPrefix);

    let panelsToRender = viz.panels;
    if (opts.splitCollapsedHomozygous && viz.isCollapsedIdenticalPaths && viz.panels.length === 1) {
      const p0 = viz.panels[0];
      const evenReads = [];
      const oddReads = [];
      for (let i = 0; i < p0.reads.length; i++) {
        const clone = Object.assign({}, p0.reads[i], { isAmbiguous: true });
        if (i % 2 === 0) evenReads.push(clone);
        else oddReads.push(clone);
      }
      panelsToRender = [
        Object.assign({}, p0, { reads: evenReads }),
        Object.assign({}, p0, { reads: oddReads }),
      ];
    }

    return panelsToRender.map((panel) => hydratePanel(viz, panel, colors, opts));
  }

  function escapeXml(str) {
    return String(str)
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;');
  }

  function letterColor(letter) {
    if (letter === 'A') return '#FF6347';
    if (letter === 'T') return '#FCA100';
    if (letter === 'C') return '#393939';
    if (letter === 'G') return '#2F8734';
    return 'black';
  }

  function formatReadTooltip(seg) {
    const parts = [
      'Pos: ' + seg.start + '..' + seg.end + ' (' + (seg.end - seg.start) + ' bp)',
      'Strand: ' + (seg.isReversed ? '- (reverse)' : '+ (forward)'),
      'Phasing: ' + (seg.isAmbiguous ? 'ambiguous (both alleles)' : 'unambiguous'),
    ];
    if (seg.isOfftarget) {
      parts.push('Off-target in-repeat read pair (position within the repeat is arbitrary)');
    }
    if (seg.ops && seg.ops.length > 0) {
      const opNames = ['X', 'D', 'I', 'S', 'R'];
      const summary = seg.ops
        .map((op) => opNames[op.type] + '@' + (seg.start + op.relPos) + (op.length > 0 ? '(' + op.length + (op.bases ? ':' + op.bases : '') + ')' : ''))
        .join(', ');
      parts.push('Residual ops: ' + summary);
    }
    return parts.join(' | ');
  }

  function renderSvg(vizOrEncoded, options) {
    const opts = options || {};
    const viz = typeof vizOrEncoded === 'string' ? decodeCompressedReadViz(vizOrEncoded) : vizOrEncoded;
    const idPrefix = opts.idPrefix || '';
    const baseWidth = opts.baseWidth || 10;
    const spacingBetweenLanes = opts.spacingBetweenLanes != null ? opts.spacingBetweenLanes : 5;
    const spacingBetweenLanePlots = opts.spacingBetweenLanePlots != null ? opts.spacingBetweenLanePlots : 50;
    const plotPadX = opts.plotPadX != null ? opts.plotPadX : 10;
    const plotPadY = opts.plotPadY != null ? opts.plotPadY : 5;
    const showStrandArrows = opts.colorMode === 'reviewer+strand' || opts.showStrandArrows === true;
    const includeTooltips = opts.includeTooltips !== false && !opts.strictReviewerSvg;

    const lanePlots = hydrateToLanePlots(viz, opts);

    let maxEnd = 0;
    let plotHeight = 0;
    for (let pi = 0; pi < lanePlots.length; pi++) {
      if (plotHeight !== 0) plotHeight += spacingBetweenLanePlots;
      const lp = lanePlots[pi];
      for (let li = 0; li < lp.length; li++) {
        plotHeight += lp[li].height;
        const segs = lp[li].segments;
        for (let si = 0; si < segs.length; si++) {
          if (segs[si].end > maxEnd) maxEnd = segs[si].end;
        }
      }
      plotHeight += lp.length * spacingBetweenLanes;
    }

    const plotWidth = maxEnd * baseWidth + 2 * plotPadX;
    plotHeight += 2 * plotPadY;

    const out = [];
    out.push('<svg width="' + plotWidth + '" height="' + plotHeight + '" xmlns="http://www.w3.org/2000/svg">\n');
    out.push(
      '<defs>\n' +
      '    <linearGradient id="' + idPrefix + 'BlueWhiteBlue" x1="0%" y1="0%" x2="0%" y2="100%">\n' +
      '      <stop offset="0%" style="stop-color:#8da0cb;stop-opacity:0.8" />\n' +
      '      <stop offset="50%" style="stop-color:#8da0cb;stop-opacity:0.1" />\n' +
      '      <stop offset="100%" style="stop-color:#8da0cb;stop-opacity:0.8" />\n' +
      '    </linearGradient>\n' +
      '    <linearGradient id="' + idPrefix + 'OrangeWhiteOrange" x1="0%" y1="0%" x2="0%" y2="100%">\n' +
      '      <stop offset="0%" style="stop-color:#fc8d62;stop-opacity:0.8" />\n' +
      '      <stop offset="50%" style="stop-color:#fc8d62;stop-opacity:0.1" />\n' +
      '      <stop offset="100%" style="stop-color:#fc8d62;stop-opacity:0.8" />\n' +
      '    </linearGradient>\n' +
      '    <linearGradient id="' + idPrefix + 'GreenWhiteGreen" x1="0%" y1="0%" x2="0%" y2="100%">\n' +
      '      <stop offset="0%" style="stop-color:#66c2a5;stop-opacity:0.8" />\n' +
      '      <stop offset="50%" style="stop-color:#66c2a5;stop-opacity:0.1" />\n' +
      '      <stop offset="100%" style="stop-color:#66c2a5;stop-opacity:0.8" />\n' +
      '    </linearGradient>\n' +
      '    <marker id="' + idPrefix + 'arrow" viewBox="0 0 10 10" refX="9" refY="5"\n' +
      '        markerWidth="6" markerHeight="6"\n' +
      '        orient="auto-start-reverse">\n' +
      '      <path d="M 0 0 L 10 5 L 0 10 z" />\n' +
      '    </marker>' +
      '</defs>'
    );

    const drawText = (x, y, width, height, text) => {
      const letterWidth = Math.trunc(width / text.length);
      for (let i = 0; i < text.length; i++) {
        const ch = text[i];
        if (ch !== ' ') {
          const lx = x + letterWidth * i;
          out.push(
            '<text x="' + (lx + Math.trunc(letterWidth / 2)) + '" y="' + (y + Math.trunc(height / 2)) + '"' +
            ' dy="0.25em" text-anchor="middle" font-family="monospace" font-size="11px"' +
            ' stroke="' + letterColor(ch) + '">' + escapeXml(ch) + '</text>'
          );
        }
      }
    };

    let yPos = plotPadY;
    for (let pi = 0; pi < lanePlots.length; pi++) {
      const lp = lanePlots[pi];
      for (let li = 0; li < lp.length; li++) {
        const lane = lp[li];
        const isReadLane = li >= 2;
        for (let si = 0; si < lane.segments.length; si++) {
          const seg = lane.segments[si];
          if (isReadLane && includeTooltips) {
            out.push('<g class="read-seg" data-strand="' + (seg.isReversed ? '-' : '+') + '">');
            out.push('<title>' + escapeXml(formatReadTooltip(seg)) + '</title>');
          }
          let xPos = plotPadX + seg.start * baseWidth;
          for (let fi = 0; fi < seg.features.length; fi++) {
            const f = seg.features[fi];
            const fw = f.length * baseWidth;
            if (f.type === 'rect') {
              const op = f.isSoftclip && opts.dimSoftclips ? seg.opacity * 0.45 : seg.opacity;
              out.push(
                '<rect x="' + xPos + '" y="' + yPos + '" width="' + fw + '" height="' + lane.height + '"' +
                ' stroke="' + f.stroke + '" fill="' + f.fill + '" opacity="' + op + '" />\n'
              );
              if (f.label) drawText(xPos, yPos, fw, lane.height, f.label);
            } else if (f.type === 'rectWithLeftBreak') {
              const h4 = Math.trunc(lane.height / 4);
              out.push(
                '<path d="M ' + xPos + ' ' + yPos + ' h ' + fw + ' v ' + lane.height + ' h -' + fw +
                ' l 5 ' + (-h4) + ' l -5 ' + (-h4) + ' l 5 ' + (-h4) + ' Z"' +
                ' fill="' + f.fill + '" stroke="' + f.stroke + '"/>\n'
              );
              if (f.label) drawText(xPos, yPos, fw, lane.height, f.label);
            } else if (f.type === 'rectWithRightBreak') {
              const h4 = Math.trunc(lane.height / 4);
              out.push(
                '<path d="M ' + (xPos + fw) + ' ' + yPos + ' h -' + fw + ' v ' + lane.height + ' h ' + fw +
                ' l -5 ' + (-h4) + ' l 5 ' + (-h4) + ' l -5 ' + (-h4) + ' Z"' +
                ' fill="' + f.fill + '" stroke="' + f.stroke + '"/>\n'
              );
              if (f.label) drawText(xPos, yPos, fw, lane.height, f.label);
            } else if (f.type === 'line') {
              const ym = yPos + Math.trunc(lane.height / 2);
              out.push('<line x1="' + xPos + '" y1="' + ym + '" x2="' + (xPos + fw) + '" y2="' + ym + '" stroke="' + f.stroke + '" />\n');
            } else if (f.type === 'arrows') {
              const ym = yPos + Math.trunc(lane.height / 2);
              out.push(
                '<line x1="' + xPos + '" y1="' + ym + '" x2="' + (xPos + fw) + '" y2="' + ym + '"' +
                ' stroke="' + f.stroke + '" marker-start="url(#' + idPrefix + 'arrow)" marker-end="url(#' + idPrefix + 'arrow)" />\n'
              );
              if (f.label) {
                const xm = xPos + Math.trunc(fw / 2);
                out.push(
                  '<text x="' + xm + '" y="' + ym + '" dy="0.25em" text-anchor="middle" font-family="monospace"' +
                  ' font-size="13px" style="stroke:white; stroke-width:1.0em" >' + escapeXml(f.label) + '</text>\n'
                );
                out.push(
                  '<text x="' + xm + '" y="' + ym + '" dy="0.25em" text-anchor="middle" font-family="monospace"' +
                  ' font-size="13px" font-weight="lighter" stroke="' + f.stroke + '" >' + escapeXml(f.label) + '</text>\n'
                );
              }
            } else if (f.type === 'verticalLine') {
              out.push(
                '<line x1="' + xPos + '" y1="' + yPos + '" x2="' + xPos + '" y2="' + (yPos + lane.height) + '"' +
                ' style="stroke:' + f.stroke + '; stroke-width:3px"/>\n'
              );
            }
            xPos += fw;
          }
          // Optional strand arrowhead cap on the 3' end of each read
          if (isReadLane && showStrandArrows) {
            const xStart = plotPadX + seg.start * baseWidth;
            const xEnd = plotPadX + seg.end * baseWidth;
            const ym = yPos + lane.height / 2;
            const tip = Math.min(5, Math.max(3, baseWidth * 0.5));
            if (seg.isReversed) {
              out.push(
                '<polygon points="' + xStart + ',' + ym + ' ' + (xStart + tip) + ',' + yPos + ' ' +
                (xStart + tip) + ',' + (yPos + lane.height) + '" fill="#b2182b" opacity="0.85" />\n'
              );
            } else {
              out.push(
                '<polygon points="' + xEnd + ',' + ym + ' ' + (xEnd - tip) + ',' + yPos + ' ' +
                (xEnd - tip) + ',' + (yPos + lane.height) + '" fill="#2166ac" opacity="0.85" />\n'
              );
            }
          }
          if (isReadLane && includeTooltips) {
            out.push('</g>\n');
          }
        }
        yPos += lane.height + spacingBetweenLanes;
      }
      yPos += spacingBetweenLanePlots;
    }

    out.push('</svg>\n');
    return out.join('');
  }

  return {
    FORMAT_VERSION,
    FLAG_DEFLATED,
    FLAG_COLLAPSED_IDENTICAL_PATHS,
    FLAG_HAS_STRAND,
    FLAG_HAS_CONSENSUS_EDITS,
    OP_MISMATCH,
    OP_DELETION,
    OP_INSERTION,
    OP_SOFTCLIP,
    OP_REVERT,
    base64UrlDecode,
    decodeCompressedReadViz,
    hydrateToLanePlots,
    renderSvg,
  };
});
