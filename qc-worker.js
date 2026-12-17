// Read-QC worker: reads one barcode's FASTQ files (plain or gzipped) and assigns each read to a
// marker with the same rules as the pipeline's 03a_trim_primers.py:
//   * primers = last 21 nt of each primer
//   * a read belongs to a marker if it holds the FW primer once and the reverse-complemented RV
//     primer once, FW first (else the same test on the reverse complement), within maxEdits edits
//   * insert = sequence between the primers; kept if 0.8-1.2 x the reference insert, otherwise
//     counted as short (primer dimer) or long
//   * markers are tried in the order of the amplicon table; the first match wins
// Matching is Myers' bit-parallel edit-distance search, so a primer must be at most 32 nt.
'use strict';

var CODE = new Uint8Array(256);           // A C G T -> 1..4, anything else 0 (always a mismatch)
CODE[65] = CODE[97] = 1; CODE[67] = CODE[99] = 2; CODE[71] = CODE[103] = 3; CODE[84] = CODE[116] = 4;
var COMP = { A: 'T', C: 'G', G: 'C', T: 'A' };
function rc(s) { var o = ''; for (var i = s.length - 1; i >= 0; i--) o += COMP[s[i]]; return o; }

function compile(p) {
  var peq = new Int32Array(5);
  for (var i = 0; i < p.length; i++) peq[CODE[p.charCodeAt(i)]] |= (1 << i);
  peq[0] = 0;
  return { peq: peq, m: p.length, hi: 1 << (p.length - 1) };
}

// Best end position of pat in seq[0..n) within k edits, and whether a second, separate hit exists.
// Returns -1 when absent, -2 when present more than once, otherwise the end index of the best hit.
function single(pat, seq, n, k) {
  var peq = pat.peq, m = pat.m, hi = pat.hi;
  var Pv = -1, Mv = 0, score = m, best = k + 1, bestEnd = -1;
  var firstEnd = -1, lastEnd = -1;
  for (var j = 0; j < n; j++) {
    var Eq = peq[CODE[seq[j]]];
    var Xv = Eq | Mv;
    var Xh = ((((Eq & Pv) + Pv) | 0) ^ Pv) | Eq;
    var Ph = Mv | ~(Xh | Pv);
    var Mh = Pv & Xh;
    if (Ph & hi) score++; else if (Mh & hi) score--;
    Ph <<= 1; Mh <<= 1;
    Pv = Mh | ~(Xv | Ph);
    Mv = Ph & Xv;
    if (score <= k) {
      if (firstEnd < 0) firstEnd = j;
      lastEnd = j;
      if (score < best) { best = score; bestEnd = j; }
    }
  }
  if (bestEnd < 0) return -1;
  // ends of one occurrence sit within a few bases of each other; a hit a full primer length away
  // from the best one is a second occurrence (03a masks the first hit and searches again)
  if (bestEnd - firstEnd >= m || lastEnd - bestEnd >= m) return -2;
  return bestEnd;
}

// 0 = no hit; otherwise insert length (>0) between FW end and RV start
function pair(a, b, seq, n, k) {
  var ea = single(a, seq, n, k);
  if (ea < 0) return 0;
  var eb = single(b, seq, n, k);
  if (eb < 0) return 0;
  var startB = eb - b.m + 1;
  if (startB <= ea + 1) return 0;
  return startB - ea - 1;
}

self.onmessage = function (ev) {
  var job = ev.data;
  run(job).then(function (res) { self.postMessage({ type: 'done', id: job.id, res: res }); },
                function (e) { self.postMessage({ type: 'fail', id: job.id, msg: String(e && e.message || e) }); });
};

async function run(job) {
  var k = job.maxEdits, MK = job.markers.map(function (m) {
    var fw = m.fw.slice(-21), rv = m.rv.slice(-21);
    return { name: m.name, lo: m.lo, hi: m.hi,
             fwd: [compile(fw), compile(rc(rv))],          // read in FW orientation
             rev: [compile(rv), compile(rc(fw))] };        // read in RV orientation
  });
  var res = { barcode: job.barcode, files: job.files.length, nIn: 0, bases: 0, noMarker: 0,
              mk: {}, lenHist: new Array(41).fill(0), qHist: new Array(51).fill(0),
              bad: 0, badMsg: '', badFiles: [] };
  MK.forEach(function (m) { res.mk[m.name] = { out: 0, short: 0, long: 0 }; });

  // one FASTQ record at a time: 4 lines, kept as byte ranges into the current buffer
  var line = 0, seqBuf = new Uint8Array(1 << 16), seqLen = 0, qSum = 0, qLen = 0, lineStart = true, firstByte = 0;
  var QERR = new Float64Array(128); for (var q = 0; q < 128; q++) QERR[q] = Math.pow(10, -Math.max(0, q - 33) / 10);
  var fileName = '';

  function bad(msg) {
    res.bad++;
    if (!res.badMsg) res.badMsg = fileName + ': ' + msg;
  }
  function endRecord() {
    res.nIn++;
    res.bases += seqLen;
    res.lenHist[Math.min(40, Math.floor(seqLen / 50))]++;
    if (qLen !== seqLen) bad('quality line is ' + qLen + ' long but the sequence is ' + seqLen + ' (read ' + res.nIn + ')');
    var meanQ = qLen ? Math.round(-10 * Math.log10(qSum / qLen)) : 0;
    res.qHist[Math.max(0, Math.min(50, meanQ))]++;
    for (var i = 0; i < MK.length; i++) {
      var m = MK[i];
      var ins = pair(m.fwd[0], m.fwd[1], seqBuf, seqLen, k);
      if (!ins) ins = pair(m.rev[0], m.rev[1], seqBuf, seqLen, k);
      if (ins) {
        var c = res.mk[m.name];
        if (ins < m.lo) c.short++; else if (ins > m.hi) c.long++; else c.out++;
        return;
      }
    }
    res.noMarker++;
  }

  function eat(b) {
    var n = b.length;
    for (var i = 0; i < n; i++) {
      var c = b[i];
      if (c === 10) {                                  // newline ends a line
        if (line === 0 && lineStart) { /* blank line */ }
        else if (line === 3) { endRecord(); line = 0; seqLen = 0; qSum = 0; qLen = 0; }
        else line++;
        lineStart = true;
        continue;
      }
      if (c === 13) continue;
      if (lineStart) {
        lineStart = false;
        if (line === 0 && c !== 64) { bad('expected a header line starting with @ (read ' + (res.nIn + 1) + ')'); throw new Error('not FASTQ'); }
        if (line === 2 && c !== 43) { bad('expected a + line (read ' + (res.nIn + 1) + ')'); throw new Error('not FASTQ'); }
      }
      if (line === 1) {
        if (seqLen === seqBuf.length) { var nb = new Uint8Array(seqBuf.length * 2); nb.set(seqBuf); seqBuf = nb; }
        seqBuf[seqLen++] = c;
      } else if (line === 3) { qSum += QERR[c & 127]; qLen++; }
    }
  }

  for (var fi = 0; fi < job.files.length; fi++) {
    var f = job.files[fi];
    fileName = f.name;
    var gz = /\.gz$/i.test(f.name);
    line = 0; seqLen = 0; qSum = 0; qLen = 0; lineStart = true;
    var fileBytes = f.size;
    try {
      if (gz) { for await (var part of gunzip(f)) for (var pi = 0; pi < part.length; pi++) eat(part[pi]); }
      else { var rd = f.stream().getReader(); for (;;) { var r = await rd.read(); if (r.done) break; eat(r.value); } }
      if (line === 3 && qLen) endRecord();
      else if (line !== 0) bad('file ends in the middle of a read');
    } catch (e) {
      res.badFiles.push(f.name + ': ' + (e.message === 'not FASTQ' ? 'not a FASTQ file' : gz ? 'not a readable gzip file (' + e.message + ')' : e.message));
    }
    self.postMessage({ type: 'progress', id: job.id, bytes: fileBytes });
  }
  return res;
}

// A .gz file can be several gzip members back to back (MinKNOW writes them that way). The browser's
// DecompressionStream stops at the end of the first member, so split the file at member starts:
// a segment is a whole member when it inflates cleanly; a false start (1f 8b 08 by chance inside
// compressed data) makes the segment end early and inflate fails, so the next candidate is tried.
async function inflateAll(bytes) {
  var out = [], rd = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip')).getReader();
  for (;;) { var r = await rd.read(); if (r.done) return out; out.push(r.value); }
}
async function* gunzip(file) {
  var buf = new Uint8Array(await file.arrayBuffer()), n = buf.length, cands = [];
  if (n < 18 || buf[0] !== 0x1f || buf[1] !== 0x8b) throw new Error('does not start like a gzip file');
  for (var i = 1; i < n - 2; i++) if (buf[i] === 0x1f && buf[i + 1] === 0x8b && buf[i + 2] === 8) cands.push(i);
  var off = 0, ci = 0;
  while (off < n) {
    var got = null;
    for (; ci < cands.length; ci++) {
      if (cands[ci] <= off) continue;
      try { got = await inflateAll(buf.subarray(off, cands[ci])); } catch (e) { got = null; continue; }
      yield got; off = cands[ci]; ci++; break;
    }
    if (got) continue;
    // last member: stream it to the end of the file
    var rd = new Blob([buf.subarray(off)]).stream().pipeThrough(new DecompressionStream('gzip')).getReader();
    for (;;) { var r = await rd.read(); if (r.done) break; yield [r.value]; }
    off = n;
  }
}
