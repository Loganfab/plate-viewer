// Start page (drop, sort and check files) and read QC (FASTQ -> reads per marker per well).
// Nothing here knows the markers: they come from the amplicon table the user drops.
(function () {
  'use strict';
  var $ = function (id) { return document.getElementById(id); };
  function esc(t) { return String(t).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;'); }
  function fmt(n) { return n >= 1e6 ? (n / 1e6).toFixed(n >= 1e7 ? 0 : 1) + 'M' : n >= 1e4 ? Math.round(n / 1e3) + 'k' : n >= 1e3 ? (n / 1e3).toFixed(1) + 'k' : String(n); }
  function bytes(n) { return n >= 1e9 ? (n / 1e9).toFixed(1) + ' GB' : n >= 1e6 ? (n / 1e6).toFixed(0) + ' MB' : Math.max(1, Math.round(n / 1e3)) + ' kB'; }
  var ROWS = 'ABCDEFGH'.split(''), COLS = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12];
  var PAL = ['#257de0', '#f47230', '#00b894', '#8e5bd0', '#d6336c', '#b08900'];
  var FASTQ = /\.(fastq|fq)(\.gz)?$/i;

  // ---------------------------------------------------------------- state
  var S = { fastq: {}, bcDirs: {}, nFiles: 0, otherExt: {}, unclassified: [], failFiles: 0, loose: [], amp: null, ampErr: null, ampName: '',
            samples: null, sampErr: null, sampName: '', other: [] };

  // ---------------------------------------------------------------- collecting dropped files
  function readAllEntries(dirReader) {
    return new Promise(function (resolve, reject) {
      var all = [];
      (function next() {
        dirReader.readEntries(function (batch) {
          if (!batch.length) resolve(all); else { all = all.concat(batch); next(); }
        }, reject);
      })();
    });
  }
  async function walk(entry, out) {
    if (entry.isFile) {
      var f = await new Promise(function (res, rej) { entry.file(res, rej); });
      out.push({ file: f, path: entry.fullPath.replace(/^\//, '') });
    } else if (entry.isDirectory) {
      out.push({ dir: true, path: entry.fullPath.replace(/^\//, '') });
      var kids = await readAllEntries(entry.createReader());
      for (var i = 0; i < kids.length; i++) await walk(kids[i], out);
    }
  }

  async function addItems(list) {
    $('errs').innerHTML = '';
    list.forEach(function (x) {
      var path = x.dir ? x.path : (x.path || x.file.webkitRelativePath || x.file.name);
      path.split('/').forEach(function (p, i, a) { if ((x.dir || i < a.length - 1) && /^barcode0*\d+$/i.test(p)) S.bcDirs[+p.replace(/\D/g, '')] = 1; });
    });
    list = list.filter(function (x) { return !x.dir; });
    S.nFiles += list.length;
    var json = list.filter(function (x) { return /\.json$/i.test(x.file.name); });
    if (json.length && json.length === list.length) {
      if (json.length > 1) { PV.showErrs(json.length + ' files', [['(files)', 'drop one page_data.json at a time']]); return; }
      PV.openPageData(json[0].file); return;
    }
    for (var i = 0; i < list.length; i++) {
      var x = list[i], name = x.file.name, path = x.path || x.file.webkitRelativePath || name;
      if (FASTQ.test(name)) {
        var parts = path.split('/');
        if (parts.some(function (p) { return /^fastq_fail/i.test(p); })) { S.failFiles++; continue; }
        var bc = null;
        for (var j = parts.length - 1; j >= 0 && !bc; j--) { var m = /^barcode0*(\d+)$/i.exec(parts[j]) || (j === parts.length - 1 && /barcode0*(\d+)/i.exec(parts[j])); if (m) bc = +m[1]; }
        if (bc) { (S.fastq[bc] = S.fastq[bc] || []).push(x.file); }
        else if (parts.some(function (p) { return /^unclassified$/i.test(p); }) || /unclassified/i.test(name)) S.unclassified.push(x.file);
        else S.loose.push(path);
      } else if (/\.(tsv|csv|txt)$/i.test(name)) {
        var text = await x.file.text();
        var kind = tableKind(text);
        if (kind === 'amp') { S.ampName = path; var a = parseAmplicons(text); S.amp = a.ok ? a.amp : null; S.ampErr = a.ok ? null : a.errs; }
        else if (kind === 'samples') { S.sampName = path; var s = parseSamples(text); S.samples = s.ok ? s.samples : null; S.sampErr = s.ok ? null : s.errs; }
        else S.other.push(path);
      } else if (/\.json$/i.test(name)) {
        S.other.push(path + ' (a page_data.json opens on its own: drop it by itself)');
      } else {
        S.other.push(path);
        var ext = (/\.([A-Za-z0-9]+)(\.gz)?$/.exec(name) || [, 'no extension'])[1].toLowerCase();
        S.otherExt[ext] = (S.otherExt[ext] || 0) + 1;
      }
    }
    drawCheck();
  }

  // ---------------------------------------------------------------- tables
  function splitTable(text) {
    var lines = text.replace(/\r/g, '').split('\n').filter(function (l) { return l.trim() && l[0] !== '#'; });
    if (!lines.length) return { head: [], rows: [] };
    var sep = lines[0].indexOf('\t') >= 0 ? '\t' : ',';
    var head = lines[0].split(sep).map(function (h) { return h.trim().toLowerCase(); });
    return { head: head, rows: lines.slice(1).map(function (l) { var c = l.split(sep), o = {}; head.forEach(function (h, i) { o[h] = (c[i] || '').trim(); }); return o; }) };
  }
  function tableKind(text) {
    var h = splitTable(text.slice(0, 5000)).head;
    if (h.indexOf('fw_primer') >= 0 || h.indexOf('rv_primer') >= 0) return 'amp';
    if (h.indexOf('barcode') >= 0 && h.indexOf('well') >= 0) return 'samples';
    return null;
  }
  function parseAmplicons(text) {
    var t = splitTable(text), errs = [], amp = [];
    ['locus', 'fw_primer', 'rv_primer', 'insert_len'].forEach(function (c) { if (t.head.indexOf(c) < 0) errs.push('column "' + c + '" is missing'); });
    if (errs.length) return { ok: false, errs: errs };
    if (!t.rows.length) return { ok: false, errs: ['has no rows'] };
    if (t.rows.length > 6) errs.push('has ' + t.rows.length + ' markers; up to 6 are supported');
    var seen = {};
    t.rows.forEach(function (r, i) {
      var p = 'row ' + (i + 2) + (r.locus ? ' (' + r.locus + ')' : '');
      if (!/^[A-Za-z][A-Za-z0-9_-]*$/.test(r.locus)) errs.push(p + ': locus must be a name of letters, digits, - or _');
      else if (seen[r.locus]) errs.push(p + ': locus "' + r.locus + '" appears twice');
      seen[r.locus] = 1;
      ['fw_primer', 'rv_primer'].forEach(function (c) {
        var s = r[c].toUpperCase();
        if (!s) errs.push(p + ': ' + c + ' is empty');
        else if (/[^ACGT]/.test(s)) errs.push(p + ': ' + c + ' has letters other than A C G T (' + s.replace(/[ACGT]/g, '').slice(0, 5) + '); write the gene-specific part only, without degenerate bases');
        else if (s.length < 15) errs.push(p + ': ' + c + ' is ' + s.length + ' nt; at least 15 are needed');
      });
      var L = +r.insert_len;
      if (!(L > 0 && Math.round(L) === L)) errs.push(p + ': insert_len must be a whole number of bases; found "' + r.insert_len + '"');
      amp.push({ name: r.locus, fw: r.fw_primer.toUpperCase(), rv: r.rv_primer.toUpperCase(), len: L });
    });
    // primer pairs that are the same would make every read ambiguous
    for (var i = 0; i < amp.length; i++) for (var j = i + 1; j < amp.length; j++)
      if (amp[i].fw.slice(-21) === amp[j].fw.slice(-21) && amp[i].rv.slice(-21) === amp[j].rv.slice(-21))
        errs.push(amp[i].name + ' and ' + amp[j].name + ' have the same primers');
    return errs.length ? { ok: false, errs: errs } : { ok: true, amp: amp };
  }
  function parseSamples(text) {
    var t = splitTable(text), errs = [], byBc = {}, wells = {};
    t.rows.forEach(function (r, i) {
      var p = 'row ' + (i + 2), m = /^barcode0*(\d+)$/i.exec(r.barcode) || /^0*(\d+)$/.exec(r.barcode);
      if (!m) { errs.push(p + ': barcode must look like barcode01; found "' + r.barcode + '"'); return; }
      var bc = +m[1], w = (r.well || '').toUpperCase().replace(/^([A-H])0(\d)$/, '$1$2');
      if (!/^[A-H](1[0-2]|[1-9])$/.test(w)) { errs.push(p + ': well must be A1 to H12; found "' + r.well + '"'); return; }
      if (byBc[bc]) errs.push(p + ': barcode' + pad(bc) + ' appears twice');
      if (wells[w]) errs.push(p + ': well ' + w + ' appears twice');
      wells[w] = 1;
      byBc[bc] = { well: w, label: r.label || r.sample || r.sample_id || '', cat: r.category || r.type || '' };
    });
    if (!t.rows.length) errs.push('has no rows');
    return errs.length ? { ok: false, errs: errs.slice(0, 20) } : { ok: true, samples: byBc };
  }
  function pad(n) { return (n < 10 ? '0' : '') + n; }
  function defaultWell(bc) { var i = bc - 1; return ROWS[i % 8] + (Math.floor(i / 8) + 1); }   // barcode01 = A1, 02 = B1, ... column by column
  function isBlank(cat, label) { return /no.?template|blank|ntc|negative|water/i.test(cat + ' ' + label); }

  // ---------------------------------------------------------------- checklist
  function drawCheck() {
    var rows = [], bcs = Object.keys(S.fastq).map(Number).sort(function (a, b) { return a - b; });
    var nFiles = 0, size = 0;
    bcs.forEach(function (b) { S.fastq[b].forEach(function (f) { nFiles++; size += f.size; }); });
    var readsOk = bcs.length > 0, det = [];
    if (bcs.length) det.push(bcs.length + (bcs.length === 1 ? ' barcode' : ' barcodes') + ' (barcode' + pad(bcs[0]) + (bcs.length > 1 ? ' to barcode' + pad(bcs[bcs.length - 1]) : '') + '), ' + nFiles.toLocaleString() + ' files, ' + bytes(size));
    var big = bcs.filter(function (b) { return b > 96; });
    if (big.length) { readsOk = false; det.push('<span class="warnc">barcode' + big.map(pad).join(', barcode') + ' cannot go on a 96-well plate</span>'); }
    if (S.unclassified.length) det.push(S.unclassified.length + ' unclassified files: counted, not placed on the plate');
    if (S.failFiles) det.push(S.failFiles + ' files from fastq_fail left out');
    if (S.loose.length) det.push('<span class="warnc">' + S.loose.length + ' FASTQ files are not in a barcodeNN folder and have no barcode in their name, so they are left out: ' + esc(S.loose.slice(0, 3).join(', ')) + (S.loose.length > 3 ? ', ...' : '') + '</span>');
    if (!bcs.length && !S.loose.length) {
      var nDirs = Object.keys(S.bcDirs).length;
      if (nDirs) det.push('<span class="warnc">found ' + nDirs + ' barcode folder' + (nDirs > 1 ? 's' : '') + ', but there are no .fastq or .fastq.gz files in them. The reads may not have been copied to this computer, or are still on the sequencer or server.</span>');
      else if (S.nFiles) det.push('<span class="warnc">none of the ' + S.nFiles + ' files dropped is a .fastq or .fastq.gz file (' + Object.keys(S.otherExt).map(function (e) { return S.otherExt[e] + ' .' + esc(e); }).join(', ') + ')</span>');
      det.push('drop the run\'s fastq_pass folder: it holds barcode01, barcode02, ... folders of .fastq.gz files');
    }
    rows.push(['Reads', readsOk ? 'ok' : 'bad', det]);

    if (S.amp) rows.push(['Amplicon table', 'ok', [esc(S.ampName) + ': ' + S.amp.map(function (a) { return esc(a.name) + ' (insert ' + a.len + ' bp)'; }).join(', ')]]);
    else if (S.ampErr) rows.push(['Amplicon table', 'bad', [esc(S.ampName) + ' cannot be used:<ul>' + S.ampErr.slice(0, 12).map(function (e) { return '<li>' + esc(e) + '</li>'; }).join('') + '</ul>']]);
    else rows.push(['Amplicon table', 'bad', ['not found. Drop the pipeline\'s amplicon table along with the reads: for Testplate 2 it is <code>config/amplicons_plate2.tsv</code> in the pipeline folder (columns locus, fw_primer, rv_primer, insert_len)']]);

    if (S.samples) {
      var sd = [esc(S.sampName) + ': ' + Object.keys(S.samples).length + ' wells'];
      var noFiles = Object.keys(S.samples).map(Number).filter(function (b) { return !S.fastq[b]; });
      var noSheet = bcs.filter(function (b) { return !S.samples[b]; });
      if (bcs.length && noFiles.length) sd.push('<span class="warnc">no reads for barcode' + noFiles.slice(0, 8).map(pad).join(', barcode') + (noFiles.length > 8 ? ' and ' + (noFiles.length - 8) + ' more' : '') + '</span>');
      if (noSheet.length) sd.push('<span class="warnc">barcode' + noSheet.slice(0, 8).map(pad).join(', barcode') + (noSheet.length > 8 ? ' and ' + (noSheet.length - 8) + ' more' : '') + ' not in the sheet: placed by number</span>');
      rows.push(['Sample sheet', 'ok', sd]);
    } else if (S.sampErr) rows.push(['Sample sheet', 'bad', [esc(S.sampName) + ' cannot be used:<ul>' + S.sampErr.map(function (e) { return '<li>' + esc(e) + '</li>'; }).join('') + '</ul>']]);
    else rows.push(['Sample sheet', 'opt', ['optional. Without it barcode01 = A1, barcode02 = B1, ... down each column, and no well is treated as a blank']]);
    if (S.other.length) rows.push(['Not used', 'opt', [(S.other.some(function (p) { return /\.xlsx?$/i.test(p); }) ? 'Excel workbooks are not read: export the plate map as samples.tsv (columns barcode, well, label, category). ' : '') + esc(S.other.slice(0, 4).join(', ')) + (S.other.length > 4 ? ' and ' + (S.other.length - 4) + ' more' : '')]]);

    var mark = { ok: '✓', bad: '✗', opt: '–' };
    $('check').innerHTML = rows.map(function (r) {
      return '<li class="' + r[1] + '"><span class="st" aria-label="' + r[1] + '">' + mark[r[1]] + '</span><span class="what">' + r[0] + '</span><span class="det">' + r[2].join('<br>') + '</span></li>';
    }).join('');
    $('check').hidden = false;
    $('qcopts').hidden = false;
    $('runQC').disabled = !(readsOk && S.amp && !S.sampErr);
  }

  // ---------------------------------------------------------------- drop zone
  var drop = $('drop');
  ['dragenter', 'dragover'].forEach(function (t) { drop.addEventListener(t, function (e) { e.preventDefault(); drop.classList.add('over'); }); });
  ['dragleave', 'drop'].forEach(function (t) { drop.addEventListener(t, function () { drop.classList.remove('over'); }); });
  drop.addEventListener('drop', async function (e) {
    e.preventDefault();
    var items = e.dataTransfer.items, out = [];
    var entries = [];
    for (var i = 0; i < items.length; i++) { var en = items[i].webkitGetAsEntry && items[i].webkitGetAsEntry(); if (en) entries.push(en); }
    if (entries.length) {
      $('errs').innerHTML = '<p class="note">Reading the folder&hellip;</p>';
      for (var j = 0; j < entries.length; j++) await walk(entries[j], out);
    } else for (var k = 0; k < e.dataTransfer.files.length; k++) out.push({ file: e.dataTransfer.files[k] });
    addItems(out);
  });
  window.addEventListener('dragover', function (e) { e.preventDefault(); });
  window.addEventListener('drop', function (e) { e.preventDefault(); });
  drop.addEventListener('click', function (e) { if (e.target.closest('button')) return; $('folder').click(); });
  drop.addEventListener('keydown', function (e) { if (e.target === drop && (e.key === 'Enter' || e.key === ' ')) { e.preventDefault(); $('folder').click(); } });
  $('pickFolder').onclick = function () { $('folder').click(); };
  $('pickFiles').onclick = function () { $('file').click(); };
  [$('file'), $('folder')].forEach(function (inp) {
    inp.addEventListener('change', function () {
      var out = []; for (var i = 0; i < inp.files.length; i++) out.push({ file: inp.files[i] });
      inp.value = ''; addItems(out);
    });
  });
  $('clearQC').onclick = function () { location.reload(); };
  window.QC = { addFiles: function (items) { return addItems(items); }, redraw: function () { if (R) drawResults(); } };   // [{file, path}], for testing

  // ---------------------------------------------------------------- run
  var R = null, workers = [], stopped = false;
  $('runQC').onclick = function () {
    var k = Math.round(+$('optK').value), lo = +$('optLo').value, hi = +$('optHi').value, low = Math.round(+$('optLow').value);
    var bad = [];
    if (!(k >= 0 && k <= 6)) bad.push(['primer edits', 'must be 0 to 6']);
    if (!(lo > 0 && lo < 1 && hi > 1)) bad.push(['insert window', 'must be below 1 and above 1, e.g. 0.8 to 1.2']);
    if (!(low >= 0)) bad.push(['flag threshold', 'must be 0 or more']);
    if (bad.length) { PV.showErrs('Settings', bad); return; }
    start({ k: k, lo: lo, hi: hi, low: low });
  };

  function start(opt) {
    var bcs = Object.keys(S.fastq).map(Number).sort(function (a, b) { return a - b; });
    var markers = S.amp.map(function (a) { return { name: a.name, fw: a.fw, rv: a.rv, lo: opt.lo * a.len, hi: opt.hi * a.len }; });
    var jobs = bcs.map(function (b) { return { id: b, barcode: b, files: S.fastq[b], markers: markers, maxEdits: opt.k }; });
    if (S.unclassified.length) jobs.push({ id: 0, barcode: 0, files: S.unclassified, markers: markers, maxEdits: opt.k });
    // biggest first so the slowest barcode does not start last
    jobs.sort(function (a, b) { return size(b.files) - size(a.files); });
    var total = jobs.reduce(function (s, j) { return s + size(j.files); }, 0), doneBytes = 0, t0 = performance.now();
    R = { opt: opt, markers: S.amp.map(function (a) { return a.name; }), res: {}, failed: {}, total: total, jobsLeft: jobs.length, sel: null, view: 'markers' };
    $('start').hidden = true; $('qcview').hidden = false;
    $('qcsub').textContent = bcs.length + ' barcodes, ' + bytes(total) + '. Markers: ' + R.markers.join(', ') + '. Up to ' + opt.k + ' primer edits, insert ' + opt.lo + '-' + opt.hi + ' x reference.';
    drawResults();
    var nW = Math.max(1, Math.min(jobs.length, (navigator.hardwareConcurrency || 4) - 1, 12)), queue = jobs.slice();
    function feed(w) {
      if (stopped) return;
      var j = queue.shift();
      if (!j) { w.terminate(); return; }
      w.postMessage(j);
    }
    for (var i = 0; i < nW; i++) (function () {
      var w = new Worker('qc-worker.js');
      workers.push(w);
      w.onmessage = function (ev) {
        var d = ev.data;
        if (d.type === 'progress') {
          doneBytes += d.bytes;
          var f = Math.min(1, doneBytes / total), el = (performance.now() - t0) / 1000;
          $('qcbar').style.width = (100 * f).toFixed(1) + '%';
          $('qcprogtxt').textContent = bytes(doneBytes) + ' of ' + bytes(total) + (f > 0.02 ? ' · about ' + eta(el / f - el) + ' left' : '');
          return;
        }
        if (d.type === 'done') R.res[d.id] = d.res; else R.failed[d.id] = d.msg;
        R.jobsLeft--;
        if (!R.jobsLeft) finish(t0);
        drawResultsSoon();
        feed(w);
      };
      w.onerror = function (e) { $('qcprogtxt').textContent = 'A worker failed: ' + (e.message || 'unknown error'); };
      feed(w);
    })();
  }
  function size(files) { return files.reduce(function (s, f) { return s + f.size; }, 0); }
  function eta(s) { return s < 90 ? Math.max(1, Math.round(s)) + ' s' : Math.round(s / 60) + ' min'; }
  function finish(t0) {
    $('qcbar').style.width = '100%';
    $('qcprogtxt').textContent = 'Done in ' + eta((performance.now() - t0) / 1000) + '.';
    $('qcStop').hidden = true;
  }
  $('qcStop').onclick = function () {
    stopped = true; workers.forEach(function (w) { w.terminate(); });
    $('qcprogtxt').textContent = 'Stopped. Wells not finished are shown as empty.'; $('qcStop').hidden = true;
  };
  $('qcAnother').onclick = function () { location.reload(); };
  var pending = false;
  function drawResultsSoon() { if (!pending) { pending = true; setTimeout(function () { pending = false; drawResults(); }, 300); } }

  // ---------------------------------------------------------------- results
  function wellInfo(bc) {
    var s = S.samples && S.samples[bc];
    return s ? { well: s.well, label: s.label, cat: s.cat, blank: isBlank(s.cat, s.label) } : { well: defaultWell(bc), label: '', cat: '', blank: false };
  }
  function wellsTable() {
    var byWell = {};
    Object.keys(S.fastq).map(Number).forEach(function (bc) {
      var info = wellInfo(bc); info.bc = bc; info.res = R.res[bc] || null; info.failed = R.failed[bc] || null; byWell[info.well] = info;
    });
    if (S.samples) Object.keys(S.samples).map(Number).forEach(function (bc) {
      var info = wellInfo(bc); if (!byWell[info.well]) { info.bc = bc; info.res = null; info.missing = true; byWell[info.well] = info; }
    });
    return byWell;
  }
  function onTarget(r) { return R.markers.reduce(function (s, m) { return s + r.mk[m].out; }, 0); }

  function drawResults() {
    var MK = R.markers, low = R.opt.low, W = wellsTable();
    MK.forEach(function (m, i) { document.documentElement.style.setProperty('--qc' + i, PAL[i]); });
    var done = Object.keys(R.res).map(Number).filter(function (b) { return b > 0; }).map(function (b) { return R.res[b]; });
    var reads = done.reduce(function (s, r) { return s + r.nIn; }, 0), on = done.reduce(function (s, r) { return s + onTarget(r); }, 0);
    var un = R.res[0];

    // tiles
    var t = '<div class="tile"><div class="k">Reads in barcoded wells</div><div class="v">' + fmt(reads) + '</div><div class="n">' + done.length + ' wells read' + (un ? ' · ' + fmt(un.nIn) + ' unclassified' : '') + '</div></div>';
    t += '<div class="tile"><div class="k">On target</div><div class="v">' + (reads ? (100 * on / reads).toFixed(0) + '%' : '–') + '</div><div class="n">reads with both primers of a marker and an insert in the length window</div></div>';
    MK.forEach(function (m, i) {
      var tot = done.reduce(function (s, r) { return s + r.mk[m].out; }, 0);
      var field = Object.keys(W).map(function (k) { return W[k]; }).filter(function (w) { return w.res && !w.blank && w.bc > 0; });
      var lowN = field.filter(function (w) { return w.res.mk[m].out < low; }).length;
      var vals = field.map(function (w) { return w.res.mk[m].out; }).sort(function (a, b) { return a - b; });
      var med = vals.length ? vals[Math.floor(vals.length / 2)] : 0;
      t += '<div class="tile"><div class="k"><i style="display:inline-block;width:10px;height:10px;border-radius:2px;background:var(--qc' + i + ')"></i> ' + esc(m) + '</div><div class="v">' + fmt(tot) + '</div><div class="n">median ' + fmt(med) + ' per well' + (lowN ? ' · <span class="warnc">' + lowN + ' under ' + low.toLocaleString() + '</span>' : '') + '</div></div>';
    });
    $('qctiles').innerHTML = t;

    // warnings
    var warn = [], missing = [];
    Object.keys(W).forEach(function (k) {
      var w = W[k];
      if (w.missing) missing.push(w);
      if (w.failed) warn.push(w.well + ' (barcode' + pad(w.bc) + '): could not be read: ' + w.failed);
      if (w.res && w.res.badFiles.length) warn.push(w.well + ' (barcode' + pad(w.bc) + '): ' + w.res.badFiles.length + ' file(s) could not be read, e.g. ' + w.res.badFiles[0]);
      if (w.res && w.res.bad && !w.res.badFiles.length) warn.push(w.well + ': ' + w.res.bad + ' malformed reads, e.g. ' + w.res.badMsg);
      if (w.res && w.blank) MK.forEach(function (m) { if (w.res.mk[m].out >= 100) warn.push(w.well + ' is a blank (' + (w.label || w.cat) + ') with ' + w.res.mk[m].out.toLocaleString() + ' ' + m + ' reads: enough to call haplotypes from (the pipeline calls wells from 100 reads)'); });
    });
    if (missing.length) {
      missing.sort(function (a, b) { return a.bc - b.bc; });
      warn.unshift(missing.length + ' well' + (missing.length > 1 ? 's are' : ' is') + ' in the sample sheet but have no FASTQ files: ' + missing.slice(0, 10).map(function (w) { return w.well + ' (barcode' + pad(w.bc) + ')'; }).join(', ') + (missing.length > 10 ? ' and ' + (missing.length - 10) + ' more' : ''));
    }
    if (!S.samples) warn.unshift('No sample sheet: wells are placed by barcode number, and blanks are not checked.');
    $('qcwarn').innerHTML = warn.length ? '<div class="warnbox"><h3>' + warn.length + ' thing' + (warn.length > 1 ? 's' : '') + ' to check</h3><ul>' + warn.slice(0, 30).map(function (x) { return '<li>' + esc(x) + '</li>'; }).join('') + (warn.length > 30 ? '<li>and ' + (warn.length - 30) + ' more</li>' : '') + '</ul></div>' : '';

    plate(W);
    panel(W);
    table(W);
  }

  function plate(W) {
    var MK = R.markers, low = R.opt.low, h = '<thead><tr><th></th>' + COLS.map(function (c) { return '<th scope="col">' + c + '</th>'; }).join('') + '</tr></thead><tbody>';
    var barh = Math.max(3, Math.min(9, Math.floor(36 / MK.length) - 2));
    ROWS.forEach(function (r) {
      h += '<tr><th scope="row">' + r + '</th>';
      COLS.forEach(function (c) {
        var w = W[r + c], cls = ['cell'], inner = '', bg = '';
        if (!w) { h += '<td class="cell" style="background:var(--empty);cursor:default" aria-label="' + r + c + ' no barcode"></td>'; return; }
        if (w.blank) cls.push('blank');
        if (w.res && !w.blank && MK.some(function (m) { return w.res.mk[m].out < low; })) cls.push('low');
        if (w.missing || w.failed) cls.push('low');
        if (!w.res) inner = '<span class="t" style="color:var(--ink2)">' + (w.missing ? '—' : w.failed ? '!' : '…') + '</span>';
        else if (R.view === 'markers') inner = '<div class="mini">' + MK.map(function (m, i) {
          var v = w.res.mk[m].out, pct = v ? Math.max(2, 100 * Math.log10(v) / 5.1) : 0;
          return '<span style="height:' + barh + 'px;width:' + pct + '%;background:var(--qc' + i + ')"></span>'; }).join('') + '</div>';
        else if (R.view === 'total') inner = '<span class="t">' + fmt(w.res.nIn) + '</span>';
        else inner = '<span class="t">' + (w.res.nIn ? Math.round(100 * onTarget(w.res) / w.res.nIn) + '%' : '–') + '</span>';
        if (R.sel === w.well) cls.push('sel');
        h += '<td class="' + cls.join(' ') + '" tabindex="' + (R.sel === w.well ? 0 : -1) + '" data-w="' + w.well + '"' + (bg ? ' style="background:' + bg + '"' : '') + '>' + inner + '</td>';
      });
      h += '</tr>';
    });
    $('qcplate').innerHTML = h + '</tbody>';
    var k = R.view === 'markers' ? MK.map(function (m, i) { return '<span><i style="background:var(--qc' + i + ')"></i>' + esc(m) + '</span>'; }).join('') + '<span>bar length = reads kept (log scale)</span>' : '';
    k += '<span>— = no FASTQ files</span>';
    k += '<span>dashed = blank</span><span><i style="box-shadow:inset 0 0 0 2px var(--warn)"></i>a marker under ' + R.opt.low.toLocaleString() + ' reads, or no data</span>';
    $('qckey').innerHTML = k;
  }

  function hist(arr, labelFn, title) {
    var last = arr.length - 1; while (last > 0 && !arr[last]) last--;
    var first = 0; while (first < last && !arr[first]) first++;
    var a = arr.slice(first, last + 1), mx = Math.max.apply(null, a.concat([1])), W = 300, H = 60, bw = W / Math.max(a.length, 1);
    var s = '<div class="note">' + title + '</div><svg class="hist" viewBox="0 0 ' + W + ' ' + (H + 14) + '" role="img" aria-label="' + title + '">';
    a.forEach(function (v, i) { var bh = v ? Math.max(1, H * v / mx) : 0; s += '<rect x="' + (i * bw + 0.5) + '" y="' + (H - bh) + '" width="' + Math.max(1, bw - 1) + '" height="' + bh + '" fill="var(--accent)"/>'; });
    s += '<text class="dim" x="0" y="' + (H + 12) + '" style="font-size:10px">' + labelFn(first) + '</text><text class="dim" x="' + W + '" y="' + (H + 12) + '" text-anchor="end" style="font-size:10px">' + labelFn(last) + '</text></svg>';
    return s;
  }
  function panel(W) {
    var keys = Object.keys(W);
    if (!R.sel || !W[R.sel]) R.sel = keys.filter(function (k) { return W[k].res; }).sort()[0] || keys[0];
    var w = W[R.sel];
    if (!w) { $('qcpanel').innerHTML = '<div class="note">No wells yet.</div>'; return; }
    var h = '<h3>' + w.well + (w.label ? ' · ' + esc(w.label) : '') + '</h3><div class="meta">barcode' + pad(w.bc) + (w.cat ? ' · ' + esc(w.cat) : '') + (w.res ? ' · ' + w.res.files + ' files' : '') + '</div>';
    if (!w.res) { $('qcpanel').innerHTML = h + '<div class="note">' + (w.missing ? 'No FASTQ files for this barcode.' : w.failed ? esc(w.failed) : 'Still reading…') + '</div>'; return; }
    var r = w.res;
    h += '<table class="data" style="margin-bottom:10px"><thead><tr><th>marker</th><th></th><th></th><th>kept</th><th>short</th><th>long</th></tr></thead><tbody>';
    R.markers.forEach(function (m, i) {
      var c = r.mk[m];
      h += '<tr><td><i style="display:inline-block;width:10px;height:10px;border-radius:2px;background:var(--qc' + i + ')"></i> ' + esc(m) + '</td><td></td><td></td><td' + (c.out < R.opt.low && !w.blank ? ' class="warnc"' : '') + '>' + c.out.toLocaleString() + '</td><td>' + c.short.toLocaleString() + '</td><td>' + c.long.toLocaleString() + '</td></tr>';
    });
    h += '<tr><td>no marker</td><td></td><td></td><td>' + r.noMarker.toLocaleString() + '</td><td></td><td></td></tr>';
    h += '<tr><td><b>all reads</b></td><td></td><td></td><td><b>' + r.nIn.toLocaleString() + '</b></td><td></td><td></td></tr></tbody></table>';
    h += hist(r.lenHist, function (i) { return i >= 40 ? '2000+ bp' : (i * 50) + ' bp'; }, 'Read length');
    h += hist(r.qHist, function (i) { return 'Q' + i; }, 'Mean read quality');
    $('qcpanel').innerHTML = h;
  }

  var sortKey = 'well', sortDir = 1;
  function rowsFor(W) {
    return Object.keys(W).map(function (k) {
      var w = W[k], o = { well: w.well, ord: COLS.indexOf(+w.well.slice(1)) * 8 + ROWS.indexOf(w.well[0]), bc: 'barcode' + pad(w.bc), label: w.label, cat: w.cat, w: w };
      o.reads = w.res ? w.res.nIn : -1;
      R.markers.forEach(function (m) { o['mk_' + m] = w.res ? w.res.mk[m].out : -1; });
      o.on = w.res && w.res.nIn ? 100 * onTarget(w.res) / w.res.nIn : -1;
      return o;
    });
  }
  function table(W) {
    var cols = [['well', 'well'], ['bc', 'barcode'], ['label', 'sample'], ['reads', 'reads']].concat(R.markers.map(function (m) { return ['mk_' + m, m]; }), [['on', 'on target %']]);
    var rows = rowsFor(W);
    rows.sort(function (a, b) { var k = sortKey === 'well' ? 'ord' : sortKey; return (a[k] > b[k] ? 1 : a[k] < b[k] ? -1 : 0) * sortDir; });
    var h = '<thead><tr>' + cols.map(function (c) { return '<th data-k="' + c[0] + '">' + esc(c[1]) + (sortKey === c[0] ? (sortDir > 0 ? ' ▲' : ' ▼') : '') + '</th>'; }).join('') + '</tr></thead><tbody>';
    rows.forEach(function (r) {
      h += '<tr><td>' + r.well + '</td><td>' + r.bc + '</td><td>' + esc(r.label) + '</td><td>' + (r.reads < 0 ? '–' : r.reads.toLocaleString()) + '</td>' +
        R.markers.map(function (m) { var v = r['mk_' + m]; return '<td' + (v >= 0 && v < R.opt.low && !r.w.blank ? ' class="warnc"' : '') + '>' + (v < 0 ? '–' : v.toLocaleString()) + '</td>'; }).join('') +
        '<td>' + (r.on < 0 ? '–' : r.on.toFixed(1)) + '</td></tr>';
    });
    var t = $('qctab'); t.innerHTML = h + '</tbody>';
    t.querySelectorAll('th').forEach(function (th) { th.onclick = function () { var k = th.dataset.k; if (k === sortKey) sortDir *= -1; else { sortKey = k; sortDir = (k === 'well' || k === 'bc' || k === 'label') ? 1 : -1; } table(wellsTable()); }; });
  }

  $('qcplate').addEventListener('click', function (e) { var td = e.target.closest('td[data-w]'); if (!td) return; R.sel = td.dataset.w; var W = wellsTable(); plate(W); panel(W); });
  $('qcplate').addEventListener('keydown', function (e) {
    var mv = { ArrowUp: [-1, 0], ArrowDown: [1, 0], ArrowLeft: [0, -1], ArrowRight: [0, 1] }[e.key]; if (!mv || !R.sel) return;
    e.preventDefault();
    var r = Math.max(0, Math.min(7, ROWS.indexOf(R.sel[0]) + mv[0])), c = Math.max(1, Math.min(12, +R.sel.slice(1) + mv[1]));
    var W = wellsTable(); if (!W[ROWS[r] + c]) return;
    R.sel = ROWS[r] + c; plate(W); panel(W); var s = $('qcplate').querySelector('td.sel'); if (s) s.focus();
  });
  $('qcseg').querySelectorAll('button').forEach(function (b) {
    b.onclick = function () { $('qcseg').querySelectorAll('button').forEach(function (x) { x.setAttribute('aria-pressed', x === b); }); R.view = b.dataset.v; plate(wellsTable()); };
  });

  // ---------------------------------------------------------------- downloads
  function download(name, text) {
    var a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([text], { type: 'text/tab-separated-values' })); a.download = name;
    document.body.appendChild(a); a.click(); setTimeout(function () { URL.revokeObjectURL(a.href); a.remove(); }, 1000);
  }
  $('dlDemux').onclick = function () {
    // same columns as the pipeline's 03a output (FileR1 left empty: no files are written)
    var out = ['SampleID\tBarcodePair\tMarkerID\tnumReadIn\tnumReadOut\tnumShort\tnumLong\tFileR1\tSampleName'];
    Object.keys(R.res).map(Number).filter(function (b) { return b > 0; }).sort(function (a, b) { return a - b; }).forEach(function (b) {
      var r = R.res[b], id = 'barcode' + pad(b);
      R.markers.slice().sort().forEach(function (m) { out.push([id, id, m, r.nIn, r.mk[m].out, r.mk[m].short, r.mk[m].long, '', wellInfo(b).well].join('\t')); });
    });
    download('demultiplexMarkerSummary.tsv', out.join('\n') + '\n');
  };
  $('dlQC').onclick = function () {
    var W = wellsTable(), head = ['well', 'barcode', 'label', 'category', 'reads', 'bases', 'no_marker'];
    R.markers.forEach(function (m) { head.push(m + '_kept', m + '_short', m + '_long'); });
    head.push('on_target_pct', 'median_read_len_bin', 'problems');
    var out = [head.join('\t')];
    rowsFor(W).sort(function (a, b) { return a.ord - b.ord; }).forEach(function (o) {
      var w = o.w, r = w.res, row = [w.well, o.bc, w.label, w.cat];
      if (r) {
        row.push(r.nIn, r.bases, r.noMarker);
        R.markers.forEach(function (m) { row.push(r.mk[m].out, r.mk[m].short, r.mk[m].long); });
        var half = r.nIn / 2, acc = 0, bin = 0; for (var i = 0; i < r.lenHist.length; i++) { acc += r.lenHist[i]; if (acc >= half) { bin = i; break; } }
        row.push(r.nIn ? (100 * onTarget(r) / r.nIn).toFixed(2) : '', (bin * 50) + '-' + (bin * 50 + 49), r.badFiles.concat(r.bad ? [r.badMsg] : []).join('; '));
      } else {
        row.push('', '', ''); R.markers.forEach(function () { row.push('', '', ''); }); row.push('', '', w.missing ? 'no FASTQ files' : (w.failed || 'not read'));
      }
      out.push(row.join('\t'));
    });
    download('read_qc_per_well.tsv', out.join('\n') + '\n');
  };
})();
