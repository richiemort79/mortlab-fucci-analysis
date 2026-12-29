'use strict';
/* Fucci track analysis: reads Fucci_Tools results tables (or simulator exports) and draws the Fucci_Tools plots,
   phase calls, time-ensemble MSD and lineage trees. Everything runs in the browser. */

const $ = id => document.getElementById(id);
const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));

/* ---------------- constants ---------------- */
// Fucci_Tools profile order: cyan, green, red, far-red, brightfield (pro_channel_order = 12304 for the example data)
const LEN = 9;   // internal channel number for the cilia Length column
const chLabel = c => c === LEN ? 'Length' : 'Ch' + c;
const ROLES = [
  { k: 'cyan', name: 'Cyan', def: 1, plot: true },
  { k: 'green', name: 'Green', def: 2, plot: true },
  { k: 'red', name: 'Red', def: 3, plot: true },
  { k: 'fred', name: 'Far-red', def: 0, plot: true },
  { k: 'bright', name: 'Bright', def: 4, plot: false },
  { k: 'cilia', name: 'Cilia length', def: LEN, plot: true },   // the Fucci_Tools Length column (Arl13b cilia)
];
const PAL = {
  dark: { cyan: '#3cd7ff', green: '#4cdc4c', red: '#ff5a5a', fred: '#ff4dff', bright: '#b0b0b0', cilia: '#3cd7ff', yellow: '#ffdc32', blue: '#7d8cff', white: '#ebebeb',
    accent: '#4f9cf0', fit: '#ff7a5c', grey: '#8a8a8a', bg: '#0d0d0d', fg: '#e8e8e8', grid: '#242424', axis: '#5a5a5a', sub: '#9a9a9a', nodata: '#3a3a3a' },
  light: { cyan: '#0096c0', green: '#1e9a1e', red: '#d62828', fred: '#b000b0', bright: '#777777', cilia: '#0096c0', yellow: '#d4a800', blue: '#4a5ad8', white: '#a8a8a8',
    accent: '#2166ac', fit: '#d6604d', grey: '#9a9a9a', bg: '#ffffff', fg: '#222222', grid: '#e6e6e6', axis: '#888888', sub: '#666666', nodata: '#d4d4d4' },
};
const CALL_COL = { R: 'red', Y: 'yellow', G: 'green', B: 'blue', W: 'white' };
// what each call means for each reporter, in cycle order
const PHASES = {
  sa: [['B', 'early G1'], ['R', 'G1'], ['Y', 'G1/S'], ['G', 'S/G2/M']],
  ca: [['B', 'no signal'], ['R', 'G1'], ['G', 'S'], ['Y', 'G2/M']],
  qucci: [['B', 'no signal'], ['R', 'G1'], ['G', 'S'], ['Y', 'G2/M'], ['W', 'G0']],
};
// the simulator's reporters, and the call scheme each uses: the nuclear markers (H2B, H1.0) and Arl13b do not change
// the calls; Qucci adds G0 (white: hCdt1 with p27K⁻ high) from the p27K⁻-Cerulean channel
const SCHEME = { sa: 'sa', h2bsa: 'sa', arl: 'sa', ca: 'ca', h1ca: 'ca', qucci: 'qucci' };
const PAGE = 48;

/* ---------------- state ---------------- */
let tracks = [];          // all loaded tracks
let byKey = new Map();
let chansPresent = new Set();
let dupNotes = [];        // tracks with a frame recorded twice (the repeat is dropped)
let S = {};               // settings
let sel = [];             // selected tracks
let page = 0;
let activeView = 'traces';
const dirty = new Set();
const CSV = {};           // downloadable tables, by key

const col = name => PAL[S.theme || 'dark'][name];

/* ---------------- parsing ---------------- */
function parseTable(text, fname) {
  const lines = text.replace(/^﻿/, '').split(/\r?\n/).filter(l => l.trim() !== '');
  if (lines.length < 2) throw new Error(`${fname}: no data rows`);
  const delim = lines[0].includes('\t') ? '\t' : ',';
  const split = l => l.split(delim).map(s => s.trim().replace(/^"(.*)"$/, '$1'));
  const hdr = split(lines[0]);
  const find = (...names) => {
    for (const n of names) { const j = hdr.findIndex(h => h.toLowerCase() === n.toLowerCase()); if (j >= 0) return j; }
    return -1;
  };
  const iT = find('Track', 'TRACK_ID', 'track_id'), iF = find('Frame', 'Slice', 'FRAME', 't');
  const iX = find('X', 'POSITION_X'), iY = find('Y', 'POSITION_Y'), iI = find('Image_ID'), iM = find('Mother?');
  const iCC = find('Complete_Cycle');   // written by the lineage page: its own verdict on each cell
  if (iT < 0 || iF < 0 || iX < 0 || iY < 0) throw new Error(`${fname}: needs Track, Frame (or Slice), X and Y columns`);
  const chCols = [];
  hdr.forEach((h, j) => { const m = /^Ch(\d+)_Mean$/i.exec(h); if (m) chCols.push([+m[1], j]); });
  const iL = find('Length');
  if (iL >= 0) chCols.push([LEN, iL]);
  const map = new Map();
  for (let r = 1; r < lines.length; r++) {
    const v = split(lines[r]);
    if (v.length < hdr.length - 1) continue;
    const image = iI >= 0 && v[iI] ? v[iI] : fname, name = v[iT];
    const f = parseFloat(v[iF]), x = parseFloat(v[iX]), y = parseFloat(v[iY]);
    if (!name || !Number.isFinite(f) || !Number.isFinite(x) || !Number.isFinite(y)) continue;
    const key = image + '\u0001' + name;
    let tr = map.get(key);
    if (!tr) { tr = { key, image, name, file: fname, mother: iM >= 0 ? parseInt(v[iM], 10) : NaN, given: iCC >= 0 ? parseInt(v[iCC], 10) : NaN, rows: [] }; map.set(key, tr); }
    const ch = {};
    for (const [c, j] of chCols) ch[c] = parseFloat(v[j]);
    tr.rows.push({ f, x, y, ch });
  }
  const out = [];
  for (const tr of map.values()) {
    tr.rows.sort((a, b) => a.f - b.f);
    // drop repeated frames (keep the first)
    const rows = tr.rows.filter((r, i, a) => i === 0 || r.f !== a[i - 1].f);
    if (rows.length < tr.rows.length) dupNotes.push(`${tr.name} (frame ${tr.rows.find((r, i, a) => i && r.f === a[i - 1].f).f})`);
    tr.frames = rows.map(r => r.f); tr.px = rows.map(r => r.x); tr.py = rows.map(r => r.y);
    tr.ch = {};
    for (const [c] of chCols) tr.ch[c] = rows.map(r => r.ch[c]);
    tr.n = rows.length;
    if (!Number.isFinite(tr.mother)) tr.mother = /[a-z]$/i.test(tr.name) ? 0 : 1;
    delete tr.rows;
    out.push(tr);
  }
  // the cilia Length column only counts if something was measured
  const chans = chCols.map(c => c[0]).filter(c => c !== LEN || out.some(t => t.ch[LEN].some(v => v > 0)));
  return { tracks: out, chans };
}

function nameOrder(a, b) {
  if (a.image !== b.image) return a.image < b.image ? -1 : 1;
  const na = parseInt(a.name, 10), nb = parseInt(b.name, 10);
  if (na !== nb && Number.isFinite(na) && Number.isFinite(nb)) return na - nb;
  return a.name < b.name ? -1 : a.name > b.name ? 1 : 0;
}

function addTracks(list) {
  for (const tr of list) {
    if (byKey.has(tr.key)) {   // same image and track in another file: keep both
      tr.image = tr.file + ': ' + tr.image; tr.key = tr.image + '\u0001' + tr.name;
      if (byKey.has(tr.key)) continue;
    }
    byKey.set(tr.key, tr); tracks.push(tr);
  }
  tracks.sort(nameOrder);
  // lineage links: the parent of "3ab" is "3a"
  for (const tr of tracks) { tr.parent = null; tr.children = []; }
  for (const tr of tracks) {
    if (!/[a-z]$/i.test(tr.name)) continue;
    const p = byKey.get(tr.image + '\u0001' + tr.name.slice(0, -1));
    if (p) { tr.parent = p; p.children.push(tr); }
  }
  // does each image follow lineages beyond the first daughters (granddaughters recorded)? The simulator always does, so
  // there a daughter without daughters was still cycling when recording stopped, even if no granddaughter was recorded
  const deep = new Set(tracks.filter(t => t.parent && t.children.length).map(t => t.image));
  for (const tr of tracks) tr.deep = deep.has(tr.image) || /^FucciSim_/i.test(tr.image);
}

function clearData() { dupNotes = []; tracks = []; byKey = new Map(); chansPresent = new Set(); page = 0; }

function autoSettings(files) {
  // simulator exports carry reporter and interval in the Image_ID: FucciSim_<reporter>_<interval>min
  const sim = tracks.map(t => /^FucciSim_([a-z0-9]+)_(\d+(?:\.\d+)?)min/i.exec(t.image)).find(Boolean);
  if (sim) {
    $('dt').value = sim[2]; $('cal').value = 1;
    const r = sim[1].toLowerCase();
    $('preset').value = r in SCHEME ? r : 'sa';
  }
  $('complete').checked = false;   // switched on after processing if any complete cycles are found
  $('useD').checked = true; $('useM').checked = false;
  const nChildren = tracks.filter(t => !t.mother).length;
  if (!nChildren) $('useM').checked = true;   // no lineage information (e.g. a Manual Tracking table): use every track
  // keep the user's channel choices for their own tables, but simulator tables and the examples have a known layout
  // (Fucci_Tools order: Ch1 cyan, Ch2 green, Ch3 red, Ch4 bright), so reset to it rather than keep a previous table's
  const known = sim || exampleLoading;
  for (const r of ROLES) {
    const s = $('ch-' + r.k);
    if (known || !chansPresent.has(+s.value)) s.value = r.def && chansPresent.has(r.def) ? r.def : 0;
  }
  // with Arl13b data plot the measured cilia length rather than the Cerulean intensity; otherwise plot the blue
  // channel, where a histone or p27 marker would show
  $('pl-cyan').checked = !chansPresent.has(LEN);
  // the simulator writes every Fucci_Tools column; for the two-colour reporters Ch1 is only camera background, which
  // normalising per track would stretch into an apparent blue signal, so leave it unmapped
  if (sim && ['sa', 'ca'].includes(sim[1].toLowerCase())) $('ch-cyan').value = 0;
  void files;
}

async function loadFiles(fileList) {
  const res = [];
  try {
    for (const f of fileList) res.push([f.name, await f.text()]);
    $('example').value = '';
    loadTexts(res, true);
  } catch (e) {   // show the problem rather than failing silently
    const names = esc([...fileList].map(f => f.name).join(', '));
    // a sandboxed browser (Flatpak or Snap on Linux) is told the dropped file's path but may not be allowed to open it
    $('dataSummary').innerHTML = e.name === 'NotFoundError' || e.name === 'NotReadableError'
      ? `<div style="color:#ff7a5c">Your browser could not open the dropped file ${names}. This happens when the browser is sandboxed (e.g. a Flatpak or Snap browser on Linux) and the file is in a folder it cannot see. Click the box above to choose the file instead, or drag it from your Downloads or Documents folder.</div>`
      : `<div style="color:#ff7a5c">Could not read ${names}: ${esc(e.message)}</div>`;
  }
}

function loadTexts(list, replace) {
  const errs = [];
  if (replace) { clearData(); exampleNote = ''; }
  for (const [name, text] of list) {
    try {
      const { tracks: t, chans } = parseTable(text, name.replace(/\.(csv|xls|txt|tsv)$/i, ''));
      chansPresent = new Set([...chansPresent, ...chans]);
      addTracks(t);
    } catch (e) { errs.push(e.message); }
  }
  buildChannelMap();
  autoSettings(list);
  update();
  if (tracks.some(t => t.complete && !t.mother)) { $('complete').checked = true; update(); }
  if (errs.length) $('dataSummary').innerHTML += `<div style="color:#ff7a5c">${errs.map(esc).join('<br>')}</div>`;
}

// XMLHttpRequest rather than fetch, so the examples also load when the page is opened from disk in browsers that allow it
const getText = url => new Promise((ok, fail) => {
  const x = new XMLHttpRequest();
  x.open('GET', url);
  x.onload = () => (x.status === 200 || (x.status === 0 && x.responseText) ? ok(x.responseText) : fail(new Error('HTTP ' + x.status)));
  x.onerror = () => fail(new Error('blocked'));
  x.send();
});
// An example: read directly, or, when the page is opened from disk and the browser blocks that, from its script copy
// (examples/…/name.js, made by tools/example_scripts.py), which a page on disk may still load
async function getExample(path) {
  try { return await getText(path); } catch (e) {
    const name = path.split('/').pop();
    if (!(window.EXAMPLES && EXAMPLES[name])) await new Promise((ok, fail) => {
      const s = document.createElement('script');
      s.src = path.replace(/\.csv$/, '.js'); s.onload = ok; s.onerror = () => fail(e);
      document.head.appendChild(s);
    });
    return EXAMPLES[name];
  }
}
// Example data: a key of REAL (cells tracked with Fucci_Tools) or a simulator reporter key (examples/simulator/). Simulator
// files set their reporter and frame interval from the Image_ID; the real sets get theirs here
const README = ' <a href="https://github.com/richiemort79/mortlab-fucci-analysis#input" target="_blank" rel="noopener">Details</a>';
const DF1_NOTE = 'Selected cells, for demonstration.' + README, MM_NOTE = 'Selected cells, for demonstration. Pixel size assumed.' + README;
const REAL = {
  tracked: { file: 'Arl13bCerulean-Fucci2a_Example_Results.csv', dt: 20, cal: 0.6288, preset: 'arl' },   // from the original nd2 files (1.5903 px per µm)
  // Sudderick et al. 2026, made by tools/curate_chick.py. 10 min is from the paper. DF1 pixel size: the
  // tracks of Position 2 (CA) and Position 6 (2A) lie on the nuclei of S1 and S2 Video at 1.93 video px per tracking px, and the 50 µm bar
  // is 144 video px, so 0.670 µm in both (±0.7%, one video px of bar). S3 Video matches none of the micromass movies: DF1 value assumed
  df1_2a: { file: 'DF1_H2B-Fucci2a_Results.csv', dt: 10, cal: 0.67, preset: 'h2bsa', note: DF1_NOTE },
  df1_ca: { file: 'DF1_H1.0-FucciCA_Results.csv', dt: 10, cal: 0.67, preset: 'h1ca', note: DF1_NOTE },
  micromass: { file: 'Limb_micromass_H1.0-FucciCA_Results.csv', dt: 10, cal: 0.67, preset: 'h1ca', note: MM_NOTE },
};
let exampleLoading = false, exampleNote = '';   // exampleNote: shown under the data summary while that example is loaded
async function loadExample(which) {
  if (which === 'sim') which = 'arl';   // older links
  const nd = which === 'sa_nd';   // a short Fucci(SA) run in which many founder cells never divide
  if (!nd && !(which in SCHEME) && !Object.hasOwn(REAL, which)) which = 'tracked';
  const real = Object.hasOwn(REAL, which) ? REAL[which] : null;
  const path = real ? 'examples/' + real.file
    : nd ? 'examples/simulator/FucciSim_sa_20min_nondividers_Results.csv' : `examples/simulator/FucciSim_${which}_20min_Results.csv`;
  $('example').value = which;
  try {
    const text = await getExample(path);
    exampleLoading = true;
    try { loadTexts([[path.split('/').pop(), text]], true); } finally { exampleLoading = false; }
    if (real) { exampleNote = real.note || ''; $('dt').value = real.dt; $('cal').value = real.cal; $('preset').value = real.preset; update(); }
  } catch (e) {
    $('dataSummary').textContent = 'Could not load the example (' + e.message + ').';
  }
}

/* ---------------- settings ---------------- */
function buildChannelMap() {
  const el = $('chmap');
  const prev = {};
  for (const r of ROLES) { const s = $('ch-' + r.k); if (s) prev[r.k] = [s.value, $('pl-' + r.k).checked]; }
  const optsFor = r => (r.k === 'cilia' ? [0, LEN] : [0, 1, 2, 3, 4, 5]).map(c => `<option value="${c}">${c ? chLabel(c) : '–'}</option>`).join('');
  el.innerHTML = '<span></span><span class="h">colour</span><span class="h">column</span><span class="h">plot</span>' +
    ROLES.map(r => `<span class="dot" style="background:${PAL.dark[r.k]}"></span><label for="ch-${r.k}">${r.name}</label>
      <select id="ch-${r.k}">${optsFor(r)}</select><input type="checkbox" id="pl-${r.k}" ${r.plot ? 'checked' : ''} aria-label="Plot ${r.name}">`).join('');
  for (const r of ROLES) {
    $('ch-' + r.k).value = prev[r.k] ? prev[r.k][0] : r.def;
    if (prev[r.k]) $('pl-' + r.k).checked = prev[r.k][1];
  }
}

function readSettings() {
  const num = (id, d) => { const v = parseFloat($(id).value); return Number.isFinite(v) ? v : d; };
  S = {
    dt: Math.max(1e-3, num('dt', 20)), cal: Math.max(1e-6, num('cal', 1)), preset: $('preset').value, scheme: SCHEME[$('preset').value] || 'sa', thrQ: num('thrQ', 0.75), qTop: num('qTop', NaN),
    useM: $('useM').checked, useD: $('useD').checked, complete: $('complete').checked, minLen: Math.max(2, num('minLen', 5)),
    smoothP: Math.max(0, Math.round(num('smoothP', 1))), smoothI: Math.max(0, Math.round(num('smoothI', 10))), norm: $('normBy').value !== 'none', normBy: $('normBy').value, refCh: $('refCh').value, refBy: $('refBy').value, bg: Math.max(0, num('bg', 0)), smoothMode: $('smoothMode').value,
    smoothC: Math.max(0, Math.round(num('smoothC', 10))), thrR: num('thrR', 0.2), thrG: num('thrG', 0.2),
    theme: $('theme').value, ch: {}, plot: {},
  };
  for (const r of ROLES) { S.ch[r.k] = +$('ch-' + r.k).value; S.plot[r.k] = $('pl-' + r.k).checked; }
}

/* ---------------- processing ---------------- */
// Fucci_Tools smooth(): three-point running mean applied in place, so each point sees the already-smoothed previous one
function smooth(a) {
  for (let j = 1; j < a.length - 1; j++) a[j] = (a[j - 1] + a[j] + a[j + 1]) / 3;
  return a;
}
// Cilia length: 0 means no cilium, and a cilium can appear or be lost (disassembled or shed) between two frames. Each stretch
// with a cilium is smoothed on its own, so those steps stay where they were measured
function smoothCilia(a, passes) {
  for (let i = 0; i < a.length;) {
    if (!(a[i] > 0)) { i++; continue; }
    let j = i;
    while (j < a.length && a[j] > 0) j++;
    const run = a.slice(i, j);
    for (let p = 0; p < passes; p++) smooth(run);
    for (let q = i; q < j; q++) a[q] = run[q - i];
    i = j;
  }
  return a;
}
function normalise(a) {
  let lo = Infinity, hi = -Infinity;
  for (const v of a) { if (v < lo) lo = v; if (v > hi) hi = v; }
  const d = hi - lo;
  for (let i = 0; i < a.length; i++) a[i] = d > 0 ? (a[i] - lo) / d : 0;
  return a;
}
// ImageJ Array.resample: linear interpolation onto n evenly spaced points spanning the array
function resample(a, n) {
  const out = new Array(n), m = a.length;
  if (m === 1) return out.fill(a[0]);
  for (let i = 0; i < n; i++) {
    const p = i * (m - 1) / (n - 1), j = Math.min(m - 2, Math.floor(p)), f = p - j;
    out[i] = a[j] * (1 - f) + a[j + 1] * f;
  }
  return out;
}

// Tracks that hardly change on a channel (a cell arrested in one phase, or a short piece of a track) would have their
// noise stretched to fill 0–1 by per-track normalisation, and called as if they cycled. A channel counts as flat when
// its lightly smoothed range is under 6 × the track's own frame-to-frame noise (a cycling cell's range is many times its
// noise, however bright it is); a flat channel is put on the dataset's scale (1st–99th percentile of all its values)
// instead, as fucci_diffusion.ijm normalises its calls over the whole dataset.
// The same shared scale can be chosen for every track (Normalise: whole dataset, or each movie), for mixed populations in
// which some cells never cycle: per-track scaling needs each track to span the channel's full range.
let dsRange = {};   // role → Map(group → [low, high]); the group is the movie when normalising by movie, otherwise ''
const sharedNorm = () => S.normBy === 'dataset' || S.normBy === 'image';
const rangeOf = (tr, k) => dsRange[k] && dsRange[k].get(S.normBy === 'image' ? tr.image : '');
function datasetRanges() {
  dsRange = {};
  for (const r of ROLES) {
    const groups = new Map();
    for (const t of tracks) {
      if (!t.val[r.k]) continue;
      const g = S.normBy === 'image' ? t.image : '';
      if (!groups.has(g)) groups.set(g, []);
      const v = groups.get(g);
      for (const x of t.val[r.k]) if (Number.isFinite(x)) v.push(x);
    }
    dsRange[r.k] = new Map();
    for (const [g, v] of groups) {
      if (v.length < 2) continue;
      v.sort((a, b) => a - b);
      const lo = v[Math.floor(0.01 * (v.length - 1))], hi = v[Math.floor(0.99 * (v.length - 1))];
      if (hi > lo) dsRange[r.k].set(g, [lo, hi]);
    }
  }
}
// Reference channel: red and green divided by a marker present in every nucleus (e.g. H2B), after subtracting the camera
// background from both, and multiplied by the reference's dataset median so the values stay in intensity units. "Each
// time point" also corrects changes over time (focus, bleaching) but carries any change of the marker through the cycle into
// red and green; "track median" only corrects differences between cells. The reference is never
// taken as less than 10% of its dataset median, so a frame where it is lost does not blow up.
let refInfo = { on: false, why: '' };
function channelValues() {
  refInfo = { on: false, why: '' };
  for (const t of tracks) {
    t.val = {};
    for (const r of ROLES) { const c = S.ch[r.k]; if (c && t.ch[c]) t.val[r.k] = t.ch[c]; }
  }
  const k = S.refCh, c = S.ch[k];
  if (!k || !tracks.length) return;
  if (k === 'cyan' && (S.scheme === 'qucci' || S.preset === 'arl')) {
    refInfo.why = `The blue channel is ${S.preset === 'arl' ? 'the cilium' : 'p27K⁻'} with this reporter, not a constant marker, so it is not used as a reference.`; return;
  }
  const v = c ? tracks.flatMap(t => t.ch[c] || []).filter(Number.isFinite).map(x => x - S.bg) : [];
  if (!v.length) { refInfo.why = 'No column is set for the reference under Channels, so no reference is used.'; return; }
  const med = median(v);
  if (!(med > 0)) { refInfo.why = 'The background is above the typical reference intensity, so no reference is used.'; return; }
  refInfo.on = true;
  for (const t of tracks) {
    if (!t.ch[c]) continue;
    const ok = t.ch[c].filter(Number.isFinite), tm = ok.length ? median(ok) : med + S.bg;
    let f = t.ch[c].map(x => (Number.isFinite(x) ? x : tm) - S.bg);
    if (S.refBy === 'track') f.fill(tm - S.bg);   // otherwise each time point is divided by its own reference value
    f = f.map(x => med / Math.max(x, 0.1 * med));
    for (const q of ['red', 'green']) if (t.val[q] && q !== k) t.val[q] = t.val[q].map((x, i) => (x - S.bg) * f[i]);
  }
}
const normText = () => ({ track: 'scaled 0–1 per track', dataset: 'scaled 0–1 over the whole dataset', image: 'scaled 0–1 over each movie', none: 'raw' })[S.normBy] +
  (refInfo.on ? `, red and green ÷ ${ROLES.find(r => r.k === S.refCh).name.toLowerCase()} (${S.refBy === 'track' ? 'track median' : 'each time point'})` : '');
// frame-to-frame noise (SD) of one track, from each point's distance to the middle of its neighbours
function noiseSD(a) {
  const res = [];
  for (let i = 1; i < a.length - 1; i++) res.push(Math.abs(a[i] - (a[i - 1] + a[i + 1]) / 2));
  return median(res) * 1.4826 / Math.sqrt(1.5);
}
// Channels with no signal in the whole dataset (e.g. the unused Ch1 of a two-colour reporter, which holds only camera
// background): any 0–1 scale would stretch their noise into an apparent signal. A channel is empty if the smoothed values
// of all tracks together (1st–99th percentile) span under 5 × the noise; background alone spans about 2.5 ×, and the
// weakest real channel in the examples 11 ×. Empty channels are not drawn when normalised. Those the phase calls depend on
// are kept, with a warning
const EMPTY_SPAN = 5;
let emptyCh = {};
const callRole = k => k === 'red' || k === 'green' || pScaled(k);
const hiddenCh = k => S.norm && !!emptyCh[k] && !callRole(k);
function findEmpty() {
  emptyCh = {};
  const notes = [];
  for (const r of ROLES) {
    const c = S.ch[r.k];
    if (!c || !tracks.length) continue;
    const nm = `${r.name} (${chLabel(c)})`;
    if (!chansPresent.has(c)) { if (S.plot[r.k]) notes.push(`${nm}: this table has no such column.`); continue; }
    const T = tracks.filter(t => t.ch[c] && t.n >= 5 && t.ch[c].every(Number.isFinite));
    if (!T.length) continue;
    const v = T.flatMap(t => smooth(smooth(t.ch[c].slice()))).sort((a, b) => a - b);
    const span = v[Math.floor(0.99 * (v.length - 1))] - v[Math.floor(0.01 * (v.length - 1))];
    if (span > EMPTY_SPAN * median(T.map(t => noiseSD(t.ch[c])))) continue;
    emptyCh[r.k] = true;
    if (callRole(r.k)) notes.push(`${nm} does not change by more than its noise in this dataset, so phase calls that use it are not reliable.`);
    else if (S.plot[r.k] && S.norm) notes.push(`${nm} does not change by more than its noise in this dataset, so it is not drawn. Set Scale 0–1 to Off to see its raw values.`);
  }
  $('chNote').innerHTML = notes.map(esc).join('<br>');
  $('chNote').hidden = !notes.length;
}
function isFlat(a) {
  if (a.length < 5) return false;
  const sigma = noiseSD(a);
  const b = smooth(smooth(a.slice()));
  return Math.max(...b) - Math.min(...b) < 6 * sigma;
}
function dsScale(a, [lo, hi]) {
  for (let i = 0; i < a.length; i++) a[i] = Math.max(0, Math.min(1, (a[i] - lo) / (hi - lo)));
  return a;
}

function processTrack(tr) {
  const dtH = S.dt / 60;
  tr.tAbs = tr.frames.map(f => f * dtH);                    // h
  tr.tRel = tr.frames.map(f => (f - tr.frames[0]) * dtH);   // h from the first frame
  tr.dur = tr.n * dtH;                                      // frames × time step
  tr.xu = tr.px.map(v => v * S.cal); tr.yu = tr.py.map(v => v * S.cal);
  tr.prof = {}; tr.flat = {};
  const shared = {};   // channels on the shared scale: all of them if chosen, otherwise only the flat ones
  for (const r of ROLES) {
    const c = S.ch[r.k];
    if (!c || !tr.val[r.k]) continue;
    if (hiddenCh(r.k)) continue;
    const rg = rangeOf(tr, r.k);
    tr.flat[r.k] = !!rg && isFlat(tr.val[r.k]);
    shared[r.k] = !!rg && (sharedNorm() || tr.flat[r.k]);
    // Qucci p27K⁻ stays on the dataset scale (1 = G0 level), as for the G0 calls: normalising it per track would lift
    // every cycling cell's mid-G1 peak to 1
    if (S.norm && pScaled(r.k)) { tr.prof[r.k] = qucciQ(tr); continue; }
    const a = tr.val[r.k].slice();
    if (r.k === 'cilia') {   // scaled from 0 (no cilium) to the track's longest, or the shared scale's top; its curve is made by fitCilia
      smoothCilia(a, S.smoothP);
      const top = shared.cilia && sharedNorm() ? rg[1] : Math.max(...a.filter(Number.isFinite), 0);
      tr.prof.cilia = S.norm ? a.map(v => top > 0 ? Math.min(1, v / top) : 0) : a;
      continue;
    }
    for (let p = 0; p < S.smoothP; p++) smooth(a);
    if (S.norm) shared[r.k] ? dsScale(a, rg) : normalise(a);
    tr.prof[r.k] = a;
  }
  // phase calls, as fucci_call_plot.ijm: smooth + renormalise red and green repeatedly, then threshold
  tr.calls = null;
  const cr = S.ch.red, cg = S.ch.green;
  if (cr && cg && tr.ch[cr] && tr.ch[cg]) {
    const R = tr.val.red.slice(), G = tr.val.green.slice(), fR = shared.red, fG = shared.green;
    if (fR) dsScale(R, rangeOf(tr, 'red'));   // a channel on the shared scale is scaled once and only smoothed after that
    if (fG) dsScale(G, rangeOf(tr, 'green'));
    if (!S.smoothC) { if (!fR) normalise(R); if (!fG) normalise(G); }
    for (let p = 0; p < S.smoothC; p++) { smooth(R); smooth(G); if (!fR) normalise(R); if (!fG) normalise(G); }
    tr.q = qucciQ(tr);
    tr.calls = callFrames(R, G, tr.q);
  }
  tr.callsFitted = false;
  setOnset(tr);
  // Complete cycle (followed from one division to the next). Where the table follows lineages past the daughters
  // (the simulator), that means the track has a recorded mother and daughters. In a Fucci_Tools table, daughters are
  // tracked to their own mitosis, but the mitosis click can be a frame early or late and cytokinesis may not be
  // reached: a daughter counts as complete if Geminin is at its late-cycle peak in the last four frames.
  // A table from the lineage page says which cells are complete (Complete_Cycle), after its own checks: both divisions
  // pass the Fucci check, the cell is long enough and passes through G1. That verdict is used as it stands.
  if (Number.isFinite(tr.given)) tr.complete = tr.given === 1;
  else if (tr.deep) tr.complete = !!(tr.parent && tr.children.length);
  else {
    tr.complete = false;
    if (!tr.mother && cg && tr.ch[cg] && tr.n >= 6) {
      const g = smooth(tr.ch[cg].slice());
      let lo = Infinity, late = -Infinity, end = -Infinity;
      for (let i = 0; i < tr.n; i++) { lo = Math.min(lo, g[i]); if (i >= Math.floor(0.4 * tr.n)) late = Math.max(late, g[i]); if (i >= tr.n - 4) end = Math.max(end, g[i]); }
      tr.complete = late > lo && (end - lo) >= 0.8 * (late - lo);
    }
  }
  // speed (µm/h) between consecutive frames, assigned to the later frame; the first frame copies the second
  tr.speed = tr.xu.map((x, i) => i === 0 ? NaN :
    Math.hypot(x - tr.xu[i - 1], tr.yu[i] - tr.yu[i - 1]) / ((tr.frames[i] - tr.frames[i - 1]) * dtH));
  if (tr.n > 1) tr.speed[0] = tr.speed[1];
}

// red > θR and green > θG → yellow; red only → red; green only → green; neither → blue (on 0–1 traces)
// with Qucci, p27K⁻ above its threshold (on the dataset-wide 0–1 scale, see qucciQ) calls G0 whatever red and green show
const callFrames = (R, G, Q) => R.map((r, i) => Q && Q[i] > S.thrQ ? 'W' : r > S.thrR ? (G[i] > S.thrG ? 'Y' : 'R') : (G[i] > S.thrG ? 'G' : 'B'));
// Qucci G0 signal: p27K⁻ (the cyan channel), smoothed like the plotted traces (lightly: heavy smoothing smears G0 entry
// and exit) and scaled over the whole dataset rather than per track, so a cycling cell's mid-G1 p27 peak stays below
// G0. The top of the scale is the G0 level if one is given (raw intensity of a quiescent nucleus), otherwise the 99th
// percentile: that is only right if some cells are quiescent, or the mid-G1 peaks set the top and are called G0
let qRange = null;
const pScaled = k => k === 'cyan' && !!qRange;   // channel plotted on the Qucci dataset scale
function qucciRange() {
  qRange = null;
  const c = S.ch.cyan;
  if (S.scheme !== 'qucci' || !c) return;
  const v = tracks.flatMap(t => t.ch[c] || []).filter(Number.isFinite).sort((a, b) => a - b);
  if (v.length < 2) return;
  const lo = v[Math.floor(0.01 * (v.length - 1))], hi = v[Math.floor(0.99 * (v.length - 1))];
  const top = S.qTop > lo ? S.qTop : hi;
  if (top > lo) qRange = [lo, top, S.qTop > lo];
}
function qucciQ(tr) {
  const c = S.ch.cyan;
  if (!qRange || !tr.ch[c]) return null;
  const q = tr.ch[c].slice();
  for (let p = 0; p < S.smoothP; p++) smooth(q);
  return q.map(v => (v - qRange[0]) / (qRange[1] - qRange[0]));
}
// A daughter often starts green with Geminin left over from her mother: the cycle starts at the first red or blue
// frame (s0), and G1/S is the first yellow or green frame after that (on)
function setOnset(tr) {
  tr.s0 = -1; tr.on = -1;
  if (tr.calls) {
    tr.s0 = tr.calls.findIndex(c => c === 'R' || c === 'B' || c === 'W');
    if (tr.s0 >= 0) for (let i = tr.s0 + 1; i < tr.n; i++) if (tr.calls[i] === 'Y' || tr.calls[i] === 'G') { tr.on = i; break; }
  }
  tr.onFrac = tr.on > 0 && tr.n > 1 ? tr.on / (tr.n - 1) : NaN;
  // second landmark, the red fall: the first frame from G1/S on where red is below threshold (end of the yellow)
  tr.off = -1;
  if (tr.on > 0) for (let i = tr.on; i < tr.n; i++) if (tr.calls[i] === 'G' || tr.calls[i] === 'B') { tr.off = i; break; }
  tr.offFrac = tr.off > tr.on && tr.n > 1 ? tr.off / (tr.n - 1) : NaN;
}

function selectTracks() {
  sel = tracks.filter(t => (t.mother ? S.useM : S.useD) && t.n >= S.minLen && (!S.complete || t.complete));
}

// "Fit traces". Tracks are registered on two landmarks from their own phase calls: G1/S (green onset,
// the start of the yellow) and the red fall (its end). The template for each channel is the mean of the selected tracks
// after warping them piecewise-linearly so their landmarks sit at the mean landmark positions (averaging unaligned
// tracks would blur the transitions and lengthen the yellow). Each track is then fitted with the template warped back
// onto its own landmarks, scaled and offset by least squares.
let templates = {}, templateOn = NaN, templateOff = NaN;
// A track's fitted curve is used only if it explains at least this share of the track's variance (R²); otherwise the track
// keeps its smoothed trace and the phase calls made from it. The template has a fixed shape, stretched only between the two
// landmarks, so a cell whose cycle differs from the average is poorly described by it. At 0.6 every cell in the simulated
// and hand-tracked examples is still fitted (their medians are 0.9 or more); in automatically tracked data the poorly
// described cells keep their own data. Was 0.25 until Dec 2026; phase lengths moved by under 0.3 h on test data.
const FIT_MIN_R2 = 0.6;
// piecewise-linear map through the knots (xs[i] → ys[i]), both increasing from 0 to 1
function pwl(v, xs, ys) {
  for (let i = 1; i < xs.length; i++) if (v <= xs[i] || i === xs.length - 1) {
    const d = xs[i] - xs[i - 1];
    return d > 0 ? ys[i - 1] + (v - xs[i - 1]) / d * (ys[i] - ys[i - 1]) : ys[i];
  }
  return v;
}
// knots for one track: its landmark fractions → the template's
function knots(t) {
  const a = t.onFrac, b = t.offFrac, A = templateOn, B = templateOff;
  if (!(a > 0 && a < 1 && A > 0 && A < 1)) return [[0, 1], [0, 1]];
  if (b > a && b < 1 && B > A && B < 1) return [[0, a, b, 1], [0, A, B, 1]];
  return [[0, a, 1], [0, A, 1]];
}
// Cilia length curve, one per cell: a smooth curve (penalised least squares on its curvature) through the measured lengths,
// from 0 at the frame before the cilium appears straight to its first level, the mean of the first CIL_FIRST measured lengths
// (one reading is too noisy; smoothing across that step would invent a slow start), and stopping at its last measured frame, so its loss is not drawn as a slope to 0. Features shorter than about CIL_PERIOD are treated as noise, and single outlying measurements
// count for little. Gaps of up to 2 frames are taken as missed detections and bridged; after a longer gap a new curve starts.
// Stretches of fewer than 5 measurements get no curve
const CIL_PERIOD = 8;   // h
const CIL_FIRST = 3;    // frames
// plateau length: the mean of the longest half of a curve, so growth at the start or shortening at the end does not lower
// it, and it is steadier than the peak. Normalised cilia curves are scaled to it (1 = plateau), so they can pass 1 a little
const plateau = a => { const v = a.filter(x => x > 0).sort((x, y) => y - x); return v.length ? mean(v.slice(0, Math.ceil(v.length / 2))) : NaN; };
function ciliaRuns(a) {
  const runs = [];
  a.forEach((v, i) => { if (!(v > 0)) return; const r = runs[runs.length - 1]; if (r && i - r[1] <= 3) r[1] = i; else runs.push([i, i]); });
  return runs;
}
// minimise Σ w (y − z)² + λ Σ (second difference of z)²: a five-diagonal system, solved by LDLᵀ
function whittaker(y, w, lam) {
  const n = y.length, d = w.slice(), e = new Array(n).fill(0), f = new Array(n).fill(0), z = y.map((v, i) => w[i] * v);
  for (let i = 0; i + 2 < n; i++) { d[i] += lam; d[i + 1] += 4 * lam; d[i + 2] += lam; e[i] -= 2 * lam; e[i + 1] -= 2 * lam; f[i] += lam; }
  for (let i = 0; i < n; i++) {
    const e0 = e[i], f0 = f[i];
    e[i] = e0 / d[i]; f[i] = f0 / d[i];
    if (i + 1 < n) { d[i + 1] -= e[i] * e0; e[i + 1] -= e[i] * f0; z[i + 1] -= e[i] * z[i]; }
    if (i + 2 < n) { d[i + 2] -= f[i] * f0; z[i + 2] -= f[i] * z[i]; }
  }
  for (let i = n - 1; i >= 0; i--) z[i] = z[i] / d[i] - (i + 1 < n ? e[i] * z[i + 1] : 0) - (i + 2 < n ? f[i] * z[i + 2] : 0);
  return z;
}
function fitCilia(t) {
  const raw = t.val.cilia;
  t.cilRun = null;
  if (!raw) return;
  const curve = new Array(t.n).fill(NaN), w0 = 2 * Math.PI * (S.dt / 60) / CIL_PERIOD, lam = 1 / (2 - 2 * Math.cos(Math.min(Math.PI, w0))) ** 2;
  for (const [i0, i1] of ciliaRuns(raw)) {
    const idx = []; for (let i = i0; i <= i1; i++) if (raw[i] > 0) idx.push(i - i0);
    if (idx.length < 5) continue;
    const y = raw.slice(i0, i1 + 1).map(v => v > 0 ? v : 0), base = y.map(v => v > 0 ? 1 : 0);
    y[0] = mean(idx.slice(0, CIL_FIRST).map(i => y[i])); base[0] = 1e6;   // held at the first level
    let w = base, z;
    for (let k = 0; k < 4; k++) {   // bisquare reweighting against outliers
      z = whittaker(y, w, lam);
      const res = y.map((v, i) => v - z[i]), sc = 6 * median(idx.map(i => Math.abs(res[i]))) || 1;
      w = base.map((b, i) => b > 1 ? b : b * Math.max(1e-3, 1 - Math.min(1, (res[i] / sc) ** 2)) ** 2);
    }
    z.forEach((v, i) => { curve[i0 + i] = Math.max(0, v); });
    if (i0 > 0) curve[i0 - 1] = 0;
    if (!t.cilRun || i1 - i0 > t.cilRun[1] - t.cilRun[0]) t.cilRun = [i0, i1];
  }
  if (!t.cilRun) return;
  const rg = rangeOf(t, 'cilia'), top = !S.norm ? 1 : sharedNorm() && rg ? rg[1] : plateau(curve);
  t.fit = t.fit || {}; t.fitPts = t.fitPts || {};
  t.fit.cilia = curve.map(v => v / top); t.fitPts.cilia = raw.map(v => v > 0 ? v / top : NaN);
}
// Markers that are not part of the Fucci cycle (blue histone, far-red) have no mean-cycle shape to be fitted to. They are smoothed,
// not fitted: the same smoothing (penalised least squares on the curvature) at every frame of every track, complete or not, which
// halves features MARK_PERIOD long and removes shorter ones. 1 h because the histone peak at division is about 20 min wide at half height in the full
// chick data (10 min frames): on unsmoothed data 1 h keeps about 93% of its height there (median) and cuts
// the frame-to-frame jitter to about 30%; 3 h would keep about 70%
const OWN_CURVE = ['cyan', 'fred'], MARK_PERIOD = 1;   // h
function smoothMarkers(t) {
  for (const k of OWN_CURVE) {
    const y = t.prof[k];
    if (!y || t.n < 5 || pScaled(k) || hiddenCh(k) || !y.every(Number.isFinite)) continue;
    const lam = 1 / (2 - 2 * Math.cos(Math.min(Math.PI, 2 * Math.PI * (S.dt / 60) / MARK_PERIOD))) ** 2;
    let f = whittaker(y, y.map(() => 1), lam), pts = y;
    if (S.norm && !sharedNorm() && !t.flat[k]) {   // as for the fitted channels: the curve spans 0–1, and the points get the same rescaling; a flat channel is not stretched
      const lo = Math.min(...f), d = Math.max(...f) - lo;
      if (d > 0) { f = f.map(v => (v - lo) / d); pts = y.map(v => (v - lo) / d); }
    }
    t.fit = t.fit || {}; t.fitPts = t.fitPts || {};
    t.fit[k] = f; t.fitPts[k] = pts;
  }
}
// where the phase calls of these tracks come from, in words
function callSource(list) {
  if (S.smoothMode !== 'fit') return `called from smoothed data (${S.smoothC} passes)`;
  const c = list.filter(t => t.calls), own = c.filter(t => !t.callsFitted).length;
  return !own ? 'called from the fitted curves' : own === c.length ? `called from smoothed data (${S.smoothC} passes)`
    : `called from the fitted curves in ${c.length - own} tracks, and from their own smoothed data in ${own} not fitted (incomplete, or red or green R² < ${FIT_MIN_R2})`;
}
function computeFits() {
  templates = {}; templateOn = NaN; templateOff = NaN;
  for (const t of tracks) { t.fit = null; t.fitPts = null; t.unfit = null; t.cilRun = null; }
  if (S.smoothMode !== 'fit' || !sel.length) return;
  // the mean cycle is made of whole cycles: tracks that start or end part-way through one (founders, cells still cycling
  // when the movie ends) would smear it, and cannot be registered on it, so where there are complete cycles only they
  // are fitted; the rest keep their smoothed traces and the calls made from them
  const comp = sel.filter(t => t.complete && t.n >= 2), NP = 100, use = comp.length ? comp : sel.filter(t => t.n >= 2);
  const ons = use.map(t => t.onFrac).filter(Number.isFinite), offs = use.filter(t => Number.isFinite(t.onFrac)).map(t => t.offFrac).filter(Number.isFinite);
  templateOn = ons.length ? mean(ons) : NaN;
  templateOff = offs.length ? mean(offs) : NaN;
  const at = (T, p) => { const x = Math.max(0, Math.min(1, p)) * (T.length - 1), j = Math.min(T.length - 2, Math.floor(x)), f = x - j; return T[j] * (1 - f) + T[j + 1] * f; };
  for (const r of ROLES) {
    if (OWN_CURVE.includes(r.k)) continue;   // see smoothMarkers
    if (r.k === 'cilia') continue;   // a cilium comes and goes in steps, at a different time in each cell: a mean curve would turn them into slopes
    const arr = use.filter(t => t.prof[r.k] && !t.flat[r.k]).map(t => {   // flat tracks have no cycle to contribute
      const [xs, ys] = knots(t);   // sample the track at the inverse warp of each template position
      return Array.from({ length: NP }, (_, i) => at(t.prof[r.k], pwl(i / (NP - 1), ys, xs)));
    });
    if (arr.length) templates[r.k] = normalise(arr[0].map((_, i) => mean(arr.map(a => a[i]))));
  }
  for (const t of tracks) {
    if (t.n < 3 || (comp.length && !t.complete)) continue;
    const [xs, ys] = knots(t);
    const ps = t.frames.map((_, i) => pwl(i / (t.n - 1), xs, ys));
    t.fit = {}; t.fitPts = {};
    for (const k in templates) {
      const y = t.prof[k];
      if (!y || pScaled(k) || t.flat[k]) continue;   // Qucci p27K⁻ is not fitted (the mean mixes G0 and cycling cells), nor a flat channel
      const x = ps.map(p => at(templates[k], p)), lf = linfit(x, y);
      // the template must describe the track: an inverted or poor fit (R² < FIT_MIN_R2) is shown unfitted
      if (!(lf.slope > 0) || !(lf.r2 >= FIT_MIN_R2)) { (t.unfit = t.unfit || []).push(k); continue; }
      let f = x.map(v => lf.icpt + lf.slope * v), pts = y;
      if (S.norm && !sharedNorm()) {   // normalise after fitting: the fitted curve spans 0–1, and the points get the same rescaling
        const lo = Math.min(...f), d = Math.max(...f) - lo;
        if (d > 0) { f = f.map(v => (v - lo) / d); pts = y.map(v => (v - lo) / d); }
      }
      t.fit[k] = f; t.fitPts = t.fitPts || {}; t.fitPts[k] = pts;
    }
    // with fitted traces, the phase calls (and so G1/S and the phase lengths) come from the fitted red and green
    // curves; the warp above used the onset from the smoothed-data calls
    if (t.fit.red && t.fit.green) {
      const own = a => sharedNorm() ? a : normalise(a.slice());   // on a shared scale the levels are kept
      t.calls = callFrames(own(t.fit.red), own(t.fit.green), t.q);
      t.callsFitted = true;
      setOnset(t);
    }
  }
}

function update() {
  readSettings();
  $('qCtl').hidden = S.scheme !== 'qucci';
  qucciRange();
  findEmpty();
  channelValues();
  datasetRanges();
  $('refCtl').hidden = !S.refCh;
  $('refNote').textContent = refInfo.why;
  $('refNote').hidden = !refInfo.why;
  for (const t of tracks) processTrack(t);
  selectTracks();
  computeFits();
  if (S.smoothMode === 'fit') tracks.forEach(smoothMarkers);
  if (S.smoothMode === 'fit' && !hiddenCh('cilia')) tracks.forEach(fitCilia);
  const imgs = new Set(tracks.map(t => t.image));
  const nM = tracks.filter(t => t.mother).length, nComp = tracks.filter(t => t.complete).length;
  $('dataSummary').innerHTML = tracks.length
    ? `<b>${tracks.length}</b> tracks (${nM} mother${nM === 1 ? '' : 's'}, ${tracks.length - nM} daughters) · <b>${nComp}</b> complete cycles · ${imgs.size} movie${imgs.size > 1 ? 's' : ''}`
    : 'No data loaded.';
  if (dupNotes.length) $('dataSummary').innerHTML += `<div style="color:#ffb35c">Repeated frame dropped in ${dupNotes.slice(0, 6).map(esc).join(', ')}${dupNotes.length > 6 ? ` and ${dupNotes.length - 6} more` : ''}.</div>`;
  if (exampleNote) $('dataSummary').innerHTML += `<div>${exampleNote}</div>`;
  $('selSummary').textContent = tracks.length ? `${sel.length} tracks selected` : '';
  if (page * PAGE >= sel.length) page = 0;
  for (const v of ['traces', 'interp', 'phases', 'motion', 'division', 'lineage', 'sim']) dirty.add(v);
  render();
  viewerUpdate();
}

$('mdfBtn').addEventListener('click', () => exportCalls('mdf'));
function render() {
  $('mdfBtn').disabled = !tracks.length;
  $('viewerBtn').disabled = !tracks.length || simulated();
  if (!dirty.has(activeView)) return;
  dirty.delete(activeView);
  const el = $('v-' + activeView);
  if (!tracks.length) { el.innerHTML = `<div class="panel empty">Load a results table, or try one of the examples.</div>`; return; }
  ({ traces: viewTraces, interp: viewInterp, phases: viewPhases, motion: viewMotion, division: viewDivision, lineage: viewLineage, sim: viewSim })[activeView](el);
}

/* ---------------- statistics ---------------- */
const mean = a => a.reduce((s, v) => s + v, 0) / a.length;
function sd(a) { if (a.length < 2) return NaN; const m = mean(a); return Math.sqrt(a.reduce((s, v) => s + (v - m) ** 2, 0) / (a.length - 1)); }
function median(a) { const b = [...a].sort((x, y) => x - y), n = b.length; return n % 2 ? b[(n - 1) / 2] : (b[n / 2 - 1] + b[n / 2]) / 2; }
function quantile(a, p) { const b = [...a].sort((x, y) => x - y), h = p * (b.length - 1), i = Math.floor(h); return b[i] + (h - i) * ((b[i + 1] ?? b[i]) - b[i]); }
function linfit(x, y) {
  const n = x.length, mx = mean(x), my = mean(y);
  let sxx = 0, sxy = 0, syy = 0;
  for (let i = 0; i < n; i++) { sxx += (x[i] - mx) ** 2; sxy += (x[i] - mx) * (y[i] - my); syy += (y[i] - my) ** 2; }
  const slope = sxy / sxx, icpt = my - slope * mx;
  return { slope, icpt, r2: syy > 0 ? (sxy * sxy) / (sxx * syy) : 1 };
}
function pearson(x, y) {
  if (x.length < 3) return NaN;
  const mx = mean(x), my = mean(y);
  let a = 0, b = 0, c = 0;
  for (let i = 0; i < x.length; i++) { a += (x[i] - mx) * (y[i] - my); b += (x[i] - mx) ** 2; c += (y[i] - my) ** 2; }
  return a / Math.sqrt(b * c);
}
const fx = (v, d = 2) => Number.isFinite(v) ? v.toFixed(d) : '–';
const fsig = (v, s = 4) => !Number.isFinite(v) ? '–' : Math.abs(v) >= 1e5 || (Math.abs(v) < 1e-3 && v !== 0) ? v.toExponential(s - 1) : (+v.toPrecision(s)).toString();

/* ---------------- SVG plotting ---------------- */
let plotId = 0;
function niceTicks(lo, hi, n = 5) {
  const span = hi - lo || 1, raw = span / n, mag = 10 ** Math.floor(Math.log10(raw)), r = raw / mag;
  const step = (r < 1.5 ? 1 : r < 3 ? 2 : r < 7 ? 5 : 10) * mag, out = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) out.push(+v.toPrecision(12));
  return out;
}
function logTicks(lo, hi) {
  const out = [];
  for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e++)
    for (const m of [1, 2, 5]) { const v = m * 10 ** e; if (v >= lo * 0.999 && v <= hi * 1.001) out.push(v); }
  return out;
}
const tickLabel = v => { const a = Math.abs(v); return a === 0 ? '0' : a >= 1e5 || a < 1e-3 ? v.toExponential(0) : String(+v.toPrecision(4)); };

// o: { w, h, m:{l,r,t,b}, x:{min,max,log,label,ticks,tickFmt}, y:{...}, layers:[...], small, id }
function svgPlot(o) {
  const w = o.w || 420, h = o.h || 240, small = !!o.small;
  const m = Object.assign(small ? { l: 26, r: 6, t: 6, b: 16 } : { l: 52, r: 12, t: 10, b: 40 }, o.m || {});
  const X = o.x, Y = o.y, pw = w - m.l - m.r, ph = h - m.t - m.b;
  const tf = (ax, v) => ax.log ? Math.log10(v) : v;
  const sx = v => m.l + (tf(X, v) - tf(X, X.min)) / (tf(X, X.max) - tf(X, X.min)) * pw;
  const sy = v => m.t + ph - (tf(Y, v) - tf(Y, Y.min)) / (tf(Y, Y.max) - tf(Y, Y.min)) * ph;
  const id = o.id || 'p' + (++plotId), clip = id + 'c', fs = small ? 8 : 11;
  const P = [];
  P.push(`<svg class="plot" id="${id}" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" font-family="Roboto, Helvetica, Arial, sans-serif" font-size="${fs}">`);
  P.push(`<rect width="${w}" height="${h}" fill="${col('bg')}"/>`);
  P.push(`<defs><clipPath id="${clip}"><rect x="${m.l}" y="${m.t}" width="${pw}" height="${ph}"/></clipPath></defs>`);
  const xt = X.ticks || (X.log ? logTicks(X.min, X.max) : niceTicks(X.min, X.max, small ? 4 : 6));
  const yt = Y.ticks || (Y.log ? logTicks(Y.min, Y.max) : niceTicks(Y.min, Y.max, small ? 3 : 5));
  const xf = X.tickFmt || tickLabel, yf = Y.tickFmt || tickLabel;
  for (const v of xt) { const p = sx(v); if (p < m.l - 0.5 || p > m.l + pw + 0.5) continue;
    P.push(`<line x1="${p}" x2="${p}" y1="${m.t}" y2="${m.t + ph}" stroke="${col('grid')}"/>`);
    P.push(`<text x="${p}" y="${m.t + ph + (small ? 9 : 14)}" text-anchor="middle" fill="${col('sub')}">${String(xf(v)).split('\n').map((q, i) => i ? `<tspan x="${p}" dy="1.25em">${esc(q)}</tspan>` : esc(q)).join('')}</text>`); }
  for (const v of yt) { const p = sy(v); if (p < m.t - 0.5 || p > m.t + ph + 0.5) continue;
    P.push(`<line x1="${m.l}" x2="${m.l + pw}" y1="${p}" y2="${p}" stroke="${col('grid')}"/>`);
    P.push(`<text x="${m.l - 4}" y="${p + fs * 0.35}" text-anchor="end" fill="${col('sub')}">${esc(yf(v))}</text>`); }
  P.push(`<g clip-path="url(#${clip})">`);
  for (const L of o.layers || []) {
    const c = L.c || col('fg');
    if (L.band) {
      const up = [], dn = [];
      L.x.forEach((x, i) => { if (Number.isFinite(L.lo[i]) && Number.isFinite(L.hi[i])) { up.push(`${sx(x)},${sy(L.hi[i])}`); dn.push(`${sx(x)},${sy(L.lo[i])}`); } });
      if (up.length) P.push(`<polygon points="${up.join(' ')} ${dn.reverse().join(' ')}" fill="${c}" fill-opacity="${L.op ?? 0.22}" stroke="none"/>`);
    } else if (L.line) {
      let d = '', pen = false;
      L.x.forEach((x, i) => {
        const y = L.y[i];
        if (!Number.isFinite(y) || !Number.isFinite(x) || (Y.log && y <= 0) || (X.log && x <= 0)) { pen = false; return; }
        d += `${pen ? 'L' : 'M'}${sx(x).toFixed(2)},${sy(y).toFixed(2)}`; pen = true;
      });
      if (d) P.push(`<path d="${d}" fill="none" stroke="${c}" stroke-width="${L.w ?? 1.5}" ${L.dash ? `stroke-dasharray="${L.dash}"` : ''} stroke-opacity="${L.op ?? 1}" stroke-linejoin="round"/>`);
    } else if (L.pts) {
      const r = L.r ?? 2;
      L.x.forEach((x, i) => {
        const y = L.y[i];
        if (!Number.isFinite(y) || (Y.log && y <= 0) || (X.log && x <= 0)) return;
        P.push(L.open ? `<circle cx="${sx(x).toFixed(2)}" cy="${sy(y).toFixed(2)}" r="${r}" fill="none" stroke="${L.cs ? L.cs[i] : c}" stroke-width="0.8"/>`
          : `<circle cx="${sx(x).toFixed(2)}" cy="${sy(y).toFixed(2)}" r="${r}" fill="${L.cs ? L.cs[i] : c}" fill-opacity="${L.op ?? 1}"/>`);
      });
    } else if (L.boxes) {   // box and whiskers: [x, half-width, whisker low, Q1, median, Q3, whisker high, fill colour]; the lines are grey
      for (const [x, hw, a, q1, md, q3, b, bc] of L.boxes) {
        const l = (x0, y0, x1, y1, sw) => `<line x1="${sx(x0).toFixed(2)}" y1="${sy(y0).toFixed(2)}" x2="${sx(x1).toFixed(2)}" y2="${sy(y1).toFixed(2)}" stroke="${col('grey')}" stroke-width="${sw}"/>`;
        P.push(`<rect x="${sx(x - hw).toFixed(2)}" y="${sy(q3).toFixed(2)}" width="${(sx(x + hw) - sx(x - hw)).toFixed(2)}" height="${Math.max(0.5, sy(q1) - sy(q3)).toFixed(2)}" fill="${bc}" fill-opacity="0.22" stroke="${col('grey')}" stroke-width="1.3"/>`,
          l(x, q3, x, b, 1.3), l(x, q1, x, a, 1.3), l(x - hw / 2, b, x + hw / 2, b, 1.3), l(x - hw / 2, a, x + hw / 2, a, 1.3), l(x - hw, md, x + hw, md, 3));
      }
    } else if (L.rects) {
      for (const [x0, x1, y0, y1, rc] of L.rects) {
        const a = sx(x0), b = sx(x1), ya = sy(y0), yb = sy(y1), top = Math.min(ya, yb);
        P.push(`<rect x="${a.toFixed(2)}" y="${top.toFixed(2)}" width="${Math.max(0.3, b - a).toFixed(2)}" height="${Math.max(0.3, Math.abs(ya - yb)).toFixed(2)}" fill="${rc}"/>`);
      }
    } else if (L.segs) {
      for (const [x0, y0, x1, y1, sc] of L.segs)
        P.push(`<line x1="${sx(x0).toFixed(2)}" y1="${sy(y0).toFixed(2)}" x2="${sx(x1).toFixed(2)}" y2="${sy(y1).toFixed(2)}" stroke="${sc || c}" stroke-width="${L.w ?? 1}" stroke-opacity="${L.op ?? 1}"${L.dash ? ` stroke-dasharray="${L.dash}"` : ''}/>`);
    } else if (L.text) {
      for (const [x, y, s, anchor, tc] of L.text)
        P.push(`<text x="${sx(x).toFixed(2)}" y="${sy(y).toFixed(2)}" text-anchor="${anchor || 'start'}" fill="${tc || c}" font-size="${L.fs || fs}">${esc(s)}</text>`);
    }
  }
  P.push('</g>');
  P.push(`<rect x="${m.l}" y="${m.t}" width="${pw}" height="${ph}" fill="none" stroke="${col('axis')}"/>`);
  if (X.label) P.push(`<text x="${m.l + pw / 2}" y="${h - (small ? 2 : 6)}" text-anchor="middle" fill="${col('fg')}">${esc(X.label)}</text>`);
  if (Y.label) P.push(`<text transform="translate(${small ? 8 : 13},${m.t + ph / 2}) rotate(-90)" text-anchor="middle" fill="${col('fg')}">${esc(Y.label)}</text>`);
  if (o.legend) {
    let lx = m.l + 8;
    for (const [c, s] of o.legend) {
      P.push(`<rect x="${lx}" y="${m.t + 6}" width="10" height="3" fill="${c}"/><text x="${lx + 14}" y="${m.t + 10}" fill="${col('fg')}">${esc(s)}</text>`);
      lx += 22 + s.length * fs * 0.55;
    }
  }
  if (o.note) P.push(`<text x="${m.l + pw - 6}" y="${m.t + 14}" text-anchor="end" fill="${col('fg')}">${o.note.split('\n').map((s, i) => `<tspan x="${m.l + pw - 6}" dy="${i ? 1.25 : 0}em">${esc(s)}</tspan>`).join('')}</text>`);
  P.push('</svg>');
  return P.join('');
}

/* ---------------- downloads ---------------- */
function download(name, data, type) {
  const url = URL.createObjectURL(data instanceof Blob ? data : new Blob([data], { type }));
  const a = document.createElement('a');
  a.href = url; a.download = name; document.body.appendChild(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 2000);
}
function svgText(id) { return '<?xml version="1.0" encoding="UTF-8"?>\n' + document.getElementById(id).outerHTML.replace(' class="plot"', ''); }
function savePNG(id, name) {
  const el = document.getElementById(id), vb = el.viewBox.baseVal, k = 3;
  const img = new Image();
  img.onload = () => {
    const c = document.createElement('canvas'); c.width = vb.width * k; c.height = vb.height * k;
    c.getContext('2d').drawImage(img, 0, 0, c.width, c.height);
    c.toBlob(b => download(name, b));
  };
  img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(svgText(id));
}
function toCSV(header, rows) {
  const q = v => { const s = typeof v === 'number' ? (Number.isFinite(v) ? String(+v.toPrecision(8)) : 'NaN') : String(v ?? ''); return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s; };
  return [header.map(q).join(','), ...rows.map(r => r.map(q).join(','))].join('\n') + '\n';
}
const figTools = (id, name) => `<button type="button" class="mini" data-svg="${id}" data-name="${name}">SVG</button><button type="button" class="mini" data-png="${id}" data-name="${name}">PNG</button>`;
const csvTool = (key, label = 'CSV') => `<button type="button" class="mini" data-csv="${key}">${label}</button>`;
function card(title, sub, tools, inner, cls = '') {
  return `<div class="panel card ${cls}"><h3>${title}${sub ? ` <span class="sub">${sub}</span>` : ''}<span class="tools">${tools || ''}</span></h3>${inner}</div>`;
}
document.addEventListener('click', e => {
  const b = e.target.closest('button');
  if (!b) return;
  if (b.dataset.svg) download(b.dataset.name + '.svg', svgText(b.dataset.svg), 'image/svg+xml');
  else if (b.dataset.png) savePNG(b.dataset.png, b.dataset.name + '.png');
  else if (b.dataset.csv && CSV[b.dataset.csv]) download(CSV[b.dataset.csv].name, CSV[b.dataset.csv].text, 'text/csv');
  else if (b.dataset.export) exportCalls(b.dataset.export);
});

/* ---------------- phase calls for ImageJ ---------------- */
// MTrackJ data file of the phase calls, to overlay on the movie (Plugins › Tracking › MTrackJ › Load). As the
// "Parse to mdf2" tool in Fucci_Tools, but MTrackJ colours whole tracks, not points, so each run of frames with one
// call becomes its own MTrackJ track, coloured like the plots. The numbers tie the runs back to the cells:
//   cluster = the family (lineage), numbered as in the table (track 3, 3a, 3b … → cluster 3);
//   track   = the cell's place in the family, then the run number in its last digit(s). The family founder is
//             cell 1 and the daughters of cell k are 2k (a) and 2k+1 (b), so 3 → 1, 3a → 2, 3b → 3, 3aa → 4 …
//   e.g. cluster 3, track 32 is 3b's second run (MTrackJ numbers tracks within each cluster and keeps the file's
//   numbers on Load). Tracks whose names are not number + a/b letters get a cluster each. The calls CSV lists the
//   cluster and track of every point. Written in the MTrackJ 1.5.1 format, with the display line MTrackJ itself
//   saves. Coordinates are the table's own (pixels); frames must start at 1.
const MDF_HEAD = ['MTrackJ 1.5.1 Data File', 'Displaying true true true 1 2 0 0 100 10 0 0 0 2 1 12 0 true false false false'];
function callRuns() {
  const ph = PHASES[S.scheme], keys = [...ph.map(p => p[0]), '-'];
  const out = new Map();   // image → { off, fams: Map(cluster → runs), dig }
  for (const t of tracks) {
    if (!out.has(t.image)) out.set(t.image, { list: [] });
    out.get(t.image).list.push(t);
  }
  for (const [, g] of out) {
    const f0 = Math.min(...g.list.map(t => t.frames[0]));
    g.off = f0 < 1 ? 1 - f0 : 0;   // TrackMate frames start at 0
    const all = [], used = new Set();
    let extra = 0, maxRun = 1;
    for (const t of g.list) {
      const m = /^(\d+)([ab]*)$/.exec(String(t.name).trim());
      if (m) used.add(+m[1]);
      const c = i => t.calls ? t.calls[i] : '-';
      const runs = [];
      for (let i = 0; i < t.n;) {
        let j = i;
        while (j + 1 < t.n && c(j + 1) === c(i)) j++;
        runs.push({ t, i, j, c: c(i), m });
        i = j + 1;
      }
      runs.forEach((r, k) => { r.seg = k + 1; all.push(r); });
      maxRun = Math.max(maxRun, runs.length);
    }
    const top = Math.max(0, ...used);
    g.dig = String(maxRun).length;
    g.fams = new Map();
    const cellOf = new Map();
    for (const r of all) {
      let fam, cell;
      if (r.m) { fam = +r.m[1]; cell = [...r.m[2]].reduce((k, l) => 2 * k + (l === 'b' ? 1 : 0), 1); }
      else { if (!cellOf.has(r.t)) cellOf.set(r.t, top + ++extra); fam = cellOf.get(r.t); cell = 1; }
      r.cluster = fam; r.id = cell * 10 ** g.dig + r.seg;
      if (!g.fams.has(fam)) g.fams.set(fam, []);
      g.fams.get(fam).push(r);
    }
    for (const rs of g.fams.values()) rs.sort((p, q) => p.id - q.id);
  }
  return { ph, keys, out };
}
// every tracked point with its phase call
function callsCSV() {
  const { ph, out } = callRuns(), nm = Object.fromEntries([...ph, ['-', 'not called']]), rows = [];
  for (const [img, g] of out) for (const rs of g.fams.values()) for (const r of rs) for (let i = r.i; i <= r.j; i++)
    rows.push([img, r.t.name, r.t.mother, r.t.frames[i], r.t.px[i], r.t.py[i], r.c, nm[r.c], r.cluster, r.id]);
  rows.sort((a, b) => a[0] < b[0] ? -1 : a[0] > b[0] ? 1 : a[8] - b[8] || a[9] - b[9] || a[3] - b[3]);
  return toCSV(['Image_ID', 'Track', 'Mother?', 'Frame', 'X', 'Y', 'Call', 'Phase', 'MTrackJ_Cluster', 'MTrackJ_Track'], rows);
}
function exportCalls(kind) {
  if (kind === 'calls') { download('Phase_calls_per_frame.csv', callsCSV(), 'text/csv'); return; }
  const { out } = callRuns(), hex = c => (c === '-' ? '#ffffff' : PAL.dark[CALL_COL[c]]).slice(1).toUpperCase();
  for (const [img, g] of out) {
    const L = [...MDF_HEAD, 'Assembly 1 FFFFFF'];
    for (const [fam, rs] of [...g.fams].sort((a, b) => a[0] - b[0])) {
      L.push(`Cluster ${fam} FFFFFF`);
      for (const r of rs) {
        L.push(`Track ${r.id} ${hex(r.c)} true`);
        for (let i = r.i, p = 1; i <= r.j; i++, p++)
          L.push(`Point ${p} ${(+r.t.px[i]).toFixed(1)} ${(+r.t.py[i]).toFixed(1)} 1.0 ${(r.t.frames[i] + g.off).toFixed(1)} 1.0`);
      }
    }
    L.push('End of MTrackJ Data File');
    download((img || 'Fucci') + '_phase_calls.mdf', L.join('\n') + '\n', 'text/plain');
  }
}

/* ---------------- the track viewer ----------------
   Sends the tracks, as loaded (not smoothed or normalised), and their phase calls to the track viewer page, which shows each cell
   in its movie. The viewer opens in its own tab and is reused, so its movie stays loaded; when a setting changes here, the
   new calls follow by themselves. The data go straight from tab to tab: nothing is uploaded, and nothing comes back. */
const VIEWER_URL = location.protocol === 'file:' ? new URL('../mortlab-fucci-viewer/index.html', location.href).href : 'https://richiemort79.github.io/mortlab-fucci-viewer/';
const viewer = { win: null, data: null, n: 0, cell: null, wait: 0, live: false, timer: 0 };
const viewerPost = m => viewer.win.postMessage(m, VIEWER_URL.startsWith('file:') ? '*' : new URL(VIEWER_URL).origin);   // a page on disk has no origin to name
const simulated = () => tracks.every(t => /^FucciSim_/i.test(t.image));
function rawTable() {
  const chans = [...new Set(tracks.flatMap(t => Object.keys(t.ch).map(Number)))].sort((a, b) => a - b);
  return toCSV(['Image_ID', 'Track', 'Mother?', 'Frame', 'X', 'Y', ...chans.map(c => c === LEN ? 'Length' : `Ch${c}_Mean`)],
    tracks.flatMap(t => t.frames.map((f, i) => [t.image, t.name, t.mother, f, t.px[i], t.py[i], ...chans.map(c => t.ch[c] ? t.ch[c][i] : NaN)])));
}
const viewerSettings = () => ({ calls: tracks.some(t => t.calls) ? callsCSV() : '', dt: S.dt, cal: S.cal, ch: S.ch, preset: S.preset });
function viewerSend() {
  Object.assign(viewer, { data: tracks, n: tracks.length });
  viewerPost({ type: 'fucci-tracks', csv: rawTable(), cell: viewer.cell, ...viewerSettings() });
}
function openViewer(t) {
  const w = window.open('', 'fucci-viewer');   // the viewer already open, or a new empty tab
  if (!w) { alert('The browser blocked the new tab. Allow pop-ups for this page.'); return; }
  viewer.win = w; viewer.cell = t ? { image: t.image, name: t.name } : null; viewer.live = false;
  let blank = false;
  try { blank = w.location.href === 'about:blank'; } catch (e) { /* another origin, so a page is there already */ }
  clearTimeout(viewer.wait);
  if (blank) w.location.href = VIEWER_URL;   // it asks for the tracks once it has loaded
  else { viewerSend(); w.focus(); viewer.wait = setTimeout(() => { if (!viewer.live) w.location.href = VIEWER_URL; }, 4000); }   // no answer: not the viewer any more
}
window.addEventListener('message', e => {
  if (!viewer.win || e.source !== viewer.win || !e.data) return;
  if (e.data.type === 'fucci-viewer-ready' && tracks.length) viewerSend();
  else if (e.data.type === 'fucci-viewer-got') { viewer.live = true; clearTimeout(viewer.wait); }
});
// new calls for the tracks the viewer already has
function viewerUpdate() {
  clearTimeout(viewer.timer);
  if (!viewer.live || viewer.win.closed || viewer.data !== tracks || viewer.n !== tracks.length) return;
  viewer.timer = setTimeout(() => viewerPost({ type: 'fucci-calls', ...viewerSettings() }), 250);
}
$('viewerBtn').addEventListener('click', () => openViewer());

const shortImg = s => s.length > 28 ? '…' + s.slice(-27) : s;
const roleCols = () => ROLES.filter(r => S.plot[r.k] && S.ch[r.k] && !hiddenCh(r.k));
function callKey() {
  return `<span class="callkey">${PHASES[S.scheme].map(([c, nm]) => `<span><i style="background:${col(CALL_COL[c])}"></i>${nm}</span>`).join('')}</span>`;
}

/* ---------------- view: intensity traces ---------------- */
// x axis of the individual plots, the same for every cell: 0–100% of the track (of the cycle, for a complete one), or hours up to
// the longest selected track
const TR = { x: 'pct' };
const xLast = t => Math.max(t.tRel[t.n - 1], S.dt / 60);
function tracePlot(tr, big) {
  const pct = TR.x === 'pct', kx = pct ? 100 / xLast(tr) : 1, X = tr.tRel.map(v => v * kx);
  const layers = [], roles = roleCols();
  const ymin = tr.calls ? -0.16 : 0;
  for (const r of roles) {
    const a = tr.prof[r.k];
    if (!a) continue;
    const dash = r.k === 'cilia' ? '4 3' : undefined, fitted = tr.fit && tr.fit[r.k];
    if (r.k === 'cilia' && !fitted) {   // drawn only while there is a cilium, so the line stops where it was lost
      const y = a.map(v => v > 0 ? v : NaN);
      layers.push({ line: true, x: X, y, c: col(r.k), w: big ? 1.6 : 1.2, dash });
      layers.push({ pts: true, x: X, y, c: col(r.k), r: big ? 2.2 : 1.3, open: true });
    } else if (fitted) {   // fit to the mean cycle: measured points faint, fitted curve solid
      layers.push({ pts: true, x: X, y: tr.fitPts[r.k], c: col(r.k), r: big ? 2 : 1.2, op: 0.35 });
      layers.push({ line: true, x: X, y: fitted, c: col(r.k), w: big ? 2 : 1.5, dash });
    } else {
      layers.push({ line: true, x: X, y: a, c: col(r.k), w: big ? 1.6 : 1.2, dash });
      layers.push({ pts: true, x: X, y: a, c: col(r.k), r: big ? 2.2 : 1.3, open: true });
    }
  }
  if (tr.calls) {
    const hw = S.dt / 60 / 2 * kx;
    layers.push({ rects: tr.calls.map((c, i) => [X[i] - hw, X[i] + hw, -0.14, -0.05, col(CALL_COL[c])]) });
  }
  let ymax = 1;
  if (S.norm && pScaled('cyan') && roles.some(r => r.k === 'cyan') && tr.prof.cyan) {
    ymax = Math.max(1, ...tr.prof.cyan);   // G0 can sit a little above the top of the scale
    const t1 = xLast(tr) * kx;
    layers.unshift({ segs: [[0, S.thrQ, t1, S.thrQ, col('cilia')]], w: 0.8, dash: '3 3', op: 0.6 });   // G0 threshold
  }
  if (!S.norm) { ymax = -Infinity; for (const r of roles) for (const v of tr.prof[r.k] || []) ymax = Math.max(ymax, v); if (!Number.isFinite(ymax)) ymax = 1; }
  // cilia curves are scaled to their plateau, so leave room above 1
  if (S.norm && !sharedNorm() && tr.fit && tr.fit.cilia && roles.some(r => r.k === 'cilia')) ymax = Math.max(ymax, 1.25, ...tr.fit.cilia.filter(Number.isFinite));
  const yLo = S.norm ? ymin : 0;
  return svgPlot({
    w: big ? 820 : 260, h: big ? 360 : 130, small: !big, m: big ? {} : { r: 9 },
    x: { min: 0, max: pct ? 100 : Math.max(xLast(tr), ...sel.map(xLast)), label: big ? (!pct ? 'Time (h)' : tr.complete ? 'Time (% of cycle)' : 'Time (% of track; not a whole cycle)') : '' },
    y: { min: S.norm ? yLo : 0, max: ymax * (S.norm ? 1.02 : 1.05), label: big ? (S.norm ? 'Normalised intensity' : 'Mean intensity') : '',
      ticks: S.norm ? [0, 0.5, 1] : undefined },
    layers, id: big ? 'bigPlot' : undefined,
  });
}

const unfitRG = t => (t.unfit || []).filter(k => k === 'red' || k === 'green');   // the channels the phases are called from
function viewTraces(el) {
  const nP = Math.ceil(sel.length / PAGE) || 1, list = sel.slice(page * PAGE, page * PAGE + PAGE);
  const rows = [];
  const used = ROLES.filter(r => S.ch[r.k]), fitMode = S.smoothMode === 'fit';
  for (const t of sel) for (let i = 0; i < t.n; i++)
    rows.push([t.image, t.name, t.mother, t.complete ? 1 : 0, t.frames[i], t.tRel[i], 100 * t.tRel[i] / xLast(t), ...used.map(r => t.prof[r.k] ? t.prof[r.k][i] : NaN),
      ...(fitMode ? used.map(r => t.fit && t.fit[r.k] ? t.fit[r.k][i] : NaN) : []), t.calls ? t.calls[i] : '', t.calls ? (t.callsFitted ? 'fitted curves' : 'smoothed data') : '']);
  CSV.traces = { name: 'Fucci_processed_traces.csv',
    text: toCSV(['Image_ID', 'Track', 'Mother?', 'Complete_cycle', 'Frame', 'Time_h', 'Percent_of_track', ...used.map(r => r.name.replace(/ /g, '_')),
      ...(fitMode ? used.map(r => r.name.replace(/ /g, '_') + (r.k === 'cilia' || OWN_CURVE.includes(r.k) ? '_smooth' : '_fit')) : []), 'Call', 'Call_from'], rows) };
  const pager = nP > 1 ? `<div class="pager"><button type="button" class="mini" id="pgPrev" ${page ? '' : 'disabled'}>‹ Prev</button>
    Tracks ${page * PAGE + 1}–${Math.min(sel.length, (page + 1) * PAGE)} of ${sel.length}
    <button type="button" class="mini" id="pgNext" ${page < nP - 1 ? '' : 'disabled'}>Next ›</button></div>` : '';
  const key = roleCols().map(r => `<span><i style="background:${col(r.k)}"></i>${r.name} (${chLabel(S.ch[r.k])})</span>`).join('');
  el.innerHTML = card('Individual plots', `<span title="${normText()}, ${S.smoothP} smoothing pass${S.smoothP === 1 ? '' : 'es'}${fitMode ? ', red and green fitted to the mean cycle' + (roleCols().some(r => OWN_CURVE.includes(r.k) && !pScaled(r.k)) ? `, blue and far-red smoothed over ${MARK_PERIOD} h (not fitted)` : '') : ''}">${sel.length} tracks</span> · click a plot to enlarge`,
    csvTool('traces'),
    `<div class="ctlrow"><label>x axis <select id="trX"><option value="pct">0–100% of ${sel.every(t => t.complete) ? 'cycle' : 'track'}</option><option value="h">hours, same scale</option></select></label><span class="callkey">${key}</span>${sel.some(t => t.calls) ? '<span title="' + callSource(sel) + '" style="color:' + col('sub') + '">strip:</span> ' + callKey() : ''}</div>
     ${sel.length ? `<div class="montage">${list.map(t => `<div class="cell" data-k="${esc(t.key)}"><div class="t"><span>${esc(t.name)}${t.mother ? ' (mother)' : ''}${t.complete ? ' ✓' : ' · partial'}${unfitRG(t).length ? ` <span style="color:#ffb35c" title="The mean cycle explains less than ${FIT_MIN_R2 * 100}% of this channel in this cell, so its own smoothed data are shown">${unfitRG(t).join(', ')} not fitted</span>` : ''}</span><span>${t.n} frames · ${fx(t.dur, 1)} h</span></div>${tracePlot(t, false)}</div>`).join('')}</div>`
       : '<div class="empty">No tracks match the selection. Tick Mothers or Daughters, or untick Complete cycles only.</div>'}${pager}`);
  $('trX').value = TR.x;
  $('trX').onchange = e => { TR.x = e.target.value; dirty.add('traces'); render(); };
  if ($('pgPrev')) { $('pgPrev').onclick = () => { page--; dirty.add('traces'); render(); }; $('pgNext').onclick = () => { page++; dirty.add('traces'); render(); }; }
  el.querySelectorAll('.cell').forEach(c => c.addEventListener('click', () => {
    const t = byKey.get(c.dataset.k);
    $('bigBody').innerHTML = `<h3 style="margin:0 0 6px;font-size:0.95rem">Track ${esc(t.name)} <span class="sub" style="color:#9a9a9a;font-weight:400">${esc(t.image)} · frames ${t.frames[0]}–${t.frames[t.n - 1]}</span>
      <span style="float:right">${simulated() ? '' : '<button type="button" class="mini" id="bigView" title="Opens this cell in the track viewer. You need its movie as a TIFF">View in movie</button> '}${figTools('bigPlot', 'Track_' + t.name)}</span></h3>${tracePlot(t, true)}`;
    if ($('bigView')) $('bigView').onclick = () => openViewer(t);
    $('big').showModal();
  }));
}

/* ---------------- view: interpolated cycle ---------------- */
function meanCI(rowsArr) {
  const n = rowsArr.length, L = rowsArr[0].length, m = [], lo = [], hi = [];
  for (let i = 0; i < L; i++) {
    const v = rowsArr.map(r => r[i]).filter(Number.isFinite);
    const mu = mean(v), ci = v.length > 1 ? 1.96 * sd(v) / Math.sqrt(v.length) : 0;
    m.push(mu); lo.push(mu - ci); hi.push(mu + ci);
  }
  return { m, lo, hi, n };
}
// renorm: null = automatic: on, as Fucci_Tools, except on a shared scale, where it would hide the levels just kept
const INT = { renorm: null, speed: false };
// extra smoothing of each resampled track before averaging, for an idealised cycle: in 100ths of the cycle, so the same at any frame rate
const smoothN = (a, n) => { for (let p = 0; p < n; p++) smooth(a); return a; };
function viewInterp(el) {
  const renorm = INT.renorm ?? !sharedNorm();
  const NP = 100, use = sel.filter(t => t.n >= 2), roles = roleCols(), xs = [...Array(NP).keys()];
  if (!use.length) { el.innerHTML = '<div class="panel empty">No tracks selected.</div>'; return; }
  const per = {}, layers = [], legend = [], meanRows = xs.map(i => [i]);
  let cilNote = '';
  for (const r of roles) {
    const arr = use.filter(t => t.prof[r.k]).map(t => smoothN(resample(t.prof[r.k], NP), r.k === 'cilia' ? 0 : S.smoothI));   // cilia have their own curve
    if (!arr.length) continue;
    per[r.k] = arr;
    if (r.k === 'cilia') {
      // cilia appear and go at different times, so averaging at each % of the track would turn both into slopes. The cells
      // are lined up on their own cilium instead: from its first level to its last length, after a step up from 0, drawn between the median times of the two
      const cs = use.map(t => {
        const rn = t.cilRun || ciliaRuns(t.prof.cilia || []).filter(q => q[1] - q[0] >= 4).sort((a, b) => (b[1] - b[0]) - (a[1] - a[0]))[0];
        return rn && { zero: rn[0] > 0 ? (rn[0] - 1) / (t.n - 1) : NaN, on: rn[0] / (t.n - 1), off: rn[1] / (t.n - 1), y: resample((t.fit && t.fit.cilia || t.prof.cilia).slice(rn[0], rn[1] + 1), NP) };
      }).filter(Boolean);
      const blank = () => xs.forEach(i => meanRows[i].push(NaN, NaN));
      if (!cs.length) { blank(); continue; }
      const x0 = 99 * median(cs.map(c => c.on)), x1 = 99 * median(cs.map(c => c.off)), s = meanCI(cs.map(c => c.y));
      if (renorm) { const top = plateau(s.m) || 1; for (const a of [s.m, s.lo, s.hi]) for (let i = 0; i < NP; i++) a[i] /= top; }
      const cx = xs.map(i => x0 + (x1 - x0) * i / (NP - 1)), zs = cs.map(c => c.zero).filter(Number.isFinite);
      if (zs.length) { cx.unshift(Math.min(x0, 99 * median(zs))); for (const a of [s.m, s.lo, s.hi]) a.unshift(0); }   // no cilium in the frame before
      layers.push({ band: true, x: cx, lo: s.lo, hi: s.hi, c: col(r.k), cil: true }, { line: true, x: cx, y: s.m, c: col(r.k), w: 1.8, dash: '5 3' });
      legend.push([col(r.k), r.name]);
      xs.forEach(i => {
        const j = cx.findIndex((v, k) => k + 1 < cx.length && i >= v && i <= cx[k + 1]);
        if (j < 0) { meanRows[i].push(NaN, NaN); return; }
        const f = cx[j + 1] > cx[j] ? (i - cx[j]) / (cx[j + 1] - cx[j]) : 1, at = a => a[j] * (1 - f) + a[j + 1] * f;
        meanRows[i].push(at(s.m), at(s.hi) - at(s.m));
      });
      cilNote = ` · cilium: mean of ${cs.length} cells, from its median appearance (${fx(x0, 0)}%) to its median loss (${fx(x1, 0)}%)`;
      continue;
    }
    const s = meanCI(arr);
    if (renorm && !pScaled(r.k)) {   // as Fucci_Tools: rescale the mean to 0–1 after averaging (the CI scales with it)
      const lo = Math.min(...s.m), d = Math.max(...s.m) - lo || 1;
      for (const a of [s.m, s.lo, s.hi]) for (let i = 0; i < a.length; i++) a[i] = (a[i] - lo) / d;
    }
    layers.push({ band: true, x: xs, lo: s.lo, hi: s.hi, c: col(r.k) }, { line: true, x: xs, y: s.m, c: col(r.k), w: 1.8, dash: r.k === 'cilia' ? '5 3' : undefined });
    legend.push([col(r.k), r.name]);
    xs.forEach(i => meanRows[i].push(s.m[i], s.hi[i] - s.m[i]));
  }
  const sp = use.map(t => resample(t.speed, NP)), ss = meanCI(sp);
  xs.forEach(i => meanRows[i].push(ss.m[i], ss.hi[i] - ss.m[i]));
  // Fucci_Tools "Normalised Interpolated Data" table, with speed added
  const rows = [];
  let k = 1;
  use.forEach((t, j) => xs.forEach(i => rows.push([k++, t.image, t.name, i,
    ...ROLES.map(r => per[r.k] && t.prof[r.k] ? resample(t.prof[r.k], NP)[i] : 0), sp[j][i]])));
  CSV.interp = { name: 'Normalised_Interpolated_Data.csv', text: toCSV([' ', 'Image_ID', 'Track', 'Int_Time', 'Cyan', 'Green', 'Red', 'Far_Red', 'Bright', 'Cilia_Length', 'Speed_um_per_h'], rows) };
  CSV.interpMean = { name: 'Interpolated_Mean_CI.csv',
    text: toCSV(['Int_Time', ...Object.keys(per).flatMap(k2 => [ROLES.find(r => r.k === k2).name + '_mean', ROLES.find(r => r.k === k2).name + '_CI95']), 'Speed_mean', 'Speed_CI95'], meanRows) };
  let ymax = 1.02;
  if (renorm) for (const L of layers) if (L.hi) ymax = Math.max(ymax, ...L.hi.filter(Number.isFinite) .map(v => v * 1.02));
  else if (S.norm) for (const L of layers) if (L.cil) ymax = Math.max(ymax, ...L.hi.filter(Number.isFinite).map(v => v * 1.02));
  if (!S.norm && !renorm) { ymax = 0; for (const L of layers) if (L.hi) ymax = Math.max(ymax, ...L.hi.filter(Number.isFinite)); ymax *= 1.05; }
  const sMax = Math.max(1e-9, ...ss.hi.filter(Number.isFinite)) * 1.08;
  el.innerHTML =
    card('Interpolated plot', `mean ± 95% CI of ${use.length} tracks, each resampled to 100 points${cilNote}`, csvTool('interp', 'Per-track CSV') + csvTool('interpMean', 'Mean CSV') + figTools('pInterp', 'Interpolated_Plot'),
      `<div class="ctlrow"><label><input type="checkbox" id="iRenorm" ${renorm ? 'checked' : ''}> normalise the mean 0–1 after averaging</label>
       <label><input type="checkbox" id="iSpeed" ${INT.speed ? 'checked' : ''}> show speed</label></div>` +
      svgPlot({ id: 'pInterp', w: 820, h: 340, x: { min: 0, max: 99, label: 'Time (% of track)' },
        y: { min: Math.min(0, ...layers.filter(L => L.lo).flatMap(L => L.lo.filter(Number.isFinite))), max: ymax, label: renorm || S.norm ? 'Normalised intensity' : 'Mean intensity' }, layers, legend })) +
    (!INT.speed ? '' : card('Speed through the cycle', 'frame-to-frame speed, mean ± 95% CI', figTools('pSpeed', 'Interpolated_Speed'),
      svgPlot({ id: 'pSpeed', w: 820, h: 240, x: { min: 0, max: 99, label: 'Time (% of track)' }, y: { min: 0, max: sMax, label: 'Speed (µm/h)' },
        layers: [{ band: true, x: xs, lo: ss.lo, hi: ss.hi, c: col('accent') }, { line: true, x: xs, y: ss.m, c: col('accent'), w: 1.8 }] })));
  $('iRenorm').onchange = e => { INT.renorm = e.target.checked; dirty.add('interp'); render(); };
  $('iSpeed').onchange = e => { INT.speed = e.target.checked; dirty.add('interp'); render(); };
}

/* ---------------- around division (Riddell et al. 2023, Fig 1) ---------------- */
// Every division in the data lined up at mitosis (time 0 = the mother's last frame): the mother before it and both
// daughters after it. A daughter's first step is measured from where her mother divided, so it includes the separation
// at cytokinesis. The time-ensemble MSD compares the mother's last 3 h with her daughters' first 3 h and the 3 h after,
// and with cells not seen to divide: in a Fucci_Tools table, tracks named with a number only that have no daughters.
const DIV = { win: 6 };
const DIV_WIN = 3;   // h, the paper's 180 min windows
const isNonDivider = t => !t.parent && !t.children.length && !/[a-z]$/i.test(t.name);
function divisionData() {
  const dtH = S.dt / 60, W = Math.max(1, Math.round(DIV.win / dtH)), K = 2 * W + 1;
  const ks = Array.from({ length: K }, (_, j) => (j - W) * dtH);
  const blank = () => Array.from({ length: K }, () => []), pair = () => ({ mo: blank(), da: blank() });
  const out = { dtH, W, ks, speed: pair(), dist: pair(), pers: pair(), rows: [], seg: { mo: [], da1: [], da2: [], nd: [] } };
  const divs = tracks.filter(t => t.children.length && t.n >= 1);
  out.divs = divs;
  const wF = Math.max(2, Math.round(DIV_WIN / dtH));   // frames in a 3 h window
  const put = (arr, k, v) => { if (k >= -W && k <= W && Number.isFinite(v)) arr[k + W].push(v); };
  for (const m of divs) {
    const f0 = m.frames[m.n - 1], x0 = m.xu[m.n - 1], y0 = m.yu[m.n - 1];
    // mother, from division backwards
    let path = 0;
    for (let i = m.n - 1; i >= 0; i--) {
      const k = m.frames[i] - f0;
      if (k < -W) break;
      if (i < m.n - 1) path += Math.hypot(m.xu[i + 1] - m.xu[i], m.yu[i + 1] - m.yu[i]);
      const d = Math.hypot(m.xu[i] - x0, m.yu[i] - y0), p = path > 0 ? d / path : NaN;
      if (i > 0) put(out.speed.mo, k, m.speed[i]);
      put(out.dist.mo, k, d); put(out.pers.mo, k, k < 0 ? p : 1);   // persistence 1 at the division point itself
      out.rows.push([m.image, m.name, 'mother', k, k * dtH, i > 0 ? m.speed[i] : NaN, d, k < 0 ? p : NaN]);
    }
    const ms = { frames: [], xu: [], yu: [] };
    for (let i = 0; i < m.n; i++) if (m.frames[i] >= f0 - wF) { ms.frames.push(m.frames[i]); ms.xu.push(m.xu[i]); ms.yu.push(m.yu[i]); }
    out.seg.mo.push(ms);
    // daughters, from the division point forwards
    for (const c of m.children) {
      let px = x0, py = y0, pf = f0, path2 = 0;
      const s1 = { frames: [f0], xu: [x0], yu: [y0] }, s2 = { frames: [], xu: [], yu: [] };
      for (let i = 0; i < c.n; i++) {
        const k = c.frames[i] - f0, step = Math.hypot(c.xu[i] - px, c.yu[i] - py);
        path2 += step;
        const sp = (c.frames[i] - pf) > 0 ? step / ((c.frames[i] - pf) * dtH) : NaN;
        const d = Math.hypot(c.xu[i] - x0, c.yu[i] - y0), p = path2 > 0 ? d / path2 : NaN;
        px = c.xu[i]; py = c.yu[i]; pf = c.frames[i];
        if (k <= wF) { s1.frames.push(c.frames[i]); s1.xu.push(c.xu[i]); s1.yu.push(c.yu[i]); }
        if (k >= wF && k <= 2 * wF) { s2.frames.push(c.frames[i]); s2.xu.push(c.xu[i]); s2.yu.push(c.yu[i]); }
        if (k > W) continue;
        put(out.speed.da, k, sp); put(out.dist.da, k, d); put(out.pers.da, k, p);
        out.rows.push([c.image, c.name, 'daughter', k, k * dtH, sp, d, p]);
      }
      out.seg.da1.push(s1); if (s2.frames.length) out.seg.da2.push(s2);
    }
  }
  // cells not seen to divide: whole tracks, pooled over the same lags
  for (const t of tracks) if (isNonDivider(t)) out.seg.nd.push({ frames: t.frames, xu: t.xu, yu: t.yu });
  return out;
}
// Time-ensemble MSD (µm²) at lags 1…maxLag frames, pooled across tracks, with a 95% band from resampling the tracks;
// D (µm²/h) is a quarter of the slope of MSD against lag over lags up to half a window (MSD = 4D·τ)
function windowMSD(segs, dtH, maxLag) {
  const pieces = segs.filter(s => s.frames.length >= 2);
  const fitLag = Math.max(1, Math.floor(Math.round(DIV_WIN / dtH) / 2));
  const res = { n: pieces.length, lags: [], msd: [], lo: [], hi: [], D: NaN, Dlo: NaN, Dhi: NaN, fitLag };
  if (!pieces.length) return res;
  const sums = pieces.map(s => {
    const sm = new Array(maxLag + 1).fill(0), cn = new Array(maxLag + 1).fill(0);
    for (let i = 0; i < s.frames.length; i++) for (let j = i + 1; j < s.frames.length; j++) {
      const u = Math.round(s.frames[j] - s.frames[i]);
      if (u < 1 || u > maxLag) continue;
      sm[u] += (s.xu[j] - s.xu[i]) ** 2 + (s.yu[j] - s.yu[i]) ** 2; cn[u]++;
    }
    return { sm, cn };
  });
  const curve = idx => Array.from({ length: maxLag }, (_, q) => {
    let a = 0, b = 0;
    for (const i of idx) { a += sums[i].sm[q + 1]; b += sums[i].cn[q + 1]; }
    return b ? a / b : NaN;
  });
  const slopeD = c => {
    const x = [], y = [];
    for (let u = 1; u <= fitLag; u++) if (Number.isFinite(c[u - 1])) { x.push(u * dtH); y.push(c[u - 1]); }
    return x.length === 1 ? y[0] / (4 * x[0]) : x.length ? linfit(x, y).slope / 4 : NaN;
  };
  const all = pieces.map((_, i) => i), c0 = curve(all);
  res.lags = c0.map((_, q) => (q + 1) * dtH); res.msd = c0; res.D = slopeD(c0);
  if (pieces.length >= 2) {
    let seed = 12345;
    const rnd = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
    const boots = [], Ds = [];
    for (let b = 0; b < 400; b++) { const c = curve(all.map(() => Math.floor(rnd() * pieces.length))); boots.push(c); Ds.push(slopeD(c)); }
    const q = (arr, p) => { const v = arr.filter(Number.isFinite).sort((a, b) => a - b); return v.length ? v[Math.min(v.length - 1, Math.floor(p * v.length))] : NaN; };
    res.lo = c0.map((_, i) => q(boots.map(c => c[i]), 0.025)); res.hi = c0.map((_, i) => q(boots.map(c => c[i]), 0.975));
    res.Dlo = q(Ds, 0.025); res.Dhi = q(Ds, 0.975);
  }
  return res;
}
/* ---------------- view: around division ---------------- */
function viewDivision(el) {
  el.innerHTML = divisionCards();
  $('divWin').onchange = e => { DIV.win = +e.target.value; dirty.add('division'); render(); };
}
function divisionCards() {
  const dd = divisionData();
  const ctl = `<div class="ctlrow"><label>Show <select id="divWin">${[3, 6, 12, 24].map(h => `<option value="${h}" ${DIV.win === h ? 'selected' : ''}>${h} h</option>`).join('')}</select> either side of division</label></div>`;
  if (!dd.divs.length)
    return card('Around division', 'no divisions: the table needs mothers with their daughters (e.g. 1 → 1a, 1b)', '', ctl);
  const stat = arr => {
    const m = [], lo = [], hi = [], n = [];
    for (const v of arr) {
      const mu = v.length ? mean(v) : NaN, ci = v.length > 1 ? 1.96 * sd(v) / Math.sqrt(v.length) : NaN;
      m.push(mu); lo.push(mu - ci); hi.push(mu + ci); n.push(v.length);
    }
    return { m, lo, hi, n };
  };
  const cMo = col('accent'), cDa = col('fit'), cDa2 = col('yellow'), cNd = col('grey');
  const ks = dd.ks, xr = { min: ks[0], max: ks[ks.length - 1], label: 'Time from division (h)' };
  const both = p => ({ mo: stat(p.mo), da: stat(p.da) });
  const plot = (id, s, label, h = 220, w = 820) => {
    const vals = [s.mo, s.da].flatMap(q => [...q.hi, ...q.m]).filter(Number.isFinite);
    const ymax = Math.max(1e-9, ...vals) * 1.08, layers = [{ segs: [[0, 0, 0, ymax, col('axis')]], dash: '4 3' }];
    // the daughters' line starts from the mother at time 0, so the two join at division
    const W = dd.W, da = { ...s.da, m: s.da.m.slice(), lo: s.da.lo.slice(), hi: s.da.hi.slice() };
    if (!Number.isFinite(da.m[W])) for (const f of ['m', 'lo', 'hi']) da[f][W] = s.mo[f][W];
    for (const [q, c] of [[s.mo, cMo], [da, cDa]])
      layers.push({ band: true, x: ks, lo: q.lo, hi: q.hi, c }, { line: true, x: ks, y: q.m, c, w: 1.8 }, { pts: true, x: ks, y: q.m, c, r: 1.8 });
    return svgPlot({ id, w, h, x: xr, y: { min: 0, max: ymax, label }, layers, legend: [[cMo, 'Mother'], [cDa, 'Daughters']] });
  };
  const sSp = both(dd.speed), sDi = both(dd.dist), sPe = both(dd.pers);
  // time-ensemble MSD in the windows, as Riddell et al. 2023 Fig 1F–G
  const wF = Math.max(2, Math.round(DIV_WIN / dd.dtH));
  const groups = [['Mother, 3 h before division', dd.seg.mo, cMo], ['Daughters, 0–3 h after', dd.seg.da1, cDa], ['Daughters, 3–6 h after', dd.seg.da2, cDa2]];
  if (dd.seg.nd.length) groups.push(['Not seen to divide', dd.seg.nd, cNd]);
  const Ms = groups.map(([name, segs, c]) => ({ name, c, r: windowMSD(segs, dd.dtH, wF) }));
  const base = Ms[0].r.D;
  const mLayers = [], mMax = Math.max(1e-9, ...Ms.flatMap(g => [...g.r.hi, ...g.r.msd]).filter(Number.isFinite)) * 1.08;
  for (const g of Ms) {
    if (!g.r.lags.length) continue;
    const x = g.r.lags.map(v => v * 60);
    mLayers.push({ band: true, x, lo: g.r.lo, hi: g.r.hi, c: g.c, op: 0.15 }, { line: true, x, y: g.r.msd, c: g.c, w: 1.8 }, { pts: true, x, y: g.r.msd, c: g.c, r: 2.2 });
  }
  const pMSD = svgPlot({ id: 'pDivMSD', w: 420, h: 300, x: { min: 0, max: wF * S.dt, label: 'Lag τ (min)' }, y: { min: 0, max: mMax, label: 'MSD (µm²)' },
    layers: mLayers });   // the table beside it is the key
  const tbl = `<table class="tbl"><thead><tr><th>Window</th><th>D (µm²/h)</th><th>95% CI</th><th>× mother</th><th>tracks</th></tr></thead><tbody>${Ms.map(({ name, c, r }) =>
    `<tr><td><span class="dot" style="background:${c};margin-right:6px"></span>${name}</td><td>${fx(r.D, 1)}</td><td>${fx(r.Dlo, 1)}–${fx(r.Dhi, 1)}</td><td>${fx(r.D / base, 2)}</td><td>${r.n}</td></tr>`).join('')}</tbody></table>`;
  const ndNote = dd.seg.nd.length ? '' : `<p class="hint">No cells not seen to divide in this table. In a Fucci_Tools table these are tracks named with a number only (e.g. 12) that have no daughters (12a, 12b).</p>`;
  CSV.div = { name: 'Around_division_per_cell.csv', text: toCSV(['Image_ID', 'Track', 'Cell', 'Frames_from_division', 'Hours_from_division', 'Speed_um_per_h', 'Distance_from_division_um', 'Persistence'], dd.rows) };
  CSV.divMean = { name: 'Around_division_mean_CI.csv', text: toCSV(['Hours_from_division', 'Cell', 'Speed_mean', 'Speed_CI95', 'Distance_mean', 'Distance_CI95', 'Persistence_mean', 'Persistence_CI95', 'N'],
    ['mo', 'da'].flatMap(w => ks.map((k, j) => [k, w === 'mo' ? 'mother' : 'daughters', sSp[w].m[j], sSp[w].hi[j] - sSp[w].m[j], sDi[w].m[j], sDi[w].hi[j] - sDi[w].m[j], sPe[w].m[j], sPe[w].hi[j] - sPe[w].m[j], sDi[w].n[j]]))
      .filter(r => r[8] > 0)) };
  CSV.divD = { name: 'Around_division_diffusion.csv', text: toCSV(['Window', 'D_um2_per_h', 'CI95_low', 'CI95_high', 'Ratio_to_mother', 'N_tracks'], Ms.map(({ name, r }) => [name, r.D, r.Dlo, r.Dhi, r.D / base, r.n])) };
  CSV.divMSD = { name: 'Around_division_MSD.csv', text: toCSV(['Window', 'Lag_min', 'MSD_um2', 'CI95_low', 'CI95_high'], Ms.flatMap(({ name, r }) => r.lags.map((l, i) => [name, l * 60, r.msd[i], r.lo[i], r.hi[i]]))) };
  const nKids = dd.divs.reduce((s, m) => s + m.children.length, 0);
  return card('Speed', `${dd.divs.length} divisions, ${nKids} daughters · mean ± 95% CI`,
      csvTool('div', 'Per-cell CSV') + csvTool('divMean', 'Mean CSV') + figTools('pDivSpeed', 'Division_speed'),
      ctl + plot('pDivSpeed', sSp, 'Speed (µm/h)')) +
    `<div class="grid2">` +
    card('Distance from the division site', '', figTools('pDivDist', 'Division_distance'), plot('pDivDist', sDi, 'Distance (µm)', 260, 420)) +
    card('Persistence', 'straight-line ÷ path distance, to or from division', figTools('pDivPers', 'Division_persistence'), plot('pDivPers', sPe, 'Persistence', 260, 420)) +
    `</div>` +
    card('Diffusion before and after division', `time-ensemble MSD in ${DIV_WIN} h windows · D from lags up to ${fx(DIV_WIN / 2, 1)} h · 95% CI from resampling tracks`,
      csvTool('divMSD', 'MSD CSV') + csvTool('divD', 'D CSV') + figTools('pDivMSD', 'Division_MSD'),
      `<div class="grid2"><div>${pMSD}</div><div>${tbl}${ndNote}</div></div>`);
}

/* ---------------- view: phase lengths ---------------- */
function phaseStats() {
  const dtH = S.dt / 60, use = sel.filter(t => t.calls);
  return use.map(t => {
    const s0 = t.s0, on = t.on;   // cycle start (first red/blue frame) and G1/S (first green after it): see processTrack
    const cnt = { B: 0, R: 0, Y: 0, G: 0, W: 0 };
    if (s0 >= 0) for (let i = s0; i < t.n; i++) cnt[t.calls[i]]++;
    // cilium: time present, and when it first appears as a % of the track
    const L = S.ch.cilia && t.ch[S.ch.cilia], c0 = L ? L.findIndex(v => v > 0) : -1, c1 = L ? L.findLastIndex(v => v > 0) : -1;
    const cil = L ? { h: L.filter(v => v > 0).length * dtH, on: c0 < 0 ? NaN : 100 * c0 / (t.n - 1), lost: c1 < 0 ? NaN : (t.n - 1 - c1) * dtH, len: c0 < 0 ? NaN : mean(L.filter(v => v > 0)) * S.cal } : null;
    return { cil, t, h: Object.fromEntries(Object.entries(cnt).map(([c, v]) => [c, v * dtH])), carry: s0 < 0 ? NaN : s0 * dtH,
      onset: on < 0 ? NaN : (on - s0) * dtH, post: on < 0 ? NaN : (t.n - on) * dtH, total: t.dur };
  });
}
// Beeswarm: sideways offsets (px) that set points at heights ys (px) side by side about the centre line, each as near to it
// as it fits without touching those already placed (d apart). Where a row is wider than ±half, points share the space
// as evenly as they can. No randomness, so the same data always give the same plot
function swarm(ys, d, half) {
  const out = new Array(ys.length), done = [];
  const tries = [0];
  for (let o = 0.5; o <= half; o += 0.5) tries.push(o, -o);
  ys.map((y, i) => [y, i]).sort((a, b) => a[0] - b[0] || a[1] - b[1]).forEach(([y, i], n) => {
    const near = done.filter(q => y - q[1] < d);
    let best = 0, gap = -1;
    for (const t of tries) {
      const o = n % 2 ? -t : t;   // alternate the side tried first, to keep the swarm even
      const g = Math.min(d, ...near.map(q => Math.hypot(o - q[0], y - q[1])));
      if (g > gap + 1e-9) { gap = g; best = o; }
      if (g >= d - 1e-9) break;
    }
    out[i] = best; done.push([best, y]);
  });
  return out;
}
const PHV = { unit: 'h' };   // phase plot: hours, or % of the cycle
function viewPhases(el) {
  if (!S.ch.red || !S.ch.green) { el.innerHTML = '<div class="panel empty">Phase calls need red and green channels: set them under Channels.</div>'; return; }
  const st = phaseStats();
  if (!st.length) { el.innerHTML = '<div class="panel empty">No selected tracks have red and green data.</div>'; return; }
  const ph = PHASES[S.scheme];
  // the single phases in cycle order, then the totals made from them; k: value in hours for one track
  const g1 = S.scheme === 'qucci' ? 'G0/G1' : 'G1';
  const defs = [...ph.map(([c, nm]) => ({ nm, tick: `${nm}\n(${c === 'B' ? 'dim' : CALL_COL[c]})`, c: col(CALL_COL[c]), k: s => s.h[c], call: c })),
    { nm: `${g1} (to green onset)`, tick: `All ${g1}\n(before green)`, c: col('red'), k: s => s.onset, total: true },
    { nm: 'S/G2/M (from onset)', tick: 'All after G1\n(from green on)', c: col('green'), k: s => s.post, total: true },
    { nm: 'Track length', tick: S.complete ? 'Whole cycle' : 'Track length', c: col('fg'), k: s => s.total, total: true }];
  const cats = defs.map(d => ({ ...d, v: st.map(d.k).filter(Number.isFinite) }));
  const cilSt = st.filter(s => s.cil);
  const cilRows = cilSt.length ? [
    { nm: 'Cilium present (h)', c: col('cilia'), v: cilSt.map(s => s.cil.h) },
    { nm: 'Cilium appears (% of track)', c: col('cilia'), v: cilSt.map(s => s.cil.on).filter(Number.isFinite) },
    { nm: 'Cilium lost before track end (h)', c: col('cilia'), v: cilSt.map(s => s.cil.lost).filter(Number.isFinite) },
    { nm: 'Cilium length (µm)', c: col('cilia'), v: cilSt.map(s => s.cil.len).filter(Number.isFinite) }].filter(k => k.v.length) : [];
  const summary = `<table class="tbl"><thead><tr><th>Phase (h unless stated)</th><th>mean</th><th>SD</th><th>median</th><th>IQR</th><th>min</th><th>max</th><th>n</th></tr></thead><tbody>${[...cats, ...cilRows].map(k =>
    `<tr><td><span class="dot" style="background:${k.c};width:8px;height:8px"></span> ${esc(k.nm)}</td><td>${fx(mean(k.v))}</td><td>${fx(sd(k.v))}</td><td>${fx(median(k.v))}</td><td>${k.v.length ? `${fx(quantile(k.v, 0.25))}–${fx(quantile(k.v, 0.75))}` : '–'}</td><td>${fx(Math.min(...k.v))}</td><td>${fx(Math.max(...k.v))}</td><td>${k.v.length}</td></tr>`).join('')}</tbody></table>`;
  CSV.phaseSum = { name: 'Phase_length_summary.csv', text: toCSV(['Phase', 'Mean_h', 'SD_h', 'Median_h', 'Min_h', 'Max_h', 'n', 'Q1_h', 'Q3_h'],
    [...cats, ...cilRows].map(k => [k.nm, mean(k.v), sd(k.v), median(k.v), Math.min(...k.v), Math.max(...k.v), k.v.length, k.v.length ? quantile(k.v, 0.25) : NaN, k.v.length ? quantile(k.v, 0.75) : NaN])) };
  CSV.phaseTracks = { name: 'Phase_lengths_per_track.csv', text: toCSV(['Image_ID', 'Track', 'Mother?', 'Complete_cycle', 'Frames', ...ph.map(p => p[1] + '_h'), 'G1_to_onset_h', 'SG2M_from_onset_h', 'Leading_carryover_h', 'Track_h', 'Cilium_present_h', 'Cilium_onset_pct', 'Cilium_mean_length_um', 'Cilium_lost_before_end_h'],
    st.map(s => [s.t.image, s.t.name, s.t.mother, s.t.complete ? 1 : 0, s.t.n, ...ph.map(([c]) => s.h[c]), s.onset, s.post, s.carry, s.total, s.cil ? s.cil.h : NaN, s.cil ? s.cil.on : NaN, s.cil ? s.cil.len : NaN, s.cil ? s.cil.lost : NaN])) };
  // box plot with every track as a point: the phases in cycle order, then, past a divider, the totals that overlap them.
  // A phase no track shows (e.g. no-signal frames with Fucci(CA)) is left out. As % of the cycle each track is divided by
  // its own length from the cycle start (first red or blue frame), so the phases add up to 100
  const pct = PHV.unit === 'pct';
  const cols = defs.filter(d => !(pct && d.nm === 'Track length') && (d.total || st.some(s => d.k(s) > 0)))
    .map(d => ({ ...d, v: st.map(s => pct ? 100 * d.k(s) / (s.total - s.carry) : d.k(s)).filter(Number.isFinite) }));
  const nPh = cols.filter(d => !d.total).length, xAt = i => i < nPh ? i : i + 0.4, xEnd = xAt(cols.length - 1) + 0.6;
  const layers = [{ segs: [[nPh - 0.3, 0, nPh - 0.3, 1e6, col('axis')]], w: 1, dash: '4 3' }];
  const ymax = Math.max(0, ...cols.flatMap(k => k.v)) * 1.08 || 1;
  const W = 820, H = 340, mB = 48, pxX = (W - 64) / (xEnd + 0.6), yLow = -0.015 * ymax, pxY = (H - 10 - mB) / (ymax - yLow);   // px per column and per unit, for the swarm; yLow leaves room for points at 0
  cols.forEach((k, i) => {
    if (!k.v.length) return;
    const x = xAt(i);
    if (k.v.length >= 5) {   // quartiles of fewer cells mean little: those are shown as points and a median line
      const q1 = quantile(k.v, 0.25), q3 = quantile(k.v, 0.75), w = 1.5 * (q3 - q1);
      const inside = k.v.filter(v => v >= q1 - w && v <= q3 + w);
      layers.push({ boxes: [[x, 0.3, Math.min(q1, ...inside), q1, median(k.v), q3, Math.max(q3, ...inside), k.c]] });
    } else layers.push({ segs: [[x - 0.3, median(k.v), x + 0.3, median(k.v), col('grey')]], w: 3 });
    const r = k.v.length > 150 ? 1.6 : 2.3, off = swarm(k.v.map(v => v * pxY), 2 * r + 0.6, 0.27 * pxX);
    layers.push({ pts: true, x: off.map(o => x + o / pxX), y: k.v, c: k.c, r, op: 0.9 });
  });
  const strip = svgPlot({ id: 'pStrip', w: W, h: H, m: { b: mB }, x: { min: -0.6, max: xEnd, ticks: cols.map((_, i) => xAt(i)), tickFmt: x => { const i = cols.findIndex((_, j) => xAt(j) === x); return `${cols[i].tick}\nn = ${cols[i].v.length}`; } },
    y: { min: yLow, max: ymax, label: pct ? 'Share of the cycle (%)' : 'Duration (h)' }, layers });
  const phCtl = `<div class="ctlrow" style="margin-top:10px"><label>Show <select id="phUnit"><option value="h">hours</option><option value="pct">${S.complete ? '% of the cycle' : '% of the track'}</option></select></label></div>`;
  // summary raster ("Summarise tracks plot"): one row per track, absolute time
  const dtH = S.dt / 60, rects = [];
  st.forEach((s, j) => s.t.calls.forEach((c, i) => rects.push([s.t.tAbs[i] - dtH / 2, s.t.tAbs[i] + dtH / 2, j + 0.1, j + 0.9, col(CALL_COL[c])])));
  const tMax = Math.max(...st.map(s => s.t.tAbs[s.t.n - 1])) + dtH;
  const raster = svgPlot({ id: 'pRaster', w: 820, h: Math.min(2400, Math.max(160, st.length * (st.length <= 40 ? 16 : 8) + 60)), x: { min: 0, max: tMax, label: 'Time (h)' },
    y: { min: st.length, max: 0, label: 'Track', ticks: st.length <= 40 ? st.map((_, j) => j + 0.5) : niceTicks(0, st.length, 6), tickFmt: v => st.length <= 40 ? (st[Math.floor(v)] ? st[Math.floor(v)].t.name : '') : String(v) },
    layers: [{ rects }] });
  // population summary, as the simulator's charts: tracked cells and the fraction in each call at every frame (all tracks,
  // so it follows the culture rather than the selection)
  const byT = new Map();
  for (const t of tracks) if (t.calls) t.calls.forEach((c, i) => {
    const k = t.tAbs[i];
    let e = byT.get(k);
    if (!e) byT.set(k, e = { t: k, n: 0, B: 0, R: 0, Y: 0, G: 0, W: 0 });
    e.n++; e[c]++;
  });
  const tl = [...byT.values()].sort((a, b) => a.t - b.t), tx = tl.map(e => e.t);
  const fracLayers = ph.map(([c]) => ({ line: true, x: tx, y: tl.map(e => e[c] / e.n), c: col(CALL_COL[c]), w: 1.6 }));
  const pFrac = svgPlot({ id: 'pFrac', w: 420, h: 240, x: { min: tx[0], max: tx[tx.length - 1], label: 'Time (h)' }, y: { min: 0, max: 1, label: 'Fraction of cells' },
    layers: fracLayers, legend: ph.map(([c, nm]) => [col(CALL_COL[c]), nm]) });
  const pPop = svgPlot({ id: 'pPop', w: 420, h: 240, x: { min: tx[0], max: tx[tx.length - 1], label: 'Time (h)' }, y: { min: 0, max: Math.max(...tl.map(e => e.n)) * 1.08, label: 'Tracked cells' },
    layers: [{ line: true, x: tx, y: tl.map(e => e.n), c: col('accent'), w: 1.6 }] });
  const tot = { n: 0, B: 0, R: 0, Y: 0, G: 0, W: 0 };
  for (const e of tl) for (const k in tot) tot[k] += e[k];
  const visible = tot.n - tot.B, vis = S.scheme === 'qucci' ? ['R', 'Y', 'G', 'W'] : ['R', 'Y', 'G'];
  const overall = `<div class="results">${ph.map(([c, nm]) => `<div><div class="k"><span class="dot" style="background:${col(CALL_COL[c])};width:8px;height:8px"></span> ${esc(nm)}</div><div class="v">${fx(100 * tot[c] / tot.n, 0)} <small>% of cell-frames</small></div></div>`).join('')}
    <div><div class="k">Visible nuclei (scored by colour)</div><div class="v">${vis.map(c => `<span style="color:${col(CALL_COL[c])}">${fx(100 * tot[c] / (visible || 1), 0)}</span>`).join(' / ')} <small>% ${vis.map(c => CALL_COL[c]).join(' / ')}</small></div></div></div>`;
  CSV.fractions = { name: 'Phase_fractions_over_time.csv', text: toCSV(['Time_h', 'Cells', ...ph.map(p => p[1].replace(/ /g, '_') + '_fraction')], tl.map(e => [e.t, e.n, ...ph.map(([c]) => e[c] / e.n)])) };
  const perTrack = `<div class="tblwrap"><table class="tbl"><thead><tr><th>Track</th><th>frames</th>${ph.map(p => `<th>${p[1]} (h)</th>`).join('')}<th>G1 to onset</th><th>S/G2/M</th><th>length (h)</th></tr></thead><tbody>${st.map(s =>
    `<tr><td>${esc(s.t.name)}${s.t.mother ? ' (m)' : ''}</td><td>${s.t.n}</td>${ph.map(([c]) => `<td>${fx(s.h[c])}</td>`).join('')}<td>${fx(s.onset)}</td><td>${fx(s.post)}</td><td>${fx(s.total)}</td></tr>`).join('')}</tbody></table></div>`;
  el.innerHTML =
    card('Phase lengths', `${st.length} tracks${S.scheme !== 'qucci' ? '' : !qRange ? ' · no p27K⁻ channel for G0' : qRange[2] ? '' : ' · G0 level auto: assumes some cells are in G0'}`, csvTool('phaseSum', 'Summary CSV') + figTools('pStrip', 'Phase_lengths'), phCtl + strip + summary) +
    card('Phase fractions over time', `all ${tracks.length} tracks, as in the simulator`, csvTool('fractions'), overall +
      `<div class="grid2"><div>${pPop}<div style="text-align:right;margin-top:4px">${figTools('pPop', 'Tracked_cells')}</div></div><div>${pFrac}<div style="text-align:right;margin-top:4px">${figTools('pFrac', 'Phase_fractions')}</div></div></div>`) +
    card('Calls per frame', callKey(), `<button type="button" class="mini" data-export="calls" title="Every tracked point with its phase call">Calls CSV</button>` + figTools('pRaster', 'Phase_calls'), raster) +
    card('Per track', S.complete ? 'complete cycles only (✓ on the traces)' : 'durations are only cycle phases for complete cycles: tick Complete cycles only', csvTool('phaseTracks'), perTrack);
  $('phUnit').value = PHV.unit;
  $('phUnit').onchange = e => { PHV.unit = e.target.value; dirty.add('phases'); render(); };
}

/* ---------------- view: migration & MSD ---------------- */
function ensembleMSD(list) {
  // time-ensemble MSD (Charsooghi et al. 2011): pool every pair of positions u frames apart within each track
  const sum = [], cnt = [];
  for (const t of list) {
    for (let i = 0; i < t.n; i++) for (let j = i + 1; j < t.n; j++) {
      const u = Math.round(t.frames[j] - t.frames[i]);
      if (u < 1) continue;
      const d2 = (t.xu[j] - t.xu[i]) ** 2 + (t.yu[j] - t.yu[i]) ** 2;
      sum[u] = (sum[u] || 0) + d2; cnt[u] = (cnt[u] || 0) + 1;
    }
  }
  const out = [];
  for (let u = 1; u < sum.length; u++) if (cnt[u]) out.push({ u, tau: u * S.dt, msd: sum[u] / cnt[u], n: cnt[u] });
  return out;
}
const M = { start: 2, auto: true, end: 20, minPairs: 1, colour: 'calls' };
function viewMotion(el) {
  const use = sel.filter(t => t.n >= 2);
  if (!use.length) { el.innerHTML = '<div class="panel empty">No tracks selected.</div>'; return; }
  const msd = ensembleMSD(use).filter(r => r.n >= M.minPairs);
  // fit region, as Ensemble_Diffusion_Analysis.ijm: from the start lag (2), keeping each lag while its MSD is greater
  // than the one before (lag 2 is compared with lag 1), and stopping at the first that is not; or up to a fixed lag
  let fitRows = [];
  if (M.auto) {
    for (let k = 0; k < msd.length; k++) {
      if (msd[k].u < M.start) continue;
      if (k > 0 && msd[k].msd <= msd[k - 1].msd) break;
      fitRows.push(msd[k]);
    }
  } else fitRows = msd.filter(r => r.u >= M.start && r.u <= M.end);
  let fit = null, alpha = NaN, alphaFit = null;
  if (fitRows.length >= 2) {
    fit = linfit(fitRows.map(r => r.tau), fitRows.map(r => r.msd));
    alphaFit = linfit(fitRows.map(r => Math.log(r.tau)), fitRows.map(r => Math.log(r.msd)));
    alpha = alphaFit.slope;
  }
  const D = fit ? fit.slope / 4 : NaN;   // µm²/min
  const inFit = new Set(fitRows.map(r => r.u));
  CSV.msd = { name: 'Ensemble_MSD.csv', text: toCSV(['Lag_window', 'Time_min', 'MSD_um2', 'N_pairs', 'In_fit'], msd.map(r => [r.u, r.tau, r.msd, r.n, inFit.has(r.u) ? 1 : 0])) };
  CSV.msdSum = { name: 'Diffusion_results_summary.csv', text: toCSV(['Tracks', 'Time_step_min', 'Pixel_um', 'Fit_from_lag', 'Fit_to_lag', 'Slope_um2_per_min', 'Intercept_um2', 'R2', 'D_um2_per_min', 'D_um2_per_h', 'D_um2_per_s', 'Alpha'],
    [[use.length, S.dt, S.cal, fitRows.length ? fitRows[0].u : NaN, fitRows.length ? fitRows[fitRows.length - 1].u : NaN, fit ? fit.slope : NaN, fit ? fit.icpt : NaN, fit ? fit.r2 : NaN, D, D * 60, D / 60, alpha]]) };
  // per-track motility
  const per = use.map(t => {
    let path = 0;
    for (let i = 1; i < t.n; i++) path += Math.hypot(t.xu[i] - t.xu[i - 1], t.yu[i] - t.yu[i - 1]);
    const net = Math.hypot(t.xu[t.n - 1] - t.xu[0], t.yu[t.n - 1] - t.yu[0]), T = (t.frames[t.n - 1] - t.frames[0]) * S.dt / 60;
    // anomalous exponent from this track's own time-averaged MSD, fitted on log–log from the start lag to a quarter of
    // the track (at least 3 lags); Hurst exponent H = α / 2 (H = 0.5 for a random walk, > 0.5 persistent)
    let alpha = NaN, Dt = NaN;
    const uMax = Math.floor((t.frames[t.n - 1] - t.frames[0]) / 4);
    if (uMax - M.start + 1 >= 3) {
      const ms = ensembleMSD([t]).filter(r => r.u >= M.start && r.u <= uMax && r.msd > 0);
      if (ms.length >= 3) {
        alpha = linfit(ms.map(r => Math.log(r.tau)), ms.map(r => Math.log(r.msd))).slope;
        Dt = linfit(ms.map(r => r.tau), ms.map(r => r.msd)).slope / 4;
      }
    }
    return { t, path, net, T, speed: T > 0 ? path / T : NaN, straight: path > 0 ? net / path : NaN, alpha, H: alpha / 2, D: Dt };
  });
  CSV.motility = { name: 'Track_motility.csv', text: toCSV(['Image_ID', 'Track', 'Frames', 'Duration_h', 'Accumulated_distance_um', 'Euclidean_distance_um', 'Mean_speed_um_per_h', 'Persistence', 'D_um2_per_min', 'Alpha', 'Hurst'],
    per.map(p => [p.t.image, p.t.name, p.t.n, p.T, p.path, p.net, p.speed, p.straight, p.D, p.alpha, p.H])) };

  const taus = msd.map(r => r.tau), vals = msd.map(r => r.msd);
  const fitLine = fit ? { line: true, x: [0, fitRows[fitRows.length - 1].tau * 1.15], y: [fit.icpt, fit.icpt + fit.slope * fitRows[fitRows.length - 1].tau * 1.15], c: col('fit'), dash: '6 4', w: 1.6 } : null;
  const msdMax = Math.max(...vals) * 1.05;
  const pLin = svgPlot({ id: 'pMSD', w: 420, h: 280, x: { min: 0, max: Math.max(...taus), label: 'Time window τ (min)' }, y: { min: 0, max: msdMax, label: 'MSD (µm²)' },
    layers: [{ line: true, x: taus, y: vals, c: col('grey'), w: 1 }, { pts: true, x: taus, y: vals, c: col('grey'), r: 1.6 },
      { line: true, x: fitRows.map(r => r.tau), y: fitRows.map(r => r.msd), c: col('accent'), w: 2.2 }, ...(fitLine ? [fitLine] : [])],
    note: fit ? `D = ${fsig(D)} µm²/min\nR² = ${fx(fit.r2, 3)}` : '' });
  const pos = msd.filter(r => r.msd > 0);
  const lx = pos.map(r => r.tau), ly = pos.map(r => r.msd);
  const lmin = Math.min(...ly), lmax = Math.max(...ly);
  const aLine = alphaFit ? { line: true, x: [lx[0], lx[lx.length - 1]], y: [Math.exp(alphaFit.icpt) * lx[0] ** alpha, Math.exp(alphaFit.icpt) * lx[lx.length - 1] ** alpha], c: col('fit'), dash: '6 4', w: 1.6 } : null;
  const pLog = svgPlot({ id: 'pMSDlog', w: 420, h: 280, x: { min: lx[0], max: lx[lx.length - 1], log: true, label: 'Time window τ (min)' }, y: { min: lmin / 1.2, max: lmax * 1.2, log: true, label: 'MSD (µm²)' },
    layers: [{ pts: true, x: lx, y: ly, c: col('grey'), r: 1.6 }, { pts: true, x: fitRows.map(r => r.tau), y: fitRows.map(r => r.msd), c: col('accent'), r: 2.2 }, ...(aLine ? [aLine] : [])],
    note: Number.isFinite(alpha) ? `α = ${fx(alpha, 3)}` : '' });
  const pPairs = svgPlot({ id: 'pPairs', w: 420, h: 240, x: { min: 0, max: Math.max(...taus), label: 'Time window τ (min)' }, y: { min: 0, max: Math.max(...msd.map(r => r.n)) * 1.05, label: 'Pairs' },
    layers: [{ line: true, x: taus, y: msd.map(r => r.n), c: col('grey'), w: 1.2 },
      ...(fitRows.length ? [{ segs: [[fitRows[fitRows.length - 1].tau, 0, fitRows[fitRows.length - 1].tau, 1e12, col('fit')]], w: 1 }] : [])] });
  // xy-zeroed tracks
  let R = 1;
  for (const t of use) for (let i = 0; i < t.n; i++) R = Math.max(R, Math.abs(t.xu[i] - t.xu[0]), Math.abs(t.yu[i] - t.yu[0]));
  R = niceTicks(0, R * 1.05, 4).find(v => v >= R * 1.02) || R * 1.1;
  const segs = [], hue = i => `hsl(${(i * 137.508) % 360} 70% ${S.theme === 'light' ? 42 : 62}%)`;
  use.forEach((t, k) => { for (let i = 1; i < t.n; i++)
    segs.push([t.xu[i - 1] - t.xu[0], -(t.yu[i - 1] - t.yu[0]), t.xu[i] - t.xu[0], -(t.yu[i] - t.yu[0]), M.colour === 'calls' && t.calls ? col(CALL_COL[t.calls[i]]) : hue(k)]); });
  const zt = niceTicks(-R, R, 6);   // the same marks on both axes
  const pZero = svgPlot({ id: 'pZero', w: 420, h: 406, m: { l: 52, r: 12, t: 10, b: 40 },   // a square plot area (356 × 356), so 1 µm is the same length on both axes
    x: { min: -R, max: R, label: 'X (µm)', ticks: zt }, y: { min: -R, max: R, label: 'Y (µm)', ticks: zt },
    layers: [{ segs, w: 1, op: 0.85 }] });
  const sp = per.map(p => p.speed).filter(Number.isFinite), stv = per.map(p => p.straight).filter(Number.isFinite);
  const res = [
    ['D (MSD = 4Dτ + b)', `${fsig(D)} <small>µm²/min</small>`], ['', `${fsig(D * 60)} <small>µm²/h</small>`], ['', `${fsig(D / 60)} <small>µm²/s</small>`],
    ['Slope', `${fsig(fit ? fit.slope : NaN)} <small>µm²/min</small>`], ['Intercept b', `${fsig(fit ? fit.icpt : NaN)} <small>µm²</small>`], ['R²', fx(fit ? fit.r2 : NaN, 4)],
    ['Anomalous exponent α', fx(alpha, 3)], ['Fit region', fitRows.length ? `${fitRows[0].u}–${fitRows[fitRows.length - 1].u} frames <small>(${fsig(fitRows[0].tau)}–${fsig(fitRows[fitRows.length - 1].tau)} min)</small>` : '–'],
    ['Tracks', `${use.length}`], ['Mean speed', `${fx(mean(sp), 1)} <small>± ${fx(sd(sp), 1)} µm/h</small>`], ['Persistence (Euc / Acc)', `${fx(mean(sp.length ? stv : [NaN]), 2)} <small>± ${fx(sd(stv), 2)}</small>`],
    ['Hurst exponent (ensemble)', `${fx(alpha / 2, 3)} <small>= α / 2</small>`],
    ['Hurst exponent (per track)', (() => { const h = per.map(p => p.H).filter(Number.isFinite); return h.length ? `${fx(mean(h), 2)} <small>± ${fx(sd(h), 2)} (${h.length} tracks)</small>` : '–'; })()],
  ].map(([k, v]) => `<div><div class="k">${k || '&nbsp;'}</div><div class="v">${v}</div></div>`).join('');
  const ctl = `<div class="ctlrow">
    <label>Fit from time window (frames) <input type="number" id="mStart" min="1" step="1" value="${M.start}"></label>
    <label><input type="checkbox" id="mAuto" ${M.auto ? 'checked' : ''}> while the MSD keeps rising</label>
    <label>or to <input type="number" id="mEnd" min="2" step="1" value="${M.end}" ${M.auto ? 'disabled' : ''}></label>
    <label>Min. pairs per window <input type="number" id="mPairs" min="1" step="1" value="${M.minPairs}"></label></div>`;
  el.innerHTML =
    card('Time-ensemble MSD', `${use.length} tracks · Δt ${S.dt} min · ${S.cal} µm/px`, csvTool('msd', 'MSD CSV') + csvTool('msdSum', 'Summary CSV'), ctl + `<div class="results">${res}</div>`) +
    `<div class="grid2">` +
    card('MSD', 'grey: all time windows · blue: fit region · dashed: fit', figTools('pMSD', 'MSD'), pLin) +
    card('log–log MSD', 'slope = α', figTools('pMSDlog', 'MSD_loglog'), pLog) +
    card('Tracks, origin-zeroed', `<label style="font-weight:400"><select id="mCol" class="mini"><option value="calls">colour: phase call</option><option value="track">colour: track</option></select></label>`, figTools('pZero', 'Zeroed_tracks'), pZero) +
    card('Pairs per time window', 'red line: end of fit', figTools('pPairs', 'MSD_pairs'), pPairs) +
    `</div>` +
    card('Per-track motility', 'persistence = Euclidean / accumulated distance · D, α and H from each track’s own time-averaged MSD, time windows from the fit start to a quarter of the track', csvTool('motility'), `<div class="tblwrap"><table class="tbl"><thead><tr><th>Track</th><th>frames</th><th>duration (h)</th><th title="total distance along the track">accumulated (µm)</th><th title="straight-line distance from first to last position">Euclidean (µm)</th><th>speed (µm/h)</th><th title="Euclidean / accumulated: 1 = a straight line">persistence</th><th>D (µm²/min)</th><th>α</th><th>H</th></tr></thead><tbody>${per.map(p =>
      `<tr><td>${esc(p.t.name)}</td><td>${p.t.n}</td><td>${fx(p.T)}</td><td>${fx(p.path, 1)}</td><td>${fx(p.net, 1)}</td><td>${fx(p.speed, 1)}</td><td>${fx(p.straight, 3)}</td><td>${fsig(p.D, 3)}</td><td>${fx(p.alpha, 2)}</td><td>${fx(p.H, 2)}</td></tr>`).join('')}</tbody></table></div>`);
  $('mCol').value = M.colour;
  const re = () => { dirty.add('motion'); render(); };
  $('mStart').onchange = e => { M.start = Math.max(1, Math.round(+e.target.value) || 1); re(); };
  $('mAuto').onchange = e => { M.auto = e.target.checked; re(); };
  $('mEnd').onchange = e => { M.end = Math.max(2, Math.round(+e.target.value) || 2); re(); };
  $('mPairs').onchange = e => { M.minPairs = Math.max(1, Math.round(+e.target.value) || 1); re(); };
  $('mCol').onchange = e => { M.colour = e.target.value; re(); };
}

/* ---------------- view: lineage trees ---------------- */
const LIN = { colour: 'calls', labels: true };
function viewLineage(el) {
  const dtH = S.dt / 60;
  const images = [...new Set(tracks.map(t => t.image))];
  // cycle-length statistics for complete cycles
  const comp = tracks.filter(t => t.complete);
  const sis = [], md = [];
  for (const t of comp) {
    if (t.name.endsWith('a')) { const b = byKey.get(t.image + '\u0001' + t.name.slice(0, -1) + 'b'); if (b && b.complete) sis.push([t.dur, b.dur]); }
    if (t.parent && t.parent.complete) md.push([t.parent.dur, t.dur]);
  }
  const cyc = comp.map(t => t.dur);
  const res = [['Complete cycles', comp.length], ['Cycle length', comp.length ? `${fx(mean(cyc))} <small>± ${fx(sd(cyc))} h</small>` : '–'],
    ['Sister–sister r', sis.length >= 3 ? `${fx(pearson(sis.map(s => s[0]), sis.map(s => s[1])), 2)} <small>(${sis.length} pairs)</small>` : '–'],
    ['Mother–daughter r', md.length >= 3 ? `${fx(pearson(md.map(s => s[0]), md.map(s => s[1])), 2)} <small>(${md.length} pairs)</small>` : '–'],
    ['Divisions', tracks.filter(t => t.children.length).length]]
    .map(([k, v]) => `<div><div class="k">${k}</div><div class="v">${v}</div></div>`).join('');
  CSV.cycles = { name: 'Cycle_lengths.csv', text: toCSV(['Image_ID', 'Track', 'Generation', 'Cycle_h', 'Sister', 'Sister_cycle_h', 'Mother_cycle_h'],
    comp.map(t => { const s = byKey.get(t.image + '\u0001' + t.name.slice(0, -1) + (t.name.endsWith('a') ? 'b' : 'a'));
      return [t.image, t.name, t.name.replace(/^\d+/, '').length, t.dur, s ? s.name : '', s && s.complete ? s.dur : NaN, t.parent && t.parent.complete ? t.parent.dur : NaN]; })) };

  const colourAt = (t, i) => {
    if (LIN.colour === 'calls') return t.calls ? col(CALL_COL[t.calls[i]]) : col('grey');
    const v = k => (t.prof[k] ? Math.max(0, Math.min(1, t.prof[k][i])) : 0) * 255;
    return `rgb(${v('red') | 0},${v('green') | 0},${Math.max(v('cyan'), v('fred')) | 0})`;
  };
  let html = '';
  for (const img of images) {
    const roots = tracks.filter(t => t.image === img && !t.parent);
    let row = 0;
    const rects = [], segs = [], text = [], Y = new Map();
    const place = t => {   // binary-tree layout: leaves in order, a mother centred between her daughters
      const kids = [...t.children].sort((a, b) => a.name < b.name ? -1 : 1);
      if (!kids.length) { Y.set(t, row++); return; }
      if (kids.length === 1) {   // only one daughter followed: a step up (a) or down (b), as if her sister were there, so the division shows
        const down = /b$/i.test(kids[0].name);
        if (down) row++;
        place(kids[0]);
        Y.set(t, Y.get(kids[0]) + (down ? -1 : 1));
        row = Math.max(row, Y.get(t) + 1);
        return;
      }
      kids.forEach(place);
      Y.set(t, mean(kids.map(k => Y.get(k))));
    };
    for (const r of roots) { place(r); row += 0.8; }
    const tMin = Math.min(...tracks.filter(t => t.image === img).map(t => t.tAbs[0])) - dtH;
    const tMax = Math.max(...tracks.filter(t => t.image === img).map(t => t.tAbs[t.n - 1])) + dtH;
    // room for the longest name after the last frame (about 5 px a letter on a plot 760 px wide)
    const labT = LIN.labels ? (tMax - tMin) * (5 * Math.max(...tracks.filter(t => t.image === img).map(t => t.name.length)) + 8) / 760 : 0;
    for (const t of tracks.filter(t => t.image === img)) {
      const y = Y.get(t);
      if (y === undefined) continue;
      for (let i = 0; i < t.n; i++) {
        rects.push([t.tAbs[i] - dtH / 2, t.tAbs[i] + dtH / 2, y - 0.3, y + 0.3, colourAt(t, i)]);
        // frames with no data inside a track (the cell was lost and found again): a muted grey bar, so the track reads as one cell
        if (i < t.n - 1 && t.tAbs[i + 1] - t.tAbs[i] > 1.5 * dtH) rects.push([t.tAbs[i] + dtH / 2, t.tAbs[i + 1] - dtH / 2, y - 0.3, y + 0.3, col('nodata')]);
      }
      if (t.children.length) {
        const xe = t.tAbs[t.n - 1] + dtH / 2, ys = t.children.map(k => Y.get(k));
        segs.push([xe, Math.min(y, ...ys), xe, Math.max(y, ...ys), col('fg')]);
        for (const k of t.children) if (k.tAbs[0] - dtH / 2 > xe) segs.push([xe, Y.get(k), k.tAbs[0] - dtH / 2, Y.get(k), col('fg')]);
      }
      if (LIN.labels && (!t.parent || t.children.length < 2)) text.push([t.tAbs[t.n - 1] + dtH, y + 0.25, t.name, 'start', col('sub')]);
    }
    const H = Math.max(120, row * 9 + 56);
    const id = 'pLin' + images.indexOf(img);
    html += card(`Lineages: ${esc(shortImg(img))}`, `${roots.length} mother${roots.length === 1 ? '' : 's'}`, figTools(id, 'Lineage_' + img.replace(/[^\w.-]+/g, '_')),
      svgPlot({ id, w: 820, h: Math.min(H, 4000), m: { l: 20, r: LIN.labels ? 40 : 12 }, x: { min: tMin, max: tMax + labT, label: 'Time (h)' },
        y: { min: row, max: -0.8, ticks: [] }, layers: [{ segs, w: 1 }, { rects }, { text, fs: 8 }] }));
  }
  el.innerHTML = card('Lineage trees', `all ${tracks.length} tracks`, csvTool('cycles', 'Cycle lengths CSV'),
    `<div class="ctlrow"><label>Colour <select id="lCol"><option value="calls">phase call</option><option value="rgb">channels (R, G, B = red, green, cyan)</option></select></label>
     <label><input type="checkbox" id="lLab" ${LIN.labels ? 'checked' : ''}> track names</label>${LIN.colour === 'calls' ? callKey() : ''}</div><div class="results">${res}</div>`) + html;
  $('lCol').value = LIN.colour;
  $('lCol').onchange = e => { LIN.colour = e.target.value; dirty.add('lineage'); render(); };
  $('lLab').onchange = e => { LIN.labels = e.target.checked; dirty.add('lineage'); render(); };
}

/* ---------------- wiring ---------------- */
buildChannelMap();
$('controls').addEventListener('change', e => { if (e.target.id !== 'file' && e.target.id !== 'example') update(); });
$('drop').addEventListener('click', () => $('file').click());
$('drop').addEventListener('keydown', e => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); $('file').click(); } });
$('file').addEventListener('change', e => { if (e.target.files.length) loadFiles(e.target.files); e.target.value = ''; });
// files can be dropped anywhere on the page (otherwise the browser opens a file dropped outside the box); the box lights up
const hasFiles = e => e.dataTransfer && [...e.dataTransfer.types].includes('Files');
for (const ev of ['dragenter', 'dragover']) window.addEventListener(ev, e => {
  if (!hasFiles(e)) return;
  e.preventDefault(); e.dataTransfer.dropEffect = 'copy'; $('drop').classList.add('over');
});
window.addEventListener('dragleave', e => { if (!e.relatedTarget) $('drop').classList.remove('over'); });   // left the window
window.addEventListener('drop', e => {
  if (!hasFiles(e)) return;
  e.preventDefault(); $('drop').classList.remove('over');
  if (e.dataTransfer.files.length) loadFiles(e.dataTransfer.files);
});
$('example').addEventListener('change', e => { if (e.target.value) loadExample(e.target.value); });
$('tabs').addEventListener('click', e => {
  const b = e.target.closest('button[data-v]');
  if (!b) return;
  activeView = b.dataset.v;
  for (const x of $('tabs').querySelectorAll('button')) x.setAttribute('aria-selected', x === b ? 'true' : 'false');
  for (const v of document.querySelectorAll('.view')) v.classList.toggle('on', v.id === 'v-' + activeView);
  render();
});
$('bigClose').addEventListener('click', () => $('big').close());
$('big').addEventListener('click', e => { if (e.target === $('big')) $('big').close(); });
update();

// A table sent from the TrackMate lineage page ('Open in the analysis page'): that page opened this one and waits for
// 'fucci-ready', then sends the table with its time step, pixel size, reporter and channels. Only the opener is listened to
if (window.opener) {
  window.addEventListener('message', e => {
    const d = e.data;
    if (e.source !== window.opener || !d || d.type !== 'fucci-table' || typeof d.csv !== 'string') return;
    $('example').value = '';
    loadTexts([[String(d.name || 'Lineage_Results.csv'), d.csv]], true);
    if (d.dt > 0) $('dt').value = d.dt;
    if (d.cal > 0) $('cal').value = d.cal;
    if (d.preset in SCHEME) $('preset').value = d.preset;
    for (const r of ROLES) {
      const sel = $('ch-' + r.k);
      if (sel && d.ch && [...sel.options].some(o => +o.value === d.ch[r.k])) sel.value = d.ch[r.k];
      if (d.plot && r.k in d.plot) $('pl-' + r.k).checked = !!d.plot[r.k];
    }
    update();
  });
  try { window.opener.postMessage({ type: 'fucci-ready' }, '*'); } catch (e) { /* opener gone */ }
}
// ?example=tracked|df1_2a|df1_ca|micromass|sa|h2bsa|ca|h1ca|qucci|arl|sa_nd loads an example (sim = arl); ?tab=traces|interp|phases|motion|division|lineage|sim opens a view
const qs = new URLSearchParams(location.search);
const qTab = qs.get('tab') && document.querySelector(`#tabs button[data-v="${qs.get('tab')}"]`);
if (qTab) qTab.click();
if (qs.get('example')) loadExample(qs.get('example'));

/* ---------------- view: simulator settings ----------------
   Estimates the Fucci simulator's settings from the loaded tracks, so a simulation can be tuned to the cells:
   phase durations from the phase calls of complete cycles; the motility coefficient D and Hurst exponent H from the
   pooled MSD, which in the simulator is 4D·τ^(2H) in 2D (τ in h); the post-division burst from how much further
   daughters move per frame soon after birth than later; and the measurement noise from the frame-to-frame jitter. */
const SIM_URL = 'https://richiemort79.github.io/mortlab-fucci-sim/';
const SIM_DEF = { T0: 10, T1: 1.5, T2: 6.5, T3: 4, D: 25, hurst: 0.75, burstT: 3, burstV: 10, frameMin: 20, noise: 5 };
const SIM_RANGE = { T0: [1, 40, 0.5], T1: [0.25, 10, 0.25], T2: [1, 30, 0.5], T3: [0.5, 20, 0.5], D: [0, 500, 5], hurst: [0.1, 0.95, 0.05],
  burstT: [0, 8, 0.5], burstV: [0, 40, 1], frameMin: [5, 60, 5], noise: [0, 20, 1] };
// Crowding. The simulator's D and H are a free cell's; neighbours slow it. CROWD holds what the analysis below measures
// (apparent D as a fraction of the true D, and apparent H) for simulated cells held at each confluence (area covered by
// cells) for 24 h, tracked at 20 min, at true D 10–200 µm²/h and H 0.5–0.9 (tools/crowding_calibration.js, 2 runs each).
// Given the confluence, crowdCorrect finds the true D and H whose measurement matches the one made here.
const CROWD = {"cover":[0.02,0.1,0.199,0.298,0.396,0.491,0.581,0.665,0.742,0.818],"D":[10,25,50,100,200],"H":[0.5,0.65,0.75,0.9],"ratio":[[[0.973,0.976,0.912,0.859,0.787,0.707,0.622,0.534,0.465,0.404],[0.991,0.953,0.898,0.836,0.763,0.691,0.614,0.562,0.522,0.493],[0.965,0.948,0.886,0.831,0.771,0.711,0.663,0.637,0.618,0.609],[0.982,0.945,0.902,0.856,0.816,0.799,0.776,0.77,0.779,0.79],[0.981,0.97,0.942,0.932,0.919,0.928,0.933,0.933,0.954,0.977]],[[0.997,0.976,0.888,0.821,0.74,0.655,0.566,0.478,0.407,0.336],[0.996,0.958,0.872,0.791,0.712,0.637,0.561,0.495,0.443,0.392],[1.0,0.936,0.871,0.792,0.718,0.643,0.583,0.53,0.492,0.456],[1.016,0.942,0.864,0.797,0.733,0.671,0.623,0.587,0.556,0.535],[1.008,0.943,0.892,0.837,0.786,0.739,0.705,0.68,0.672,0.658]],[[1.065,0.976,0.896,0.787,0.705,0.616,0.528,0.449,0.376,0.304],[1.004,0.978,0.873,0.776,0.69,0.605,0.526,0.456,0.404,0.356],[1.032,0.986,0.872,0.763,0.691,0.613,0.538,0.486,0.439,0.396],[1.054,0.959,0.861,0.773,0.695,0.63,0.569,0.522,0.484,0.457],[1.059,0.975,0.875,0.802,0.736,0.668,0.627,0.583,0.557,0.536]],[[1.365,1.099,0.935,0.815,0.697,0.594,0.5,0.412,0.334,0.272],[1.18,1.047,0.924,0.802,0.685,0.598,0.509,0.429,0.371,0.314],[1.264,1.091,0.915,0.796,0.685,0.598,0.513,0.453,0.399,0.359],[1.241,1.028,0.934,0.789,0.711,0.61,0.545,0.479,0.438,0.394],[1.188,1.06,0.955,0.812,0.736,0.642,0.581,0.525,0.479,0.446]]],"happ":[[[0.49,0.492,0.472,0.454,0.441,0.423,0.405,0.391,0.374,0.358],[0.506,0.489,0.478,0.458,0.438,0.437,0.428,0.426,0.427,0.43],[0.509,0.479,0.478,0.467,0.456,0.451,0.452,0.454,0.459,0.46],[0.491,0.489,0.485,0.48,0.475,0.471,0.479,0.478,0.477,0.481],[0.505,0.494,0.492,0.494,0.494,0.491,0.492,0.49,0.491,0.498]],[[0.643,0.643,0.619,0.611,0.593,0.576,0.56,0.544,0.537,0.519],[0.642,0.64,0.617,0.605,0.591,0.579,0.568,0.561,0.554,0.548],[0.654,0.64,0.624,0.611,0.599,0.586,0.581,0.576,0.573,0.568],[0.656,0.64,0.629,0.619,0.605,0.6,0.596,0.591,0.59,0.588],[0.655,0.643,0.636,0.633,0.626,0.616,0.615,0.614,0.609,0.607]],[[0.757,0.747,0.729,0.714,0.702,0.688,0.67,0.66,0.646,0.626],[0.747,0.744,0.727,0.709,0.695,0.686,0.669,0.661,0.655,0.645],[0.761,0.748,0.73,0.711,0.701,0.691,0.676,0.669,0.66,0.656],[0.759,0.739,0.731,0.718,0.707,0.7,0.688,0.682,0.679,0.674],[0.769,0.751,0.734,0.734,0.726,0.714,0.713,0.704,0.699,0.701]],[[0.917,0.897,0.879,0.867,0.853,0.842,0.827,0.815,0.801,0.791],[0.905,0.889,0.877,0.863,0.849,0.839,0.824,0.813,0.802,0.791],[0.912,0.894,0.88,0.864,0.85,0.839,0.826,0.816,0.808,0.803],[0.907,0.892,0.885,0.866,0.86,0.845,0.836,0.826,0.822,0.81],[0.909,0.894,0.889,0.874,0.869,0.861,0.853,0.844,0.839,0.836]]]};
function crowdCorrect(T, Dapp, Happ, c) {
  const cv = T.cover, k = Math.max(0, Math.min(cv.length - 2, cv.findIndex((v, i) => i === cv.length - 1 || cv[i + 1] >= c)));
  const w = Math.max(0, Math.min(1, (c - cv[k]) / (cv[k + 1] - cv[k])));
  const at = (A, h, d) => A[h][d][k] * (1 - w) + A[h][d][k + 1] * w;
  const lD = T.D.map(Math.log);
  const pred = (logD, H) => {   // bilinear in (log D, H)
    const i = Math.max(0, Math.min(lD.length - 2, lD.findIndex((v, j) => j === lD.length - 1 || lD[j + 1] >= logD)));
    const j = Math.max(0, Math.min(T.H.length - 2, T.H.findIndex((v, q) => q === T.H.length - 1 || T.H[q + 1] >= H)));
    const a = Math.max(0, Math.min(1, (logD - lD[i]) / (lD[i + 1] - lD[i]))), b = Math.max(0, Math.min(1, (H - T.H[j]) / (T.H[j + 1] - T.H[j])));
    const bl = A => (at(A, j, i) * (1 - a) + at(A, j, i + 1) * a) * (1 - b) + (at(A, j + 1, i) * (1 - a) + at(A, j + 1, i + 1) * a) * b;
    return [Math.exp(logD) * bl(T.ratio), bl(T.happ)];
  };
  let best = null;
  for (let x = Math.log(5); x <= Math.log(400); x += 0.02) for (let H = 0.4; H <= 0.98; H += 0.005) {
    const [d, h] = pred(x, H), e = ((Math.log(d) - Math.log(Dapp)) / 0.1) ** 2 + ((h - Happ) / 0.02) ** 2;
    if (!best || e < best.e) best = { e, D: Math.exp(x), H };
  }
  return best;
}

const simSnap = (k, v) => { const [lo, hi, st] = SIM_RANGE[k]; return +Math.min(hi, Math.max(lo, Math.round(v / st) * st)).toFixed(2); };
function simEstimate() {
  const dtH = S.dt / 60, E = {}, how = {};
  // phases: mean time in each call over complete cycles. Fucci(SA): early G1 is dim (no signal) then red, G1/S yellow,
  // S/G2/M green, so S and G2/M are split in the simulator's default ratio. Fucci(CA): G1 red, G1/S + S green, G2/M yellow,
  // so G1/S and S are split in the default ratio
  const comp = tracks.filter(t => t.complete && t.calls && t.n >= S.minLen);
  E.nCycles = comp.length;
  if (comp.length) {
    const tot = { B: 0, R: 0, Y: 0, G: 0, W: 0 };
    for (const t of comp) for (const k of t.calls) tot[k] += dtH / comp.length;
    E.cycle = mean(comp.map(t => t.n * dtH));
    if (S.scheme === 'sa') {
      const sg = tot.G, r = SIM_DEF.T2 / (SIM_DEF.T2 + SIM_DEF.T3);
      Object.assign(E, { T0: tot.B + tot.R, T1: tot.Y, T2: sg * r, T3: sg * (1 - r) });
      Object.assign(how, { T0: 'no signal + red', T1: 'yellow', T2: `green × ${fx(r, 2)} (S and G2/M)`, T3: `green × ${fx(1 - r, 2)}` });
    } else {
      const gs = tot.G, r = SIM_DEF.T1 / (SIM_DEF.T1 + SIM_DEF.T2);
      Object.assign(E, { T0: tot.R + tot.B + tot.W, T1: gs * r, T2: gs * (1 - r), T3: tot.Y });
      Object.assign(how, { T0: 'red (+ no signal)', T1: `green × ${fx(r, 2)} (G1/S and S)`, T2: `green × ${fx(1 - r, 2)}`, T3: 'yellow' });
    }
  }
  // motility: pooled MSD over all tracks, log–log fit from 1 h to a quarter of the median track (at least 2 h)
  const all = tracks.filter(t => t.n >= 4);
  const medDur = all.length ? median(all.map(t => (t.n - 1) * dtH)) : 0;
  E.msd = ensembleMSD(all).filter(r => r.msd > 0);
  E.msdFit = E.msd.filter(r => r.tau / 60 >= Math.min(1, 2 * dtH) && r.tau / 60 <= Math.max(2, medDur / 4));
  if (E.msdFit.length >= 3) {
    const f = linfit(E.msdFit.map(r => Math.log(r.tau / 60)), E.msdFit.map(r => Math.log(r.msd)));
    E.hurst = f.slope / 2; E.D = Math.exp(f.icpt) / 4; E.msdLine = f;
    E.Dapp = E.D; E.Happ = E.hurst;
    if (Number.isFinite(SIMC.conf)) {   // corrected for crowding at the confluence given
      const c = crowdCorrect(CROWD, E.Dapp, E.Happ, SIMC.conf / 100);
      E.D = c.D; E.hurst = c.H;
      E.outside = c.D < CROWD.D[0] || c.D > CROWD.D[CROWD.D.length - 1] || c.H < CROWD.H[0] || c.H > CROWD.H[CROWD.H.length - 1];
    }
    how.D = how.hurst = `${Number.isFinite(SIMC.conf) ? `corrected for ${SIMC.conf}% confluence; ` : ''}MSD of ${all.length} tracks, ${fx(E.msdFit[0].tau / 60, 1)}–${fx(E.msdFit[E.msdFit.length - 1].tau / 60, 1)} h`;
  }
  // burst: daughters' mean squared step per half hour since birth, against the same 8–20 h after birth
  const bins = [], daughters = tracks.filter(t => !t.mother);
  for (const t of daughters) for (let i = 1; i < t.n; i++) {
    if (t.frames[i] - t.frames[i - 1] !== 1) continue;
    const b = Math.floor((t.frames[i] - t.frames[0] - 0.5) * dtH / 0.5);
    (bins[b] = bins[b] || []).push((t.xu[i] - t.xu[i - 1]) ** 2 + (t.yu[i] - t.yu[i - 1]) ** 2);
  }
  const m2 = Array.from({ length: Math.max(bins.length, 16) }, (_, b) => bins[b] && bins[b].length >= 5 ? mean(bins[b]) : NaN);
  const lateV = m2.slice(16, 40).filter(Number.isFinite);
  if (lateV.length >= 3 && Number.isFinite(m2[0])) {
    // the extra squared step is (speed × frame)²: its plateau (the mean of the half-hours above half the peak, over a 3-bin
    // running mean) gives the extra speed, and the total excess divided by the plateau how long it lasts
    const late = mean(lateV), ex = m2.slice(0, 16).map(v => Number.isFinite(v) ? v - late : 0);
    const sm = ex.map((_, b) => mean(ex.slice(Math.max(0, b - 1), b + 2))), peak = Math.max(...sm);
    E.burstCurve = m2.slice(0, 24).map(v => v / late);
    if (peak > 0) {
      const top = ex.filter((_, b) => sm[b] >= 0.5 * peak), plateau = Math.max(1e-9, mean(top));
      E.burstV = Math.sqrt(plateau) / dtH;
      E.burstT = ex.reduce((s, v) => s + Math.max(0, v) * 0.5, 0) / plateau + 0.25;
    } else { E.burstV = 0; E.burstT = 0; }
    how.burstT = how.burstV = `${daughters.length} daughters, movement after birth vs 8–20 h`;
  }
  // measurement noise: jitter of red and green about a curve through the frames either side, as a % of the
  // track's range, allowing for the simulator's shot-like noise (larger on brighter frames)
  const nz = [];
  for (const t of tracks) for (const k of ['red', 'green']) {
    const c = S.ch[k], a = c && t.ch[c];
    if (!a || t.n < 8) continue;
    const lo = Math.min(...a), rg = Math.max(...a) - lo;
    if (!(rg > 0)) continue;
    for (let i = 2; i < t.n - 2; i++) {
      if (t.frames[i + 2] - t.frames[i - 2] !== 4) continue;
      // predicted from two frames either side by a cubic through them, which follows a rising or falling signal
      const d = a[i] - (-a[i - 2] + 4 * a[i - 1] + 4 * a[i + 1] - a[i + 2]) / 6, v = (a[i] - lo) / rg;
      nz.push(d * d / (1.944 * rg * rg * (0.02 + v)));   // var(d) = (1 + 34/36) σ²
    }
  }
  if (nz.length > 20) { E.noise = 100 * Math.sqrt(median(nz) / 0.455); how.noise = 'frame-to-frame jitter (approximate)'; }   // median of χ²₁ = 0.455 × mean
  E.frameMin = S.dt; how.frameMin = 'time step';
  E.how = how;
  return E;
}
const SIMC = { conf: NaN };   // confluence (%) for the crowding correction; NaN = none
function viewSim(el) {
  const E = simEstimate(), dtH = S.dt / 60;
  const ROWS = [['T0', 'G1 duration', 'h'], ['T1', 'G1/S duration', 'h'], ['T2', 'S duration', 'h'], ['T3', 'G2/M duration', 'h'],
    ['D', 'Motility coefficient D', 'µm²/h'], ['hurst', 'Hurst exponent', ''], ['burstT', 'Fast migration after birth', 'h'], ['burstV', 'Extra speed in that period', 'µm/h'],
    ['frameMin', 'Frame interval', 'min'], ['noise', 'Measurement noise', '%']];
  const q = new URLSearchParams({ reporter: S.preset });
  for (const [k] of ROWS) if (Number.isFinite(E[k])) q.set(k, simSnap(k, E[k]));
  q.set('record', '1');
  const url = SIM_URL + '?' + q;
  CSV.sim = { name: 'Simulator_settings.csv', text: toCSV(['Setting', 'Estimate', 'Simulator_value', 'Default', 'Unit', 'From'],
    ROWS.map(([k, nm, u]) => [nm, E[k], Number.isFinite(E[k]) ? simSnap(k, E[k]) : '', SIM_DEF[k], u, E.how[k] || 'not estimated'])) };
  const corr = Number.isFinite(SIMC.conf) && Number.isFinite(E.Dapp);
  const confRow = `<div class="ctlrow"><label>Confluence while tracked <input type="number" id="simConf" min="0" max="90" step="5" placeholder="none" value="${Number.isFinite(SIMC.conf) ? SIMC.conf : ''}"> %</label>
    <span class="sub">${corr ? `crowding correction: measured D ${fsig(E.Dapp, 3)} µm²/h, H ${fx(E.Happ, 2)} → free D ${fsig(E.D, 3)}, H ${fx(E.hurst, 2)}${E.outside ? ' (outside the calibrated range: extrapolated)' : ''}`
      : 'area covered by cells; give it to correct D and H for crowding'}</span></div>`;
  const tbl = confRow + `<div class="tblwrap" style="max-height:none"><table class="tbl"><thead><tr><th>setting</th><th>estimate</th><th>in the simulator</th><th>default</th><th style="text-align:left">from</th></tr></thead><tbody>` +
    `<tr><td>Fucci reporter</td><td>${esc($('preset').selectedOptions[0].text)}</td><td>${esc(S.preset)}</td><td>sa</td><td style="text-align:left">Reporter setting</td></tr>` +
    ROWS.map(([k, nm, u]) => `<tr><td>${nm}${u ? ` (${u})` : ''}</td><td>${Number.isFinite(E[k]) ? fsig(E[k], 3) : '–'}</td><td>${Number.isFinite(E[k]) ? simSnap(k, E[k]) : '<span class="sub">default</span>'}</td><td>${SIM_DEF[k]}</td><td style="text-align:left">${esc(E.how[k] || (k.startsWith('T') ? 'needs complete cycles' : 'not enough data'))}</td></tr>`).join('') +
    `</tbody></table></div>`;
  const note = `${E.nCycles} complete cycle${E.nCycles === 1 ? '' : 's'}${Number.isFinite(E.cycle) ? `, mean ${fx(E.cycle, 1)} h` : ''}. Not measurable from tracks: neighbour alignment, cell radius, crowding and seeding.`;
  // plots: pooled MSD with the fitted power law; burst
  let pM = '', pB = '';
  if (E.msd.length) {
    const xs = E.msd.map(r => r.tau / 60), ys = E.msd.map(r => r.msd), L = E.msdLine;
    pM = svgPlot({ id: 'pSimMSD', w: 420, h: 260, x: { min: xs[0], max: xs[xs.length - 1], log: true, label: 'Time window τ (h)' }, y: { min: Math.min(...ys) / 1.2, max: Math.max(...ys) * 1.2, log: true, label: 'MSD (µm²)' },
      layers: [{ pts: true, x: xs, y: ys, c: col('grey'), r: 1.6 }, { pts: true, x: E.msdFit.map(r => r.tau / 60), y: E.msdFit.map(r => r.msd), c: col('accent'), r: 2.2 },
        ...(L ? [{ line: true, x: [xs[0], xs[xs.length - 1]], y: [Math.exp(L.icpt) * xs[0] ** L.slope, Math.exp(L.icpt) * xs[xs.length - 1] ** L.slope], c: col('fit'), dash: '6 4', w: 1.6 }] : [])],
      m: { l: 52, r: 12, t: 10, b: 40 } });
  }
  if (E.burstCurve) {
    const xs = E.burstCurve.map((_, b) => (b + 0.5) * 0.5);
    pB = svgPlot({ id: 'pSimBurst', w: 420, h: 260, x: { min: 0, max: xs[xs.length - 1] + 0.25, label: 'Time since birth (h)' }, y: { min: 0, max: Math.max(2, ...E.burstCurve.filter(Number.isFinite)) * 1.1, label: 'Movement per frame (× later)' },
      layers: [{ segs: [[0, 1, 99, 1, col('grey')]], w: 1, dash: '3 3' }, { line: true, x: xs, y: E.burstCurve, c: col('accent'), w: 1.6 }, { pts: true, x: xs, y: E.burstCurve, c: col('accent'), r: 2 },
        ...(E.burstT > 0 ? [{ segs: [[E.burstT, 0, E.burstT, 99, col('fit')]], w: 1, dash: '6 4' }] : [])],
      note: Number.isFinite(E.burstV) ? `${fx(E.burstT, 1)} h at +${fx(E.burstV, 1)} µm/h` : '' });
  }
  el.innerHTML = card('Simulator settings from these tracks', '', csvTool('sim') ,
    `<p class="hint" style="margin:0 0 8px">${note}</p>${tbl}<div class="simgo"><a class="subbtn primary" href="${esc(url)}" target="_blank" rel="noopener">Open in the simulator</a>
     <span class="hint">with these settings, recording tracks to compare here</span></div>`) +
    `<div class="grid2">${pM ? card('Motility', Number.isFinite(E.D) ? `MSD = 4D·τ<sup>2H</sup>: D = ${fsig(E.D, 3)} µm²/h, H = ${fx(E.hurst, 2)} · blue: fitted` : 'pooled MSD', figTools('pSimMSD', 'Sim_MSD'), pM) : ''}${pB ? card('Dispersal after division', 'daughters\' mean squared step against 8–20 h after birth', figTools('pSimBurst', 'Sim_burst'), pB) : ''}</div>`;
  $('simConf').onchange = e => { const v = parseFloat(e.target.value); SIMC.conf = Number.isFinite(v) ? Math.max(0, Math.min(90, v)) : NaN; dirty.add('sim'); render(); };
}
