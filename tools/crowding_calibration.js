// Crowding calibration for the Simulator settings tab (the CROWD table in app.js).
// Load this after abm.js in the Fucci simulator page, with the grid in the URL, e.g. (headless Chromium, file://):
//   index.html?D=10,25,50,100,200&H=0.5,0.65,0.75,0.9&N=113,565,1130,1695,2260,2825,3390,3955,4520,5085
// Each run spreads N0 cells evenly at the start of a 100 h cycle (so none divide), lets them settle for 2 h, tracks 1500 of
// them for 24 h at 20 min, and measures D and H as the analysis page does. Every result is logged as a CAL line:
// average the runs for each D, H and N0, and divide the apparent D by the true D, to rebuild the table.
function linfit(x, y) { const n = x.length, mx = x.reduce((a, b) => a + b) / n, my = y.reduce((a, b) => a + b) / n; let sxy = 0, sxx = 0; for (let i = 0; i < n; i++) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) ** 2; } const slope = sxy / sxx; return { slope, icpt: my - slope * mx }; }
function cover() { let s = 0; for (let i = 0; i < n; i++) s += RAD[i] * RAD[i]; return Math.PI * s / (W * H); }
function runOne(D, h, N0, hours) {
  Object.assign(P, { D, hurst: h, N0, layout: 'uniform', boundary: 'periodic', sync: 'sync', T0: 40, T1: 10, T2: 30, T3: 20, burstT: 0, autoPause: false,
    record: false, nTrack: 1500, frameMin: 20, align: 1 });
  FBM = fitFBM(P.hurst); computeTheory(); reset();
  for (let k = 0; k < 2 / DT; k++) step();   // settle
  P.record = true; startRecording();
  let cs = 0, cn = 0;
  const steps = Math.round(hours / DT);
  for (let k = 0; k < steps; k++) { step(); if (k % 20 === 0) { cs += cover(); cn++; } }
  rec.on = false;
  // tracks from the rows: id, frame, ux, uy
  const T = new Map();
  for (let r = 0; r < rec.rows.length; r += REC_F) { const id = rec.rows[r]; if (!T.has(id)) T.set(id, []); T.get(id).push([rec.rows[r + 1], rec.rows[r + 2], rec.rows[r + 3]]); }
  const sum = [], cnt = [];
  for (const pts of T.values()) for (let i = 0; i < pts.length; i++) for (let j = i + 1; j < pts.length; j++) {
    const u = pts[j][0] - pts[i][0]; sum[u] = (sum[u] || 0) + (pts[j][1] - pts[i][1]) ** 2 + (pts[j][2] - pts[i][2]) ** 2; cnt[u] = (cnt[u] || 0) + 1;
  }
  const dtH = 20 / 60, lens = [...T.values()].map(p => (p.length - 1) * dtH).sort((a, b) => a - b), med = lens[lens.length >> 1];
  const xs = [], ys = [];
  for (let u = 1; u < sum.length; u++) { const tau = u * dtH; if (cnt[u] && tau >= Math.min(1, 2 * dtH) - 1e-9 && tau <= Math.max(2, med / 4) + 1e-9) { xs.push(Math.log(tau)); ys.push(Math.log(sum[u] / cnt[u])); } }
  const f = linfit(xs, ys);
  return { D, h, N0, cells: n, cover: cs / cn, Dapp: Math.exp(f.icpt) / 4, Happ: f.slope / 2 };
}
setTimeout(() => {
  const q = new URLSearchParams(location.search), Ds = q.get('D').split(',').map(Number), Hs = q.get('H').split(',').map(Number), Ns = q.get('N').split(',').map(Number);
  running = false;
  for (const D of Ds) for (const h of Hs) for (const N0 of Ns) {
    const t0 = performance.now(), r = runOne(D, h, N0, +(q.get('hours') || 24));
    console.log('CAL ' + JSON.stringify(r) + ' ms ' + Math.round(performance.now() - t0));
  }
  console.log('CAL done');
}, 500);
