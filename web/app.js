'use strict';

const BOX = 2.0;            // box is BOX x BOX metres
const DT = 1 / 60;
const SEED = 1234;
const HISTORY = 600;        // frames kept in the plots (10 s)
const COLORS = ['#d9822b', '#2f6fb3'];
const NAMES = ['PBD', 'XPBD'];

const $ = (id) => document.getElementById(id);
const ui = {
  scenario: $('scenario'), n: $('n'), radius: $('radius'), gravity: $('gravity'),
  substeps: $('substeps'), iterations: $('iterations'), k: $('k'), kcorr: $('kcorr'), alpha: $('alpha'),
};

let ex = null;
let running = true;
const hist = [makeHist(), makeHist()];
const stepMs = [0, 0];
let pressScale = 1;

function makeHist() {
  return { ke: [], maxPen: [], meanPen: [], floor: [] };
}

async function loadWasm() {
  const url = 'solver.wasm';
  let inst;
  try {
    inst = await WebAssembly.instantiateStreaming(fetch(url), {});
  } catch (e) {
    const buf = await (await fetch(url)).arrayBuffer();
    inst = await WebAssembly.instantiate(buf, {});
  }
  return inst.instance.exports;
}

// ---- parameters ------------------------------------------------------------

function alphaValue() {
  const v = parseFloat(ui.alpha.value);
  return v <= parseFloat(ui.alpha.min) ? 0 : Math.pow(10, v);
}

function readParams() {
  return {
    scenario: ui.scenario.value,
    n: parseInt(ui.n.value, 10),
    radius: parseFloat(ui.radius.value),
    gravity: parseFloat(ui.gravity.value),
    S: parseInt(ui.substeps.value, 10),
    I: parseInt(ui.iterations.value, 10),
    k: parseFloat(ui.k.value),
    kcorr: ui.kcorr.checked ? 1 : 0,
    alpha: alphaValue(),
  };
}

function updateLabels() {
  const p = readParams();
  $('n_out').textContent = p.n;
  $('radius_out').textContent = p.radius.toFixed(4);
  $('gravity_out').textContent = p.gravity.toFixed(2);
  $('substeps_out').textContent = p.S;
  $('iterations_out').textContent = p.I;
  $('k_out').textContent = p.k.toFixed(2);
  $('kcorr_out').textContent = ex ? 'k′=' + ex.ps_k_eff(p.k, p.kcorr ? p.I : 1).toFixed(3) : '';
  $('alpha_out').textContent = p.alpha === 0 ? '0' : p.alpha.toExponential(1);
}

function applyParams() {
  const p = readParams();
  ex.ps_set_params(0, 0, p.S, p.I, DT, p.gravity, p.k, p.kcorr, 0);
  ex.ps_set_params(1, 1, p.S, p.I, DT, p.gravity, 1, 0, p.alpha);
  updateLabels();
}

function reset() {
  const p = readParams();
  const lift = p.scenario === 'drop' ? 0.15 : 0;
  const vspread = p.scenario === 'gas' ? 1.5 : 0;
  for (let w = 0; w < 2; ++w) {
    ex.ps_init(w, p.n, p.radius, BOX, BOX, SEED, vspread, lift);
    hist[w] = makeHist();
  }
  applyParams();
  pressScale = 1;
  draw();
}

// ---- simulation ------------------------------------------------------------

function metrics(w) {
  const m = new Float32Array(ex.memory.buffer, ex.ps_metrics(w), 6);
  return { ke: m[0], pe: m[1], maxPen: m[2], meanPen: m[3], floor: m[4], contacts: m[5] };
}

function stepAll() {
  const r = parseFloat(ui.radius.value);
  for (let w = 0; w < 2; ++w) {
    const t0 = performance.now();
    ex.ps_step(w);
    const dt = performance.now() - t0;
    stepMs[w] = stepMs[w] * 0.9 + dt * 0.1;
    const m = metrics(w);
    const h = hist[w];
    push(h.ke, m.ke);
    push(h.maxPen, 100 * m.maxPen / r);
    push(h.meanPen, 100 * m.meanPen / r);
    push(h.floor, m.floor);
  }
}

function push(arr, v) {
  arr.push(v);
  if (arr.length > HISTORY) arr.shift();
}

// ---- drawing ---------------------------------------------------------------

function fitCanvas(c) {
  const dpr = window.devicePixelRatio || 1;
  const w = Math.round(c.clientWidth * dpr), h = Math.round(c.clientHeight * dpr);
  if (c.width !== w || c.height !== h) { c.width = w; c.height = h; }
  return dpr;
}

function shade(t) {
  // light grey-blue -> deep ink
  t = Math.max(0, Math.min(1, t));
  const a = [226, 231, 238], b = [24, 38, 64];
  const c = a.map((v, i) => Math.round(v + (b[i] - v) * t));
  return `rgb(${c[0]},${c[1]},${c[2]})`;
}

function drawWorld(w) {
  const c = $('c' + w);
  fitCanvas(c);
  const ctx = c.getContext('2d');
  const s = c.width / BOX;
  ctx.clearRect(0, 0, c.width, c.height);

  const n = ex.ps_count(w);
  const xs = new Float32Array(ex.memory.buffer, ex.ps_x(w), n);
  const ys = new Float32Array(ex.memory.buffer, ex.ps_y(w), n);
  const pr = new Float32Array(ex.memory.buffer, ex.ps_press(w), n);
  const r = parseFloat(ui.radius.value) * s;
  const g = Math.max(parseFloat(ui.gravity.value), 1e-6);

  // Bucket by colour to keep fillStyle switches down.
  const buckets = 12;
  const paths = Array.from({ length: buckets }, () => new Path2D());
  for (let i = 0; i < n; ++i) {
    const t = Math.sqrt(pr[i] / g / pressScale);   // sqrt: spread the low end
    const b = Math.min(buckets - 1, Math.floor(t * buckets));
    const px = xs[i] * s, py = c.height - ys[i] * s;
    paths[b].moveTo(px + r, py);
    paths[b].arc(px, py, r, 0, Math.PI * 2);
  }
  for (let b = 0; b < buckets; ++b) {
    ctx.fillStyle = shade((b + 0.5) / buckets);
    ctx.fill(paths[b]);
  }
  ctx.strokeStyle = COLORS[w];
  ctx.lineWidth = 2;
  ctx.strokeRect(1, 1, c.width - 2, c.height - 2);
}

function updatePressScale() {
  // Shared scale across both worlds so shading is comparable; smoothed max in particle weights.
  const g = Math.max(parseFloat(ui.gravity.value), 1e-6);
  let mx = 1e-9;
  for (let w = 0; w < 2; ++w) {
    const n = ex.ps_count(w);
    const pr = new Float32Array(ex.memory.buffer, ex.ps_press(w), n);
    for (let i = 0; i < n; ++i) mx = Math.max(mx, pr[i] / g);
  }
  pressScale = pressScale * 0.95 + mx * 0.05;
}

function fmt(v, d = 3) {
  if (v === 0) return '0';
  const a = Math.abs(v);
  return (a >= 1e4 || a < 1e-3) ? v.toExponential(2) : v.toFixed(d);
}

function drawStats(w) {
  const m = metrics(w);
  const r = parseFloat(ui.radius.value);
  const rows = [
    ['KE (J)', fmt(m.ke)],
    ['max overlap', (100 * m.maxPen / r).toFixed(2) + ' % r'],
    ['mean overlap', (100 * m.meanPen / r).toFixed(2) + ' % r'],
    ['floor / weight', m.floor.toFixed(3)],
    ['contacts', m.contacts.toFixed(0)],
    ['step', stepMs[w].toFixed(2) + ' ms'],
  ];
  $('s' + w).innerHTML = rows.map(([k, v]) => `<span>${k}</span><span>${v}</span>`).join('');
}

const STRIPS = [
  { key: 'ke', title: 'Kinetic energy (J, log)', log: true },
  { key: 'maxPen', title: 'Max overlap (% r)' },
  { key: 'meanPen', title: 'Mean overlap (% r)' },
  { key: 'floor', title: 'Floor force / weight', ref: 1 },
];

function drawPlots() {
  const c = $('plot');
  const dpr = fitCanvas(c);
  const ctx = c.getContext('2d');
  ctx.clearRect(0, 0, c.width, c.height);
  const padL = 58 * dpr, padR = 8 * dpr, gap = 10 * dpr, titleH = 14 * dpr;
  const stripH = (c.height - gap * (STRIPS.length - 1)) / STRIPS.length;
  ctx.font = `${11 * dpr}px system-ui, sans-serif`;

  STRIPS.forEach((st, si) => {
    const top = si * (stripH + gap);
    const y0 = top + titleH, y1 = top + stripH;
    const x0 = padL, x1 = c.width - padR;
    const tf = st.log ? (v) => Math.log10(Math.max(v, 1e-6)) : (v) => v;

    let lo = Infinity, hi = -Infinity;
    for (let w = 0; w < 2; ++w) for (const v of hist[w][st.key]) { const t = tf(v); lo = Math.min(lo, t); hi = Math.max(hi, t); }
    if (st.ref !== undefined) { lo = Math.min(lo, st.ref); hi = Math.max(hi, st.ref); }
    if (!isFinite(lo)) { lo = 0; hi = 1; }
    if (hi - lo < 1e-9) { hi += 0.5; lo -= 0.5; }
    const pad = (hi - lo) * 0.08; lo -= pad; hi += pad;
    if (!st.log && st.ref === undefined && lo < 0 && hist[0][st.key].every((v) => v >= 0)) lo = 0;
    const Y = (v) => y1 - (tf(v) - lo) / (hi - lo) * (y1 - y0);
    const X = (i) => x0 + i / (HISTORY - 1) * (x1 - x0);

    ctx.fillStyle = '#1d2430';
    ctx.textAlign = 'left'; ctx.textBaseline = 'top';
    ctx.fillText(st.title, x0, top);
    ctx.strokeStyle = '#e4e8ee'; ctx.lineWidth = 1;
    ctx.strokeRect(x0, y0, x1 - x0, y1 - y0);

    ctx.fillStyle = '#667085'; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
    const lab = (t) => st.log ? '1e' + t.toFixed(0) : fmt(t, 2);
    ctx.fillText(lab(hi), x0 - 4 * dpr, y0 + 6 * dpr);
    ctx.fillText(lab(lo), x0 - 4 * dpr, y1 - 6 * dpr);

    if (st.ref !== undefined) {
      ctx.strokeStyle = '#b8c0cc'; ctx.setLineDash([4 * dpr, 4 * dpr]);
      ctx.beginPath(); ctx.moveTo(x0, Y(st.ref)); ctx.lineTo(x1, Y(st.ref)); ctx.stroke();
      ctx.setLineDash([]);
    }

    ctx.save();
    ctx.beginPath(); ctx.rect(x0, y0, x1 - x0, y1 - y0); ctx.clip();
    for (let w = 0; w < 2; ++w) {
      const a = hist[w][st.key];
      const off = HISTORY - a.length;
      ctx.strokeStyle = COLORS[w]; ctx.lineWidth = 1.5 * dpr;
      ctx.beginPath();
      a.forEach((v, i) => (i ? ctx.lineTo(X(i + off), Y(v)) : ctx.moveTo(X(i + off), Y(v))));
      ctx.stroke();
    }
    ctx.restore();
  });
}

function draw() {
  updatePressScale();
  drawWorld(0); drawWorld(1);
  drawStats(0); drawStats(1);
  drawPlots();
}

function frame() {
  if (running) { stepAll(); draw(); }
  requestAnimationFrame(frame);
}

// ---- wiring ----------------------------------------------------------------

async function main() {
  ex = await loadWasm();

  for (const id of ['substeps', 'iterations', 'k', 'kcorr', 'alpha', 'gravity'])
    ui[id].addEventListener('input', applyParams);
  for (const id of ['n', 'radius'])
    ui[id].addEventListener('input', () => { updateLabels(); });
  for (const id of ['n', 'radius'])
    ui[id].addEventListener('change', reset);
  ui.scenario.addEventListener('change', () => {
    ui.gravity.value = ui.scenario.value === 'gas' ? 0 : 9.81;
    reset();
  });
  $('reset').addEventListener('click', reset);
  $('run').addEventListener('click', () => {
    running = !running;
    $('run').textContent = running ? 'Pause' : 'Run';
  });
  $('stepBtn').addEventListener('click', () => {
    running = false; $('run').textContent = 'Run';
    stepAll(); draw();
  });
  window.addEventListener('resize', draw);

  reset();
  requestAnimationFrame(frame);
}

main().catch((e) => {
  document.querySelector('main').insertAdjacentHTML('afterbegin',
    `<p class="panel" style="color:#b42318">Failed to load solver.wasm: ${e}</p>`);
});
