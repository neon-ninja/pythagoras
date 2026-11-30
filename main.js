import { buildGeometry, FlipFluid, hexLattice, sampleSDF } from './sim.js';

/* ------------------------------------------------------------------ constants */

const C_SIM = 5;            // hypotenuse length in simulation units
const H = 0.1;              // grid cell size
const GRAVITY = 22;         // sim units / s²
const DT = 1 / 60;
const STEP = { substeps: 2, pressureIters: 30, tolerance: 1e-3, densityIters: 15, separationIters: 1, flipRatio: 0.9 };
const KERNEL = 1.25 * H;    // radius used to draw the water surface
const FILL_TIME = 2.8;
const ROT_TIME = 4.2;

const PRESETS = [
  { label: '3 · 4 · 5', a: 4, b: 3, c: 5 },
  { label: '5 · 12 · 13', a: 12, b: 5, c: 13 },
  { label: '8 · 15 · 17', a: 15, b: 8, c: 17 },
  { label: '1 · 1 · √2', a: 1, b: 1, c: Math.SQRT2, sq: [1, 1, 2] },
];

const STEPS = [
  'Triangle',
  'Squares per side',
  'Fill with water',
  'Start rotating around ×',
  'Water filled is now on top and…',
  '…starts flowing',
  'Water that used to fill <i>c</i>² is exactly the right amount to fill <i>a</i>² + <i>b</i>²',
];
const STEP_BACK = 'And back again: <i>a</i>² + <i>b</i>² holds exactly enough to refill <i>c</i>²';

/* ------------------------------------------------------------------ DOM */

const $ = (id) => document.getElementById(id);
const canvas = $('view');
const ctx = canvas.getContext('2d');
const wrap = $('wrap');
const btnFlip = $('flip'), btnPause = $('pause'), btnReplay = $('replay');
const capNum = $('capNum'), capText = $('capText');
const angleInput = $('angle'), angleOut = $('angleOut');
const meters = {};
for (const k of ['a', 'b', 'c']) {
  const el = $('m-' + k);
  meters[k] = { fill: el.querySelector('.fill'), val: el.querySelector('.val') };
}

const stepsEl = $('steps');
STEPS.forEach((s) => {
  const li = document.createElement('li');
  li.innerHTML = s;
  stepsEl.appendChild(li);
});

const presetsEl = $('presets');
PRESETS.forEach((p, i) => {
  const b = document.createElement('button');
  b.textContent = p.label;
  b.addEventListener('click', () => setShape(presetAngle(p), i));
  presetsEl.appendChild(b);
});

/* ------------------------------------------------------------------ helpers */

const clamp = (x, a, b) => (x < a ? a : x > b ? b : x);
const easeInOut = (u) => (u < 0.5 ? 4 * u * u * u : 1 - Math.pow(-2 * u + 2, 3) / 2);
const presetAngle = (p) => (Math.atan2(p.b, p.a) * 180) / Math.PI;

function hexToRgb(hex) {
  const m = hex.trim().replace('#', '');
  const v = parseInt(m.length === 3 ? m.replace(/./g, (c) => c + c) : m, 16);
  return [(v >> 16) & 255, (v >> 8) & 255, v & 255];
}

let theme = {};
function readTheme() {
  const cs = getComputedStyle(document.documentElement);
  const g = (n) => cs.getPropertyValue(n).trim();
  theme = {
    ink: g('--ink'), muted: g('--muted'), water: g('--water'), accent: g('--accent'),
    glass: g('--glass'), bg: g('--bg'),
    waterRgb: hexToRgb(g('--water')), deepRgb: hexToRgb(g('--water-deep')),
  };
}
readTheme();
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', readTheme);

/* ------------------------------------------------------------------ world */

let geom, sim, fillPts, fillTarget, unitArea, display, presetIndex = 0;
let rd; // render data

function setShape(thetaDeg, pIndex = -1) {
  presetIndex = pIndex;
  angleInput.value = thetaDeg.toFixed(1);
  angleOut.textContent = thetaDeg.toFixed(1) + '°';
  [...presetsEl.children].forEach((b, i) => b.setAttribute('aria-pressed', String(i === pIndex)));

  geom = buildGeometry(thetaDeg, { c: C_SIM, h: H });
  sim = new FlipFluid(geom, { maxParticles: 16000 });

  // Water: exactly what fills square c² (a packed lattice of particles, bottom row first).
  // Packed 2% tighter than rest: standing water settles about that much under its own
  // weight, and a² and b² have sharp tips where even 1% too little would show.
  const r = sim.r, sqC = geom.squares.c;
  fillPts = hexLattice(0, geom.width, sqC.S[1] - C_SIM + r, sqC.S[1], sim.spacing / Math.sqrt(1.02), (x, y) =>
    sampleSDF(geom.sdf, x, y) < -0.9 * r && geom.classify(x, y) === 0 &&
    (x - sqC.S[0]) * sqC.n[0] + (y - sqC.S[1]) * sqC.n[1] >= 0.9 * r);
  fillTarget = fillPts.length / 2;
  unitArea = (C_SIM * C_SIM) / fillTarget; // area of water each particle stands for
  sim.setCapacity(fillTarget);

  // Numbers shown in the panel
  if (pIndex >= 0) {
    const p = PRESETS[pIndex];
    const sq = p.sq ?? [p.a * p.a, p.b * p.b, p.c * p.c];
    display = { k: p.c / C_SIM, sq, digits: 0 };
  } else {
    const th = (thetaDeg * Math.PI) / 180;
    const c = 10;
    display = { k: c / C_SIM, sq: [(c * Math.cos(th)) ** 2, (c * Math.sin(th)) ** 2, c * c], digits: 1 };
  }
  const f = (x) => x.toFixed(display.digits);
  $('eqNums').textContent = `${f(display.sq[0])} + ${f(display.sq[1])} = ${f(display.sq[2])}`;

  rd = buildRenderData();
  layout();
  resetStory(1);
}

/* ------------------------------------------------------------------ water rendering */

function splat(x, y, R, dens, spd, sp, nxNodes, nyNodes, hr) {
  const inv = 1 / hr, R2 = R * R, iR2 = 1 / R2;
  const i0 = Math.max(0, Math.ceil((x - R) * inv)), i1 = Math.min(nxNodes - 1, Math.floor((x + R) * inv));
  const j0 = Math.max(0, Math.ceil((y - R) * inv)), j1 = Math.min(nyNodes - 1, Math.floor((y + R) * inv));
  for (let j = j0; j <= j1; j++) {
    const dy = j * hr - y, dy2 = dy * dy, row = j * nxNodes;
    for (let i = i0; i <= i1; i++) {
      const dx = i * hr - x, d2 = dx * dx + dy2;
      if (d2 >= R2) continue;
      const q = 1 - d2 * iR2, w = q * q * q;
      dens[row + i] += w;
      if (spd) spd[row + i] += w * sp;
    }
  }
}

function buildRenderData() {
  const sdf = geom.sdf, nxN = sdf.snx, nyN = sdf.sny, hr = sdf.hs, N = nxN * nyN;
  const cov = new Float32Array(N);
  // How much "full water" each node would see — normalises the surface near walls.
  const virt = hexLattice(0, geom.width, 0, geom.height, sim.spacing, (x, y) => sampleSDF(sdf, x, y) < -0.9 * sim.r);
  for (let i = 0; i < virt.length; i += 2) splat(virt[i], virt[i + 1], KERNEL, cov, null, 0, nxN, nyN, hr);
  let sum = 0, cnt = 0;
  for (let k = 0; k < N; k++) if (sdf.d[k] < -(KERNEL + hr)) { sum += cov[k]; cnt++; }
  const rho0 = sum / cnt;

  const inside = [], edge = [], mirror = [];
  for (let j = 0; j < nyN; j++) {
    for (let i = 0; i < nxN; i++) {
      const k = j * nxN + i, d = sdf.d[k];
      if (d < 0) { inside.push(k); continue; }
      if (d > 2.5 * hr) continue;
      // nodes just outside a wall copy a node just inside, so the clip edge is crisp
      for (const extra of [1, 2, 3]) {
        const x = i * hr - sdf.gx[k] * (d + extra * hr), y = j * hr - sdf.gy[k] * (d + extra * hr);
        const ii = Math.round(x / hr), jj = Math.round(y / hr);
        if (ii < 0 || jj < 0 || ii >= nxN || jj >= nyN) break;
        const kk = jj * nxN + ii;
        if (sdf.d[kk] < 0) { edge.push(k); mirror.push(kk); break; }
      }
    }
  }
  const covFloor = 0.3 * rho0;
  const invCov = new Float32Array(N);
  for (let k = 0; k < N; k++) invCov[k] = 1 / Math.max(cov[k], covFloor);

  const off = document.createElement('canvas');
  off.width = nxN; off.height = nyN;
  const offCtx = off.getContext('2d');
  return {
    nxN, nyN, hr, inside: Int32Array.from(inside), edge: Int32Array.from(edge), mirror: Int32Array.from(mirror),
    invCov, dens: new Float32Array(N), spd: new Float32Array(N),
    img: offCtx.createImageData(nxN, nyN), off, offCtx, dirty: true,
  };
}

function updateWaterTexture() {
  const { nxN, nyN, hr, dens, spd, inside, edge, mirror, invCov, img } = rd;
  dens.fill(0); spd.fill(0);
  const pos = sim.pos, vel = sim.vel;
  for (let i = 0; i < sim.numParticles; i++) {
    const vx = vel[2 * i], vy = vel[2 * i + 1];
    splat(pos[2 * i], pos[2 * i + 1], KERNEL, dens, spd, Math.sqrt(vx * vx + vy * vy), nxN, nyN, hr);
  }
  const px = img.data;
  const [wr, wg, wb] = theme.waterRgb;
  for (let n = 0; n < inside.length; n++) {
    const k = inside[n];
    const rho = dens[k] * invCov[k];
    let a = clamp((rho - 0.36) / 0.26, 0, 1);
    a = a * a * (3 - 2 * a);
    const o = 4 * k;
    if (a === 0) { px[o + 3] = 0; continue; }
    // fast-moving water turns a little foamy
    const sp = dens[k] > 1e-6 ? spd[k] / dens[k] : 0;
    const foam = clamp((sp - 4) / 14, 0, 0.55);
    px[o] = wr + (255 - wr) * foam;
    px[o + 1] = wg + (255 - wg) * foam;
    px[o + 2] = wb + (255 - wb) * foam;
    px[o + 3] = 255 * a;
  }
  for (let n = 0; n < edge.length; n++) {
    const o = 4 * edge[n], s = 4 * mirror[n];
    px[o] = px[s]; px[o + 1] = px[s + 1]; px[o + 2] = px[s + 2]; px[o + 3] = px[s + 3];
  }
  rd.offCtx.putImageData(img, 0, 0);
}

/* ------------------------------------------------------------------ view */

const view = { dpr: 1, w: 0, h: 0, scale: 1, cx: 0, cy: 0 };

function layout() {
  const rect = wrap.getBoundingClientRect();
  view.dpr = Math.min(window.devicePixelRatio || 1, 2);
  view.w = Math.max(1, Math.round(rect.width * view.dpr));
  view.h = Math.max(1, Math.round(rect.height * view.dpr));
  canvas.width = view.w;
  canvas.height = view.h;
  if (!geom) return;
  let R = 0;
  for (const p of geom.outer) R = Math.max(R, Math.hypot(p[0] - geom.G[0], p[1] - geom.G[1]));
  const bottomPad = (tiltBtn.hidden ? 34 : 50) * view.dpr; // room for the hint row
  view.scale = Math.min(view.w, view.h - bottomPad) / 2 / (R * 1.05);
  view.cx = view.w / 2;
  view.cy = (view.h - bottomPad) / 2;
}
new ResizeObserver(layout).observe(wrap);

function bodyTransform() {
  const s = view.scale, c = Math.cos(state.theta), sn = Math.sin(state.theta);
  const a = s * c, b = -s * sn, cc = -s * sn, d = -s * c;
  const G = geom.G;
  return [a, b, cc, d, view.cx - (a * G[0] + cc * G[1]), view.cy - (b * G[0] + d * G[1])];
}
function toScreen(p, m) {
  return [m[0] * p[0] + m[2] * p[1] + m[4], m[1] * p[0] + m[3] * p[1] + m[5]];
}
function polyPath(poly) {
  ctx.moveTo(poly[0][0], poly[0][1]);
  for (let i = 1; i < poly.length; i++) ctx.lineTo(poly[i][0], poly[i][1]);
  ctx.closePath();
}

function draw() {
  const m = bodyTransform();
  const px = 1 / view.scale; // one device pixel in body units
  const dpr = view.dpr;
  ctx.setTransform(1, 0, 0, 1, 0, 0);
  ctx.clearRect(0, 0, view.w, view.h);

  const st = state.stage;
  const squaresAlpha = st >= 1 ? (st === 1 ? clamp(state.stageT / 0.8, 0, 1) : 1) : 0;
  const triProgress = st === 0 ? clamp(state.stageT / 0.9, 0, 1) : 1;

  ctx.setTransform(...m);
  ctx.lineJoin = 'round';
  ctx.lineCap = 'round';

  // squares and triangle: faint glass
  if (squaresAlpha > 0) {
    ctx.globalAlpha = squaresAlpha;
    ctx.fillStyle = theme.glass;
    ctx.beginPath();
    polyPath(geom.outer);
    ctx.fill();
    ctx.globalAlpha = 1;
  }

  // water, clipped to the container
  if (sim.numParticles > 0) {
    if (rd.dirty) { updateWaterTexture(); rd.dirty = false; }
    ctx.save();
    ctx.beginPath();
    polyPath(geom.outer);
    ctx.clip();
    ctx.imageSmoothingEnabled = true;
    ctx.imageSmoothingQuality = 'high';
    ctx.drawImage(rd.off, -rd.hr / 2, -rd.hr / 2, rd.nxN * rd.hr, rd.nyN * rd.hr);
    ctx.restore();
  }

  // squares: dotted outlines, as in the sketch
  if (squaresAlpha > 0) {
    ctx.globalAlpha = squaresAlpha;
    ctx.strokeStyle = theme.ink;
    ctx.lineWidth = 2.6 * dpr * px;
    ctx.setLineDash([0, 7 * dpr * px]);
    for (const k of ['a', 'b', 'c']) {
      ctx.beginPath();
      polyPath(geom.squares[k].poly);
      ctx.stroke();
    }
    ctx.setLineDash([]);
    ctx.globalAlpha = 1;
  }

  // triangle: drawn complete, and water passes straight through it
  const tri = geom.tri;
  ctx.strokeStyle = theme.ink;
  ctx.lineWidth = 2.6 * dpr * px;
  if (triProgress < 1) {
    const L = geom.c + geom.a + geom.b;
    ctx.setLineDash([L * triProgress, L]);
  }
  ctx.beginPath();
  polyPath(tri);
  ctx.stroke();
  ctx.setLineDash([]);

  // labels, drawn upright in the body frame (they turn with the figure)
  ctx.setTransform(1, 0, 0, 1, 0, 0);
  const s = view.scale;
  const sideFont = clamp(0.36 * s, 12 * dpr, 30 * dpr);
  const G = geom.G;
  const sideLabel = (p, q, txt) => {
    const mid = [(p[0] + q[0]) / 2, (p[1] + q[1]) / 2];
    const dx = G[0] - mid[0], dy = G[1] - mid[1], l = Math.hypot(dx, dy);
    const off = Math.min(0.32, l * 0.55);
    text(toScreen([mid[0] + (dx / l) * off, mid[1] + (dy / l) * off], m), txt, sideFont, theme.ink, triProgress);
  };
  sideLabel(geom.P, geom.R, 'a');
  sideLabel(geom.R, geom.Q, 'b');
  sideLabel(geom.P, geom.Q, 'c');
  if (squaresAlpha > 0) {
    for (const k of ['a', 'b', 'c']) {
      const sq = geom.squares[k];
      const f = clamp(0.32 * sq.L * s, 13 * dpr, 46 * dpr);
      text(toScreen(sq.center, m), k, f, theme.ink, squaresAlpha * 0.8, true);
    }
  }

  // rotation centre: green ×
  const gc = toScreen(G, m);
  const xr = clamp(0.13 * s, 6 * dpr, 12 * dpr);
  ctx.save();
  ctx.translate(gc[0], gc[1]);
  ctx.rotate(-state.theta);
  ctx.strokeStyle = theme.accent;
  ctx.lineWidth = 3.2 * dpr;
  ctx.lineCap = 'round';
  ctx.globalAlpha = squaresAlpha;
  ctx.beginPath();
  ctx.moveTo(-xr, -xr); ctx.lineTo(xr, xr);
  ctx.moveTo(xr, -xr); ctx.lineTo(-xr, xr);
  ctx.stroke();
  ctx.restore();

  // turning arrow while rotating
  if (state.rot || state.dragging) drawTurnArrow(gc, xr * 2.6);
}

function text(p, label, size, color, alpha, squared = false) {
  if (alpha <= 0) return;
  ctx.save();
  ctx.translate(p[0], p[1]);
  ctx.rotate(-state.theta);
  ctx.globalAlpha = alpha;
  ctx.fillStyle = color;
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  ctx.font = `italic ${size}px "Iowan Old Style", "Palatino Linotype", Palatino, Georgia, serif`;
  if (!squared) {
    ctx.fillText(label, 0, 0);
  } else {
    const w = ctx.measureText(label).width;
    const sup = size * 0.6;
    ctx.fillText(label, -sup * 0.3, 0);
    ctx.font = `${sup}px "Iowan Old Style", "Palatino Linotype", Palatino, Georgia, serif`;
    ctx.fillText('2', w / 2 + sup * 0.05, -size * 0.32);
  }
  ctx.restore();
}

function drawTurnArrow(c, r) {
  const dir = state.omega >= 0 ? 1 : -1;
  const start = -state.theta * 1.5;
  const sweep = 4.6;
  ctx.save();
  ctx.translate(c[0], c[1]);
  ctx.strokeStyle = theme.water;
  ctx.fillStyle = theme.water;
  ctx.lineWidth = 4 * view.dpr;
  ctx.lineCap = 'round';
  ctx.beginPath();
  // screen y is down, so a visually counter-clockwise turn runs to negative angles
  ctx.arc(0, 0, r, start, start - dir * sweep, dir > 0);
  ctx.stroke();
  const e = start - dir * sweep;
  const ex = Math.cos(e) * r, ey = Math.sin(e) * r;
  const tx = Math.sin(e) * dir, ty = -Math.cos(e) * dir; // direction of travel
  const ah = 9 * view.dpr;
  ctx.beginPath();
  ctx.moveTo(ex + tx * ah, ey + ty * ah);
  ctx.lineTo(ex - tx * ah * 0.4 + Math.cos(e) * ah * 0.8, ey - ty * ah * 0.4 + Math.sin(e) * ah * 0.8);
  ctx.lineTo(ex - tx * ah * 0.4 - Math.cos(e) * ah * 0.8, ey - ty * ah * 0.4 - Math.sin(e) * ah * 0.8);
  ctx.closePath();
  ctx.fill();
  ctx.restore();
}

/* ------------------------------------------------------------------ story / state */

const state = {
  stage: 0, stageT: 0, auto: true, free: false, paused: false,
  theta: 0, thetaTarget: 0, omega: 0, alpha: 0,
  rot: null, fill: null, flowT: 0, settleT: 0, finalBack: false,
  dragging: false, lastAngle: 0, worldPrev: 0,
};

function resetStory(stage = 0) {
  sim.clear();
  Object.assign(state, {
    stage, stageT: 0, auto: true, free: false,
    theta: 0, thetaTarget: 0, omega: 0, alpha: 0,
    rot: null, fill: null, flowT: 0, settleT: 0, finalBack: false,
  });
  state.worldPrev = tilt.value;
  tilt.stageRef = tilt.value;
  rd.dirty = true;
  updateCaption();
  updateMeters();
}

function setStage(n) {
  state.stage = n;
  state.stageT = 0;
  tilt.stageRef = tilt.value;
  updateCaption();
}

function enterFreePlay() {
  state.rot = null;
  state.auto = false;
  state.free = true;
  updateCaption();
}

let capHTML = '';
function setCaption(html) {
  if (html === capHTML) return;
  capHTML = html;
  capText.innerHTML = html;
}

function freeCaption() {
  const n = sim.numParticles;
  if (n > 0 && waterSpawned()) {
    if (counts.c < 0.03 * n && counts.a + counts.b > 0.9 * n) return 'The water from <i>c</i>² exactly fills <i>a</i>² + <i>b</i>²';
    if (counts.a + counts.b < 0.03 * n && counts.c > 0.9 * n) return 'All of it fits back in <i>c</i>²';
  }
  return tilt.enabled ? 'Free play: tilt your phone, or drag the figure' : 'Free play: turn the figure any way you like';
}

function updateCaption() {
  const n = state.stage;
  if (state.free) {
    capNum.textContent = '↻';
    capNum.classList.add('free');
    setCaption(freeCaption());
  } else {
    capNum.textContent = String(n + 1);
    capNum.classList.remove('free');
    setCaption(n === 6 && state.finalBack ? STEP_BACK : STEPS[n]);
  }
  [...stepsEl.children].forEach((li, i) => {
    li.classList.toggle('active', !state.free && i === n);
    li.classList.toggle('done', !state.free && i < n);
  });
  btnFlip.classList.toggle('invite', !state.free && n === 6);
}

function waterSpawned() {
  return state.fill && state.fill.spawned >= fillTarget;
}

function startFill() {
  if (state.fill) return;
  state.fill = { t: 0, spawned: 0 };
  setStage(2);
}

function spawnUpTo(count) {
  const f = state.fill;
  const max = Math.min(count, fillTarget, fillPts.length / 2);
  while (f.spawned < max) {
    sim.addParticle(fillPts[2 * f.spawned], fillPts[2 * f.spawned + 1]);
    f.spawned++;
  }
}

function startFlip() {
  if (!state.fill) state.fill = { t: FILL_TIME, spawned: 0 };
  spawnUpTo(fillTarget);
  const from = state.theta;
  const k = Math.floor(from / Math.PI + 1e-3) + 1;
  const to = k * Math.PI;
  state.rot = { from, to, t: 0, dur: ROT_TIME * clamp((to - from) / Math.PI, 0.45, 1.2) };
  state.thetaTarget = to;
  state.auto = true;
  state.free = false;
  setStage(3);
}

function tick(dt) {
  state.stageT += dt;

  if (state.fill && state.fill.spawned < fillTarget) {
    state.fill.t += dt;
    spawnUpTo(Math.floor(fillTarget * clamp(state.fill.t / FILL_TIME, 0, 1)));
  }

  if (state.rot) {
    const r = state.rot;
    r.t += dt;
    const u = clamp(r.t / r.dur, 0, 1);
    state.theta = state.thetaTarget = r.from + (r.to - r.from) * easeInOut(u);
    if (state.stage === 3 && u > 0.62) setStage(4);
    if (u >= 1) {
      state.rot = null;
      state.flowT = 0;
      state.settleT = 0;
      state.finalBack = Math.cos(state.theta + tilt.value) > 0;
      setStage(5);
    }
  } else {
    state.theta += (state.thetaTarget - state.theta) * (1 - Math.exp(-dt * 14));
  }
  // The figure's angle in the world = its angle on screen + how far the phone is turned.
  tickTilt(dt);
  const th = state.theta + tilt.value;
  const omega = (th - state.worldPrev) / dt;
  state.worldPrev = th;
  const alphaRaw = (omega - state.omega) / dt;
  state.omega = clamp(omega, -3, 3);
  state.alpha += (clamp(alphaRaw, -30, 30) - state.alpha) * 0.5;

  // turning the phone a long way takes over from the storyboard
  if (tilt.enabled && !state.free && !state.rot && state.stage >= 2 && Math.abs(tilt.value - tilt.stageRef) > 0.6) {
    enterFreePlay();
  }

  sim.step(dt, {
    gx: -GRAVITY * Math.sin(th), gy: -GRAVITY * Math.cos(th),
    omega: state.omega, alpha: state.alpha, cx: geom.G[0], cy: geom.G[1],
  }, STEP);
  rd.dirty = true;

  if (state.free) return;
  switch (state.stage) {
    case 0: if (state.auto && state.stageT > 1.6) setStage(1); break;
    case 1: if (state.auto && state.stageT > 1.8) startFill(); break;
    case 2: if (state.auto && waterSpawned() && state.stageT > FILL_TIME + 1.2) startFlip(); break;
    case 5: {
      state.flowT += dt;
      const src = state.finalBack ? counts.a + counts.b : counts.c;
      if (src < 0.03 * sim.numParticles) state.settleT += dt; else state.settleT = 0;
      if (state.settleT > 1.0 || state.flowT > 12) setStage(6);
      break;
    }
  }
}

/* ------------------------------------------------------------------ meters */

const counts = { a: 0, b: 0, c: 0 };
function countWater() {
  counts.a = counts.b = counts.c = 0;
  const sqs = geom.squares, pos = sim.pos;
  const list = [['c', sqs.c], ['a', sqs.a], ['b', sqs.b]];
  for (let i = 0; i < sim.numParticles; i++) {
    const x = pos[2 * i], y = pos[2 * i + 1];
    for (const [k, sq] of list) {
      const px = x - sq.S[0], py = y - sq.S[1];
      const s = px * sq.u[0] + py * sq.u[1];
      const t = px * sq.n[0] + py * sq.n[1];
      if (s >= 0 && s <= sq.L && t >= 0 && t <= sq.L) { counts[k]++; break; }
    }
  }
}

function updateMeters() {
  countWater();
  const unit = unitArea * display.k * display.k;
  const sq = { a: display.sq[0], b: display.sq[1], c: display.sq[2] };
  for (const k of ['a', 'b', 'c']) {
    // the simulation is a particle approximation; don't show 101% for a full square
    const amount = Math.min(counts[k] * unit, sq[k]);
    meters[k].fill.style.width = ((amount / sq[k]) * 100).toFixed(1) + '%';
    meters[k].val.innerHTML = `<b>${amount.toFixed(1)}</b> / ${sq[k].toFixed(display.digits)}`;
  }
  if (state.free) setCaption(freeCaption());
}

/* ------------------------------------------------------------------ input */

function pointerAngle(e) {
  const rect = canvas.getBoundingClientRect();
  const x = (e.clientX - rect.left) * view.dpr - view.cx;
  const y = (e.clientY - rect.top) * view.dpr - view.cy;
  return Math.atan2(-y, x);
}

canvas.addEventListener('pointerdown', (e) => {
  if (state.stage < 1) setStage(1);
  state.dragging = true;
  state.lastAngle = pointerAngle(e);
  canvas.setPointerCapture(e.pointerId);
  canvas.classList.add('dragging');
  enterFreePlay();
});
canvas.addEventListener('pointermove', (e) => {
  if (!state.dragging) return;
  const a = pointerAngle(e);
  let d = a - state.lastAngle;
  if (d > Math.PI) d -= 2 * Math.PI;
  if (d < -Math.PI) d += 2 * Math.PI;
  state.thetaTarget += d;
  state.lastAngle = a;
});
const endDrag = () => {
  state.dragging = false;
  canvas.classList.remove('dragging');
};
canvas.addEventListener('pointerup', endDrag);
canvas.addEventListener('pointercancel', endDrag);

btnFlip.addEventListener('click', () => {
  if (state.paused) togglePause();
  startFlip();
});
btnReplay.addEventListener('click', () => {
  if (state.paused) togglePause();
  resetStory(0);
});
btnPause.addEventListener('click', togglePause);
function togglePause() {
  state.paused = !state.paused;
  btnPause.textContent = state.paused ? 'Play' : 'Pause';
}
window.addEventListener('keydown', (e) => {
  if (e.target instanceof HTMLInputElement) return;
  if (e.code === 'Space' && !(e.target instanceof HTMLButtonElement)) {
    e.preventDefault();
    if (state.paused) togglePause();
    startFlip();
  }
});

let pendingAngle = null;
angleInput.addEventListener('input', () => {
  const v = parseFloat(angleInput.value);
  pendingAngle = v;
  angleOut.textContent = v.toFixed(1) + '°';
});
let lastShapeBuild = 0;
function applyPendingAngle() {
  if (pendingAngle === null) return;
  const now = performance.now();
  if (now - lastShapeBuild < 120) return; // rebuilding costs a few tens of ms
  lastShapeBuild = now;
  const v = pendingAngle;
  pendingAngle = null;
  const idx = PRESETS.findIndex((p) => Math.abs(presetAngle(p) - v) < 0.06);
  setShape(idx >= 0 ? presetAngle(PRESETS[idx]) : v, idx);
}

/* ------------------------------------------------------------------ phone tilt */

// On a phone, the phone *is* the apparatus: the figure stays put on the screen and the
// simulation's gravity follows the real downward direction in the plane of the screen.
const DEG = Math.PI / 180;
const TWO_PI = 2 * Math.PI;
const tiltBtn = $('tiltBtn'), hint = $('hint');
const tilt = {
  // iOS only hands out motion data after a tap and a permission prompt
  needsPermission: typeof DeviceOrientationEvent !== 'undefined' && typeof DeviceOrientationEvent.requestPermission === 'function',
  touch: matchMedia('(pointer: coarse)').matches,
  available: false, // a sensor has reported
  enabled: false,
  userOff: false,
  target: 0,        // screen's turn from upright (unwrapped), from the sensor
  value: 0,         // smoothed version used by the simulation
  lastPsi: null,
  stageRef: 0,
};

function screenAngle() {
  const so = screen.orientation;
  if (so && typeof so.angle === 'number') return so.angle * DEG;
  return typeof window.orientation === 'number' ? window.orientation * DEG : 0;
}

function onOrientation(e) {
  if (!tilt.touch || e.beta == null || e.gamma == null) return;
  if (!tilt.available) {
    tilt.available = true;
    if (!tilt.userOff) tilt.enabled = true;
    updateTiltUI();
  }
  // Gravity in device coordinates (x right, y up the screen) from the W3C Euler angles…
  const b = e.beta * DEG, g = e.gamma * DEG;
  const dx = Math.cos(b) * Math.sin(g), dy = -Math.sin(b);
  // …then into page coordinates, which turn with the screen in landscape.
  const a = screenAngle(), ca = Math.cos(a), sa = Math.sin(a);
  const px = ca * dx - sa * dy, py = sa * dx + ca * dy;
  // Phone lying flat: the in-screen direction is just noise, so keep the last one.
  if (Math.hypot(px, py) < 0.25) return;
  const psi = Math.atan2(-px, -py); // 0 when the phone is upright, + when turned anticlockwise
  if (tilt.lastPsi === null) {
    tilt.target = psi;
  } else {
    let d = psi - tilt.lastPsi;
    if (d > Math.PI) d -= TWO_PI;
    if (d < -Math.PI) d += TWO_PI;
    tilt.target += d;
  }
  tilt.lastPsi = psi;
}
window.addEventListener('deviceorientation', onOrientation);

function tickTilt(dt) {
  // when switched off, settle back to the nearest upright-equivalent angle
  const goal = tilt.enabled ? tilt.target : Math.round(tilt.value / TWO_PI) * TWO_PI;
  tilt.value += (goal - tilt.value) * (1 - Math.exp(-dt / 0.08));
}

function updateTiltUI() {
  const wasHidden = tiltBtn.hidden;
  tiltBtn.hidden = !(tilt.available || (tilt.needsPermission && tilt.touch));
  tiltBtn.textContent = tilt.enabled ? 'Phone tilt: on' : tilt.available ? 'Phone tilt: off' : 'Use phone tilt';
  tiltBtn.setAttribute('aria-pressed', String(tilt.enabled));
  hint.textContent = tilt.enabled ? 'Tilt your phone, or drag the figure' : 'Drag the figure to turn it yourself';
  if (wasHidden !== tiltBtn.hidden) layout();
  if (state.free) updateCaption();
}

tiltBtn.addEventListener('click', async () => {
  if (tilt.enabled) {
    tilt.enabled = false;
    tilt.userOff = true;
    updateTiltUI();
    return;
  }
  if (tilt.needsPermission) {
    try {
      if ((await DeviceOrientationEvent.requestPermission()) !== 'granted') {
        hint.textContent = 'Motion access was declined';
        return;
      }
    } catch {
      hint.textContent = 'Phone tilt isn’t available here';
      return;
    }
  }
  tilt.userOff = false;
  tilt.enabled = true;
  // don't spin through whole turns made while tilt was off
  tilt.target -= Math.round((tilt.target - tilt.value) / TWO_PI) * TWO_PI;
  updateTiltUI();
});
updateTiltUI();

/* ------------------------------------------------------------------ loop */

let last = performance.now(), acc = 0, frameNo = 0;
function frame(now) {
  applyPendingAngle();
  const el = Math.min(0.1, (now - last) / 1000);
  last = now;
  if (!state.paused) {
    acc += el;
    let n = 0;
    while (acc >= DT && n < 2) { tick(DT); acc -= DT; n++; }
    if (acc > DT) acc = 0; // can't keep up: run in slow motion rather than spiral
  }
  if (frameNo++ % 6 === 0) updateMeters();
  draw();
  requestAnimationFrame(frame);
}

setShape(presetAngle(PRESETS[0]), 0);
resetStory(0);
requestAnimationFrame(frame);

// handy for debugging from the console
window.pythagoras = { state, tilt, get sim() { return sim; }, get geom() { return geom; }, counts };
