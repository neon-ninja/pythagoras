// 2D FLIP fluid simulation for the Pythagoras water demo.
//
// Everything here lives in the *body frame* of the apparatus: the container is
// fixed on the grid, and gravity (plus the fictitious forces of a rotating frame)
// turns instead. That keeps the walls static, which makes the solver simple.
//
// The FLIP core follows Matthias Müller's "Ten Minute Physics" FLIP tutorial,
// extended with arbitrary container walls via a signed distance field.

const FLUID = 0, AIR = 1, SOLID = 2;
const clamp = (x, a, b) => (x < a ? a : x > b ? b : x);

/* ------------------------------------------------------------------ geometry */

export function pointInPoly(x, y, poly) {
  let inside = false;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const xi = poly[i][0], yi = poly[i][1], xj = poly[j][0], yj = poly[j][1];
    if ((yi > y) !== (yj > y) && x < ((xj - xi) * (y - yi)) / (yj - yi) + xi) inside = !inside;
  }
  return inside;
}

function signedArea(poly) {
  let s = 0;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    s += poly[j][0] * poly[i][1] - poly[i][0] * poly[j][1];
  }
  return s / 2;
}

/**
 * Build the container: three squares on the sides of a right triangle, joined
 * by small openings where the triangle's acute corners are cut away.
 *
 * Body frame: hypotenuse from P=(0,0) to Q=(c,0), right angle at R above it.
 * `thetaDeg` is the angle at P, so |PR| = c·cos θ (side a) and |QR| = c·sin θ (side b).
 * Returned coordinates are *local grid* coordinates (grid origin at 0,0).
 */
export function buildGeometry(thetaDeg, { c = 5, h = 0.1, margin = 4, opening = 0.09 } = {}) {
  const th = (thetaDeg * Math.PI) / 180;
  const thQ = Math.PI / 2 - th;
  const a = c * Math.cos(th);
  const b = c * Math.sin(th);
  const add = (p, d, s) => [p[0] + d[0] * s, p[1] + d[1] * s];
  const unit = (p, q) => {
    const dx = q[0] - p[0], dy = q[1] - p[1], l = Math.hypot(dx, dy);
    return [dx / l, dy / l];
  };
  const out = (d) => [d[1], -d[0]]; // outward normal of an edge of a CCW polygon

  let P = [0, 0], Q = [c, 0], R = [a * Math.cos(th), a * Math.sin(th)];
  const uPQ = unit(P, Q), uQR = unit(Q, R), uRP = unit(R, P);
  const nC = out(uPQ), nB = out(uQR), nA = out(uRP);

  // Openings: cut the two acute corners off the (solid) triangle so each outer
  // square connects to the hypotenuse square. Sized so the cut is ~w0 wide.
  const w0 = opening * c;
  const dP = Math.min(w0 / (2 * Math.sin(th / 2)), 0.4 * a, 0.3 * c);
  const dQ = Math.min(w0 / (2 * Math.sin(thQ / 2)), 0.4 * b, 0.3 * c);

  // Outer boundary of the union of the three squares (CCW)…
  let outer = [add(P, nC, c), add(Q, nC, c), Q, add(Q, nB, b), add(R, nB, b), R, add(R, nA, a), add(P, nA, a), P];
  // …minus the solid triangle with its two acute corners cut off.
  let hole = [add(P, uPQ, dP), add(Q, uPQ, -dQ), add(Q, uQR, dQ), R, add(P, uRP, -dP)];

  const sqDefs = { c: [P, uPQ, nC, c], a: [R, uRP, nA, a], b: [Q, uQR, nB, b] };
  const wedgeArea = 0.5 * dP * dP * Math.sin(th) + 0.5 * dQ * dQ * Math.sin(thQ);

  // Local grid frame
  let minx = Infinity, miny = Infinity, maxx = -Infinity, maxy = -Infinity;
  for (const p of outer) {
    minx = Math.min(minx, p[0]); maxx = Math.max(maxx, p[0]);
    miny = Math.min(miny, p[1]); maxy = Math.max(maxy, p[1]);
  }
  const nx = Math.ceil((maxx - minx) / h) + 2 * margin;
  const ny = Math.ceil((maxy - miny) / h) + 2 * margin;
  const ox = minx - margin * h, oy = miny - margin * h;
  const shift = (p) => [p[0] - ox, p[1] - oy];
  outer = outer.map(shift);
  hole = hole.map(shift);
  P = shift(P); Q = shift(Q); R = shift(R);

  const squares = {};
  for (const k of ['a', 'b', 'c']) {
    const [S0, u, n, L] = sqDefs[k];
    const S = shift(S0);
    squares[k] = {
      S, u, n, L,
      poly: [S, add(S, u, L), add(add(S, u, L), n, L), add(S, n, L)],
      center: add(add(S, u, L / 2), n, L / 2),
    };
  }
  const G = [(P[0] + Q[0] + R[0]) / 3, (P[1] + Q[1] + R[1]) / 3];

  const geom = {
    c, a, b, theta: th, h, nx, ny, width: nx * h, height: ny * h,
    P, Q, R, G, outer, hole, squares, wedgeArea, dP, dQ,
  };
  geom.sdf = buildSDF(geom);
  return geom;
}

/** Signed distance (negative inside the container) on a grid of spacing h/2, row-major. */
function buildSDF(geom) {
  const hs = geom.h / 2;
  const snx = 2 * geom.nx + 1, sny = 2 * geom.ny + 1;
  const segs = [];
  for (const [poly, isHole] of [[geom.outer, false], [geom.hole, true]]) {
    const ccw = signedArea(poly) > 0;
    for (let i = 0; i < poly.length; i++) {
      const p = poly[i], q = poly[(i + 1) % poly.length];
      const ex = q[0] - p[0], ey = q[1] - p[1], l = Math.hypot(ex, ey);
      // normal pointing out of the fluid region
      let nx = ey / l, ny = -ex / l; // outward for CCW polygon
      if (!ccw) { nx = -nx; ny = -ny; }
      if (isHole) { nx = -nx; ny = -ny; }
      segs.push([p[0], p[1], ex, ey, ex * ex + ey * ey, nx, ny]);
    }
  }
  const d = new Float32Array(snx * sny);
  const gx = new Float32Array(snx * sny);
  const gy = new Float32Array(snx * sny);
  for (let j = 0; j < sny; j++) {
    const y = j * hs;
    for (let i = 0; i < snx; i++) {
      const x = i * hs;
      let best = Infinity, bcx = 0, bcy = 0, bs = null;
      for (const s of segs) {
        let t = ((x - s[0]) * s[2] + (y - s[1]) * s[3]) / s[4];
        t = t < 0 ? 0 : t > 1 ? 1 : t;
        const cx = s[0] + s[2] * t, cy = s[1] + s[3] * t;
        const dd = (x - cx) * (x - cx) + (y - cy) * (y - cy);
        if (dd < best) { best = dd; bcx = cx; bcy = cy; bs = s; }
      }
      const dist = Math.sqrt(best);
      const inside = pointInPoly(x, y, geom.outer) && !pointInPoly(x, y, geom.hole);
      const k = j * snx + i;
      d[k] = inside ? -dist : dist;
      if (dist > 1e-7) {
        const sgn = inside ? -1 : 1;
        gx[k] = (sgn * (x - bcx)) / dist;
        gy[k] = (sgn * (y - bcy)) / dist;
      } else {
        gx[k] = bs[5];
        gy[k] = bs[6];
      }
    }
  }
  return { hs, snx, sny, d, gx, gy };
}

export function sampleSDF(sdf, x, y) {
  const inv = 1 / sdf.hs;
  let fx = x * inv, fy = y * inv;
  let i0 = Math.floor(fx), j0 = Math.floor(fy);
  i0 = clamp(i0, 0, sdf.snx - 2); j0 = clamp(j0, 0, sdf.sny - 2);
  const tx = clamp(fx - i0, 0, 1), ty = clamp(fy - j0, 0, 1);
  const k = j0 * sdf.snx + i0, d = sdf.d;
  return (1 - tx) * (1 - ty) * d[k] + tx * (1 - ty) * d[k + 1] +
    (1 - tx) * ty * d[k + sdf.snx] + tx * ty * d[k + sdf.snx + 1];
}

/** Hexagonal lattice points (flat array) in a box, filtered by `keep(x, y)`, row by row upward. */
export function hexLattice(x0, x1, y0, y1, dx, keep) {
  const dy = (dx * Math.sqrt(3)) / 2;
  const pts = [];
  let row = 0;
  for (let y = y0; y <= y1 + 1e-9; y += dy, row++) {
    const off = row % 2 ? dx / 2 : 0;
    for (let x = x0 + off; x <= x1 + 1e-9; x += dx) if (keep(x, y)) pts.push(x, y);
  }
  return pts;
}

/* ------------------------------------------------------------------ fluid */

export class FlipFluid {
  constructor(geom, { maxParticles = 30000, particleRadius = 0.3, separation = 0.88 } = {}) {
    this.geom = geom;
    const h = geom.h;
    this.h = h;
    this.invH = 1 / h;
    this.nx = geom.nx;
    this.ny = geom.ny;
    const n = this.nx * this.ny;
    this.numCells = n;
    this.u = new Float64Array(n);
    this.v = new Float64Array(n);
    this.du = new Float64Array(n);
    this.dv = new Float64Array(n);
    this.prevU = new Float64Array(n);
    this.prevV = new Float64Array(n);
    this.s = new Float64Array(n);
    this.uMask = new Float32Array(n);
    this.vMask = new Float32Array(n);
    this.cellType = new Uint8Array(n);
    this.density = new Float64Array(n);
    this.fluidCells = new Int32Array(n);
    // pressure solve (MIC(0)-PCG) work arrays
    for (const k of ['Ad', 'Ax', 'Ay', 'precon', 'p', 'pPrev', 'q', 'qPrev', 'rhs', 'res', 'zv', 'dv2', 'qv']) this[k] = new Float64Array(n);
    this.fast = true; // separate particles / correct density once per step instead of per substep
    this.compressStiffness = 3.0;
    this.expandStiffness = 1.5;
    this.numFluid = 0;

    // particles
    this.r = particleRadius * h;
    this.spacing = 2 * this.r; // rest lattice spacing
    this.areaPerParticle = this.spacing * this.spacing * Math.sqrt(3) / 2;
    this.restDensity = (h * h) / this.areaPerParticle;
    // Particles may pack a little tighter than the rest lattice, so that the grid's
    // density correction (not random packing) is what fixes the water's volume.
    this.minDist = separation * this.spacing;
    this.maxParticles = maxParticles;
    this.pos = new Float32Array(2 * maxParticles);
    this.vel = new Float32Array(2 * maxParticles);
    this.numParticles = 0;

    // spatial hash for particle separation
    this.pInv = 1 / (2.2 * this.r);
    this.pnx = Math.floor(geom.width * this.pInv) + 1;
    this.pny = Math.floor(geom.height * this.pInv) + 1;
    this.pCells = this.pnx * this.pny;
    this.cellCount = new Int32Array(this.pCells);
    this.cellStart = new Int32Array(this.pCells + 1);
    this.cellIds = new Int32Array(maxParticles);

    // solid cells: cell center outside the container (plus the grid border)
    const sdf = geom.sdf;
    const nx = this.nx, ny = this.ny;
    for (let i = 0; i < nx; i++) {
      for (let j = 0; j < ny; j++) {
        const border = i === 0 || j === 0 || i === nx - 1 || j === ny - 1;
        const dc = sdf.d[(2 * j + 1) * sdf.snx + (2 * i + 1)];
        this.s[i * ny + j] = !border && dc < 0 ? 1 : 0;
      }
    }
    for (let i = 0; i < nx; i++) {
      for (let j = 0; j < ny; j++) {
        const k = i * ny + j;
        this.uMask[k] = i > 0 && this.s[k] && this.s[k - ny] ? 1 : 0;
        this.vMask[k] = j > 0 && this.s[k] && this.s[k - 1] ? 1 : 0;
      }
    }

  }

  clear() {
    this.numParticles = 0;
    this.u.fill(0); this.v.fill(0);
    this.prevU.fill(0); this.prevV.fill(0);
    this.pPrev.fill(0);
    this.qPrev.fill(0);
  }

  addParticle(x, y, vx = 0, vy = 0) {
    if (this.numParticles >= this.maxParticles) return;
    const i = this.numParticles++;
    this.pos[2 * i] = x; this.pos[2 * i + 1] = y;
    this.vel[2 * i] = vx; this.vel[2 * i + 1] = vy;
  }

  /**
   * Advance by dt. `f` holds the body-frame forcing:
   * gx, gy (gravity), omega, alpha (frame angular velocity / acceleration), cx, cy (rotation centre).
   */
  step(dt, f, { substeps = 2, pressureIters = 30, separationIters = 1, flipRatio = 0.9, tolerance = 1e-3, densityIters = 15 } = {}) {
    if (this.numParticles === 0) return;
    const sdt = dt / substeps;
    for (let s = 0; s < substeps; s++) {
      const last = s === substeps - 1;
      this.integrate(sdt, f);
      if (s === 0 || !this.fast) this.pushApart(separationIters);
      this.collide();
      this.toGrid();
      this.updateDensity();
      this.solve(pressureIters, sdt, tolerance);
      this.toParticles(flipRatio);
      if (!this.fast) this.correctDensity(sdt, densityIters, 1e-2);
      else if (last) this.correctDensity(dt, densityIters, 1e-2);
    }
  }

  integrate(dt, f) {
    const { gx, gy, omega, alpha, cx, cy } = f;
    const pos = this.pos, vel = this.vel, w2 = omega * omega, w2x = 2 * omega;
    const vmax = (1.2 * this.h) / dt, vmax2 = vmax * vmax;
    for (let i = 0; i < this.numParticles; i++) {
      const x = pos[2 * i], y = pos[2 * i + 1];
      let vx = vel[2 * i], vy = vel[2 * i + 1];
      const rx = x - cx, ry = y - cy;
      // gravity + Coriolis + centrifugal + Euler (rotating frame)
      vx += (gx + w2x * vy + w2 * rx + alpha * ry) * dt;
      vy += (gy - w2x * vx + w2 * ry - alpha * rx) * dt;
      const sp2 = vx * vx + vy * vy;
      if (sp2 > vmax2) { const k = vmax / Math.sqrt(sp2); vx *= k; vy *= k; }
      vel[2 * i] = vx; vel[2 * i + 1] = vy;
      pos[2 * i] = x + vx * dt;
      pos[2 * i + 1] = y + vy * dt;
    }
  }

  pushApart(iters) {
    const pos = this.pos, np = this.numParticles;
    const pInv = this.pInv, pnx = this.pnx, pny = this.pny;
    const count = this.cellCount, start = this.cellStart, ids = this.cellIds;
    count.fill(0);
    for (let i = 0; i < np; i++) {
      const xi = clamp(Math.floor(pos[2 * i] * pInv), 0, pnx - 1);
      const yi = clamp(Math.floor(pos[2 * i + 1] * pInv), 0, pny - 1);
      count[xi * pny + yi]++;
    }
    let first = 0;
    for (let i = 0; i < this.pCells; i++) { first += count[i]; start[i] = first; }
    start[this.pCells] = first;
    for (let i = 0; i < np; i++) {
      const xi = clamp(Math.floor(pos[2 * i] * pInv), 0, pnx - 1);
      const yi = clamp(Math.floor(pos[2 * i + 1] * pInv), 0, pny - 1);
      const c = xi * pny + yi;
      start[c]--;
      ids[start[c]] = i;
    }
    const minDist = this.minDist, minDist2 = minDist * minDist;
    for (let it = 0; it < iters; it++) {
      for (let i = 0; i < np; i++) {
        const px = pos[2 * i], py = pos[2 * i + 1];
        const pxi = Math.floor(px * pInv), pyi = Math.floor(py * pInv);
        const x0 = Math.max(pxi - 1, 0), y0 = Math.max(pyi - 1, 0);
        const x1 = Math.min(pxi + 1, pnx - 1), y1 = Math.min(pyi + 1, pny - 1);
        for (let xi = x0; xi <= x1; xi++) {
          for (let yi = y0; yi <= y1; yi++) {
            const c = xi * pny + yi;
            for (let j = start[c], last = start[c + 1]; j < last; j++) {
              const id = ids[j];
              if (id === i) continue;
              let dx = pos[2 * id] - px, dy = pos[2 * id + 1] - py;
              const d2 = dx * dx + dy * dy;
              if (d2 > minDist2 || d2 === 0) continue;
              const d = Math.sqrt(d2);
              const s = (0.5 * (minDist - d)) / d;
              dx *= s; dy *= s;
              pos[2 * i] -= dx; pos[2 * i + 1] -= dy;
              pos[2 * id] += dx; pos[2 * id + 1] += dy;
            }
          }
        }
      }
    }
  }

  /** Keep particles at least r inside the container walls (via the SDF). */
  collide() {
    const sdf = this.geom.sdf, d = sdf.d, gxA = sdf.gx, gyA = sdf.gy;
    const snx = sdf.snx, inv = 1 / sdf.hs, imax = snx - 2, jmax = sdf.sny - 2;
    const pos = this.pos, vel = this.vel, r = this.r;
    for (let i = 0; i < this.numParticles; i++) {
      let x = pos[2 * i], y = pos[2 * i + 1];
      const fx = x * inv, fy = y * inv;
      let i0 = Math.floor(fx), j0 = Math.floor(fy);
      if (i0 < 0) i0 = 0; else if (i0 > imax) i0 = imax;
      if (j0 < 0) j0 = 0; else if (j0 > jmax) j0 = jmax;
      const tx = clamp(fx - i0, 0, 1), ty = clamp(fy - j0, 0, 1);
      const k = j0 * snx + i0;
      const w00 = (1 - tx) * (1 - ty), w10 = tx * (1 - ty), w01 = (1 - tx) * ty, w11 = tx * ty;
      const dist = w00 * d[k] + w10 * d[k + 1] + w01 * d[k + snx] + w11 * d[k + snx + 1];
      if (dist <= -r) continue;
      let nx = w00 * gxA[k] + w10 * gxA[k + 1] + w01 * gxA[k + snx] + w11 * gxA[k + snx + 1];
      let ny = w00 * gyA[k] + w10 * gyA[k + 1] + w01 * gyA[k + snx] + w11 * gyA[k + snx + 1];
      const len = Math.hypot(nx, ny);
      if (len < 1e-6) continue;
      nx /= len; ny /= len;
      const pen = dist + r;
      x -= nx * pen; y -= ny * pen;
      pos[2 * i] = x; pos[2 * i + 1] = y;
      const vn = vel[2 * i] * nx + vel[2 * i + 1] * ny;
      if (vn > 0) { vel[2 * i] -= vn * nx; vel[2 * i + 1] -= vn * ny; }
    }
  }

  toGrid() {
    const n = this.ny, h = this.h, h1 = this.invH, h2 = 0.5 * h;
    const nx = this.nx, ny = this.ny;
    const pos = this.pos, vel = this.vel, np = this.numParticles;
    this.prevU.set(this.u);
    this.prevV.set(this.v);
    this.du.fill(0); this.dv.fill(0); this.u.fill(0); this.v.fill(0);
    const ct = this.cellType, s = this.s;
    for (let i = 0; i < this.numCells; i++) ct[i] = s[i] === 0 ? SOLID : AIR;
    for (let i = 0; i < np; i++) {
      const xi = clamp(Math.floor(pos[2 * i] * h1), 0, nx - 1);
      const yi = clamp(Math.floor(pos[2 * i + 1] * h1), 0, ny - 1);
      const c = xi * n + yi;
      if (ct[c] === AIR) ct[c] = FLUID;
    }
    let nf = 0;
    for (let i = 0; i < this.numCells; i++) if (ct[i] === FLUID) this.fluidCells[nf++] = i;
    this.numFluid = nf;

    for (let comp = 0; comp < 2; comp++) {
      const dx = comp === 0 ? 0 : h2, dy = comp === 0 ? h2 : 0;
      const f = comp === 0 ? this.u : this.v;
      const w = comp === 0 ? this.du : this.dv;
      for (let i = 0; i < np; i++) {
        const x = clamp(pos[2 * i], h, (nx - 1) * h);
        const y = clamp(pos[2 * i + 1], h, (ny - 1) * h);
        const x0 = Math.min(Math.floor((x - dx) * h1), nx - 2);
        const tx = (x - dx - x0 * h) * h1;
        const x1 = Math.min(x0 + 1, nx - 2);
        const y0 = Math.min(Math.floor((y - dy) * h1), ny - 2);
        const ty = (y - dy - y0 * h) * h1;
        const y1 = Math.min(y0 + 1, ny - 2);
        const sx = 1 - tx, sy = 1 - ty;
        const d0 = sx * sy, d1 = tx * sy, d2 = tx * ty, d3 = sx * ty;
        const pv = vel[2 * i + comp];
        const n0 = x0 * n + y0, n1 = x1 * n + y0, n2 = x1 * n + y1, n3 = x0 * n + y1;
        f[n0] += pv * d0; w[n0] += d0;
        f[n1] += pv * d1; w[n1] += d1;
        f[n2] += pv * d2; w[n2] += d2;
        f[n3] += pv * d3; w[n3] += d3;
      }
      const mask = comp === 0 ? this.uMask : this.vMask;
      for (let i = 0; i < f.length; i++) {
        if (w[i] > 0) f[i] /= w[i];
        f[i] *= mask[i]; // walls are at rest in the body frame
      }
    }
  }

  updateDensity() {
    const n = this.ny, h = this.h, h1 = this.invH, h2 = 0.5 * h;
    const nx = this.nx, ny = this.ny, d = this.density, pos = this.pos;
    d.fill(0);
    for (let i = 0; i < this.numParticles; i++) {
      const x = clamp(pos[2 * i], h, (nx - 1) * h);
      const y = clamp(pos[2 * i + 1], h, (ny - 1) * h);
      const x0 = Math.floor((x - h2) * h1);
      const tx = (x - h2 - x0 * h) * h1;
      const x1 = Math.min(x0 + 1, nx - 2);
      const y0 = Math.floor((y - h2) * h1);
      const ty = (y - h2 - y0 * h) * h1;
      const y1 = Math.min(y0 + 1, ny - 2);
      const sx = 1 - tx, sy = 1 - ty;
      d[x0 * n + y0] += sx * sy;
      d[x1 * n + y0] += tx * sy;
      d[x1 * n + y1] += tx * ty;
      d[x0 * n + y1] += sx * ty;
    }
  }

  /** Build the pressure Poisson matrix and MIC(0) preconditioner for the current fluid cells. */
  buildSystem() {
    const n = this.ny, s = this.s, ct = this.cellType;
    const cells = this.fluidCells, nf = this.numFluid;
    const Ad = this.Ad, Ax = this.Ax, Ay = this.Ay, pc = this.precon;
    Ax.fill(0);
    Ay.fill(0);
    for (let f = 0; f < nf; f++) {
      const c = cells[f];
      const diag = s[c - n] + s[c + n] + s[c - 1] + s[c + 1];
      Ad[c] = diag === 0 ? 1 : diag;
      if (ct[c + n] === FLUID) Ax[c] = -1;
      if (ct[c + 1] === FLUID) Ay[c] = -1;
    }
    const tau = 0.97, sigma = 0.25;
    for (let f = 0; f < nf; f++) {
      const c = cells[f], l = c - n, b = c - 1;
      const axl = Ax[l] * pc[l], ayb = Ay[b] * pc[b];
      let e = Ad[c] - axl * axl - ayb * ayb - tau * (Ax[l] * Ay[l] * pc[l] * pc[l] + Ay[b] * Ax[b] * pc[b] * pc[b]);
      if (e < sigma * Ad[c]) e = Ad[c];
      pc[c] = 1 / Math.sqrt(e);
    }
  }

  /** Solve A x = b (b given per fluid cell in `rhs`) with MIC(0)-PCG, warm-started from xPrev. */
  pcg(rhs, x, xPrev, maxIters, tolerance) {
    const n = this.ny, cells = this.fluidCells, nf = this.numFluid;
    const Ad = this.Ad, Ax = this.Ax, Ay = this.Ay, pc = this.precon;
    const r = this.res, z = this.zv, d = this.dv2, q = this.qv;
    const applyA = (v, out) => {
      for (let f = 0; f < nf; f++) {
        const c = cells[f];
        out[c] = Ad[c] * v[c] + Ax[c] * v[c + n] + Ax[c - n] * v[c - n] + Ay[c] * v[c + 1] + Ay[c - 1] * v[c - 1];
      }
    };
    const precond = () => {
      for (let f = 0; f < nf; f++) {
        const c = cells[f], l = c - n, b = c - 1;
        q[c] = (r[c] - Ax[l] * pc[l] * q[l] - Ay[b] * pc[b] * q[b]) * pc[c];
      }
      for (let f = nf - 1; f >= 0; f--) {
        const c = cells[f];
        z[c] = (q[c] - Ax[c] * pc[c] * z[c + n] - Ay[c] * pc[c] * z[c + 1]) * pc[c];
      }
    };
    let bmax = 0;
    for (let f = 0; f < nf; f++) {
      const c = cells[f];
      x[c] = xPrev[c];
      const a = Math.abs(rhs[c]);
      if (a > bmax) bmax = a;
    }
    const tol = tolerance * Math.max(bmax, 1e-3);
    applyA(x, z);
    let rmax = 0;
    for (let f = 0; f < nf; f++) {
      const c = cells[f];
      r[c] = rhs[c] - z[c];
      const a = Math.abs(r[c]);
      if (a > rmax) rmax = a;
    }
    let it = 0;
    if (rmax > tol) {
      precond();
      let sig = 0;
      for (let f = 0; f < nf; f++) { const c = cells[f]; d[c] = z[c]; sig += z[c] * r[c]; }
      for (it = 1; it <= maxIters; it++) {
        applyA(d, z);
        let dz = 0;
        for (let f = 0; f < nf; f++) { const c = cells[f]; dz += d[c] * z[c]; }
        if (dz === 0) break;
        const alpha = sig / dz;
        rmax = 0;
        for (let f = 0; f < nf; f++) {
          const c = cells[f];
          x[c] += alpha * d[c];
          r[c] -= alpha * z[c];
          const a = Math.abs(r[c]);
          if (a > rmax) rmax = a;
        }
        if (rmax <= tol) break;
        precond();
        let sigNew = 0;
        for (let f = 0; f < nf; f++) { const c = cells[f]; sigNew += z[c] * r[c]; }
        const beta = sigNew / sig;
        sig = sigNew;
        for (let f = 0; f < nf; f++) { const c = cells[f]; d[c] = z[c] + beta * d[c]; }
      }
    }
    xPrev.fill(0);
    for (let f = 0; f < nf; f++) { const c = cells[f]; xPrev[c] = x[c]; }
    return it;
  }

  /** Add the face-velocity change produced by cell pressures x to (fu, fv). */
  applyPressure(x, fu, fv) {
    const n = this.ny, s = this.s, cells = this.fluidCells;
    for (let f = 0; f < this.numFluid; f++) {
      const c = cells[f], p = x[c];
      fu[c] -= s[c - n] * p;
      fu[c + n] += s[c + n] * p;
      fv[c] -= s[c - 1] * p;
      fv[c + 1] += s[c + 1] * p;
    }
  }

  /**
   * Pressure projection: make the grid velocity divergence-free with a
   * MIC(0)-preconditioned conjugate gradient solve, warm-started from last step.
   */
  solve(maxIters, dt, tolerance = 1e-3) {
    const n = this.ny, u = this.u, v = this.v, cells = this.fluidCells, rhs = this.rhs;
    this.prevU.set(u);
    this.prevV.set(v);
    this.buildSystem();
    for (let f = 0; f < this.numFluid; f++) {
      const c = cells[f];
      rhs[c] = -(u[c + n] - u[c] + v[c + 1] - v[c]);
    }
    this.lastIters = this.pcg(rhs, this.p, this.pPrev, maxIters, tolerance);
    this.applyPressure(this.p, u, v);
  }

  /**
   * Volume keeping. Particle advection slowly lets water bunch up or spread out.
   * Measure the particle density per cell and nudge particles (positions only, so no
   * energy is added) to spread out where too dense and, in the interior, to close up
   * where too sparse. Without this the water's area drifts, and the demo is about area.
   */
  correctDensity(dt, maxIters, tolerance) {
    const n = this.ny, h = this.h, h1 = this.invH, h2 = 0.5 * h;
    const nx = this.nx, ny = this.ny, ct = this.cellType, dens = this.density, rest = this.restDensity;
    const cells = this.fluidCells, nf = this.numFluid, rhs = this.rhs;
    const kc = (this.compressStiffness * h) / dt / rest;
    const ke = (this.expandStiffness * h) / dt / rest;
    for (let f = 0; f < nf; f++) {
      const c = cells[f];
      const comp = dens[c] - rest;
      if (comp > 0) rhs[c] = kc * comp;
      else if (ct[c - n] !== AIR && ct[c + n] !== AIR && ct[c - 1] !== AIR && ct[c + 1] !== AIR) rhs[c] = ke * comp;
      else rhs[c] = 0;
    }
    this.pcg(rhs, this.q, this.qPrev, maxIters, tolerance);
    const cu = this.du, cv = this.dv; // reuse as scratch
    cu.fill(0);
    cv.fill(0);
    this.applyPressure(this.q, cu, cv);

    const pos = this.pos;
    for (let i = 0; i < this.numParticles; i++) {
      const x = clamp(pos[2 * i], h, (nx - 1) * h);
      const y = clamp(pos[2 * i + 1], h, (ny - 1) * h);
      let disp = [0, 0];
      for (let comp = 0; comp < 2; comp++) {
        const dx = comp === 0 ? 0 : h2, dy = comp === 0 ? h2 : 0;
        const fld = comp === 0 ? cu : cv, off = comp === 0 ? n : 1;
        const x0 = Math.min(Math.floor((x - dx) * h1), nx - 2);
        const tx = (x - dx - x0 * h) * h1;
        const x1 = Math.min(x0 + 1, nx - 2);
        const y0 = Math.min(Math.floor((y - dy) * h1), ny - 2);
        const ty = (y - dy - y0 * h) * h1;
        const y1 = Math.min(y0 + 1, ny - 2);
        const n0 = x0 * n + y0, n1 = x1 * n + y0, n2 = x1 * n + y1, n3 = x0 * n + y1;
        const w0 = ct[n0] === FLUID || ct[n0 - off] === FLUID ? (1 - tx) * (1 - ty) : 0;
        const w1 = ct[n1] === FLUID || ct[n1 - off] === FLUID ? tx * (1 - ty) : 0;
        const w2 = ct[n2] === FLUID || ct[n2 - off] === FLUID ? tx * ty : 0;
        const w3 = ct[n3] === FLUID || ct[n3 - off] === FLUID ? (1 - tx) * ty : 0;
        const ws = w0 + w1 + w2 + w3;
        if (ws > 0) disp[comp] = ((w0 * fld[n0] + w1 * fld[n1] + w2 * fld[n2] + w3 * fld[n3]) / ws) * dt;
      }
      // never move more than a fraction of a cell per step
      const lim = 0.25 * h;
      pos[2 * i] += clamp(disp[0], -lim, lim);
      pos[2 * i + 1] += clamp(disp[1], -lim, lim);
    }
  }

  toParticles(flipRatio) {
    const n = this.ny, h = this.h, h1 = this.invH, h2 = 0.5 * h;
    const nx = this.nx, ny = this.ny, pos = this.pos, vel = this.vel, ct = this.cellType;
    for (let comp = 0; comp < 2; comp++) {
      const dx = comp === 0 ? 0 : h2, dy = comp === 0 ? h2 : 0;
      const f = comp === 0 ? this.u : this.v;
      const pf = comp === 0 ? this.prevU : this.prevV;
      const off = comp === 0 ? n : 1;
      for (let i = 0; i < this.numParticles; i++) {
        const x = clamp(pos[2 * i], h, (nx - 1) * h);
        const y = clamp(pos[2 * i + 1], h, (ny - 1) * h);
        const x0 = Math.min(Math.floor((x - dx) * h1), nx - 2);
        const tx = (x - dx - x0 * h) * h1;
        const x1 = Math.min(x0 + 1, nx - 2);
        const y0 = Math.min(Math.floor((y - dy) * h1), ny - 2);
        const ty = (y - dy - y0 * h) * h1;
        const y1 = Math.min(y0 + 1, ny - 2);
        const sx = 1 - tx, sy = 1 - ty;
        const d0 = sx * sy, d1 = tx * sy, d2 = tx * ty, d3 = sx * ty;
        const n0 = x0 * n + y0, n1 = x1 * n + y0, n2 = x1 * n + y1, n3 = x0 * n + y1;
        // Only faces touching a fluid cell carry information. Faces buried in a wall
        // are ignored, so walls are free-slip and thin films can still drain.
        const v0 = ct[n0] === FLUID || ct[n0 - off] === FLUID ? d0 : 0;
        const v1 = ct[n1] === FLUID || ct[n1 - off] === FLUID ? d1 : 0;
        const v2 = ct[n2] === FLUID || ct[n2 - off] === FLUID ? d2 : 0;
        const v3 = ct[n3] === FLUID || ct[n3 - off] === FLUID ? d3 : 0;
        const wsum = v0 + v1 + v2 + v3;
        if (wsum > 0) {
          const pic = (v0 * f[n0] + v1 * f[n1] + v2 * f[n2] + v3 * f[n3]) / wsum;
          const corr = (v0 * (f[n0] - pf[n0]) + v1 * (f[n1] - pf[n1]) + v2 * (f[n2] - pf[n2]) + v3 * (f[n3] - pf[n3])) / wsum;
          const flip = vel[2 * i + comp] + corr;
          vel[2 * i + comp] = (1 - flipRatio) * pic + flipRatio * flip;
        }
      }
    }
  }
}
