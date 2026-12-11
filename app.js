'use strict';
/* ============================================================
 * Hyperbolic Geometry Explorer
 *
 * Architecture
 * ------------
 * Canonical model: the hyperboloid (Minkowski) model
 *     H = { h = (x,y,z) : x²+y²−z² = −1, z > 0 }
 * with Minkowski bilinear form  B(u,v) = ux·vx + uy·vy − uz·vz.
 * All points A,B,C are stored canonically as hyperboloid points.
 * Distance:  d(u,v) = arcosh(−B(u,v)).
 * Geodesic from u toward v:  x(t) = cosh(t)·u + sinh(t)·e2,
 *     e2 = (v − c·u)/√(c²−1),  c = −B(u,v)   (unit spacelike, B(e2,u)=0)
 *     so x(0)=u, x(arcosh c)=v, and t is hyperbolic arc length.
 * Angle at u between geodesics to v,w: acos(B(e2_uv, e2_uw)) — the
 *     model is "conformal" here in the Minkowski sense, and every 2D
 *     projection below inherits angles/distances through this.
 *
 * Each 2D/3D view model is a pure projection of H:
 *   poincare   disk d = (x+iy)/(1+z)                     (stereographic)
 *   klein      k = (x+iy)/z                               (gnomonic)
 *   halfplane  ζ = i(1+d)/(1−d)                           (Cayley of disk)
 *   band       (x,y) = (Re ζ, 2·arctan(Im ζ))            (strip 0<y<π)
 *   gans       (x,y)                                    (orthographic)
 *   hyperboloid  h itself, shown in a rotatable 3D view
 *   hemi       s = (2u, 2v, 1−|d|²)/(1+|d|²)              (inv. stereographic
 *              of the disk onto the upper unit hemisphere; geodesics are
 *              semicircles orthogonal to the equator)
 * ============================================================ */

const TAU = Math.PI * 2;
const canvas = document.getElementById('view');
const ctx = canvas.getContext('2d');
const SIZE = 720;
const CEN = SIZE / 2;
const DPR = Math.min(window.devicePixelRatio || 1, 2);
canvas.width = SIZE * DPR;
canvas.height = SIZE * DPR;
canvas.style.width = SIZE + 'px';
canvas.style.height = SIZE + 'px';
ctx.setTransform(DPR, 0, 0, DPR, 0, 0);

/* ---------- small vector helpers ---------- */
const norm2 = p => p.x * p.x + p.y * p.y;
const cross2 = (p, q) => p.x * q.y - p.y * q.x;
const sub2 = (p, q) => ({ x: p.x - q.x, y: p.y - q.y });
const len2 = p => Math.hypot(p.x, p.y);
const dot3 = (a, b) => a.x * b.x + a.y * b.y + a.z * b.z;
const mink = (a, b) => a.x * b.x + a.y * b.y - a.z * b.z;
const cross3 = (a, b) => ({ x: a.y * b.z - a.z * b.y, y: a.z * b.x - a.x * b.z, z: a.x * b.y - a.y * b.x });
const add3 = (a, b) => ({ x: a.x + b.x, y: a.y + b.y, z: a.z + b.z });
const scale3 = (a, s) => ({ x: a.x * s, y: a.y * s, z: a.z * s });
const len3 = a => Math.sqrt(dot3(a, a));
const normAng = x => ((x % TAU) + TAU) % TAU;
const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));
const cdiv = (a, b) => { const d = b.x * b.x + b.y * b.y; return { x: (a.x * b.x + a.y * b.y) / d, y: (a.y * b.x - a.x * b.y) / d }; };

/* ---------- canonical hyperboloid math ---------- */

// arcosh near 1 amplifies fp noise (arcosh(1+ε) ≈ √(2ε)); snap to 0 below resolution,
// with the threshold scaled by the point magnitudes (Minkowski form of a point ~ z²)
const distH = (u, v) => {
  const x = -mink(u, v);
  const scale = Math.max(1, dot3(u, u), dot3(v, v));
  return x <= 1 + 1e-12 * scale ? 0 : Math.acosh(x);
};

// unit spacelike tangent at u pointing along the geodesic toward v
function e2dir(u, v) {
  const c = -mink(u, v);
  const w = { x: v.x - c * u.x, y: v.y - c * u.y, z: v.z - c * u.z };
  const s = Math.sqrt(mink(w, w)); // = sqrt(c²−1)
  return { x: w.x / s, y: w.y / s, z: w.z / s };
}

// point at hyperbolic arc length t from u along the geodesic toward v
function geodesicH(u, v, t) {
  const e2 = e2dir(u, v);
  return {
    x: Math.cosh(t) * u.x + Math.sinh(t) * e2.x,
    y: Math.cosh(t) * u.y + Math.sinh(t) * e2.y,
    z: Math.cosh(t) * u.z + Math.sinh(t) * e2.z,
  };
}

// hyperbolic angle at p between geodesics p→q and p→r
function angleAtH(p, q, r) {
  const t1 = e2dir(p, q), t2 = e2dir(p, r);
  return Math.acos(clamp(mink(t1, t2), -1, 1));
}

function triangleH(A, B, C) {
  if (!A || !B || !C) return null;
  if (distH(A, B) < 1e-9 || distH(B, C) < 1e-9 || distH(C, A) < 1e-9) return null;
  const a = distH(B, C), b = distH(C, A), c = distH(A, B);
  const alpha = angleAtH(A, B, C), beta = angleAtH(B, C, A), gamma = angleAtH(C, A, B);
  const sum = alpha + beta + gamma;
  return { a, b, c, alpha, beta, gamma, sum, defect: Math.PI - sum };
}

// hyperbolic law of cosines (independent check of measured angles)
function locAngle(a, b, c) {
  const x = (Math.cosh(b) * Math.cosh(c) - Math.cosh(a)) / (Math.sinh(b) * Math.sinh(c));
  return Math.acos(clamp(x, -1, 1));
}

/* ---------- projections between H and the 2D models ---------- */

function hToDisk(h) { const s = 1 + h.z; return { x: h.x / s, y: h.y / s }; }
function diskToH(d) {
  const k = 1 - norm2(d);
  return { x: 2 * d.x / k, y: 2 * d.y / k, z: (1 + norm2(d)) / k };
}
function hToKlein(h) { return { x: h.x / h.z, y: h.y / h.z }; }
function kleinToH(k) {
  const s = Math.sqrt(Math.max(1e-12, 1 - norm2(k)));
  return { x: k.x / s, y: k.y / s, z: 1 / s };
}
function hToHP(h) { const d = hToDisk(h); return cdiv({ x: -d.y, y: 1 + d.x }, { x: 1 - d.x, y: -d.y }); } // i(1+d)/(1−d)
function hpToH(z) { const d = cdiv({ x: z.x, y: z.y - 1 }, { x: z.x, y: z.y + 1 }); return diskToH(d); }    // (ζ−i)/(ζ+i)
function hToBand(h) { const z = hToHP(h); return { x: z.x, y: 2 * Math.atan(z.y) }; }
function bandToH(b) { return hpToH({ x: b.x, y: Math.tan(b.y / 2) }); }
function hToGans(h) { return { x: h.x, y: h.y }; }
function gansToH(g) { return { x: g.x, y: g.y, z: Math.sqrt(1 + norm2(g)) }; }
function hToHemi(h) {
  const d = hToDisk(h), r2 = norm2(d), k = 1 + r2;
  return { x: 2 * d.x / k, y: 2 * d.y / k, z: (1 - r2) / k };
}
function hemiToH(s) { return diskToH({ x: s.x / (1 - s.z), y: s.y / (1 - s.z) }); }

/* ---------- disk-model analytic helpers (used for the disk checks) ---------- */

// geodesic through two disk points: diameter or circle orthogonal to |z|=1
function geodesicThrough(p, q) {
  const det = cross2(p, q);
  if (Math.abs(det) < 1e-12) {
    const d = sub2(q, p), l = len2(d) || 1;
    return { type: 'diameter', u: { x: d.x / l, y: d.y / l } };
  }
  const s1 = (norm2(p) + 1) / 2, s2 = (norm2(q) + 1) / 2;
  const a = (s1 * q.y - s2 * p.y) / det;
  const b = (p.x * s2 - q.x * s1) / det;
  const c = { x: a, y: b };
  const d2 = a * a + b * b;
  const r = Math.sqrt(d2 - 1);
  const d = Math.sqrt(d2);
  const h = Math.sqrt(Math.max(0, 1 - 1 / d2));
  const ux = -b / d, uy = a / d;
  return {
    type: 'arc', c, r, d, d2,
    b1: { x: a / d2 + h * ux, y: b / d2 + h * uy },
    b2: { x: a / d2 - h * ux, y: b / d2 - h * uy },
  };
}

// acute angle between tangents of unit circle and geodesic circle at boundary point b
function boundaryAngle(g, b) {
  if (g.type === 'diameter') {
    const t = { x: -g.u.y, y: g.u.x };
    return Math.acos(Math.min(1, Math.abs(t.x * g.u.x + t.y * g.u.y)));
  }
  const r1 = { x: -b.x, y: -b.y };
  const r2 = { x: b.x - g.c.x, y: b.y - g.c.y };
  return Math.acos(Math.min(1, Math.abs((r1.x * r2.x + r1.y * r2.y) / (len2(r1) * len2(r2)))));
}

// Poincaré disk distance (cross-check of the canonical distance)
function distDisk(p, q) {
  const diff = sub2(p, q);
  return Math.acosh(Math.max(1, 1 + (2 * norm2(diff)) / ((1 - norm2(p)) * (1 - norm2(q)))));
}

// Euclidean angle between disk geodesics at vertex p (conformal ⇒ hyperbolic)
function angleAtDisk(p, q, r) {
  const gpq = geodesicThrough(p, q), gpr = geodesicThrough(p, r);
  const tan = (g, to) => {
    if (g.type === 'diameter') { const d = sub2(to, p), l = len2(d) || 1; return { x: d.x / l, y: d.y / l }; }
    const rv = sub2(p, g.c);
    let t = { x: -rv.y, y: rv.x };
    const l = len2(t) || 1; t = { x: t.x / l, y: t.y / l };
    // orient toward `to` using the sub-arc midpoint
    const a1 = Math.atan2(p.y - g.c.y, p.x - g.c.x), a2 = Math.atan2(to.y - g.c.y, to.x - g.c.x);
    const m1 = a1 + normAng(a2 - a1) / 2;
    const cand = { x: g.c.x + g.r * Math.cos(m1), y: g.c.y + g.r * Math.sin(m1) };
    const mid = len2(cand) <= 1 ? cand : { x: g.c.x + g.r * Math.cos(m1 + Math.PI), y: g.c.y + g.r * Math.sin(m1 + Math.PI) };
    if (t.x * (mid.x - p.x) + t.y * (mid.y - p.y) < 0) t = { x: -t.x, y: -t.y };
    return t;
  };
  const t1 = tan(gpq, q), t2 = tan(gpr, r);
  return Math.atan2(Math.abs(cross2(t1, t2)), t1.x * t2.x + t1.y * t2.y);
}

/* ---------- model registry ---------- */

const MODELS = {};

function def2D(id, name, view, toModel, toH, domainOk, opts) {
  const vw = view.u1 - view.u0, vh = view.v1 - view.v0;
  const s = SIZE * 0.94 / Math.max(vw, vh);
  MODELS[id] = Object.assign({
    id, name, dim: 2, view, s,
    cu: (view.u0 + view.u1) / 2, cv: (view.v0 + view.v1) / 2,
    toModel, toH, domainOk,
    toPx: m => ({ x: CEN + (m.x - MODELS[id].cu) * s, y: CEN - (m.y - MODELS[id].cv) * s }),
    toModelPx: h => MODELS[id].toPx(toModel(h)),
    fromPx: px => ({ x: (px.x - CEN) / s + MODELS[id].cu, y: (CEN - px.y) / s + MODELS[id].cv }),
  }, opts || {});
}

// shared geodesic sampling for drawing: returns array of model-space points in domain
function geodesicSamples(h1, h2, n, t0, t1) {
  const d = distH(h1, h2);
  const ta = t0 === undefined ? -6 : t0, tb = t1 === undefined ? d + 6 : t1;
  const out = [];
  for (let i = 0; i <= n; i++) {
    const t = ta + (tb - ta) * i / n;
    const h = geodesicH(h1, h2, t);
    out.push({ h, t, m: MODELS[curModel].toModel(h) });
  }
  return out;
}

/* ----- Poincaré disk ----- */
def2D('poincare', 'Poincaré disk', { u0: -1.12, u1: 1.12, v0: -1.12, v1: 1.12 },
  hToDisk,
  diskToH,
  m => norm2(m) < 1,
  {
    clampM: d => { const r = len2(d); return r > 0.995 ? { x: d.x / r * 0.995, y: d.y / r * 0.995 } : d },
    boundary(g) {
      g.beginPath(); g.arc(CEN, CEN, MODELS.poincare.s, 0, TAU); g.stroke();
    },
    grid(g) {
      g.strokeStyle = 'rgba(139,148,158,0.12)';
      for (const rr of [0.25, 0.5, 0.75]) { g.beginPath(); g.arc(CEN, CEN, rr * MODELS.poincare.s, 0, TAU); g.stroke(); }
      for (let k = 0; k < 12; k++) {
        const a = k * Math.PI / 6, c = Math.cos(a), sn = Math.sin(a), R = MODELS.poincare.s;
        g.beginPath(); g.moveTo(CEN + c * R, CEN - sn * R); g.lineTo(CEN - c * R, CEN + sn * R); g.stroke();
      }
    },
    describe(hA, hB) {
      const g = geodesicThrough(hToDisk(hA), hToDisk(hB));
      return g.type === 'diameter' ? 'diameter (straight segment through origin)' : 'circular arc orthogonal to the boundary circle';
    },
    checks(hA, hB) {
      const p = hToDisk(hA), q = hToDisk(hB);
      const g = geodesicThrough(p, q);
      const rows = [];
      if (g.type === 'diameter') {
        rows.push({ label: 'diameter ⇒ straight segment', pass: Math.abs(cross2(p, q)) < 1e-9, detail: '|cross(A,B)| = ' + Math.abs(cross2(p, q)).toExponential(2) });
        rows.push({ label: 'boundary angle', pass: Math.abs(boundaryAngle(g, g.u) - Math.PI / 2) < 1e-9, detail: (boundaryAngle(g, g.u) * 180 / Math.PI).toFixed(9) + '° at both ends' });
      } else {
        const inv = g.d2 - g.r * g.r;
        rows.push({ label: 'arc ⇒ orthogonal to boundary', pass: Math.abs(boundaryAngle(g, g.b1) - Math.PI / 2) < 1e-9 && Math.abs(boundaryAngle(g, g.b2) - Math.PI / 2) < 1e-9, detail: 'tangent angles ' + (boundaryAngle(g, g.b1) * 180 / Math.PI).toFixed(6) + '° / ' + (boundaryAngle(g, g.b2) * 180 / Math.PI).toFixed(6) + '°' });
        rows.push({ label: '|c|² − r² = 1', pass: Math.abs(inv - 1) < 1e-12 * Math.max(1, g.d2), detail: inv.toFixed(12) });
        rows.push({ label: 'A,B on the circle', pass: Math.abs(len2(sub2(p, g.c)) - g.r) < 1e-9 && Math.abs(len2(sub2(q, g.c)) - g.r) < 1e-9, detail: '' });
      }
      return rows;
    },
  });

/* ----- Beltrami–Klein disk ----- */
// distance in Klein coords: arcosh((1−p·q)/√((1−|p|²)(1−|q|²)))
function distKlein(p, q) {
  const dot = p.x * q.x + p.y * q.y;
  return Math.acosh(Math.max(1, (1 - dot) / Math.sqrt((1 - norm2(p)) * (1 - norm2(q)))));
}
// angle at Klein point p between chords toward q and r, via lifting to H
function angleAtKlein(p, q, r) {
  const s = 1 / Math.sqrt(1 - norm2(p));
  const lift = dir => {
    const pd = p.x * dir.x + p.y * dir.y;
    return {
      x: s * s * s * pd * p.x + s * dir.x,
      y: s * s * s * pd * p.y + s * dir.y,
      z: s * s * s * pd,
    };
  };
  const d1 = sub2(q, p), d2 = sub2(r, p);
  const t1 = lift(d1), t2 = lift(d2);
  return Math.acos(clamp(mink(t1, t2) / Math.sqrt(mink(t1, t1) * mink(t2, t2)), -1, 1));
}
def2D('klein', 'Beltrami–Klein disk', { u0: -1.12, u1: 1.12, v0: -1.12, v1: 1.12 },
  hToKlein,
  kleinToH,
  m => norm2(m) < 1,
  {
    clampM: k => { const r = len2(k); return r > 0.995 ? { x: k.x / r * 0.995, y: k.y / r * 0.995 } : k },
    boundary(g) { g.beginPath(); g.arc(CEN, CEN, MODELS.klein.s, 0, TAU); g.stroke(); },
    grid(g) {
      g.strokeStyle = 'rgba(139,148,158,0.12)';
      for (const rr of [0.25, 0.5, 0.75]) { g.beginPath(); g.arc(CEN, CEN, rr * MODELS.klein.s, 0, TAU); g.stroke(); }
      for (let k = 0; k < 12; k++) {
        const a = k * Math.PI / 6, c = Math.cos(a), sn = Math.sin(a), R = MODELS.klein.s;
        g.beginPath(); g.moveTo(CEN + c * R, CEN - sn * R); g.lineTo(CEN - c * R, CEN + sn * R); g.stroke();
      }
    },
    describe: () => 'straight chord (geodesics are straight lines here)',
    checks(hA, hB) {
      const p = hToKlein(hA), q = hToKlein(hB);
      const s = geodesicSamples(hA, hB, 60, -6, distH(hA, hB) + 6);
      let maxCol = 0;
      for (const pt of s) {
        const k = pt.m;
        maxCol = Math.max(maxCol, Math.abs(cross2(sub2(k, p), sub2(q, p))) / Math.max(1e-12, len2(sub2(q, p))));
      }
      const endR = Math.max(norm2(s[0].m), norm2(s[s.length - 1].m));
      return [
        { label: 'geodesic is a straight chord', pass: maxCol < 1e-9, detail: 'max |cross|/|chord| = ' + maxCol.toExponential(2) },
        { label: 'extended ends reach the boundary', pass: Math.abs(endR - 1) < 1e-3, detail: '|k| at ends = ' + endR.toFixed(6) },
      ];
    },
  });

/* ----- Poincaré upper half-plane ----- */
function hpGeodesicCircle(samples) {
  // fit: either vertical line (u ≈ const) or circle centered on the real axis (v0=0)
  const us = samples.map(p => p.m.x), vs = samples.map(p => p.m.y);
  const uRange = Math.max(...us) - Math.min(...us);
  if (uRange < 1e-9) return { vertical: true, u0: us[0] };
  const [p1, p2, p3] = [samples[Math.floor(samples.length / 4)].m, samples[Math.floor(samples.length / 2)].m, samples[Math.floor(3 * samples.length / 4)].m];
  const u0 = (p2.x * p2.x - p1.x * p1.x + p2.y * p2.y - p1.y * p1.y) / (2 * (p2.x - p1.x));
  const R2 = (p1.x - u0) * (p1.x - u0) + p1.y * p1.y;
  let maxErr = 0;
  for (const p of samples) {
    const e = Math.abs((p.m.x - u0) * (p.m.x - u0) + p.m.y * p.m.y - R2);
    maxErr = Math.max(maxErr, e);
  }
  return { vertical: false, u0, R: Math.sqrt(R2), maxErr, R2 };
}
def2D('halfplane', 'Poincaré upper half-plane', { u0: -3, u1: 3, v0: -0.18, v1: 3.2 },
  hToHP,
  hpToH,
  m => m.y > 0,
  {
    clampM: z => ({ x: z.x, y: Math.max(1e-4, z.y) }),
    boundary(g, M) {
      const p = M.toPx({ x: M.view.u0, y: 0 }), q = M.toPx({ x: M.view.u1, y: 0 });
      g.beginPath(); g.moveTo(p.x, p.y); g.lineTo(q.x, q.y); g.stroke();
    },
    grid(g, M) {
      g.strokeStyle = 'rgba(139,148,158,0.12)';
      for (const v of [0.5, 1, 1.5, 2, 2.5, 3]) {
        const p = M.toPx({ x: M.view.u0, y: v }), q = M.toPx({ x: M.view.u1, y: v });
        g.beginPath(); g.moveTo(p.x, p.y); g.lineTo(q.x, q.y); g.stroke();
      }
      for (let u = -3; u <= 3; u++) {
        const p = M.toPx({ x: u, y: 0 }), q = M.toPx({ x: u, y: M.view.v1 });
        g.beginPath(); g.moveTo(p.x, p.y); g.lineTo(q.x, q.y); g.stroke();
      }
    },
    describe(hA, hB) {
      const s = geodesicSamples(hA, hB, 40, -6, distH(hA, hB) + 6).filter(p => p.m.y > 0);
      const c = hpGeodesicCircle(s);
      return c.vertical ? 'vertical ray u = ' + c.u0.toFixed(4) : 'semicircle centered on the real axis (u₀=' + c.u0.toFixed(4) + ', R=' + c.R.toFixed(4) + ')';
    },
    checks(hA, hB) {
      const s = geodesicSamples(hA, hB, 80, -6, distH(hA, hB) + 6).filter(p => p.m.y > 0);
      const c = hpGeodesicCircle(s);
      if (c.vertical) return [{ label: 'vertical geodesic (u const)', pass: true, detail: 'u = ' + c.u0.toFixed(6) }];
      return [
        { label: 'semicircle orthogonal to real axis', pass: c.maxErr < 1e-6 * Math.max(1, c.R2), detail: 'center (' + c.u0.toFixed(6) + ', 0), R = ' + c.R.toFixed(6) + ', max err ' + c.maxErr.toExponential(2) },
      ];
    },
  });

/* ----- Band (strip) model ----- */
def2D('band', 'Band model (strip 0 < y < π)', { u0: -3, u1: 3, v0: -0.18, v1: Math.PI + 0.18 },
  hToBand,
  bandToH,
  m => m.y > 0 && m.y < Math.PI,
  {
    clampM: b => ({ x: b.x, y: clamp(b.y, 1e-4, Math.PI - 1e-4) }),
    boundary(g, M) {
      g.strokeStyle = '#8b949e'; g.lineWidth = 2;
      for (const v of [0, Math.PI]) {
        const p = M.toPx({ x: M.view.u0, y: v }), q = M.toPx({ x: M.view.u1, y: v });
        g.beginPath(); g.moveTo(p.x, p.y); g.lineTo(q.x, q.y); g.stroke();
      }
    },
    grid(g, M) {
      g.strokeStyle = 'rgba(139,148,158,0.12)'; g.lineWidth = 1;
      for (const v of [Math.PI / 4, Math.PI / 2, 3 * Math.PI / 4]) {
        const p = M.toPx({ x: M.view.u0, y: v }), q = M.toPx({ x: M.view.u1, y: v });
        g.beginPath(); g.moveTo(p.x, p.y); g.lineTo(q.x, q.y); g.stroke();
      }
      for (let u = -3; u <= 3; u++) {
        const p = M.toPx({ x: u, y: 0 }), q = M.toPx({ x: u, y: Math.PI });
        g.beginPath(); g.moveTo(p.x, p.y); g.lineTo(q.x, q.y); g.stroke();
      }
    },
    describe(hA, hB) {
      const s = geodesicSamples(hA, hB, 40, -6, distH(hA, hB) + 6).filter(p => p.m.y > 0 && p.m.y < Math.PI);
      const us = s.map(p => p.m.x);
      if (Math.max(...us) - Math.min(...us) < 1e-9) return 'vertical line x = ' + us[0].toFixed(4);
      // geodesic equation in the band: (x−u0)² + tan²(y/2) = R²
      const hp = s.map(p => ({ x: p.m.x, y: Math.tan(p.m.y / 2) }));
      const c = hpGeodesicCircle(hp.map(m => ({ m })));
      return 'arc with (x−u₀)² + tan²(y/2) = R², u₀=' + c.u0.toFixed(4) + ', R=' + c.R.toFixed(4);
    },
    checks(hA, hB) {
      const s = geodesicSamples(hA, hB, 80, -6, distH(hA, hB) + 6).filter(p => p.m.y > 0 && p.m.y < Math.PI);
      const inBand = s.length > 0 && geodesicSamples(hA, hB, 80, -6, distH(hA, hB) + 6).every(p => p.m.y > -1e-9 && p.m.y < Math.PI + 1e-9);
      const hp = s.map(p => ({ m: { x: p.m.x, y: Math.tan(p.m.y / 2) } }));
      const c = hpGeodesicCircle(hp);
      const ok = c.vertical ? true : c.maxErr < 1e-6 * Math.max(1, c.R2);
      return [
        { label: 'geodesic stays in the strip', pass: inBand, detail: s.length + ' samples' },
        { label: 'maps to a half-plane circle centered on ℝ', pass: ok, detail: c.vertical ? 'vertical' : ('u₀=' + c.u0.toFixed(6) + ' R=' + c.R.toFixed(6) + ' err ' + c.maxErr.toExponential(2)) },
      ];
    },
  });

/* ----- Gans model (orthographic projection of H onto the xy-plane) ----- */
def2D('gans', 'Gans model (orthographic projection)', { u0: -3, u1: 3, v0: -3, v1: 3 },
  hToGans,
  gansToH,
  () => true,
  {
    clampM: g => ({ x: clamp(g.x, -2.9, 2.9), y: clamp(g.y, -2.9, 2.9) }),
    boundary(g, M) {
      // no finite boundary; draw reference circles ρ=1,2 (images of z=√2, √5)
      g.beginPath(); g.arc(CEN, CEN, 1 * M.s, 0, TAU); g.stroke();
      g.beginPath(); g.arc(CEN, CEN, 2 * M.s, 0, TAU); g.stroke();
    },
    grid(g, M) {
      g.strokeStyle = 'rgba(139,148,158,0.12)';
      for (let u = -3; u <= 3; u++) {
        const p = M.toPx({ x: u, y: M.view.v0 }), q = M.toPx({ x: u, y: M.view.v1 });
        g.beginPath(); g.moveTo(p.x, p.y); g.lineTo(q.x, q.y); g.stroke();
        const p2 = M.toPx({ x: M.view.u0, y: u }), q2 = M.toPx({ x: M.view.u1, y: u });
        g.beginPath(); g.moveTo(p2.x, p2.y); g.lineTo(q2.x, q2.y); g.stroke();
      }
    },
    describe: () => 'branch of a hyperbola (plane section of the hyperboloid)',
    checks(hA, hB) {
      const s = geodesicSamples(hA, hB, 80, -6, distH(hA, hB) + 6);
      const n = cross3(hA, hB); // geodesic plane through origin: n·h = 0 → (nx·x+ny·y)² = nz²(1+x²+y²)
      let maxErr = 0;
      for (const p of s) {
        const lhs = p.m.x * n.x + p.m.y * n.y;
        const rhs = n.z * n.z * (1 + norm2(p.m));
        maxErr = Math.max(maxErr, Math.abs(lhs * lhs - rhs) / Math.max(1, rhs));
      }
      return [{ label: 'geodesic is a hyperbola branch', pass: maxErr < 1e-8, detail: 'max rel err ' + maxErr.toExponential(2) }];
    },
  });

/* ----- 3D models: hyperboloid & hemisphere, with a rotatable camera ----- */

const CAMD = 10;
const cam = { rx: 0.95, ry: 0.7 };
function camR() {
  const cx = Math.cos(cam.rx), sx = Math.sin(cam.rx), cy = Math.cos(cam.ry), sy = Math.sin(cam.ry);
  // R = Rx(rx)·Ry(ry)
  return {
    // rows of the rotation matrix
    r: [
      [cy, sy * sx, sy * cx],
      [0, cx, -sx],
      [-sy, cy * sx, cy * cx],
    ],
  };
}
function mulR(R, v) {
  const r = R.r;
  return {
    x: r[0][0] * v.x + r[0][1] * v.y + r[0][2] * v.z,
    y: r[1][0] * v.x + r[1][1] * v.y + r[1][2] * v.z,
    z: r[2][0] * v.x + r[2][1] * v.y + r[2][2] * v.z,
  };
}
function mulRt(R, v) {
  const r = R.r;
  return {
    x: r[0][0] * v.x + r[1][0] * v.y + r[2][0] * v.z,
    y: r[0][1] * v.x + r[1][1] * v.y + r[2][1] * v.z,
    z: r[0][2] * v.x + r[1][2] * v.y + r[2][2] * v.z,
  };
}

// click ray in world space for the current camera
function clickRay(px) {
  const M = MODELS[curModel];
  const cx = (px.x - CEN) / M.s3, cy = (CEN - px.y) / M.s3;
  const R = camR();
  const o = mulRt(R, { x: cx, y: cy, z: CAMD });
  const d = mulRt(R, { x: 0, y: 0, z: -1 });
  return { o, d };
}

function raycastHyperboloid(px) {
  const { o, d } = clickRay(px);
  const a = mink(d, d), b = 2 * mink(o, d), c = mink(o, o) + 1;
  const disc = b * b - 4 * a * c;
  if (disc < 0) return null;
  const ts = [(-b - Math.sqrt(disc)) / (2 * a), (-b + Math.sqrt(disc)) / (2 * a)].sort((x, y) => x - y);
  for (const t of ts) {
    if (t <= 0) continue;
    const p = add3(o, scale3(d, t));
    if (p.z > 0 && Math.abs(mink(p, p) + 1) < 1e-6) return p;
  }
  return null;
}

function raycastHemisphere(px) {
  const { o, d } = clickRay(px);
  const a = dot3(d, d), b = 2 * dot3(o, d), c = dot3(o, o) - 1;
  const disc = b * b - 4 * a * c;
  if (disc < 0) return null;
  const ts = [(-b - Math.sqrt(disc)) / (2 * a), (-b + Math.sqrt(disc)) / (2 * a)].sort((x, y) => x - y);
  for (const t of ts) {
    if (t <= 0) continue;
    const p = add3(o, scale3(d, t));
    if (p.z > 1e-9) return p;
  }
  return null;
}

function def3D(id, name, s3, toSurf, toH, raycast, mesh, opts) {
  MODELS[id] = Object.assign({
    id, name, dim: 3, s3, toSurf, toH, raycast, mesh,
    toModel: toSurf,
    toModelPx(h) {
      const c = mulR(camR(), toSurf(h));
      return { x: CEN + c.x * s3, y: CEN - c.y * s3, z: c.z };
    },
  }, opts || {});
}

def3D('hyperboloid', 'Hyperboloid (Minkowski) model', 115, h => h, h => h, raycastHyperboloid, (g) => {
  const R = camR(), s3 = MODELS.hyperboloid.s3;
  const proj = h => { const c = mulR(R, h); return { x: CEN + c.x * s3, y: CEN - c.y * s3 }; };
  g.strokeStyle = 'rgba(139,148,158,0.14)'; g.lineWidth = 1;
  const RHO = 2.6, NT = 28, NR = 12;
  for (let i = 0; i <= NR; i++) { // circles of constant ρ
    const rho = RHO * i / NR, z = Math.sqrt(1 + rho * rho);
    g.beginPath();
    for (let j = 0; j <= NT; j++) {
      const th = TAU * j / NT;
      const p = proj({ x: rho * Math.cos(th), y: rho * Math.sin(th), z });
      j ? g.lineTo(p.x, p.y) : g.moveTo(p.x, p.y);
    }
    g.stroke();
  }
  for (let j = 0; j < NT; j++) { // meridians
    const th = TAU * j / NT;
    g.beginPath();
    for (let i = 0; i <= NR; i++) {
      const rho = RHO * i / NR;
      const p = proj({ x: rho * Math.cos(th), y: rho * Math.sin(th), z: Math.sqrt(1 + rho * rho) });
      i ? g.lineTo(p.x, p.y) : g.moveTo(p.x, p.y);
    }
    g.stroke();
  }
  // asymptotic cone
  g.strokeStyle = 'rgba(88,166,255,0.18)';
  for (let j = 0; j < NT; j += 2) {
    const th = TAU * j / NT;
    g.beginPath();
    let p = proj({ x: 0, y: 0, z: 0 }); g.moveTo(p.x, p.y);
    p = proj({ x: RHO * Math.cos(th), y: RHO * Math.sin(th), z: RHO }); g.lineTo(p.x, p.y);
    g.stroke();
  }
}, {
  describe: () => 'plane section through the origin (intersection of H with a plane span(A,B,O))',
  checks(hA, hB) {
    const n = cross3(hA, hB);
    const s = geodesicSamples(hA, hB, 60, -4, distH(hA, hB) + 4);
    let maxPlane = 0, maxShell = 0;
    for (const p of s) {
      maxPlane = Math.max(maxPlane, Math.abs(dot3(n, p.h)) / Math.max(1e-12, len3(n)));
      maxShell = Math.max(maxShell, Math.abs(mink(p.h, p.h) + 1));
    }
    return [
      { label: 'geodesic lies in plane through origin', pass: maxPlane < 1e-9, detail: 'max |n·x|/|n| = ' + maxPlane.toExponential(2) },
      { label: 'samples on the shell', pass: maxShell < 1e-9, detail: 'max |B(h,h)+1| = ' + maxShell.toExponential(2) },
    ];
  },
});

def3D('hemi', 'Hemisphere model', 250, hToHemi, hemiToH, raycastHemisphere, (g) => {
  const R = camR(), s3 = MODELS.hemi.s3;
  const proj = h => { const c = mulR(R, h); return { x: CEN + c.x * s3, y: CEN - c.y * s3 }; };
  g.strokeStyle = 'rgba(139,148,158,0.14)'; g.lineWidth = 1;
  const NT = 28, NP = 8;
  for (let i = 0; i <= NP; i++) { // latitude circles
    const ph = (Math.PI / 2) * i / NP;
    g.beginPath();
    for (let j = 0; j <= NT; j++) {
      const th = TAU * j / NT;
      const p = proj({ x: Math.sin(ph) * Math.cos(th), y: Math.sin(ph) * Math.sin(th), z: Math.cos(ph) });
      j ? g.lineTo(p.x, p.y) : g.moveTo(p.x, p.y);
    }
    g.stroke();
  }
  for (let j = 0; j < NT; j++) {
    const th = TAU * j / NT;
    g.beginPath();
    for (let i = 0; i <= NP; i++) {
      const ph = (Math.PI / 2) * i / NP;
      const p = proj({ x: Math.sin(ph) * Math.cos(th), y: Math.sin(ph) * Math.sin(th), z: Math.cos(ph) });
      i ? g.lineTo(p.x, p.y) : g.moveTo(p.x, p.y);
    }
    g.stroke();
  }
  // equator (boundary)
  g.strokeStyle = '#8b949e'; g.lineWidth = 2;
  g.beginPath();
  for (let j = 0; j <= 64; j++) {
    const th = TAU * j / 64;
    const p = proj({ x: Math.cos(th), y: Math.sin(th), z: 0 });
    j ? g.lineTo(p.x, p.y) : g.moveTo(p.x, p.y);
  }
  g.stroke();
}, {
  describe: () => 'semicircle orthogonal to the equator (vertical plane section of the sphere)',
  checks(hA, hB) {
    const s = geodesicSamples(hA, hB, 60, -4, distH(hA, hB) + 4).map(p => hToHemi(p.h));
    let maxSph = 0, maxVert = 0;
    const n = cross3(sub2v(s[1], s[0]), sub2v(s[2], s[0]));
    for (const p of s) {
      maxSph = Math.max(maxSph, Math.abs(len3(p) - 1), p.z < 0 ? 1 : 0);
      maxVert = Math.max(maxVert, Math.abs(dot3(n, sub2v(p, s[0]))) / Math.max(1e-12, len3(n)));
    }
    return [
      { label: 'samples on unit hemisphere', pass: maxSph < 1e-12, detail: 'max err ' + maxSph.toExponential(2) },
      { label: 'geodesic circle in a vertical plane (⊥ equator)', pass: Math.abs(n.z) / len3(n) < 1e-9 && maxVert < 1e-9, detail: 'max coplanarity err ' + maxVert.toExponential(2) },
    ];
  },
});

/* ---------- state ---------- */

let curModel = 'poincare';
let A = null, B = null, C = null;   // canonical hyperboloid points

const M = () => MODELS[curModel];

function loadFromHash() {
  try {
    const h = location.hash.replace(/^#/, '');
    if (!h) return;
    for (const part of h.split(';')) {
      let m = part.match(/^m=(\w+)$/);
      if (m && MODELS[m[1]]) { curModel = m[1]; continue; }
      m = part.match(/^([ABC])=(-?[\d.]+),(-?[\d.]+)$/);
      if (!m) continue;
      const d = { x: parseFloat(m[2]), y: parseFloat(m[3]) };
      if (len2(d) < 1) {
        const hp = diskToH(d);
        if (m[1] === 'A') A = hp; else if (m[1] === 'B') B = hp; else C = hp;
      }
    }
  } catch (e) { /* ignore */ }
}

function syncHash() {
  const parts = ['m=' + curModel];
  for (const [tag, h] of [['A', A], ['B', B], ['C', C]]) {
    if (h) { const d = hToDisk(h); parts.push(tag + '=' + d.x.toFixed(4) + ',' + d.y.toFixed(4)); }
  }
  history.replaceState(null, '', '#' + parts.join(';'));
}

/* ---------- drawing ---------- */

function projectPx(h) { return M().toModelPx(h); }

function inDomain(h) {
  const mm = M();
  if (mm.dim === 3) return true;
  return mm.domainOk(mm.toModel(h));
}

function drawGeodesicCurve(h1, h2, color, width, t0, t1, n) {
  const s = geodesicSamples(h1, h2, n, t0, t1);
  ctx.strokeStyle = color;
  ctx.lineWidth = width;
  ctx.beginPath();
  let prev = null;
  for (const pt of s) {
    if (!inDomain(pt.h)) { prev = null; continue; }
    const p = projectPx(pt.h);
    if (p.x < -30 || p.x > SIZE + 30 || p.y < -30 || p.y > SIZE + 30) { prev = null; continue; }
    if (prev) { ctx.moveTo(prev.x, prev.y); ctx.lineTo(p.x, p.y); }
    prev = p;
  }
  ctx.stroke();
}

function tangentPx(hP, hQ) {
  const t = e2dir(hP, hQ);
  const p0 = projectPx(hP);
  const p1 = projectPx(add3(hP, scale3(t, 0.05)));
  const d = { x: p1.x - p0.x, y: p1.y - p0.y };
  const l = Math.hypot(d.x, d.y) || 1;
  return { x: d.x / l, y: d.y / l };
}

function drawAngleArc(hP, hQ, hR, color, tag) {
  const q = projectPx(hP);
  const t1 = tangentPx(hP, hQ), t2 = tangentPx(hP, hR);
  const a1 = Math.atan2(t1.y, t1.x), a2 = Math.atan2(t2.y, t2.x);
  const dAng = normAng(a2 - a1);
  const ccw = dAng > Math.PI; // draw the smaller arc (interior angle ≤ π)
  ctx.strokeStyle = color;
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.arc(q.x, q.y, 26, a1, a2, ccw);
  ctx.stroke();
  let bx = t1.x + t2.x, by = t1.y + t2.y;
  const bl = Math.hypot(bx, by) || 1;
  ctx.fillStyle = color;
  ctx.font = 'bold 14px ui-monospace, Menlo, Consolas, monospace';
  ctx.fillText(tag, q.x + 38 * bx / bl, q.y + 38 * by / bl + 5);
}

function drawPoint(h, color, tag) {
  const q = projectPx(h);
  ctx.beginPath();
  ctx.arc(q.x, q.y, 7, 0, TAU);
  ctx.fillStyle = color;
  ctx.fill();
  ctx.lineWidth = 2;
  ctx.strokeStyle = '#0d1117';
  ctx.stroke();
  ctx.fillStyle = color;
  ctx.font = 'bold 14px ui-monospace, Menlo, Consolas, monospace';
  ctx.fillText(tag, q.x + 12, q.y - 10);
}

function draw() {
  ctx.clearRect(0, 0, SIZE, SIZE);
  ctx.fillStyle = '#010409';
  ctx.fillRect(0, 0, SIZE, SIZE);
  const mm = M();

  // background: boundary + grid
  ctx.lineWidth = 2;
  ctx.strokeStyle = '#8b949e';
  if (mm.dim === 3) mm.mesh(ctx);
  else {
    ctx.fillStyle = '#0d1117';
    ctx.fillRect(0, 0, SIZE, SIZE);
    mm.grid(ctx, mm);
    ctx.lineWidth = 2;
    ctx.strokeStyle = '#8b949e';
    mm.boundary(ctx, mm);
  }

  // for the disk model: dashed full geodesic circle + right-angle markers for AB
  if (curModel === 'poincare' && A && B && distH(A, B) > 1e-9) {
    const p = hToDisk(A), q = hToDisk(B);
    const g = geodesicThrough(p, q);
    if (g.type === 'arc') {
      const cp = mm.toPx(g.c);
      ctx.save();
      ctx.strokeStyle = 'rgba(88,166,255,0.25)';
      ctx.setLineDash([5, 6]);
      ctx.lineWidth = 1;
      ctx.beginPath(); ctx.arc(cp.x, cp.y, g.r * mm.s, 0, TAU); ctx.stroke();
      ctx.restore();
      // radii + right-angle markers at the boundary intersections
      ctx.strokeStyle = 'rgba(88,166,255,0.7)';
      ctx.lineWidth = 1.2;
      ctx.setLineDash([3, 4]);
      for (const b of [g.b1, g.b2]) {
        const pb = mm.toPx(b);
        ctx.beginPath(); ctx.moveTo(CEN, CEN); ctx.lineTo(pb.x, pb.y); ctx.stroke();
        ctx.beginPath(); ctx.moveTo(cp.x, cp.y); ctx.lineTo(pb.x, pb.y); ctx.stroke();
        const e1 = { x: -b.x / len2(b), y: -b.y / len2(b) };
        const r2 = sub2(b, g.c), l2 = len2(r2) || 1;
        const e2 = { x: r2.x / l2, y: r2.y / l2 };
        const s = 0.035;
        const P = v => mm.toPx(v);
        const p1 = P({ x: b.x + s * e1.x, y: b.y + s * e1.y });
        const p2 = P({ x: b.x + s * (e1.x + e2.x), y: b.y + s * (e1.y + e2.y) });
        const p3 = P({ x: b.x + s * e2.x, y: b.y + s * e2.y });
        ctx.strokeStyle = '#f85149'; ctx.lineWidth = 1.5; ctx.setLineDash([]);
        ctx.beginPath(); ctx.moveTo(p1.x, p1.y); ctx.lineTo(p2.x, p2.y); ctx.lineTo(p3.x, p3.y); ctx.stroke();
      }
      ctx.setLineDash([]);
      ctx.fillStyle = '#58a6ff';
      ctx.font = 'bold 14px ui-monospace, Menlo, Consolas, monospace';
      ctx.fillText('c', cp.x + 10, cp.y - 8);
    }
  }

  // geodesics
  const pairs = [[B, C], [C, A], [A, B]];
  for (const [h1, h2] of pairs) {
    if (!h1 || !h2 || distH(h1, h2) <= 1e-9) continue;
    drawGeodesicCurve(h1, h2, '#3fb950', 3, undefined, undefined, 400);
    drawGeodesicCurve(h1, h2, '#a5ff7f', 5, 0, distH(h1, h2), 120);
  }

  // triangle angle arcs
  if (A && B && C && triangleH(A, B, C)) {
    drawAngleArc(A, B, C, '#f0883e', 'α');
    drawAngleArc(B, C, A, '#d2a8ff', 'β');
    drawAngleArc(C, A, B, '#39c5cf', 'γ');
  }

  if (A) drawPoint(A, '#f0883e', 'A');
  if (B) drawPoint(B, '#d2a8ff', 'B');
  if (C) drawPoint(C, '#39c5cf', 'C');
}

/* ---------- panel ---------- */

const $ = id => document.getElementById(id);
const fmt = v => (typeof v === 'number' ? v.toFixed(6) : v);
const deg = r => (r * 180 / Math.PI).toFixed(4) + '°';

function fmtModelPt(h) {
  if (!h) return '—';
  const mm = M();
  if (mm.dim === 3) {
    const s = mm.toSurf(h);
    return `(${fmt(s.x)}, ${fmt(s.y)}, ${fmt(s.z)})`;
  }
  const m = mm.toModel(h);
  return `(${fmt(m.x)}, ${fmt(m.y)})`;
}

function updatePanel() {
  $('ptA').textContent = fmtModelPt(A);
  $('ptB').textContent = fmtModelPt(B);
  $('ptC').textContent = fmtModelPt(C);

  const mm = M();
  if (A && B && distH(A, B) > 1e-9) {
    $('gType').textContent = mm.describe(A, B);
    $('gDist').textContent = fmt(distH(A, B));
    const rows = mm.checks ? mm.checks(A, B) : [];
    $('modelChecks').innerHTML = rows.map(r =>
      '<tr><td class="k">' + r.label + '</td><td>' +
      (r.pass ? '<span class="ok">PASS</span>' : '<span class="bad">FAIL</span>') +
      (r.detail ? ' ' + r.detail : '') + '</td></tr>').join('') || '<tr><td class="k">—</td><td>—</td></tr>';
  } else {
    $('gType').textContent = '—';
    $('gDist').textContent = '—';
    $('modelChecks').innerHTML = '<tr><td class="k">—</td><td>place two points</td></tr>';
  }

  const tri = triangleH(A, B, C);
  if (!tri) {
    for (const id of ['triSides', 'triAngles', 'triSum', 'triDefect', 'triArea', 'triLOC', 'triX']) $(id).textContent = A && B && C ? 'degenerate' : '—';
  } else {
    $('triSides').textContent = `a=${fmt(tri.a)}  b=${fmt(tri.b)}  c=${fmt(tri.c)}`;
    $('triAngles').textContent = `α=${deg(tri.alpha)}  β=${deg(tri.beta)}  γ=${deg(tri.gamma)}`;
    $('triSum').textContent = deg(tri.sum) + '  (π = 180°; Euclidean limit)';
    $('triDefect').innerHTML = fmt(tri.defect) + ' rad ' + (tri.defect > -1e-12 ? '<span class="ok">≥ 0</span>' : '<span class="bad">FAIL</span>');
    $('triArea').textContent = fmt(tri.defect) + '  (= defect, K = −1)';
    const err = Math.max(
      Math.abs(locAngle(tri.a, tri.b, tri.c) - tri.alpha),
      Math.abs(locAngle(tri.b, tri.c, tri.a) - tri.beta),
      Math.abs(locAngle(tri.c, tri.a, tri.b) - tri.gamma));
    $('triLOC').innerHTML = 'max |measured − law-of-cosines| = ' + err.toExponential(2) + ' rad ' + (err < 1e-9 ? '<span class="ok">OK</span>' : '<span class="bad">FAIL</span>');
    // cross-model check: Poincaré disk is conformal, so its Euclidean tangent
    // angle must equal the canonical Minkowski angle
    const dA = hToDisk(A), dB = hToDisk(B), dC = hToDisk(C);
    const xerr = Math.max(
      Math.abs(angleAtDisk(dA, dB, dC) - tri.alpha),
      Math.abs(angleAtDisk(dB, dC, dA) - tri.beta),
      Math.abs(angleAtDisk(dC, dA, dB) - tri.gamma));
    $('triX').innerHTML = 'disk-Euclidean vs canonical: ' + xerr.toExponential(2) + ' rad ' + (xerr < 1e-9 ? '<span class="ok">OK</span>' : '<span class="bad">FAIL</span>');
  }
}

/* ---------- self-tests ---------- */

function mulberry32(a) {
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function randDiskPt(rng, maxR) {
  const r = Math.sqrt(rng()) * (maxR || 0.9);
  const a = rng() * TAU;
  return { x: r * Math.cos(a), y: r * Math.sin(a) };
}

function runSelfTests() {
  const lines = [];
  let pass = 0, fail = 0;
  const t = (name, cond, detail) => {
    lines.push((cond ? 'PASS' : 'FAIL') + '  ' + name + (detail ? '  [' + detail + ']' : ''));
    cond ? pass++ : fail++;
  };
  const rng = mulberry32(20240613);
  const randH = () => diskToH(randDiskPt(rng, 0.95));

  // ---- canonical hyperboloid ----
  {
    let maxShell = 0, maxZ = Infinity;
    for (let i = 0; i < 20; i++) {
      const h = randH();
      maxShell = Math.max(maxShell, Math.abs(mink(h, h) + 1));
      maxZ = Math.min(maxZ, h.z);
    }
    t('canonical points on shell x²+y²−z²=−1, z>0', maxShell < 1e-12 && maxZ > 0, 'max |B(h,h)+1| = ' + maxShell.toExponential(2));
    let maxSym = 0, maxSelf = 0, maxVsDisk = 0;
    for (let i = 0; i < 30; i++) {
      const u = randH(), v = randH();
      maxSym = Math.max(maxSym, Math.abs(distH(u, v) - distH(v, u)));
      maxSelf = Math.max(maxSelf, distH(u, u));
      maxVsDisk = Math.max(maxVsDisk, Math.abs(distH(u, v) - distDisk(hToDisk(u), hToDisk(v))));
    }
    // arcosh(1+ε) ≈ √(2ε) amplifies fp noise near 1, hence the looser bound on d(h,h)
    t('canonical distance symmetric, d(h,h)=0', maxSym < 1e-12 && maxSelf < 1e-9, 'max self-dist ' + maxSelf.toExponential(2));
    t('canonical distance = Poincaré disk formula (30 pairs)', maxVsDisk < 1e-9, 'max err ' + maxVsDisk.toExponential(2));
    let maxKlein = 0, maxAng = 0;
    for (let i = 0; i < 30; i++) {
      const u = randH(), v = randH(), w = randH();
      maxKlein = Math.max(maxKlein, Math.abs(distH(u, v) - distKlein(hToKlein(u), hToKlein(v))));
      const aCanon = angleAtH(u, v, w);
      const aDisk = angleAtDisk(hToDisk(u), hToDisk(v), hToDisk(w));
      const aKlein = angleAtKlein(hToKlein(u), hToKlein(v), hToKlein(w));
      maxAng = Math.max(maxAng, Math.abs(aCanon - aDisk), Math.abs(aCanon - aKlein));
    }
    t('canonical distance = Klein formula (30 pairs)', maxKlein < 1e-9, 'max err ' + maxKlein.toExponential(2));
    t('angles agree: canonical vs disk-Euclidean vs Klein-lift', maxAng < 1e-9, 'max err ' + maxAng.toExponential(2) + ' rad');
  }

  // ---- projection round-trips ----
  {
    let maxRt = 0;
    for (const id of ['poincare', 'klein', 'halfplane', 'band', 'gans']) {
      const mm = MODELS[id];
      for (let i = 0; i < 10; i++) {
        const h = randH();
        const back = mm.toH(mm.toModel(h));
        maxRt = Math.max(maxRt, Math.abs(hToDisk(back).x - hToDisk(h).x), Math.abs(hToDisk(back).y - hToDisk(h).y));
      }
    }
    t('2D projection round-trips (5 models × 10 pts)', maxRt < 1e-9, 'max err ' + maxRt.toExponential(2));
    let maxHemi = 0;
    for (let i = 0; i < 10; i++) {
      const h = randH();
      const s = hToHemi(h);
      maxHemi = Math.max(maxHemi, Math.abs(len3(s) - 1), Math.abs(s.z) < 0 ? 1 : 0);
      const back = hemiToH(s);
      maxHemi = Math.max(maxHemi, Math.abs(distH(back, h) ));
    }
    t('hemisphere: points on unit sphere, z>0, round-trip', maxHemi < 1e-9, 'max err ' + maxHemi.toExponential(2));
  }

  // ---- Poincaré disk: diameter & orthogonality ----
  for (const phi of [0.2, 1.7, 3.1, 5.0, Math.PI / 2]) {
    const p = { x: 0.4 * Math.cos(phi), y: 0.4 * Math.sin(phi) };
    const q = { x: -0.6 * Math.cos(phi), y: -0.6 * Math.sin(phi) };
    const g = geodesicThrough(p, q);
    t(`disk: diameter φ=${phi.toFixed(2)} classified as straight segment`, g.type === 'diameter' && Math.abs(cross2(p, q)) < 1e-12);
  }
  t('disk: geodesic through origin is a diameter', geodesicThrough({ x: 0, y: 0 }, { x: 0.3, y: 0.4 }).type === 'diameter');
  {
    let maxInv = 0, maxInc = 0, maxBnd = 0, maxAng = 0;
    for (let i = 0; i < 50; i++) {
      const p = randDiskPt(rng), q = randDiskPt(rng);
      if (Math.abs(cross2(p, q)) < 1e-3) { i--; continue; }
      const g = geodesicThrough(p, q);
      if (g.type !== 'arc') { t('disk: random pair is an arc', false); continue; }
      maxInv = Math.max(maxInv, Math.abs(g.d2 - g.r * g.r - 1));
      maxInc = Math.max(maxInc, Math.abs(len2(sub2(p, g.c)) - g.r), Math.abs(len2(sub2(q, g.c)) - g.r));
      maxBnd = Math.max(maxBnd, Math.abs(len2(g.b1) - 1), Math.abs(len2(g.b2) - 1));
      maxAng = Math.max(maxAng, Math.abs(boundaryAngle(g, g.b1) - Math.PI / 2), Math.abs(boundaryAngle(g, g.b2) - Math.PI / 2));
    }
    t('disk: orthogonality invariant |c|²−r²−1 ≈ 0 (50 pairs)', maxInv < 1e-9, 'max err ' + maxInv.toExponential(2));
    t('disk: both points lie on the geodesic circle', maxInc < 1e-9, 'max err ' + maxInc.toExponential(2));
    t('disk: boundary intersections lie on |z|=1', maxBnd < 1e-12, 'max err ' + maxBnd.toExponential(2));
    t('disk: geodesic meets boundary orthogonally (90°)', maxAng < 1e-9, 'max dev ' + (maxAng * 180 / Math.PI).toExponential(2) + '°');
    const d0 = distDisk({ x: 0, y: 0 }, { x: 0.5, y: 0 });
    t('disk: d(O,(0.5,0)) = 2·artanh(0.5)', Math.abs(d0 - 2 * Math.atanh(0.5)) < 1e-12);
  }

  // ---- Klein ----
  {
    let maxCol = 0, maxEnd = 0;
    for (let i = 0; i < 20; i++) {
      const u = randH(), v = randH();
      if (distH(u, v) < 0.05) { i--; continue; }
      const s = geodesicSamples(u, v, 60, -6, distH(u, v) + 6).map(p => ({ m: hToKlein(p.h) }));
      const p = hToKlein(u), q = hToKlein(v);
      const chord = len2(sub2(q, p)) || 1;
      for (const pt of s) maxCol = Math.max(maxCol, Math.abs(cross2(sub2(pt.m, p), sub2(q, p))) / chord);
      maxEnd = Math.max(maxEnd, Math.abs(norm2(s[0].m) - 1), Math.abs(norm2(s[s.length - 1].m) - 1));
    }
    t('klein: geodesics are straight chords (20 pairs)', maxCol < 1e-9, 'max err ' + maxCol.toExponential(2));
    t('klein: extended geodesic ends on the boundary |k|=1', maxEnd < 1e-3, 'max | |k|²−1 | = ' + maxEnd.toExponential(2));
  }

  // ---- half-plane ----
  {
    let maxFit = 0, minV = Infinity, vert = 0, circ = 0;
    for (let i = 0; i < 20; i++) {
      const u = randH(), v = randH();
      if (distH(u, v) < 0.05) { i--; continue; }
      const s = geodesicSamples(u, v, 80, -6, distH(u, v) + 6).map(p => ({ m: hToHP(p.h) })).filter(p => p.m.y > 0);
      for (const p of s) minV = Math.min(minV, p.m.y);
      const c = hpGeodesicCircle(s);
      if (c.vertical) { vert++; continue; }
      circ++;
      maxFit = Math.max(maxFit, c.maxErr / Math.max(1, c.R2));
    }
    t('halfplane: all samples in upper half-plane', minV > 0, 'min v = ' + minV.toExponential(2));
    t('halfplane: geodesics are vertical rays or semicircles centered on the real axis', maxFit < 1e-8, circ + ' circles, ' + vert + ' vertical, max rel err ' + maxFit.toExponential(2));
  }

  // ---- band ----
  {
    let maxFit = 0, okBand = true;
    for (let i = 0; i < 20; i++) {
      const u = randH(), v = randH();
      if (distH(u, v) < 0.05) { i--; continue; }
      const s = geodesicSamples(u, v, 80, -6, distH(u, v) + 6).map(p => ({ m: hToBand(p.h) }));
      const inB = s.filter(p => p.m.y > 0 && p.m.y < Math.PI);
      if (inB.length < 10) { okBand = false; continue; }
      const hp = inB.map(p => ({ m: { x: p.m.x, y: Math.tan(p.m.y / 2) } }));
      const c = hpGeodesicCircle(hp);
      if (!c.vertical) maxFit = Math.max(maxFit, c.maxErr / Math.max(1, c.R2));
    }
    t('band: geodesics stay in 0<y<π', okBand);
    t('band: geodesics map back to half-plane circles centered on ℝ', maxFit < 1e-8, 'max rel err ' + maxFit.toExponential(2));
  }

  // ---- Gans ----
  {
    let maxErr = 0;
    for (let i = 0; i < 20; i++) {
      const u = randH(), v = randH();
      if (distH(u, v) < 0.05) { i--; continue; }
      const n = cross3(u, v);
      const s = geodesicSamples(u, v, 80, -6, distH(u, v) + 6);
      for (const p of s) {
        const g = hToGans(p.h);
        const lhs = g.x * n.x + g.y * n.y;
        const rhs = n.z * n.z * (1 + norm2(g));
        maxErr = Math.max(maxErr, Math.abs(lhs * lhs - rhs) / Math.max(1, rhs));
      }
    }
    t('gans: geodesics are hyperbola branches (n·h=0 conic)', maxErr < 1e-8, 'max rel err ' + maxErr.toExponential(2));
  }

  // ---- hyperboloid ----
  {
    let maxShell = 0, maxPlane = 0;
    for (let i = 0; i < 20; i++) {
      const u = randH(), v = randH();
      if (distH(u, v) < 0.05) { i--; continue; }
      const s = geodesicSamples(u, v, 40, -4, distH(u, v) + 4);
      for (const p of s) {
        // B(x,x) = cosh²t·(−1) + sinh²t·1 = −1 in exact arithmetic; fp error scales with cosh²t
        const t = p.t;
        maxShell = Math.max(maxShell, Math.abs(mink(p.h, p.h) + 1) / Math.max(1, Math.cosh(t) * Math.cosh(t)));
        maxPlane = Math.max(maxPlane, Math.abs(dot3(cross3(u, v), p.h)) / Math.max(1e-12, len3(cross3(u, v))));
      }
    }
    t('hyperboloid: geodesic samples stay on the shell (rel. err)', maxShell < 1e-12, 'max rel err ' + maxShell.toExponential(2));
    t('hyperboloid: geodesic lies in the plane span(u,v) through the origin', maxPlane < 1e-9, 'max |n·x|/|n| = ' + maxPlane.toExponential(2));
  }

  // ---- hemisphere ----
  {
    let maxSph = 0, maxVert = 0, maxCoplanar = 0;
    for (let i = 0; i < 20; i++) {
      const u = randH(), v = randH();
      if (distH(u, v) < 0.05) { i--; continue; }
      const s = geodesicSamples(u, v, 40, -4, distH(u, v) + 4).map(p => hToHemi(p.h));
      for (const p of s) maxSph = Math.max(maxSph, Math.abs(len3(p) - 1), p.z < 0 ? 1 : 0);
      const n = cross3(sub2v(s[1], s[0]), sub2v(s[2], s[0]));
      maxVert = Math.max(maxVert, Math.abs(n.z) / Math.max(1e-12, len3(n)));
      for (const p of s) maxCoplanar = Math.max(maxCoplanar, Math.abs(dot3(n, sub2v(p, s[0]))) / Math.max(1e-12, len3(n)));
    }
    t('hemisphere: samples on unit sphere, z≥0', maxSph < 1e-12, 'max err ' + maxSph.toExponential(2));
    t('hemisphere: geodesic circles lie in vertical planes (⊥ equator)', maxVert < 1e-9 && maxCoplanar < 1e-9, 'max |n_z|/|n| = ' + maxVert.toExponential(2));
  }

  // ---- triangles (canonical) ----
  {
    let maxLocErr = 0, maxSum = -Infinity, minDefect = Infinity;
    let done = 0, guard = 0;
    while (done < 30 && guard++ < 3000) {
      const p = randH(), q = randH(), r = randH();
      const tri = triangleH(p, q, r);
      if (!tri || tri.a < 1e-3 || tri.b < 1e-3 || tri.c < 1e-3) continue;
      done++;
      maxLocErr = Math.max(maxLocErr,
        Math.abs(locAngle(tri.a, tri.b, tri.c) - tri.alpha),
        Math.abs(locAngle(tri.b, tri.c, tri.a) - tri.beta),
        Math.abs(locAngle(tri.c, tri.a, tri.b) - tri.gamma));
      maxSum = Math.max(maxSum, tri.sum);
      minDefect = Math.min(minDefect, tri.defect);
    }
    t('triangles: angles match hyperbolic law of cosines (30 random)', maxLocErr < 1e-9, 'max err ' + maxLocErr.toExponential(2) + ' rad');
    t('triangles: angle sum < π', maxSum < Math.PI, 'max sum ' + maxSum.toFixed(9));
    t('triangles: defect δ = π−Σ > 0 (= area, K=−1)', minDefect > 0, 'min defect ' + minDefect.toExponential(3));
    const s = 1e-3;
    const tri = triangleH(diskToH({ x: s, y: 0 }), diskToH({ x: 0, y: s }), diskToH({ x: -0.7 * s, y: -0.7 * s }));
    t('triangles: tiny triangle near origin has sum ≈ π (Euclidean limit)', Math.abs(tri.sum - Math.PI) < 1e-5, 'sum = ' + tri.sum.toFixed(9));
  }

  lines.unshift(`== self-tests: ${pass} passed, ${fail} failed ==`);
  $('testOut').textContent = lines.join('\n');
  return fail === 0;
}

function sub2v(a, b) { return { x: a.x - b.x, y: a.y - b.y, z: a.z - b.z }; }

/* ---------- interaction ---------- */

function canvasPos(ev) {
  const rect = canvas.getBoundingClientRect();
  return { x: (ev.clientX - rect.left) * (SIZE / rect.width), y: (ev.clientY - rect.top) * (SIZE / rect.height) };
}

function nearestPoint(px) {
  const cand = [];
  if (A) cand.push({ d: Math.hypot(projectPx(A).x - px.x, projectPx(A).y - px.y), set: v => { A = v; } });
  if (B) cand.push({ d: Math.hypot(projectPx(B).x - px.x, projectPx(B).y - px.y), set: v => { B = v; } });
  if (C) cand.push({ d: Math.hypot(projectPx(C).x - px.x, projectPx(C).y - px.y), set: v => { C = v; } });
  cand.sort((a, b) => a.d - b.d);
  return cand[0] || null;
}

// screen px → canonical hyperboloid point (or null)
function pxToH(px) {
  const mm = M();
  if (mm.dim === 3) {
    const p = mm.raycast(px);
    return p ? mm.toH(p) : null;
  }
  const m = mm.fromPx(px);
  return mm.toH(mm.clampM ? mm.clampM(m) : m);
}

let drag = null, downAt = null, rotating = false, pendingRotate = false, lastPx = null;

canvas.addEventListener('pointerdown', ev => {
  ev.preventDefault();
  const px = canvasPos(ev);
  const near = nearestPoint(px);
  if (near && near.d < 18) {
    drag = near;
  } else {
    pendingRotate = M().dim === 3;   // in 3D views, dragging empty space rotates the camera
  }
  canvas.setPointerCapture(ev.pointerId);
  downAt = px; lastPx = px;
});

canvas.addEventListener('pointermove', ev => {
  const px = canvasPos(ev);
  if (drag) {
    const h = pxToH(px);
    if (h) { drag.set(h); draw(); updatePanel(); syncHash(); }
  } else if (pendingRotate) {
    if (!rotating && Math.hypot(px.x - downAt.x, px.y - downAt.y) > 6) rotating = true;
    if (rotating) {
      cam.ry += (px.x - lastPx.x) * 0.01;
      cam.rx += (px.y - lastPx.y) * 0.01;
      draw();
    }
  }
  lastPx = px;
});

canvas.addEventListener('pointerup', ev => {
  const px = canvasPos(ev);
  if (!drag && !rotating && downAt && Math.hypot(px.x - downAt.x, px.y - downAt.y) < 6) {
    const h = pxToH(px);
    if (h) {
      if (!A) A = h;
      else if (!B) B = h;
      else if (!C) C = h;
      else nearestPoint(px).set(h);
      draw(); updatePanel(); syncHash();
    }
  }
  drag = null; downAt = null; rotating = false; pendingRotate = false;
});

canvas.addEventListener('contextmenu', ev => ev.preventDefault());

function randH(maxR) { return diskToH(randDiskPt(Math.random, maxR || 0.8)); }

$('btnClear').addEventListener('click', () => { A = null; B = null; C = null; draw(); updatePanel(); syncHash(); });
$('btnRandom').addEventListener('click', () => {
  A = randH(); B = randH();
  if (distH(A, B) < 0.05) B = { x: -B.x, y: -B.y, z: B.z };
  C = null;
  draw(); updatePanel(); syncHash();
});
$('btnTri').addEventListener('click', () => {
  A = randH(); B = randH(); C = randH();
  if (distH(A, B) < 0.05) B = { x: -B.x, y: -B.y, z: B.z };
  draw(); updatePanel(); syncHash();
});
$('btnTests').addEventListener('click', runSelfTests);
$('modelSel').addEventListener('change', ev => {
  curModel = ev.target.value;
  draw(); updatePanel(); syncHash();
});

/* ---------- init ---------- */

loadFromHash();
document.getElementById('modelSel').value = curModel;
draw();
updatePanel();
runSelfTests();
