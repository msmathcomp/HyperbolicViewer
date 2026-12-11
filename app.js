'use strict';
/* ============================================================
 * Hyperbolic Geometry Explorer — Poincaré disk model
 *
 * Math summary
 * ------------
 * Points: z = (x, y) with |z| < 1 (unit disk).
 * Geodesics: diameters (lines through the origin) or circular arcs
 * meeting the boundary circle |z| = 1 orthogonally, i.e. circles
 * with center c and radius r satisfying |c|² = r² + 1.
 * Given two points p, q, the center solves the linear system
 *     p·c = (|p|² + 1)/2 ,  q·c = (|q|² + 1)/2
 * (from |p−c|² = |c|² − 1). If det = cross(p,q) ≈ 0 the points are
 * on a diameter and the geodesic is a straight segment.
 * The model is conformal, so hyperbolic angles = Euclidean angles
 * between tangent vectors of the geodesics at a vertex.
 * Hyperbolic distance:
 *     d(p,q) = arcosh(1 + 2|p−q|² / ((1−|p|²)(1−|q|²)))
 * Triangle area (Gauss–Bonnet, curvature K = −1):  area = π − (α+β+γ).
 * Hyperbolic law of cosines (independent check of measured angles):
 *     cos α = (cosh b · cosh c − cosh a) / (sinh b · sinh c)
 * ============================================================ */

const TAU = Math.PI * 2;
const canvas = document.getElementById('view');
const ctx = canvas.getContext('2d');
const SIZE = 720;               // logical canvas size in px
const CEN = SIZE / 2;
const SCALE = 330;              // px per unit; disk radius = SCALE px
const DPR = Math.min(window.devicePixelRatio || 1, 2);
canvas.width = SIZE * DPR;
canvas.height = SIZE * DPR;
canvas.style.width = SIZE + 'px';
canvas.style.height = SIZE + 'px';
ctx.setTransform(DPR, 0, 0, DPR, 0, 0);

const toPx = p => ({ x: CEN + p.x * SCALE, y: CEN - p.y * SCALE });
const toMath = px => ({ x: (px.x - CEN) / SCALE, y: (CEN - px.y) / SCALE });
const norm2 = p => p.x * p.x + p.y * p.y;
const cross = (p, q) => p.x * q.y - p.y * q.x;
const sub = (p, q) => ({ x: p.x - q.x, y: p.y - q.y });
const len = p => Math.hypot(p.x, p.y);
const clampInside = p => {
  const r = len(p);
  const maxR = 0.995;
  return r > maxR ? { x: p.x / r * maxR, y: p.y / r * maxR } : { x: p.x, y: p.y };
};

/* ---------- core math ---------- */

// Geodesic through two interior points p, q.
function geodesicThrough(p, q) {
  const det = cross(p, q);
  if (Math.abs(det) < 1e-12) {
    // p, q, origin collinear -> diameter (straight segment through O)
    const d = sub(q, p);
    const l = len(d) || 1;
    return { type: 'diameter', u: { x: d.x / l, y: d.y / l } };
  }
  const s1 = (norm2(p) + 1) / 2;
  const s2 = (norm2(q) + 1) / 2;
  // solve [p.x p.y; q.x q.y] * c = [s1; s2]  (Cramer)
  const a = (s1 * q.y - s2 * p.y) / det;
  const b = (p.x * s2 - q.x * s1) / det;
  const c = { x: a, y: b };
  const d2 = a * a + b * b;
  const r = Math.sqrt(d2 - 1);           // from |c|² = r² + 1
  // intersections with the unit circle: foot at c/|c|², half-chord h
  const d = Math.sqrt(d2);
  const fx = a / d2, fy = b / d2;
  const h = Math.sqrt(Math.max(0, 1 - 1 / d2));
  const ux = -b / d, uy = a / d;         // unit vector perpendicular to c
  const b1 = { x: fx + h * ux, y: fy + h * uy };
  const b2 = { x: fx - h * ux, y: fy - h * uy };
  return { type: 'arc', c, r, d, b1, b2, d2 };
}

// Angle between the tangents of the unit circle and the geodesic circle
// at a boundary intersection point b. Acute angle in radians (90° iff orthogonal).
function boundaryAngle(g, b) {
  if (g.type === 'diameter') {
    const t = { x: -g.u.y, y: g.u.x };   // tangent of unit circle at +u
    return Math.acos(Math.min(1, Math.abs(t.x * g.u.x + t.y * g.u.y)));
  }
  const r1 = { x: -b.x, y: -b.y };                 // radius of unit circle (inward)
  const r2 = sub(b, g.c);                          // radius of geodesic circle
  const dot = Math.abs((r1.x * r2.x + r1.y * r2.y) / (len(r1) * len(r2)));
  return Math.acos(Math.min(1, dot));
}

function hypDistance(p, q) {
  const diff = sub(p, q);
  const t = 1 + (2 * norm2(diff)) / ((1 - norm2(p)) * (1 - norm2(q)));
  return Math.acosh(Math.max(1, t));
}

// Midpoint of the sub-arc of geodesic g from p to q that lies inside the disk.
function arcMidpoint(g, p, q) {
  if (g.type === 'diameter') {
    const m = { x: (p.x + q.x) / 2, y: (p.y + q.y) / 2 };
    return m;
  }
  const cp = g.c;
  const a1 = Math.atan2(p.y - cp.y, p.x - cp.x);
  const a2 = Math.atan2(q.y - cp.y, q.x - cp.x);
  const norm = x => ((x % TAU) + TAU) % TAU;
  const m1 = a1 + norm(a2 - a1) / 2;
  const cand = { x: cp.x + g.r * Math.cos(m1), y: cp.y + g.r * Math.sin(m1) };
  if (len(cand) <= 1) return cand;
  const m2 = m1 + Math.PI;
  return { x: cp.x + g.r * Math.cos(m2), y: cp.y + g.r * Math.sin(m2) };
}

// Unit tangent of geodesic g at point p, pointing along the geodesic toward q.
function tangentToward(g, p, q) {
  if (g.type === 'diameter') {
    const d = sub(q, p);
    const l = len(d) || 1;
    return { x: d.x / l, y: d.y / l };
  }
  const rv = sub(p, g.c);
  let t = { x: -rv.y, y: rv.x };
  const l = len(t) || 1;
  t = { x: t.x / l, y: t.y / l };
  const m = arcMidpoint(g, p, q);
  if (t.x * (m.x - p.x) + t.y * (m.y - p.y) < 0) t = { x: -t.x, y: -t.y };
  return t;
}

// Interior angle at vertex p between geodesics p–q and p–r (radians, in (0, π)).
// Conformality of the disk model: hyperbolic angle = Euclidean angle between tangents.
function angleAt(p, q, r) {
  const gpq = geodesicThrough(p, q);
  const gpr = geodesicThrough(p, r);
  const t1 = tangentToward(gpq, p, q);
  const t2 = tangentToward(gpr, p, r);
  return Math.atan2(Math.abs(cross(t1, t2)), t1.x * t2.x + t1.y * t2.y);
}

// Triangle data for vertices A, B, C (null if incomplete/degenerate).
function triangleData(A, B, C) {
  const pairs = [[A, B], [B, C], [C, A]];
  for (const [p, q] of pairs) if (len(sub(p, q)) < 1e-9) return null;
  const a = hypDistance(B, C);   // side a opposite A
  const b = hypDistance(C, A);   // side b opposite B
  const c = hypDistance(A, B);   // side c opposite C
  const alpha = angleAt(A, B, C);
  const beta = angleAt(B, C, A);
  const gamma = angleAt(C, A, B);
  const sum = alpha + beta + gamma;
  const defect = Math.PI - sum;   // = area for curvature K = −1
  return { a, b, c, alpha, beta, gamma, sum, defect };
}

// Hyperbolic law of cosines: cos α from side lengths (independent check).
function locAngle(a, b, c) {
  const x = (Math.cosh(b) * Math.cosh(c) - Math.cosh(a)) / (Math.sinh(b) * Math.sinh(c));
  return Math.acos(Math.max(-1, Math.min(1, x)));
}

/* ---------- state ---------- */

let A = null, B = null, C = null;

function loadFromHash() {
  try {
    const h = location.hash.replace(/^#/, '');
    if (!h) return;
    for (const part of h.split(';')) {
      const m = part.match(/^([ABC])=(-?[\d.]+),(-?[\d.]+)$/);
      if (!m) continue;
      const p = clampInside({ x: parseFloat(m[2]), y: parseFloat(m[3]) });
      if (len(p) < 1) {
        if (m[1] === 'A') A = p;
        else if (m[1] === 'B') B = p;
        else C = p;
      }
    }
  } catch (e) { /* ignore malformed hash */ }
}

function syncHash() {
  const parts = [];
  if (A) parts.push('A=' + A.x.toFixed(4) + ',' + A.y.toFixed(4));
  if (B) parts.push('B=' + B.x.toFixed(4) + ',' + B.y.toFixed(4));
  if (C) parts.push('C=' + C.x.toFixed(4) + ',' + C.y.toFixed(4));
  history.replaceState(null, '', parts.length ? '#' + parts.join(';') : location.pathname);
}

/* ---------- drawing ---------- */

function draw() {
  ctx.clearRect(0, 0, SIZE, SIZE);
  ctx.fillStyle = '#010409';
  ctx.fillRect(0, 0, SIZE, SIZE);

  const gAB = (A && B && len(sub(A, B)) > 1e-9) ? geodesicThrough(A, B) : null;
  const gBC = (B && C && len(sub(B, C)) > 1e-9) ? geodesicThrough(B, C) : null;
  const gCA = (C && A && len(sub(C, A)) > 1e-9) ? geodesicThrough(C, A) : null;

  // dashed extension of the AB geodesic circle (outside the disk), if arc
  if (gAB && gAB.type === 'arc') {
    const cp = toPx(gAB.c);
    ctx.save();
    ctx.strokeStyle = 'rgba(88,166,255,0.25)';
    ctx.setLineDash([5, 6]);
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.arc(cp.x, cp.y, gAB.r * SCALE, 0, TAU);
    ctx.stroke();
    ctx.restore();
  }

  // disk fill
  ctx.beginPath();
  ctx.arc(CEN, CEN, SCALE, 0, TAU);
  ctx.fillStyle = '#0d1117';
  ctx.fill();

  // reference grid: concentric circles + spokes
  ctx.strokeStyle = 'rgba(139,148,158,0.12)';
  ctx.lineWidth = 1;
  for (const rr of [0.25, 0.5, 0.75]) {
    ctx.beginPath(); ctx.arc(CEN, CEN, rr * SCALE, 0, TAU); ctx.stroke();
  }
  for (let k = 0; k < 12; k++) {
    const a = k * Math.PI / 6;
    ctx.beginPath();
    ctx.moveTo(CEN + Math.cos(a) * SCALE, CEN - Math.sin(a) * SCALE);
    ctx.lineTo(CEN - Math.cos(a) * SCALE, CEN + Math.sin(a) * SCALE);
    ctx.stroke();
  }

  // boundary circle
  ctx.strokeStyle = '#8b949e';
  ctx.lineWidth = 2;
  ctx.beginPath(); ctx.arc(CEN, CEN, SCALE, 0, TAU); ctx.stroke();

  // geodesics
  if (gBC) drawOneGeodesic(gBC, B, C, false);
  if (gCA) drawOneGeodesic(gCA, C, A, false);
  if (gAB) drawOneGeodesic(gAB, A, B, true);

  // triangle angle arcs
  if (A && B && C) {
    const tri = triangleData(A, B, C);
    if (tri) {
      drawAngleArc(A, tangentToward(geodesicThrough(A, B), A, B), tangentToward(geodesicThrough(A, C), A, C), '#f0883e', 'α');
      drawAngleArc(B, tangentToward(geodesicThrough(B, C), B, C), tangentToward(geodesicThrough(B, A), B, A), '#d2a8ff', 'β');
      drawAngleArc(C, tangentToward(geodesicThrough(C, A), C, A), tangentToward(geodesicThrough(C, B), C, B), '#39c5cf', 'γ');
    }
  }

  // points
  if (A) drawPoint(A, '#f0883e', 'A');
  if (B) drawPoint(B, '#d2a8ff', 'B');
  if (C) drawPoint(C, '#39c5cf', 'C');
}

const normAng = x => ((x % TAU) + TAU) % TAU;

// Draw full geodesic g through p,q; highlight the edge p–q.
// If isAB, also draw the center, radii to the boundary, and right-angle markers.
function drawOneGeodesic(g, p, q, isAB) {
  ctx.lineWidth = 3;
  ctx.strokeStyle = '#3fb950';
  if (g.type === 'diameter') {
    const p1 = toPx({ x: -g.u.x, y: -g.u.y });
    const p2 = toPx({ x: g.u.x, y: g.u.y });
    ctx.beginPath(); ctx.moveTo(p1.x, p1.y); ctx.lineTo(p2.x, p2.y); ctx.stroke();
    const q1 = toPx(p), q2 = toPx(q);
    ctx.strokeStyle = '#a5ff7f';
    ctx.lineWidth = 5;
    ctx.beginPath(); ctx.moveTo(q1.x, q1.y); ctx.lineTo(q2.x, q2.y); ctx.stroke();
    return;
  }
  const cp = toPx(g.c);
  const rPx = g.r * SCALE;
  // full geodesic: arc between the two boundary intersection points,
  // choosing the sweep whose midpoint lies inside the unit disk
  const P1 = toPx(g.b1), P2 = toPx(g.b2);
  const a1 = Math.atan2(P1.y - cp.y, P1.x - cp.x);
  const a2 = Math.atan2(P2.y - cp.y, P2.x - cp.x);
  const mCCW = a1 + normAng(a2 - a1) / 2;
  const qMid = toMath({ x: cp.x + rPx * Math.cos(mCCW), y: cp.y + rPx * Math.sin(mCCW) });
  const ccw = len(qMid) > 1;
  ctx.beginPath(); ctx.arc(cp.x, cp.y, rPx, a1, a2, ccw); ctx.stroke();

  // highlight edge p–q
  const PA = toPx(p), PB = toPx(q);
  const b1a = Math.atan2(PA.y - cp.y, PA.x - cp.x);
  const b2a = Math.atan2(PB.y - cp.y, PB.x - cp.x);
  const m2 = b1a + normAng(b2a - b1a) / 2;
  const qm2 = toMath({ x: cp.x + rPx * Math.cos(m2), y: cp.y + rPx * Math.sin(m2) });
  const ccw2 = len(qm2) > 1;
  ctx.strokeStyle = '#a5ff7f';
  ctx.lineWidth = 5;
  ctx.beginPath(); ctx.arc(cp.x, cp.y, rPx, b1a, b2a, ccw2); ctx.stroke();

  if (!isAB) return;
  // center marker + radii to boundary intersections (to visualize the right angle)
  ctx.strokeStyle = 'rgba(88,166,255,0.7)';
  ctx.lineWidth = 1.2;
  ctx.setLineDash([3, 4]);
  for (const b of [g.b1, g.b2]) {
    const pb = toPx(b);
    ctx.beginPath(); ctx.moveTo(CEN, CEN); ctx.lineTo(pb.x, pb.y); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(cp.x, cp.y); ctx.lineTo(pb.x, pb.y); ctx.stroke();
    drawRightAngleMark(b, g);
  }
  ctx.setLineDash([]);
  drawCross(cp, '#58a6ff');
  label(cp, 'c', '#58a6ff', 10, -8);
  label(toPx(g.b1), 'ω₁', '#8b949e', 8, -8);
  label(toPx(g.b2), 'ω₂', '#8b949e', 8, -8);
}

function drawRightAngleMark(b, g) {
  const e1 = { x: -b.x / len(b), y: -b.y / len(b) };
  let e2;
  if (g.type === 'arc') {
    const r2 = sub(b, g.c);
    const l = len(r2) || 1;
    e2 = { x: r2.x / l, y: r2.y / l };
  } else {
    e2 = { x: g.u.x, y: g.u.y };
  }
  const s = 0.035;
  const p1 = toPx({ x: b.x + s * e1.x, y: b.y + s * e1.y });
  const p2 = toPx({ x: b.x + s * (e1.x + e2.x), y: b.y + s * (e1.y + e2.y) });
  const p3 = toPx({ x: b.x + s * e2.x, y: b.y + s * e2.y });
  ctx.strokeStyle = '#f85149';
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.moveTo(p1.x, p1.y); ctx.lineTo(p2.x, p2.y); ctx.lineTo(p3.x, p3.y);
  ctx.stroke();
}

// Small arc at vertex p between tangent directions t1, t2, with label tag.
function drawAngleArc(p, t1, t2, color, tag) {
  const q = toPx(p);
  const a1 = Math.atan2(-t1.y, t1.x);   // px-space angles (y down)
  const a2 = Math.atan2(-t2.y, t2.x);
  const ccw = cross(t1, t2) > 0;          // math-ccw => canvas anticlockwise (y flipped)
  const r = 26;
  ctx.strokeStyle = color;
  ctx.lineWidth = 1.5;
  ctx.beginPath(); ctx.arc(q.x, q.y, r, a1, a2, ccw); ctx.stroke();
  // label at the bisector
  let bx = t1.x + t2.x, by = t1.y + t2.y;
  const bl = len({ x: bx, y: by }) || 1;
  bx /= bl; by /= bl;
  const lp = toPx({ x: p.x + 0.14 * bx, y: p.y + 0.14 * by });
  label(lp, tag, color, 0, 5);
}

function drawCross(p, color) {
  const r = 5;
  ctx.strokeStyle = color;
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.moveTo(p.x - r, p.y); ctx.lineTo(p.x + r, p.y);
  ctx.moveTo(p.x, p.y - r); ctx.lineTo(p.x, p.y + r);
  ctx.stroke();
}

function drawPoint(p, color, tag) {
  const q = toPx(p);
  ctx.beginPath();
  ctx.arc(q.x, q.y, 7, 0, TAU);
  ctx.fillStyle = color;
  ctx.fill();
  ctx.lineWidth = 2;
  ctx.strokeStyle = '#0d1117';
  ctx.stroke();
  label(q, tag, color, 12, -10);
}

function label(p, text, color, dx, dy) {
  ctx.fillStyle = color;
  ctx.font = 'bold 14px ui-monospace, Menlo, Consolas, monospace';
  ctx.fillText(text, p.x + dx, p.y + dy);
}

/* ---------- panel ---------- */

const $ = id => document.getElementById(id);
const fmt = v => (typeof v === 'number' ? v.toFixed(6) : v);
const deg = r => (r * 180 / Math.PI).toFixed(4) + '°';
const fmtPt = p => p ? `(${fmt(p.x)}, ${fmt(p.y)})  |z|=${fmt(len(p))}` : '—';

function updatePanel() {
  $('ptA').textContent = fmtPt(A);
  $('ptB').textContent = fmtPt(B);
  $('ptC').textContent = fmtPt(C);
  const g = (A && B && len(sub(A, B)) > 1e-9) ? geodesicThrough(A, B) : null;

  if (!A || !B) {
    for (const id of ['gType', 'gCenter', 'gRadius', 'gOrtho', 'gAngle', 'gDist', 'chkDiameter', 'chkOrtho']) $(id).textContent = '—';
  } else if (len(sub(A, B)) <= 1e-9) {
    $('gType').textContent = 'points coincide — geodesic not unique';
  } else {
    const collinear = Math.abs(cross(A, B)) < 1e-9;
    if (g.type === 'diameter') {
      $('gType').textContent = 'diameter (straight segment through origin)';
      $('gCenter').textContent = 'at infinity';
      $('gRadius').textContent = '∞';
      $('gOrtho').textContent = 'line through center ⊥ boundary circle';
      $('gAngle').textContent = (boundaryAngle(g, g.u) * 180 / Math.PI).toFixed(9) + '° at both ends';
      $('chkDiameter').innerHTML = collinear
        ? '<span class="ok">PASS</span> |cross(A,B)| = ' + Math.abs(cross(A, B)).toExponential(2) + ' → drawn as straight segment'
        : '<span class="bad">FAIL</span>';
      $('chkOrtho').textContent = 'n/a (diameter case)';
    } else {
      $('gType').textContent = 'circular arc (orthogonal to boundary)';
      $('gCenter').textContent = `(${fmt(g.c.x)}, ${fmt(g.c.y)})`;
      $('gRadius').textContent = fmt(g.r);
      const inv = g.d2 - g.r * g.r;
      // fp error of d2 - r^2 scales with d2 (catastrophic cancellation for huge r)
      const okInv = Math.abs(inv - 1) < 1e-12 * Math.max(1, g.d2);
      $('gOrtho').innerHTML = fmt(inv) + ' (should be 1) ' + (okInv ? '<span class="ok">OK</span>' : '<span class="bad">FAIL</span>');
      const a1 = boundaryAngle(g, g.b1) * 180 / Math.PI;
      const a2 = boundaryAngle(g, g.b2) * 180 / Math.PI;
      const okAng = Math.abs(a1 - 90) < 1e-6 && Math.abs(a2 - 90) < 1e-6;
      $('gAngle').innerHTML = a1.toFixed(6) + '° / ' + a2.toFixed(6) + '° ' + (okAng ? '<span class="ok">≈ 90°</span>' : '<span class="bad">FAIL</span>');
      $('chkDiameter').textContent = 'n/a (not a diameter)';
      $('chkOrtho').innerHTML = okAng
        ? '<span class="ok">PASS</span> tangent angle at both boundary points = 90°'
        : '<span class="bad">FAIL</span>';
    }
    $('gDist').textContent = fmt(hypDistance(A, B));
  }

  // triangle section
  const tri = (A && B && C) ? triangleData(A, B, C) : null;
  if (!tri) {
    for (const id of ['triSides', 'triAngles', 'triSum', 'triDefect', 'triArea', 'triLOC']) $(id).textContent = A && B && C ? 'degenerate' : '—';
  } else {
    $('triSides').textContent = `a=${fmt(tri.a)}  b=${fmt(tri.b)}  c=${fmt(tri.c)}`;
    $('triAngles').textContent = `α=${deg(tri.alpha)}  β=${deg(tri.beta)}  γ=${deg(tri.gamma)}`;
    $('triSum').textContent = deg(tri.sum) + `  (π = 180°, Euclidean limit)`;
    const okDef = tri.defect > -1e-12;
    $('triDefect').innerHTML = fmt(tri.defect) + ' rad ' + (okDef ? '<span class="ok">≥ 0</span>' : '<span class="bad">FAIL</span>');
    $('triArea').textContent = fmt(tri.defect) + '  (= defect, K = −1)';
    const locA = locAngle(tri.a, tri.b, tri.c);
    const err = Math.max(
      Math.abs(locA - tri.alpha),
      Math.abs(locAngle(tri.b, tri.c, tri.a) - tri.beta),
      Math.abs(locAngle(tri.c, tri.a, tri.b) - tri.gamma));
    $('triLOC').innerHTML = 'max |measured − law-of-cosines| = ' + err.toExponential(2) + ' rad ' +
      (err < 1e-9 ? '<span class="ok">OK</span>' : '<span class="bad">FAIL</span>');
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

function runSelfTests() {
  const lines = [];
  let pass = 0, fail = 0;
  const t = (name, cond, detail) => {
    lines.push((cond ? 'PASS' : 'FAIL') + '  ' + name + (detail ? '  [' + detail + ']' : ''));
    cond ? pass++ : fail++;
  };
  const rng = mulberry32(20240613);
  const randPt = () => {
    const r = Math.sqrt(rng()) * 0.95;
    const a = rng() * TAU;
    return { x: r * Math.cos(a), y: r * Math.sin(a) };
  };

  // 1. Diameter cases: points on a line through the origin -> straight segment
  for (const phi of [0.2, 1.7, 3.1, 5.0, Math.PI / 2]) {
    const p = { x: 0.4 * Math.cos(phi), y: 0.4 * Math.sin(phi) };
    const q = { x: -0.6 * Math.cos(phi), y: -0.6 * Math.sin(phi) };
    const g = geodesicThrough(p, q);
    t(`diameter φ=${phi.toFixed(2)} classified as straight segment`, g.type === 'diameter' && Math.abs(cross(p, q)) < 1e-12);
  }
  t('geodesic through origin is a diameter', geodesicThrough({ x: 0, y: 0 }, { x: 0.3, y: 0.4 }).type === 'diameter');

  // 2. Random pairs: orthogonality invariant, incidence, boundary, tangent angle
  let maxInv = 0, maxInc = 0, maxBnd = 0, maxAng = 0;
  for (let i = 0; i < 50; i++) {
    const p = randPt(), q = randPt();
    if (Math.abs(cross(p, q)) < 1e-3) { i--; continue; }
    const g = geodesicThrough(p, q);
    if (g.type !== 'arc') { t('random pair ' + i + ' is an arc', false); continue; }
    maxInv = Math.max(maxInv, Math.abs(g.d2 - g.r * g.r - 1));
    maxInc = Math.max(maxInc, Math.abs(len(sub(p, g.c)) - g.r), Math.abs(len(sub(q, g.c)) - g.r));
    maxBnd = Math.max(maxBnd, Math.abs(len(g.b1) - 1), Math.abs(len(g.b2) - 1));
    maxAng = Math.max(maxAng, Math.abs(boundaryAngle(g, g.b1) - Math.PI / 2), Math.abs(boundaryAngle(g, g.b2) - Math.PI / 2));
  }
  t('orthogonality invariant |c|²−r²−1 ≈ 0 (50 random pairs)', maxInv < 1e-9, 'max err ' + maxInv.toExponential(2));
  t('both points lie on the geodesic circle', maxInc < 1e-9, 'max err ' + maxInc.toExponential(2));
  t('boundary intersections lie on |z|=1', maxBnd < 1e-12, 'max err ' + maxBnd.toExponential(2));
  t('geodesic meets boundary orthogonally (tangent angle = 90°)', maxAng < 1e-9, 'max dev ' + (maxAng * 180 / Math.PI).toExponential(2) + '°');

  // 3. Distance sanity
  {
    const p = { x: 0, y: 0 }, q = { x: 0.5, y: 0 };
    const d = hypDistance(p, q);
    const expect = 2 * Math.atanh(0.5);
    t('distance O→(0.5,0) = 2·artanh(0.5)', Math.abs(d - expect) < 1e-12, d.toFixed(12) + ' vs ' + expect.toFixed(12));
    const r = randPt(), s = randPt();
    t('distance symmetric', Math.abs(hypDistance(r, s) - hypDistance(s, r)) < 1e-12);
    t('distance to self = 0', hypDistance(r, r) < 1e-12);
  }

  // 4. Triangles: measured angles vs hyperbolic law of cosines; angle sum < π; defect = area
  {
    let maxLocErr = 0, maxSum = -Infinity, minDefect = Infinity;
    let done = 0, guard = 0;
    while (done < 30 && guard++ < 2000) {
      const p = randPt(), q = randPt(), r = randPt();
      const tri = triangleData(p, q, r);
      if (!tri || tri.a < 1e-3 || tri.b < 1e-3 || tri.c < 1e-3) continue;
      done++;
      const err = Math.max(
        Math.abs(locAngle(tri.a, tri.b, tri.c) - tri.alpha),
        Math.abs(locAngle(tri.b, tri.c, tri.a) - tri.beta),
        Math.abs(locAngle(tri.c, tri.a, tri.b) - tri.gamma));
      maxLocErr = Math.max(maxLocErr, err);
      maxSum = Math.max(maxSum, tri.sum);
      minDefect = Math.min(minDefect, tri.defect);
    }
    t('30 random triangles: measured angles match law of cosines', maxLocErr < 1e-9, 'max err ' + maxLocErr.toExponential(2) + ' rad');
    t('angle sum < π for all (hyperbolic, not Euclidean)', maxSum < Math.PI, 'max sum ' + maxSum.toFixed(9) + ' < π = ' + Math.PI.toFixed(9));
    t('angle defect δ = π−Σ > 0 (= area, K=−1)', minDefect > 0, 'min defect ' + minDefect.toExponential(3));
  }

  // 5. Euclidean limit: a tiny triangle near the origin has angle sum ≈ π
  {
    const s = 1e-3;
    const tri = triangleData({ x: s, y: 0 }, { x: 0, y: s }, { x: -0.7 * s, y: -0.7 * s });
    t('tiny triangle near origin: angle sum ≈ π (Euclidean limit)', Math.abs(tri.sum - Math.PI) < 1e-5,
      'sum = ' + tri.sum.toFixed(9) + ', π = ' + Math.PI.toFixed(9));
  }

  lines.unshift(`== self-tests: ${pass} passed, ${fail} failed ==`);
  $('testOut').textContent = lines.join('\n');
  return fail === 0;
}

/* ---------- interaction ---------- */

function canvasPos(ev) {
  const rect = canvas.getBoundingClientRect();
  return { x: (ev.clientX - rect.left) * (SIZE / rect.width), y: (ev.clientY - rect.top) * (SIZE / rect.height) };
}

function nearestPoint(px) {
  const cand = [];
  if (A) cand.push({ d: Math.hypot(toPx(A).x - px.x, toPx(A).y - px.y), set: v => { A = v; } });
  if (B) cand.push({ d: Math.hypot(toPx(B).x - px.x, toPx(B).y - px.y), set: v => { B = v; } });
  if (C) cand.push({ d: Math.hypot(toPx(C).x - px.x, toPx(C).y - px.y), set: v => { C = v; } });
  cand.sort((a, b) => a.d - b.d);
  return cand[0] || null;
}

let drag = null, downAt = null;

canvas.addEventListener('pointerdown', ev => {
  ev.preventDefault();
  const px = canvasPos(ev);
  const near = nearestPoint(px);
  if (near && near.d < 18) {
    drag = near;
    canvas.setPointerCapture(ev.pointerId);
  }
  downAt = px;
});

canvas.addEventListener('pointermove', ev => {
  if (!drag) return;
  drag.set(clampInside(toMath(canvasPos(ev))));
  draw(); updatePanel(); syncHash();
});

canvas.addEventListener('pointerup', ev => {
  const px = canvasPos(ev);
  if (!drag && downAt && Math.hypot(px.x - downAt.x, px.y - downAt.y) < 6) {
    const m = clampInside(toMath(px));
    if (!A) A = m;
    else if (!B) B = m;
    else if (!C) C = m;
    else nearestPoint(px).set(m);
    draw(); updatePanel(); syncHash();
  }
  drag = null; downAt = null;
});

canvas.addEventListener('contextmenu', ev => ev.preventDefault());

function randInterior(maxR) {
  const r = Math.sqrt(Math.random()) * (maxR || 0.8);
  const a = Math.random() * TAU;
  return clampInside({ x: r * Math.cos(a), y: r * Math.sin(a) });
}

$('btnClear').addEventListener('click', () => { A = null; B = null; C = null; draw(); updatePanel(); syncHash(); });
$('btnRandom').addEventListener('click', () => {
  A = randInterior(); B = randInterior();
  if (len(sub(A, B)) < 0.05) B = { x: -B.x, y: -B.y };
  C = null;
  draw(); updatePanel(); syncHash();
});
$('btnTri').addEventListener('click', () => {
  A = randInterior(); B = randInterior(); C = randInterior();
  if (len(sub(A, B)) < 0.05) B = { x: -B.x, y: -B.y };
  draw(); updatePanel(); syncHash();
});
$('btnTests').addEventListener('click', runSelfTests);

/* ---------- init ---------- */

loadFromHash();
draw();
updatePanel();
runSelfTests();
