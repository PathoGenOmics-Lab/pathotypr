/* A pen for the drawings of the site, so that they look like the ones of the main figure: contours with a little
   pressure, shading lines that swell where it is dark, a double helix that follows any curve. Everything is a path. */
const r1 = v => Math.round(v * 10) / 10;
const num = v => { const s = String(r1(v)); return s.replace(/^(-?)0\./, '$1.'); };
const pair = (a, b) => { const x = num(a), y = num(b); return `${x}${y[0] === '-' ? '' : ' '}${y}`; };
const join2 = (p, q) => `${p}${q[0] === '-' ? '' : ' '}${q}`;

/* the data of a path through the points: smooth (each point pulls the line) or straight */
export function trace(pts, { close = false, smooth = true } = {}) {
  let X = r1(pts[0][0]), Y = r1(pts[0][1]), d = `M${pair(X, Y)}`;
  const line = ([x, y]) => { const a = r1(x - X), b = r1(y - Y); if (!a && !b) return; d += `l${pair(a, b)}`; X = r1(X + a); Y = r1(Y + b); };
  if (!smooth || pts.length < 3) { for (const p of pts.slice(1)) line(p); return close ? `${d}z` : d; }
  for (let i = 1; i < pts.length - 1; i++) {
    const [cx, cy] = pts[i], ex = (cx + pts[i + 1][0]) / 2, ey = (cy + pts[i + 1][1]) / 2, a = r1(ex - X), b = r1(ey - Y);
    d += `q${join2(pair(cx - X, cy - Y), pair(a, b))}`; X = r1(X + a); Y = r1(Y + b);
  }
  line(pts.at(-1));
  return close ? `${d}z` : d;
}
const dist = (a, b) => Math.hypot(b[0] - a[0], b[1] - a[1]);
/* the same line with a point every `step` */
function even(pts, step = 6) {
  const total = pts.slice(1).reduce((s, p, i) => s + dist(pts[i], p), 0), n = Math.max(1, Math.round(total / step)), out = [pts[0]];
  let i = 0, done = 0;
  for (let k = 1; k < n; k++) {
    const want = (total * k) / n;
    while (i < pts.length - 2 && done + dist(pts[i], pts[i + 1]) < want) { done += dist(pts[i], pts[i + 1]); i++; }
    const l = dist(pts[i], pts[i + 1]) || 1, t = (want - done) / l;
    out.push(pts[i].map((v, j) => v + (pts[i + 1][j] - v) * t));
  }
  out.push(pts.at(-1));
  return out;
}
/* a smooth line through the points (Catmull-Rom, centripetal), of any dimension */
export function spline(pts, step = 4, closed = false) {
  const p = closed ? [pts.at(-1), ...pts, pts[0], pts[1]] : [pts[0].map((v, j) => 2 * v - pts[1][j]), ...pts, pts.at(-1).map((v, j) => 2 * v - pts.at(-2)[j])], out = [];
  const len = (a, b) => Math.sqrt(Math.hypot(...a.map((v, j) => b[j] - v))) || 1e-6;
  for (let i = 1; i < p.length - 2; i++) {
    const [a, b, c, d] = [p[i - 1], p[i], p[i + 1], p[i + 2]], t1 = len(a, b), t2 = t1 + len(b, c), t3 = t2 + len(c, d), n = Math.max(2, Math.ceil(Math.hypot(...b.map((v, j) => c[j] - v)) / step));
    for (let k = 0; k < n; k++) {
      const t = t1 + ((t2 - t1) * k) / n, mix = (u, v, s, e) => u.map((x, j) => (x * (e - t) + v[j] * (t - s)) / (e - s));
      const A = mix(a, b, 0, t1), B = mix(b, c, t1, t2), C = mix(c, d, t2, t3), D = mix(A, B, 0, t2), E = mix(B, C, t1, t3);
      out.push(mix(D, E, t1, t2));
    }
  }
  if (!closed) out.push(pts.at(-1)); else out.push(out[0]);
  return out;
}
/* a slow trembling, the same every time for the same seed */
const wave = seed => { const a = seed * 1.713, b = seed * 3.177, c = seed * 5.391; return s => (Math.sin(s / 11 + a) + 0.7 * Math.sin(s / 5.3 + b) + 0.45 * Math.sin(s / 2.7 + c)) / 2.15; };
export const random = seed => { let s = (seed * 48271) % 2147483647 || 1; return () => (s = (s * 16807) % 2147483647) / 2147483647; };
let turn = 0;
export const restart = n => { turn = n; };

const normals = p => p.map((q, i) => { const a = p[Math.max(0, i - 1)], b = p[Math.min(p.length - 1, i + 1)], l = dist(a, b) || 1; return [-(b[1] - a[1]) / l, (b[0] - a[0]) / l]; });
/* a contour: `w` at its widest, thinner at the start (a) and at the end (b) */
export function brush(pts, { w = 2, a = 0.4, b = 0.4, wob = 0.3, vary = 0.2, step = 8, reach = 18 } = {}) {
  const p = even(pts, step), n = normals(p), seed = ++turn, shake = wave(seed), press = wave(seed + 91), L = p.slice(1).reduce((s, q, i) => s + dist(p[i], q), 0), left = [], right = [];
  let s = 0;
  p.forEach((q, i) => {
    if (i) s += dist(p[i - 1], q);
    const m = Math.min(reach, L / 2), k = Math.min(1, a + (1 - a) * (s / m), b + (1 - b) * ((L - s) / m)), h = Math.max(0.12, (w / 2) * k * (1 - vary + vary * press(s / 3))), o = wob * shake(s / 4) * Math.min(1, s / m, (L - s) / m);
    left.push([q[0] + n[i][0] * (o + h), q[1] + n[i][1] * (o + h)]); right.push([q[0] + n[i][0] * (o - h), q[1] + n[i][1] * (o - h)]);
  });
  return trace([...left, ...right.reverse()], { close: true });
}
/* shading as in an engraving: each line is as wide as the tone under it, and it is not there where there is light.
   lines: [[x, y, tone], ...]. One line in two and one in four need a darker tone, so the lines end at different places. */
export function engrave(lines, { w = 1.7, gain = 2, order = [0.1, 0.42, 0.24, 0.6], step = 9 } = {}) {
  let d = '';
  lines.forEach((line, j) => {
    if (line.length < 2) return;
    const p = even(line, step), n = normals(p), t0 = order[j % order.length], width = p.map(q => Math.min(w, (q[2] - t0) * gain));
    let run = [];
    const flush = () => { if (run.length > 1) d += trace([...run.map(r => r[0]), ...run.reverse().map(r => r[1])], { close: true }); run = []; };
    p.forEach((q, i) => {
      if (width[i] <= 0.16) {
        if (run.length) { run.push([[q[0], q[1]], [q[0], q[1]]]); flush(); } return;
      }
      if (!run.length && i) run.push([[p[i - 1][0], p[i - 1][1]], [p[i - 1][0], p[i - 1][1]]]);
      const h = width[i] / 2; run.push([[q[0] + n[i][0] * h, q[1] + n[i][1] * h], [q[0] - n[i][0] * h, q[1] - n[i][1] * h]]);
    });
    flush();
  });
  return d;
}
/* an ellipse from its centre and its two half axes, as vectors */
export const oval = (c, u, v, from = 0, to = Math.PI * 2, n = 28) => Array.from({ length: n + 1 }, (_, i) => { const t = from + ((to - from) * i) / n; return [c[0] + u[0] * Math.cos(t) + v[0] * Math.sin(t), c[1] + u[1] * Math.cos(t) + v[1] * Math.sin(t)]; });
export function ovalPath([cx, cy], [ux, uy], [vx, vy]) {
  const k = 0.5523, at = (a, b) => `${num(cx + ux * a + vx * b)} ${num(cy + uy * a + vy * b)}`;
  return `M${at(1, 0)}C${at(1, k)} ${at(k, 1)} ${at(0, 1)}C${at(-k, 1)} ${at(-1, k)} ${at(-1, 0)}C${at(-1, -k)} ${at(-k, -1)} ${at(0, -1)}C${at(k, -1)} ${at(1, -k)} ${at(1, 0)}z`;
}

/* a double helix along a line. It gives the parts behind, the pairs of bases and the parts in front.
   `run` is how far it went along the line, as an angle: each pair of bases keeps its letter while it travels */
export function helix(line, { r = 16, pitch = 92, pairs = 10.5, groove = 2.45, bases = 'ACGT', phase = 0, run = 0, size = () => 1 } = {}) {
  const p = even(line, 2.6), n = normals(p), at = []; let s = 0, f = phase - run;
  p.forEach((q, i) => { const d = i ? dist(p[i - 1], q) : 0; s += d; const k = size(i / (p.length - 1)); f += (d / (pitch * k)) * Math.PI * 2; at.push({ q, n: n[i], f, k }); });
  const spot = (o, turnBy) => { const e = Math.sin(o.f + turnBy) * r * o.k; return [o.q[0] + o.n[0] * e, o.q[1] + o.n[1] * e]; };
  const parts = { back: [], front: [], rungs: [] };
  for (const by of [0, groove]) for (const [side, sign] of [['back', -1], ['front', 1]]) {
    // the two parts overlap a little where a strand turns, so the contour does not break
    let part = [];
    at.forEach((o, i) => { const seen = Math.cos(o.f + by) * sign > -0.16; if (seen) part.push([...spot(o, by), o.k]); if ((!seen || i === at.length - 1) && part.length) { if (part.length > 2) parts[side].push(part); part = []; } });
  }
  const pairOf = { A: 'T', T: 'A', C: 'G', G: 'C' }, gap = (Math.PI * 2) / pairs; let k = Math.ceil(-0.5 - run / gap);
  at.forEach(o => { if (o.f < phase + (k + 0.5) * gap) return; const a = spot(o, 0), b = spot(o, groove), base = bases[((k++ % bases.length) + bases.length) % bases.length]; if (dist(a, b) > r * o.k * 0.22) parts.rungs.push({ a, b, base, other: pairOf[base], k: o.k }); });
  return { ...parts, last: k - 1 };
}
