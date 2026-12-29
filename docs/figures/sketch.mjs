/* Small drawings in ink, one for each step, as the ones of the main figure of pathotypr. Each one fills a box of
   100 by 76 and has two colours: the ink and the paper. The parts that move have a name, and js/motion.js moves them. */
import { c, esc } from './kit.mjs';
import { brush, engrave, oval, ovalPath, restart, spline, trace } from './ink.mjs';

const { cos, sin, PI, hypot, max, min } = Math, rad = d => (d * PI) / 180;
const turned = (pts, x, y, angle, k = 1) => { const a = rad(angle); return pts.map(([u, v]) => [x + (u * cos(a) - v * sin(a)) * k, y + (u * sin(a) + v * cos(a)) * k]); };
export const circle = (x, y, r, squash = 1) => oval([x, y], [r, 0], [0, r * squash], 0, 2 * PI, max(10, Math.round(r * 2.4)));
const between = (a, b, t) => a.map((v, i) => v + (b[i] - v) * t);

export function pen(ink = 'ink', paper = 'surface') {
  let out = '', wet = '';
  const dry = () => { if (wet) out += `<path d="${wet}" fill="${c(ink)}"/>`; wet = ''; };
  const p = {
    line: (pts, w = 1.5, o = {}) => { wet += brush(pts, { w, a: 0.55, b: 0.55, wob: 0.2, vary: 0.2, step: pts.length > 2 ? 5 : 11, reach: 7, ...o }); return p; },
    lines: (list, w, o) => { list.forEach(l => p.line(l, w, o)); return p; },
    fill: (pts, colour = paper, extra = '') => { dry(); out += `<path d="${typeof pts === 'string' ? pts : trace(pts, { close: true, smooth: false })}" fill="${c(colour)}"${extra}/>`; return p; },
    /* a shape with corners: each side is one stroke */
    flat: (pts, { fill = paper, w = 1.5, open = false } = {}) => { p.fill(pts, fill); pts.forEach((q, i) => { if (!open || i < pts.length - 1) p.line([q, pts[(i + 1) % pts.length]], w, { a: 0.8, b: 0.8, wob: 0.12 }); }); return p; },
    /* a round shape, in one stroke */
    round: (pts, { fill = paper, w = 1.5, step = 4, wob = 0.15 } = {}) => { p.fill(pts, fill); p.line([...pts, pts[0], pts[1]], w, { a: 1, b: 1, wob, step }); return p; },
    ball: (x, y, r, { fill = paper, w = 1.3 } = {}) => { p.fill(ovalPath([x, y], [r, 0], [0, r]), ink); return p.fill(ovalPath([x - w * 0.1, y - w * 0.14], [r - w, 0], [0, r - w]), fill); },
    dot: (x, y, r) => { wet += ovalPath([x, y], [r, 0], [0, r]); return p; },
    shade: (list, o = {}) => { wet += engrave(list, { w: 1, gain: 1.4, step: 7, order: [0.1, 0.35, 0.2, 0.5], ...o }); return p; },
    text: (x, y, s, size, { angle = 0, font = 'round', fill = ink, weight = 800, pale = false } = {}) => { dry(); out += `<text transform="translate(${+x.toFixed(1)} ${+y.toFixed(1)})${angle ? ` rotate(${angle})` : ''}"${pale ? ' opacity=".5"' : ''} text-anchor="middle" font-size="${size}" font-weight="${weight}" font-family="${c(font)}" fill="${c(fill)}">${esc(s)}</text>`; return p; },
    /* a part that moves: its name, the point it turns around, its place in the order, and how far it goes */
    part: (name, x = 50, y = 38, i = 0, far = 0, extra = '') => p.open(` data-part="${name}" style="transform-origin:${+x.toFixed(1)}px ${+y.toFixed(1)}px"${i ? ` data-i="${i}"` : ''}${far ? ` data-far="${far}"` : ''}${extra}`),
    open: (attributes = '') => { dry(); out += `<g${attributes}>`; return p; },
    end: () => { dry(); out += '</g>'; return p; },
    done: () => { dry(); return out; },
  };
  return p;
}
/* lines of shade over a rectangle: tone(u, v) from 0 to 1 */
export const strokes = (place, n, tone, m = 6) => Array.from({ length: n }, (_, j) => Array.from({ length: m }, (_, i) => { const u = i / (m - 1), v = (j + 0.5) / n; return [...place(u, v), tone(u, v)]; }));
/* a strip with steps, as the DNA of the main figure */
function strip(p, points, half, gap = 5.6, w = 1.5) {
  const mid = spline(points, 2.4), n = mid.map((q, i) => { const a = mid[max(0, i - 1)], b = mid[min(mid.length - 1, i + 1)], l = hypot(b[0] - a[0], b[1] - a[1]) || 1; return [-(b[1] - a[1]) / l, (b[0] - a[0]) / l]; });
  const side = k => mid.map((q, i) => [q[0] + n[i][0] * half * k, q[1] + n[i][1] * half * k]), l = side(1), r = side(-1);
  p.fill([...l, ...r.slice().reverse()]).line(l, w, { a: 1, b: 1 }).line(r, w * 0.85, { a: 1, b: 1 });
  let run = 0; const steps = [[l[0], r[0]]];
  mid.forEach((q, i) => { if (!i) return; run += hypot(q[0] - mid[i - 1][0], q[1] - mid[i - 1][1]); if (run >= gap) { run = 0; steps.push([l[i], r[i]]); } });
  return p.lines(steps, w * 0.75, { a: 1, b: 1, wob: 0 });
}
/* one k-mer: a short piece of that strip */
const piece = (p, x, y, angle, k = 1) => { const q = v => turned(v, x, y, angle, k); return p.flat(q([[-6, -3.6], [6, -3.6], [6, 3.6], [-6, 3.6]]), { w: 1.3 }).lines([q([[-2, -3.4], [-2, 3.4]]), q([[2, -3.4], [2, 3.4]])], 0.9, { a: 1, b: 1, wob: 0 }); };
/* a brick with round ends, as the reads of the main figure */
const brick = (p, x, y, w, h = 7.4, full = false) => { const r = h / 2, a = oval([x + r, y + r], [r, 0], [0, r], PI / 2, 1.5 * PI, 6), b = oval([x + w - r, y + r], [r, 0], [0, r], -PI / 2, PI / 2, 6); p.round([...a, ...b], { w: 1.3 }); if (full) p.lines([0.24, 0.36, 0.5, 0.62, 0.76].map(t => [[x + w * t, y + 1.2], [x + w * t, y + h - 1.2]]), 0.9, { a: 1, b: 1, wob: 0 }); return p; };
export const bush = (x, y, rx, ry, n, lift = 0.15) => Array.from({ length: n * 9 + 1 }, (_, i) => { const t = (i / (n * 9)) * 2 * PI, k = 1 - lift + lift * Math.abs(sin((n * t) / 2)) * 1.7; return [x + rx * k * cos(t), y + ry * k * sin(t)]; });
function plant(p, x, y, h, rx, ry, n, fruit = []) {
  const t = h * 0.075; p.fill([[x - t * 2.3, y], [x - t, y - h * 0.16], [x - t * 0.8, y - h * 0.5], [x + t * 0.8, y - h * 0.5], [x + t, y - h * 0.16], [x + t * 2.4, y]]);
  p.line(spline([[x - t * 3, y + 0.6], [x - t * 1.3, y - h * 0.1], [x - t * 0.9, y - h * 0.5]], 3), 1.4).line(spline([[x + t * 3, y + 0.6], [x + t * 1.3, y - h * 0.1], [x + t * 0.9, y - h * 0.5]], 3), 1.6);
  const top = y - h + ry; p.round(bush(x, top, rx, ry, n), { w: 1.5, step: 2.4 });
  p.shade(strokes((u, v) => [x - rx * 0.62 + u * rx * 1.4, top + ry * (0.1 + v * 0.66)], 6, (u, v) => 0.05 + v * 0.5 + (u > 0.4 ? u * 0.35 : 0) - (hypot((u - 0.44) * 1.75, v * 0.86) > 0.8 ? 1 : 0)), { w: 0.9 });
  for (const [a, b] of fruit) p.ball(x + rx * a, top + ry * b, 2.3, { w: 1 });
  return p;
}
const page = (p, x, y, w, h, fold = 9) => { p.fill([[x, y], [x + w - fold, y], [x + w, y + fold], [x + w, y + h], [x, y + h]]); p.lines([[[x, y], [x + w - fold, y]], [[x + w - fold, y], [x + w, y + fold]], [[x + w, y + fold], [x + w, y + h]], [[x + w, y + h], [x, y + h]], [[x, y + h], [x, y]], [[x + w - fold, y], [x + w - fold, y + fold]], [[x + w - fold, y + fold], [x + w, y + fold]]], 1.5, { a: 0.8, b: 0.8, wob: 0.12 }); return p.shade(strokes((u, v) => [x + w - fold + u * fold, y + fold * (0.2 + v * 0.8)], 3, (u, v) => (u < v ? 0.7 : 0)), { w: 0.8 }); };
const bacillus = (p, points, r, dark) => {
  const m = spline(points, 1.6), len = [0]; m.slice(1).forEach((q, i) => len.push(len[i] + hypot(q[0] - m[i][0], q[1] - m[i][1]))); const L = len.at(-1);
  const side = (k, s) => m.map((q, i) => { const a = m[max(0, i - 1)], b = m[min(m.length - 1, i + 1)], l = hypot(b[0] - a[0], b[1] - a[1]), e = min(len[i], L - len[i]), h = r * k * (e < r ? Math.sqrt(max(0, 1 - ((r - e) / r) ** 2)) : 1) * s; return [q[0] - ((b[1] - a[1]) / l) * h, q[1] + ((b[0] - a[0]) / l) * h]; });
  p.round([...side(1, 1), ...side(1, -1).reverse()], { w: 1.6, step: 2.6 });
  const rings = []; for (let s = 5; s < L - 3; s += dark ? 2.5 : 3.6) { const i = len.findIndex(v => v >= s), a = side(1, 1)[i], b = side(1, -1)[i]; rings.push(Array.from({ length: 7 }, (_, j) => [...between(b, a, 0.1 + (j / 6) * 0.82), dark ? 0.75 : (j / 6) * 0.9 - 0.15])); }
  p.shade(rings, { w: dark ? 1.3 : 0.9, step: 2.4 }); if (!dark) for (const t of [0.24, 0.42, 0.6, 0.78]) { const q = m[Math.round(t * (m.length - 1))]; p.dot(q[0], q[1], 1.5); } return p;
};
/* a k-mer: a bar of seven bases with the one that matters in front. When it is not there, only its place */
function bar(p, y, letter, { there = true, cells = 7, w = 12.4, x = 6.6, h = 14, at = 3 } = {}) {
  const e = x + cells * w, a = x + at * w - 3, b = x + (at + 1) * w + 3;
  if (!there) {
    const dashes = ([x0, y0], [x1, y1]) => { const l = hypot(x1 - x0, y1 - y0), n = max(1, Math.round(l / 7.6)); return Array.from({ length: n }, (_, i) => [between([x0, y0], [x1, y1], (i + 0.16) / n), between([x0, y0], [x1, y1], (i + 0.74) / n)]); };
    const box = (l, r, t, d) => [[[l, t], [r, t]], [[r, t], [r, d]], [[r, d], [l, d]], [[l, d], [l, t]]].flatMap(q => dashes(...q));
    p.lines(box(x, e, y, y + h), 1.1, { a: 0.8, b: 0.8, wob: 0 }); if (letter) p.part('letter', x + (at + 0.5) * w, y + h / 2).fill([[a, y - 6], [b, y - 6], [b, y + h + 4], [a, y + h + 4]], p.back).lines(box(a, b, y - 6, y + h + 4), 1.2, { a: 0.8, b: 0.8, wob: 0 }).text(x + (at + 0.5) * w, y + 12, letter, 17, { pale: true }).end();
    return p;
  }
  p.flat([[x, y], [x + 4, y - 4.5], [e + 4, y - 4.5], [e, y]], { w: 1.2 }).flat([[e, y], [e + 4, y - 4.5], [e + 4, y + h - 4.5], [e, y + h]], { w: 1.2 }).flat([[x, y], [e, y], [e, y + h], [x, y + h]]);
  for (let i = 1; i < cells; i++) p.line([[x + i * w, y + 0.5], [x + i * w, y + h - 0.5]], 0.9, { a: 1, b: 1, wob: 0 });
  for (let i = 0; i < cells; i++) if (!letter || i !== at) p.line([[x + i * w + 3, y + h / 2], [x + i * w + w - 3, y + h / 2]], 1.6, { a: 0.8, b: 0.8 });
  return letter ? p.part('letter', x + (at + 0.5) * w, y + h / 2).flat([[a, y - 6], [b, y - 6], [b, y + h + 4], [a, y + h + 4]], { w: 1.8 }).text(x + (at + 0.5) * w, y + 12, letter, 17).end() : p;
}
const flag = (p, x, y, h, k = 1, i = 0) => p.part('flag', x, y, i).line([[x, y], [x, y - h]], 1.9 * k, { a: 0.9, b: 0.9 }).flat([[x, y - h], [x + 19 * k, y - h + 5.6 * k], [x, y - h + 12 * k]], { w: 1.4 * k }).shade(strokes((u, v) => [x + 1.6 * k + v * 11 * k, y - h + (1.6 + v * 3.4 + u * (8.6 - v * 6)) * k], 4, u => 0.3 + u * 0.7), { w: 1 * k, step: 3 }).end();
/* an anchor. (x, y) is its middle and k its size */
function hook(p, x, y, k = 1) {
  const q = v => v.map(([a, b]) => [x + (a - 50) * k, y + (b - 38) * k]), o = (a, b) => [x + (a - 50) * k, y + (b - 38) * k], w = 0.55 + 0.45 * k;
  p.round(circle(...o(50, 10), 6.4 * k), { w: 1.7 * w }).round(circle(...o(50, 10), 3 * k), { w: 1.1 * w });
  const arm = s => { const a = oval([50, 40], [30, 0], [0, 29], PI / 2, PI / 2 + s * rad(82), 16), i = oval([50, 36], [25, 0], [0, 26], PI / 2, PI / 2 + s * rad(74), 16); p.fill(q([...a, ...i.slice().reverse()])); p.line(q(a), 1.9 * w, { a: 1, b: 0.6, step: 3 }).line(q(i), 1.4 * w, { a: 0.6, b: 1, step: 3 }); };
  arm(1); arm(-1); for (const s of [1, -1]) p.flat(q([[50 + s * 31.6, 28], [50 + s * 38, 45], [50 + s * 27, 42.4], [50 + s * 19, 44]]), { w: 1.5 * w });
  p.flat(q([[46.8, 17], [53.2, 17], [54, 64], [46, 64]]), { w: 1.5 * w }).shade(strokes((u, v) => o(51 + v * 2.4, 20 + u * 42), 3, () => 0.7), { w: 0.9 * w }); p.flat(q([[33, 20], [67, 20], [67, 25.4], [33, 25.4]]), { w: 1.5 * w }).ball(...o(32, 22.7), 3.8 * k, { w: 1.3 * w }).ball(...o(68, 22.7), 3.8 * k, { w: 1.3 * w }); return p.dot(...o(50, 58), 1.7 * k);
}

const DRAW = {
  /* 1 to 4: train and predict */
  cut(p) {
    strip(p, [[99, 9], [84, 4], [69, 11], [58, 23], [46, 32]], 6.4);
    const at = [33, 42], arm = (a, ring) => { const q = v => turned(v, ...at, a); p.flat(q([[-2, -2.4], [12, -2.7], [31, -0.2], [12, 1.5], [-2, 2.4]]), { w: 1.3 }); p.line(q([[4, 0], [24, -0.4]]), 0.8); p.round(q(oval([-20, ring], [8.6, 0], [0, 5.8], 0, 2 * PI, 18)), { w: 1.5 }).round(q(oval([-20.4, ring], [5.6, 0], [0, 3.2], 0, 2 * PI, 14)), { w: 1.1 }).flat(q([[-1, -2.3], [-1, 2.3], [-12.5, ring + 1.8], [-12.5, ring - 1.8]]), { w: 1.2 }); };
    p.part('blade-a', ...at); arm(-63, -1.2); p.end().part('blade-b', ...at); arm(-9, 1.2); p.end().ball(...at, 2.6, { w: 1.2 });
    [[57, 49, 24], [71, 41, -32], [66, 62, -14], [47, 63, 52], [83, 56, 40]].forEach((q, i) => { p.part('bit', q[0], q[1], i); piece(p, ...q); p.end(); }); return p;
  },
  boxes(p) {
    const cube = (x, y, k, open) => { const q = v => v.map(([a, b]) => [x + a * k, y + b * k]); p.flat(q([[-20, 0], [0, 10], [0, 32], [-20, 22]]), { w: 1.4 }).flat(q([[0, 10], [20, 0], [20, 22], [0, 32]]), { w: 1.4 }).shade(strokes((u, v) => [x + (20 - v * 19) * k, y + (1.5 + v * 9.5 + u * 19) * k], 9, u => 0.5 + u * 0.2), { w: 0.9 }); p.flat(q([[-20, 0], [0, -10], [20, 0], [0, 10]]), { w: 1.4 }); if (open) p.shade(strokes((u, v) => [x + (-17 + u * 17 + v * 17) * k, y + (0 - u * 8.6 + v * 8.6) * k], 9, (u, v) => 0.95 - v * 0.3), { w: 1.4 }); };
    cube(24, 30, 0.86, true); cube(63, 30, 0.86, true); cube(44, 46, 0.98, true);
    [[24, 12, 62], [63, 9, 108], [47, 32, 74], [40, 17, 30], [84, 14, -30]].forEach((q, i) => { p.part('fall', q[0], q[1], i); piece(p, ...q, 0.9); p.end(); }); return p;
  },
  forest(p) {
    p.line(spline([[2, 71], [30, 69], [62, 72], [98, 69]], 5), 1.2);
    plant(p.part('grow', 17, 69), 17, 69, 44, 14, 13, 8, [[-0.3, -0.2], [0.35, -0.42]]).end(); plant(p.part('grow', 84, 69, 1), 84, 69, 47, 14, 14, 8, [[0.1, -0.4], [-0.42, 0.05]]).end(); plant(p.part('grow', 50, 73, 2), 50, 73, 70, 23, 20, 10, [[-0.45, -0.1], [0.05, -0.5], [0.5, -0.2], [-0.05, 0.05]]).end();
    p.lines([[[31, 72], [30, 67]], [[33, 72], [34, 68]], [[68, 72], [67, 68]], [[70, 72], [72, 67]]], 1); p.ball(35, 70, 2.1, { w: 1 }).ball(66, 73, 2.1, { w: 1 }); return p;
  },
  ballot(p) {
    // the vote goes in through the slot: behind the front of the lid and of the box
    p.flat([[20, 38], [33, 27], [84, 27], [72, 38]], { w: 1.4 }).line([[37, 33], [67, 33]], 4.2, { a: 0.9, b: 0.9, wob: 0 });
    p.part('vote', 52, 20).flat([[40, 3], [64, 6], [62, 33], [41, 33]]).text(52, 24, 'L4', 14, { angle: 4 }).end().fill([[25.6, 35.3], [74, 35.3], [71.6, 37.4], [23.2, 37.4]]);
    p.flat([[20, 38], [72, 38], [72, 73], [20, 73]]).flat([[72, 38], [84, 27], [84, 61], [72, 73]]).shade(strokes((u, v) => [72.5 + v * 11, 38 - v * 10 + 3 + u * 30], 7, u => 0.55 + u * 0.15), { w: 0.9 });
    p.lines([[[25, 43], [67, 43]], [[67, 43], [67, 68]], [[67, 68], [25, 68]], [[25, 68], [25, 43]]], 0.9).part('check', 46, 55); return p.line([[36, 55], [43, 62], [57, 48]], 3.4, { a: 0.7, b: 0.6, step: 3 }).end();
  },
  /* 5 to 12: classify and split-fastq */
  words(p) { bar(p, 16, 'G'); return bar(p.part('twin'), 50, 'T').end(); },
  look(p) {
    strip(p, [[0, 58], [16, 66], [34, 58], [48, 40], [62, 20], [80, 8], [98, 12]], 7, 6);
    p.part('lens', 46, 36).flat(turned([[24, -3.4], [48, -4.4], [48, 4.4], [24, 3.4]], 46, 36, 43), { w: 1.4 }).shade(strokes((u, v) => turned([[27 + u * 20, 0.2 + v * 3.6]], 46, 36, 43)[0], 3, () => 0.8), { w: 1 }).line(turned([[46.5, -4.6], [46.5, 4.6]], 46, 36, 43), 1.2);
    p.round(circle(46, 36, 25), { w: 2.2 }).round(circle(46, 36, 21), { w: 1.2 }); p.lines([[[28.5, 24.5], [63.5, 24.5]], [[28.5, 47.5], [63.5, 47.5]], [[36.5, 25], [36.5, 47]], [[55.5, 25], [55.5, 47]]], 1.2, { wob: 0.1 }); p.text(46, 43, 'T', 20);
    p.line(oval([46, 36], [23, 0], [0, 23], rad(196), rad(240), 6), 1, { a: 0.2, b: 0.2 }); return p.end();
  },
  pile(p) {
    [[8, 63, 5], [16, 53.4, 4], [25, 43.8, 3], [33, 34.2, 2], [38, 24.6, 1]].forEach(([x, y, n], r) => { for (let i = 0; i < n; i++) brick(p.part('drop', x + i * 15, y, r * 3 + i), x + i * 15 + (r % 2), y, 14, 8, (i + r) % 3 !== 1).end(); });
    const flag = (x, y, i) => p.part('drop', x, y, i).line([[x, y], [x, y - 11]], 1.1).flat([[x, y - 11], [x + 7, y - 9.4], [x, y - 6.4]], { w: 1 }).end(); flag(46, 24.6, 13); flag(66, 53.4, 7);
    p.flat([[88, 6], [96, 6], [96, 72], [88, 72]], { w: 1.4 }); for (let i = 1; i < 11; i++) p.line([[88, 6 + i * 6], [i % 5 ? 91.4 : 93.6, 6 + i * 6]], 1, { a: 1, b: 1, wob: 0 }); p.part('count', 83, 36).fill([[86.5, 36], [79, 31.8], [79, 40.2]], p.ink); return p.end();
  },
  anchor(p) { p.part('hook', 50, 4); strip(p, [[97, 6], [80, 16], [66, 8], [54, 9]], 3.2, 4.2, 1.2); return hook(p, 50, 38).end(); },
  cards(p) {
    let n = 0; const card = (x, y, a, draw) => { p.part('flip', x, y, n++); const q = v => turned(v, x, y, a), k = [[-14, -21], [14, -21], [14, 21], [-14, 21]]; p.fill(q(k).map(([u, v]) => [u + 1.8, v + 1.8]), p.ink).flat(q(k), { w: 1.6 }).lines([q([[-10.5, -17], [10.5, -17]]), q([[-10.5, 17], [10.5, 17]])], 0.9); draw(q); p.end(); };
    card(22, 40, -13, q => p.line(q([[-7, 0], [-2, 6], [8, -7]]), 4, { a: 0.7, b: 0.6, step: 3 })); card(78, 40, 13, q => p.text(...q([[0, 8.4]])[0], '?', 25, { angle: 13 })); card(50, 35, 0, q => p.lines([q([[-6.5, -6.5], [6.5, 6.5]]), q([[6.5, -6.5], [-6.5, 6.5]])], 4, { a: 0.7, b: 0.7 })); return p;
  },
  tag(p) {
    const q = v => turned(v, 55, 42, -13); p.part('swing', 22, 7).line(spline([[15, 45], [4, 30], [10, 10], [24, 6], [30, 18], [21, 42]], 3), 1.5).fill(q([[-32, 0], [-22, -17], [40, -17], [40, 17], [-22, 17]]).map(([x, y]) => [x + 2, y + 2]), p.ink).flat(q([[-34, 0], [-23, -17], [40, -17], [40, 17], [-23, 17]]), { w: 1.7 });
    p.round(q(circle(-25, 0, 4.6)), { w: 1.4 }).round(q(circle(-25, 0, 2)), { w: 1 }); p.text(...q([[9, 1]])[0], 'S50L', 18, { angle: -13, font: 'mono' }).text(...q([[9, 12]])[0], 'geneR', 9.5, { angle: -13, font: 'mono', weight: 600 }); return p.end();
  },
  fork(p) {
    const w = 2.1, o = { wob: 0.1, a: 0.9, b: 0.9 }; p.lines([[[3, 38], [13, 38]], [[13, 19], [13, 56]], [[13, 19], [27, 19]], [[27, 9], [27, 29]], [[27, 9], [43, 9]], [[27, 29], [38, 29]], [[13, 56], [24, 56]], [[24, 46], [24, 67]], [[24, 46], [43, 46]], [[24, 67], [35, 67]]], w, o); [[45, 9], [40, 29], [45, 46], [37, 67]].forEach(([x, y], i) => p.part('node', x, y, i).ball(x, y, 3.6, { w: 1.4, fill: i === 2 ? p.ink : p.paper }).end());
    const q = v => turned(v, 77, 38, -52), r = 9.5, l = 13, end = (s, x) => oval([x, 0], [r, 0], [0, r], s > 0 ? -PI / 2 : PI / 2, s > 0 ? PI / 2 : 1.5 * PI, 12); p.part('pill', 77, 38).fill(q([...end(-1, -l), ...end(1, l)]).map(([x, y]) => [x + 2, y + 2]), p.ink).round(q([...end(-1, -l), ...end(1, l)]), { w: 1.7 });
    p.shade(strokes((u, v) => q([[-l - r * 0.72 + v * (l + r * 0.7), -r * 0.86 + u * r * 1.72]])[0], 13, () => 0.8), { w: 1.2 }).line(q([[0, -r], [1.4, 0], [0, r]]), 1.5, { a: 1, b: 1, step: 3 }).line(q([[4, -r * 0.55], [l + 4, -r * 0.5]]), 1.2, { a: 0.2, b: 0.2 }); return p.end();
  },
  strains(p) { bacillus(p, [[8, 26], [26, 15], [48, 15], [70, 24]], 7.6, false); bacillus(p.part('other', 62, 56), [[32, 62], [48, 52], [70, 50], [92, 58]], 7.6, true).end(); return p.part('ask', 84, 20).text(84, 28, '?', 25).end().part('ask', 16, 54, 1).text(16, 62, '?', 25).end(); },
  /* 13 to 15: match */
  abacus(p) {
    p.flat([[12, 6], [88, 6], [88, 70], [12, 70]], { w: 1.7 }).flat([[17.5, 11.5], [82.5, 11.5], [82.5, 64.5], [17.5, 64.5]], { w: 1.3 });
    [[22, [22, 28.6, 35.2, 66, 72.6]], [35, [22, 28.6, 59.4, 66, 72.6, 79]], [48, [22, 28.6, 35.2, 41.8, 79]], [59, [22, 66, 72.6, 79]]].forEach(([y, xs], r) => { p.line([[18, y], [82, y]], 1.2, { a: 1, b: 1, wob: 0 }); xs.forEach((x, i) => { if (x > 50 && xs[i - 1] < 50) p.part('beads', x, y, r, +(xs[i - 1] + 6.6 - x).toFixed(1)); p.round(oval([x, y], [3.1, 0], [0, 5], 0, 2 * PI, 14), { w: 1.3, step: 2.4 }); if (i % 2) p.shade(strokes((u, v) => [x - 1 + v * 3, y - 3.6 + u * 7.2], 3, () => 0.8), { w: 0.9, step: 3 }); }); p.end(); }); return p;
  },
  books(p) {
    const book = (x, w, h, lean = 0) => { const q = v => turned(v, x, 50, lean); p.flat(q([[0, 0], [0, -h], [w, -h], [w, 0]]), { w: 1.5 }).lines([q([[0, -h + 6], [w, -h + 6]]), q([[0, -h + 9], [w, -h + 9]]), q([[0, -7], [w, -7]])], 0.9, { a: 1, b: 1 }).shade(strokes((u, v) => q([[w - 0.8 - v * 3.4, -h + 11 + u * (h - 20)]])[0], 3, () => 0.7), { w: 0.8 }); };
    book(6, 10, 42); p.part('pull'); book(16.6, 9, 37); p.end(); book(26.4, 11, 44); book(41, 9, 38, 9); p.line([[0, 50.6], [54, 50.6]], 1.6);
    const left = spline([[62, 48], [50, 43], [32, 46], [20, 53]], 4), right = spline([[62, 48], [74, 41], [88, 40], [98, 44]], 4), low = d => d.map(([x, y]) => [x + 1, y + 22]);
    p.fill([...left, ...low(left).reverse()]).fill([...right, ...low(right).reverse()]); p.line(left, 1.6).line(right, 1.6).line(low(left), 1.9).line(low(right), 1.9).line(low(low(left)).map(([x, y]) => [x - 1, y - 19]), 1.1).line(low(low(right)).map(([x, y]) => [x - 1, y - 19]), 1.1).lines([[left.at(-1), low(left).at(-1)], [right.at(-1), low(right).at(-1)], [[62, 48], [63, 71]]], 1.5);
    for (let i = 1; i < 5; i++) p.line(left.slice(1, -1).map(([x, y]) => [x + 0.3, y + i * 4.2]), 0.9, { a: 0.6, b: 0.6 }).line(right.slice(1, -1).map(([x, y]) => [x + 0.3, y + i * 4.2]), 0.9, { a: 0.6, b: 0.6 });
    // a leaf that turns. When the drawing is still, it is not there
    return p.part('leaf', 62.5, 56, 0, 0, ' opacity="0"').fill([...right, ...low(right).reverse()]).line(right, 1.6).line(low(right), 1.6).line([right.at(-1), low(right).at(-1)], 1.5).end();
  },
  scales(p) {
    p.flat([[30, 72], [36, 66], [64, 66], [70, 72]], { w: 1.5 }).flat([[47.6, 14], [52.4, 14], [53.4, 66], [46.6, 66]], { w: 1.5 }).shade(strokes((u, v) => [50.4 + v * 2.2, 18 + u * 46], 3, () => 0.7), { w: 0.8 });
    const a = [14, 20], b = [86, 13]; p.part('beam', 50, 15).flat([[12, 18.4], [50, 14], [88, 11.4], [88, 14.4], [50, 18.6], [12, 21.6]], { w: 1.4 }).end().ball(50, 15, 4.4);
    const pan = ([x, y], h, n) => { p.lines([[[x, y], [x - 13, y + h]], [[x, y], [x + 13, y + h]]], 1.1); for (let i = 0; i < n; i++) piece(p, x - 6.4 + (i % 2) * 12.6 + (i > 1 ? 6.2 : 0), y + h - 4 - (i > 1 ? 7.4 : 0), 0, 0.92); p.fill(oval([x, y + h], [15, 0], [0, 8], 0, PI, 12)).line(oval([x, y + h], [15, 0], [0, 8], 0, PI, 12), 1.7, { a: 0.9, b: 0.9, step: 3 }).line([[x - 15.4, y + h], [x + 15.4, y + h]], 1.6).shade(strokes((u, v) => [x - 10 + u * 22, y + h + 1.6 + v * 5], 3, (u, v) => (Math.abs(u - 0.5) * 2 < 1 - v * 0.6 ? 0.2 + u * 0.6 : 0)), { w: 0.8 }); };
    p.part('pan-l'); pan(a, 33, 3); p.end().part('pan-r'); pan(b, 33, 3); return p.end();
  },
  /* the questions of the two flow charts */
  marker(p) { flag(p, 50, 41, 37, 1.15); return bar(p, 47, '?'); },
  with(p) { bar(p.part('ghost'), 16, 'G', { there: false }).end(); return bar(p, 50, 'T'); },
  without(p) { bar(p, 16, 'G'); return bar(p.part('ghost'), 50, 'T', { there: false }).end(); },
  agree(p) {
    const bubble = (x, y, s, ch) => { const w = 23, h = 17, r = 9, b = [...oval([x + w - r, y - h + r], [r, 0], [0, r], -PI / 2, 0, 5), ...oval([x + w - r, y + h - r], [r, 0], [0, r], 0, PI / 2, 5)], a = [...oval([x - w + r, y + h - r], [r, 0], [0, r], PI / 2, PI, 5), ...oval([x - w + r, y - h + r], [r, 0], [0, r], PI, 1.5 * PI, 5)], tail = [[x + s * 13, y + h], [x + s * 19, y + h + 13], [x + s * 4, y + h]], pts = [...b, ...(s > 0 ? tail : tail.slice().reverse()), ...a]; p.part('say', x + s * 19, y + h + 13, s > 0 ? 1 : 0).fill(pts.map(([u, v]) => [u + 1.6, v + 1.9]), p.ink).round(pts, { w: 1.7, step: 2.6 }).text(x, y + 9, ch, 25).end(); };
    bubble(29, 23, -1, 'T'); bubble(71, 37, 1, 'T'); return p;
  },
  change(p) {
    const tile = (x, y, a, ch) => { const q = v => turned(v, x, y, a), k = [[-15, -18], [15, -18], [15, 18], [-15, 18]]; p.fill(q(k).map(([u, v]) => [u + 2.6, v + 2.8]), p.ink).flat(q(k), { w: 1.7 }).lines([q([[-11.5, -14.6], [11.5, -14.6]]), q([[-11.5, 14.6], [11.5, 14.6]])], 0.9).text(...q([[0, 9]])[0], ch, 26, { angle: a }); };
    tile(25, 49, -8, 'G'); p.part('flip', 74, 45, 2); tile(74, 45, 7, 'T'); return p.end().part('arrow', 27, 23).line(spline([[27, 23], [38, 9], [54, 7], [66, 17]], 3), 2, { a: 0.5, b: 1, step: 3 }).lines([[[67.4, 18.6], [57.6, 17.4]], [[67.4, 18.6], [68.8, 8.6]]], 2, { a: 0.9, b: 0.5 }).end();
  },
  level(p) {
    const top = 9, low = 65, at = v => low - (v / 100) * (low - top); p.flat([[20, 73], [27, 65.6], [67, 65.6], [74, 73]], { w: 1.5 }).fill([[31, 5], [63, 5], [63, 66], [31, 66]]);
    p.part('rise', 47, low).shade(strokes((u, v) => [32.4 + v * 17, at(95) + 2 + u * (low - at(95) - 2.6)], 8, (u, v) => 0.95 - v * 0.62), { w: 1.9, order: [0.1, 0.22, 0.14, 0.3] }).line([[31.6, at(95)], [62.4, at(95)]], 2.4, { a: 1, b: 1, wob: 0.1 }).end();
    p.lines([[[31, 5], [31, 66]], [[63, 5], [63, 66]]], 1.7, { a: 1, b: 1 }).round(oval([47, 5], [16, 0], [0, 2.7], 0, 2 * PI, 24), { w: 1.4, step: 2.4 });
    for (let v = 10; v < 100; v += 10) p.line([[62.6, at(v)], [v === 50 ? 53 : 57, at(v)]], 1.2, { a: 1, b: 1, wob: 0 }); return p.line([[63, at(95)], [70, at(95)]], 2, { a: 1, b: 1, wob: 0 }).text(84.5, at(95) + 6, '95', 18);
  },
  neighbour(p) { flag(p, 32, 34, 28, 0.95); flag(p, 69, 34, 28, 0.95, 2); bar(p, 34, '', { h: 13 }); brick(p.part('slide'), 14, 58, 74, 11, true).end(); p.lines([[[32, 49.6], [32, 55.6]], [[69, 49.6], [69, 55.6]]], 1.5); return p; },
  unique(p) { p.part('hook', 37, 4); strip(p, [[84, 5], [66, 14], [54, 8], [41, 9]], 3.2, 4.2, 1.2); hook(p, 37, 38).end(); p.part('swing', 63, 33, 3).line(spline([[63, 33], [72, 31], [80, 38]], 3), 1.3); p.round(circle(80, 54, 16.5), { w: 1.8 }).round(circle(80, 54, 13.2), { w: 0.9 }).ball(80, 42.4, 1.9, { w: 0.9 }); return p.text(80, 62.6, '1', 23).end(); },
  side(p) { [[12, 50], [28, 34], [4, 58], [20, 42], [34, 28], [9, 53]].forEach(([x, w], i) => brick(p.part('arrive', x, 10, i), x, 10 + i * 10.4, w, 8.4, i % 2 === 0).end()); p.flat([[63.4, 4], [67, 4], [67, 73], [63.4, 73]], { w: 1.3 }).flat([[67, 4], [92, 11], [67, 19]], { w: 1.6 }).shade(strokes((u, v) => [69 + v * 13, 6.6 + v * 4 + u * (10 - v * 7)], 5, u => 0.3 + u * 0.7), { w: 1, step: 3 }); for (let i = 0; i < 5; i++) p.line([[73 + (i % 2) * 5, 29 + i * 10], [87 + (i % 2) * 5, 29 + i * 10]], 1.1, { a: 0.3, b: 0.3 }); return p; },
  /* two bigger scenes. A boat with two anchors reads one base of the sea floor: 192 by 178 */
  boat(p) {
    p.part('light', 95, 68).fill([[86, 68], [104, 68], [117, 142], [73, 142]], p.back).lines([[[86, 69], [73.5, 141]], [[104, 69], [116.5, 141]]], 1, { a: 0.3, b: 0.8 }).lines([[[92, 72], [89, 136]], [[98, 72], [101, 136]]], 0.7, { a: 0.2, b: 0.4 }).end().part('ship', 98, 64);
    const rope = pts => { const l = spline(pts, 3); p.line(l, 1.7, { a: 1, b: 1, wob: 0 }); for (let i = 3; i < l.length - 2; i += 3) p.line([[l[i][0] - 1.7, l[i][1] - 0.7], [l[i][0] + 1.7, l[i][1] + 0.7]], 0.9, { a: 1, b: 1, wob: 0 }); };
    rope([[56, 55], [47, 76], [41, 98]]); rope([[137, 53], [146, 74], [151, 98]]);
    p.line([[122, 45], [122, 8]], 2, { a: 0.9, b: 0.8 }).flat([[122, 9], [145, 15.5], [122, 23]], { w: 1.5 }).shade(strokes((u, v) => [124 + v * 13, 11.6 + v * 4.6 + u * (9 - v * 6)], 5, u => 0.3 + u * 0.7), { w: 1.1, step: 3 }).lines([[[122, 12], [148, 43]], [[122, 12], [110, 25]]], 0.8);
    p.flat([[70, 25], [106, 25], [106, 45], [70, 45]], { w: 1.6 }).flat([[66, 20], [110, 20], [110, 25.6], [66, 25.6]], { w: 1.6 }).round(circle(80, 35, 4.9), { w: 1.5 }).round(circle(96, 35, 4.9), { w: 1.5 }).shade(strokes((u, v) => [101 + v * 4.4, 27 + u * 17], 3, () => 0.8), { w: 1 });
    p.flat([[75, 7], [84, 7], [84, 20], [75, 20]], { w: 1.5 }).fill([[75, 9.6], [84, 9.6], [84, 13], [75, 13]], p.ink);
    const hull = [...spline([[45, 43], [51, 55], [62, 67]], 4), ...spline([[128, 67], [142, 56], [154, 39]], 4)]; p.round(hull, { w: 1.9, step: 4 }).line([[47.4, 48.4], [149.4, 45]], 1.2).shade(strokes((u, v) => [57 + v * 7 + u * (86 - v * 14), 52 + v * 14], 4, (u, v) => 0.25 + v * 0.4 + u * 0.35), { w: 1.2, step: 6 }).end();
    const sea = (x, y, n) => { p.part('wave', x, y, y % 2); for (let i = 0; i < n; i++) p.line(spline([[x + i * 13, y], [x + 4 + i * 13, y - 3], [x + 9 + i * 13, y - 0.4], [x + 13 + i * 13, y]], 2.4), 1.5, { a: 0.4, b: 0.4, step: 3 }); p.end(); }; sea(0, 63, 4); sea(144, 61, 4); sea(8, 71, 2); sea(160, 70, 2);
    const floor = 146, w = 17.3; p.flat([[1, floor], [6, floor - 6], [191, floor - 6], [186, floor]], { w: 1.4 }).flat([[1, floor], [186, floor], [186, floor + 22], [1, floor + 22]], { w: 1.7, open: true }); for (let i = 1; i < 11; i++) p.line([[w * i - 1.2, floor + 1], [w * i - 1.2, floor + 21]], 1, { a: 1, b: 1, wob: 0 }); for (let i = 0; i < 11; i++) if (i !== 5) p.line([[w * i + 4, floor + 11], [w * i + 11.6, floor + 11]], 1.9, { a: 0.8, b: 0.8 });
    hook(p, 40, 121, 0.62); hook(p, 152, 121, 0.62);
    p.part('letter', 95, floor + 9).fill([[82, floor - 9], [112, floor - 9], [112, floor + 30], [82, floor + 30]], p.ink).flat([[79.6, floor - 11.4], [109.6, floor - 11.4], [109.6, floor + 27.6], [79.6, floor + 27.6]], { w: 2 }).text(94.6, floor + 17.6, 'C', 27).end();
    bacillus(p, [[4, 98], [13, 91], [24, 90]], 4.2, false); bacillus(p, [[166, 88], [177, 84], [189, 88]], 4.2, true); [[62, 104, 1.9], [66, 95, 1.4], [128, 100, 2.1], [124, 91, 1.4], [27, 81, 1.5], [163, 77, 1.5]].forEach(([x, y, r]) => p.ball(x, y, r, { w: 0.9 })); return p;
  },
  /* the reads over one marker, each one with its base: 330 by 107 */
  pileup(p) {
    const mid = 165, rows = [[96, 118], [62, 132], [118, 126], [80, 150], [104, 104]];
    p.fill([[mid - 9.5, 0], [mid + 9.5, 0], [mid + 9.5, 88], [mid - 9.5, 88]], p.back);
    rows.forEach(([x, w], i) => { const y = 2 + i * 15.6; brick(p.part('arrive', x, y, i * 3), x, y, w, 12.6); p.shade(strokes((u, v) => [x + 6 + u * (w - 12), y + 8 + v * 3.6], 3, (u, v) => 0.3 + v * 0.55), { w: 0.9, step: 9 }); p.flat([[mid - 7, y - 0.6], [mid + 7, y - 0.6], [mid + 7, y + 13.2], [mid - 7, y + 13.2]], { w: 1.4 }).text(mid, y + 10.6, 'T', 11.6).end(); });
    const floor = 86, w = 18.2; p.flat([[2, floor], [6, floor - 4.6], [331, floor - 4.6], [327, floor]], { w: 1.2 }).flat([[2, floor], [327, floor], [327, floor + 16], [2, floor + 16]], { w: 1.6 }); for (let i = 1; i < 18; i++) p.line([[2 + i * w - 1.2, floor + 1], [2 + i * w - 1.2, floor + 15]], 0.9, { a: 1, b: 1, wob: 0 }); for (let i = 0; i < 18; i++) if (Math.abs(i - 8.5) > 1) p.line([[w * i + 6, floor + 8], [w * i + 13, floor + 8]], 1.7, { a: 0.8, b: 0.8 });
    return p.flat([[mid - 11, floor - 5], [mid + 11, floor - 5], [mid + 11, floor + 20], [mid - 11, floor + 20]], { w: 1.9 }).text(mid, floor + 14.4, 'G', 19);
  },
  /* time and memory */
  clock(p) {
    p.flat([[45, 9], [55, 9], [55, 18], [45, 18]], { w: 1.4 }).flat([[42, 4], [58, 4], [58, 10], [42, 10]], { w: 1.6 }).flat(turned([[-3.4, -32], [3.4, -32], [3.4, -25], [-3.4, -25]], 50, 44, 42), { w: 1.4 });
    p.round(circle(50, 44, 28), { w: 2 }).round(circle(50, 44, 23.4), { w: 1.2 }); p.shade(Array.from({ length: 9 }, (_, i) => oval([50, 44], [4 + i * 2.05, 0], [0, 4 + i * 2.05], -PI / 2, rad(-12), 8).map(q => [...q, 0.85])), { w: 1.3, step: 3 });
    for (let i = 0; i < 12; i++) { const a = rad(i * 30), r = i % 3 ? 20.4 : 18.4; p.line([[50 + r * cos(a), 44 + r * sin(a)], [50 + 22.6 * cos(a), 44 + 22.6 * sin(a)]], i % 3 ? 1 : 1.7, { a: 1, b: 1, wob: 0 }); }
    return p.part('hand', 50, 44).line([[50, 44], [50 + 19 * cos(rad(-12)), 44 + 19 * sin(rad(-12))]], 2.4, { a: 1, b: 0.6 }).end().line([[50, 44], [50, 25]], 1.4, { a: 1, b: 0.7 }).dot(50, 44, 2.8);
  },
  chip(p) {
    for (let i = 0; i < 6; i++) { const t = 25 + i * 10; for (const q of [[[t - 2.2, 4], [t + 2.2, 4], [t + 2.2, 14], [t - 2.2, 14]], [[t - 2.2, 62], [t + 2.2, 62], [t + 2.2, 72], [t - 2.2, 72]]]) p.flat(q, { w: 1.1 }); } for (let i = 0; i < 4; i++) { const t = 23 + i * 10; for (const q of [[[8, t - 2.2], [18, t - 2.2], [18, t + 2.2], [8, t + 2.2]], [[82, t - 2.2], [92, t - 2.2], [92, t + 2.2], [82, t + 2.2]]]) p.flat(q, { w: 1.1 }); }
    p.flat([[17, 13], [83, 13], [83, 63], [17, 63]], { w: 1.9 }).flat([[30, 24], [70, 24], [70, 52], [30, 52]], { w: 1.4 }).part('core').shade(strokes((u, v) => [31.4 + v * 37, 25.4 + u * 25], 14, (u, v) => 0.2 + v * 0.5 + u * 0.25), { w: 1.4 }); return p.end().ball(23.5, 19.5, 2, { w: 0.9 });
  },
  /* the files */
  genome(p) { page(p.part('hop'), 24, 3, 52, 70); p.text(34, 20, '>', 15, { font: 'mono' }); p.line([[41, 15], [60, 15]], 1.6); for (let i = 0; i < 2; i++) p.line([[31, 61 + i * 6], [i ? 56 : 69, 61 + i * 6]], 1.4); strip(p, [[29, 46], [40, 34], [52, 42], [71, 28]], 4.6, 4.6, 1.3); return p.end(); },
  known(p) { page(p, 36, 2, 46, 58); page(p, 28, 7, 46, 58); page(p, 20, 12, 46, 60); p.text(29, 28, '>', 14, { font: 'mono' }); p.line([[36, 23], [50, 23]], 1.5); for (let i = 0; i < 4; i++) p.line([[27, 36 + i * 6.4], [i === 3 ? 44 : 59, 36 + i * 6.4]], 1.3); const q = v => turned(v, 72, 57, -10); p.part('swing', 61.7, 58.8).fill(q([[-17, 0], [-11, -9], [17, -9], [17, 9], [-11, 9]]).map(([x, y]) => [x + 1.5, y + 1.5]), p.ink).flat(q([[-17, 0], [-11, -9], [17, -9], [17, 9], [-11, 9]]), { w: 1.6 }).ball(...q([[-10.5, 0]])[0], 2.1, { w: 1 }).text(...q([[4, 4.8]])[0], 'L2', 13, { angle: -10 }); return p.end(); },
  reads(p) { page(p, 24, 3, 52, 70); p.text(34, 19, '@', 12, { font: 'mono' }); p.line([[43, 15], [58, 15]], 1.6); [[30, 26, 16], [49, 26, 20], [35, 35.4, 22], [60, 35.4, 11], [30, 44.8, 12], [45, 44.8, 24], [33, 54.2, 19], [55, 54.2, 15], [30, 63.6, 22]].forEach(([x, y, w], i) => brick(p.part('arrive', x, y, i), x, y, w, 6, i % 2 === 0).end()); return p; },
  jar(p) { p.round([...oval([30, 24], [8, 0], [0, 8], PI, 1.5 * PI, 6), ...oval([70, 24], [8, 0], [0, 8], -PI / 2, 0, 6), ...oval([70, 64], [8, 0], [0, 8], 0, PI / 2, 6), ...oval([30, 64], [8, 0], [0, 8], PI / 2, PI, 6)], { w: 1.8 }); plant(p.part('grow', 50, 66), 50, 66, 44, 17, 15, 9, [[-0.4, -0.1], [0.1, -0.45], [0.5, 0]]).end(); p.line([[30, 66.4], [70, 66.4]], 1.1).part('lid', 27, 16).flat([[27, 7], [73, 7], [73, 16], [27, 16]], { w: 1.7 }); for (let i = 0; i < 9; i++) p.line([[31 + i * 4.8, 8.5], [31 + i * 4.8, 14.6]], 0.9, { a: 1, b: 1, wob: 0 }); return p.end().line([[26.6, 27], [26.6, 48]], 1.3, { a: 0.2, b: 0.2 }); },
  table(p) { page(p, 18, 5, 64, 66); p.fill([[24, 20], [76, 20], [76, 29], [24, 29]], p.ink); for (let i = 0; i < 4; i++) p.line([[24, 38 + i * 9], [76, 38 + i * 9]], 1.1, { a: 1, b: 1 }); for (const x of [24, 42, 59, 76]) p.line([[x, 21], [x, 65]], 1.1, { a: 1, b: 1 }); for (let i = 0; i < 4; i++) p.part('row', 28, 33.6 + i * 9, i).lines([[[28, 33.6 + i * 9], [38, 33.6 + i * 9]], [[46, 33.6 + i * 9], [54 - (i % 2) * 3, 33.6 + i * 9]], [[63, 33.6 + i * 9], [i % 2 ? 72 : 69, 33.6 + i * 9]]], 2, { a: 0.9, b: 0.9, wob: 0.1 }).end(); p.line([[24, 13], [48, 13]], 2); return p; },
  first(p) {
    for (const s of [-1, 1]) p.flat([[50 + s * 4, 44], [50 + s * 17, 40], [50 + s * 24, 71], [50 + s * 15, 67], [50 + s * 9, 74]], { w: 1.5 }); p.shade(strokes((u, v) => [57 + v * 9, 48 + u * 18 + v * 2], 5, () => 0.6), { w: 0.9 });
    p.part('rosette', 50, 29).round(bush(50, 29, 27, 27, 14, 0.09), { w: 1.7, step: 2.2 }).end().round(circle(50, 29, 19), { w: 1.4 }); return p.part('letter', 50, 29).text(50, 38, '1', 26).end();
  },
};
/* the drawing `name` at (x, y), its middle, k times its size */
export function sketch(name, x, y, k = 1, { ink = 'ink', paper = 'surface', back = paper } = {}) {
  restart([...name].reduce((s, ch) => s + ch.charCodeAt(0), 0)); const p = pen(ink, paper); p.ink = ink; p.paper = paper; p.back = back; DRAW[name](p);
  return `<g class="drawing" transform="translate(${+(x - 50 * k).toFixed(1)} ${+(y - 38 * k).toFixed(1)})${k === 1 ? '' : ` scale(${k})`}">${p.done()}</g>`;
}
