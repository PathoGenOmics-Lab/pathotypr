/* The DNA that goes into the typewriter. The build draws it once, and the page draws it again while it moves. */
import { helix, spline, trace } from './ink.mjs';

const { floor, hypot, max, min } = Math;
const BASES = 'GATTACACGTCAGT';
export const PAIR_INK = { A: 'hero-a', C: 'hero-c', G: 'hero-g', T: 'hero-t' };
/* its way, from the bacillus to the spool: x, y and size */
const WAY = [[52, 424, 0.3], [30, 414, 0.55], [22, 388, 0.85], [54, 356, 1], [78, 322, 1.05], [50, 288, 1.08], [22, 256, 1.05], [46, 226, 1], [94, 238, 0.9], [136, 256, 0.76], [166, 248, 0.58], [184, 238, 0.4]];
/* a line with its own width at each point */
export const tube = (pts, half) => { const l = [], r = []; pts.forEach((p, i) => { const a = pts[max(0, i - 1)], q = pts[min(pts.length - 1, i + 1)], d = hypot(q[0] - a[0], q[1] - a[1]) || 1, n = [-(q[1] - a[1]) / d, (q[0] - a[0]) / d], h = half(p, i); l.push([p[0] + n[0] * h, p[1] + n[1] * h]); r.push([p[0] - n[0] * h, p[1] - n[1] * h]); }); return trace([...l, ...r.reverse()], { close: true }); };

/* the layers from the back to the front, each one a colour and the data of a path. `run` is how many bases went into
   the machine, and the letter is the one that is going in now */
let line, sizes;
export function strand(run = 0) {
  line ||= spline(WAY, 3); sizes ||= line.map(p => p[2]);
  const h = helix(line.map(([x, y]) => [x, y]), { r: 13, pitch: 84, bases: BASES, phase: 0.6, run: (run * 2 * Math.PI) / 10.5, size: t => { const v = t * (sizes.length - 1), i = floor(v), b = sizes[min(sizes.length - 1, i + 1)]; return sizes[i] + (b - sizes[i]) * (v - i); } });
  const side = (runs, w) => runs.map(p => tube(p, q => (w * q[2]) / 2)).join(''), by = { A: '', C: '', G: '', T: '' }; let under = '';
  for (const { a, b, base, other, k } of h.rungs) { const m = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2]; under += tube([a, b], () => 2.5 * k); by[base] += tube([a, m], () => 1.55 * k); by[other] += tube([m, b], () => 1.55 * k); }
  const n = BASES.length, layers = [['hero-ink', side(h.back, 6.6)], ['hero-p3', side(h.back, 3.8)], ['hero-ink', under], ...Object.entries(by).map(([x, d]) => [PAIR_INK[x], d]),
    ['hero-ink', side(h.front, 7.4)], ['hero-p1', side(h.front, 4.6)], ['hero-p4', h.front.map(p => tube(p.slice(1, -1).map(([x, y, k]) => [x + 0.7 * k, y + 1.1 * k, k]), q => 0.55 * q[2])).join('')]];
  return { layers, letter: BASES[((h.last % n) + n) % n] };
}
