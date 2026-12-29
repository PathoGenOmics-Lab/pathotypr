/* The drawing of the first page. pathotypr is a typer: the DNA of a bacillus goes in where a typewriter has its
   ribbon, the keys are A, C, G and T, and the lineage and the resistance come out on the paper.
   Everything is built in space (x to the right, y to the back, z up) and seen by one camera, so all the parts agree.
   The parts that move have a class, and js/typewriter.js types with them. */
import { c, esc, figure } from './kit.mjs';
import { brush, engrave, ovalPath, restart, spline, trace } from './ink.mjs';
import { PAIR_INK, strand, tube } from './strand.mjs';

const { cos, sin, PI, hypot, atan2, min, max, round } = Math, rad = d => (d * PI) / 180, lerp = (a, b, t) => a + (b - a) * t, dot = (a, b) => a[0] * b[0] + a[1] * b[1];
const TURN = rad(25), LIFT = rad(24), FAR = 1900, OX = 216, OY = 424, W = 536, H = 486, DOWN = 9;
const cam = (x, y, z) => { const X = x * cos(TURN) + y * sin(TURN), Y = y * cos(TURN) - x * sin(TURN), k = FAR / (FAR + Y * cos(LIFT) - z * sin(LIFT)); return [OX + X * k, OY - (z * cos(LIFT) + Y * sin(LIFT)) * k]; };
const at = pts => pts.map(p => cam(...p)), shape = pts => trace(pts, { close: true, smooth: false }), soft = pts => trace([...pts, pts[0], pts[1]], { close: true });
const fill = (d, colour, extra = '') => `<path d="${d}" fill="${colour.startsWith('url') ? colour : c(colour)}"${extra}/>`;
const ink = (list, colour = 'hero-ink') => fill(list.join(''), colour);

let defs = '', shade = '';
const grad = (id, [x1, y1], [x2, y2], stops) => { const r = v => v.toFixed(1); defs += `<linearGradient id="hero-${id}" gradientUnits="userSpaceOnUse" x1="${r(x1)}" y1="${r(y1)}" x2="${r(x2)}" y2="${r(y2)}">${stops.map(([o, col, a]) => `<stop offset="${+o.toFixed(3)}" stop-color="${c(col)}"${a === undefined ? '' : ` stop-opacity="${a}"`}/>`).join('')}</linearGradient>`; return `url(#hero-${id})`; };
const clip = (id, d) => { defs += `<clipPath id="hero-${id}"><path d="${d}"/></clipPath>`; return ` clip-path="url(#hero-${id})"`; };
/* the light on a surface that runs along x: one colour for each pair of y and z */
function across(id, marks) {
  const [, y, z] = marks[marks.length >> 1][0], a = cam(-100, y, z), b = cam(100, y, z), l = hypot(b[0] - a[0], b[1] - a[1]), n = [-(b[1] - a[1]) / l, (b[0] - a[0]) / l];
  const t = marks.map(([p]) => dot(cam(...p), n)), lo = min(...t), hi = max(...t), o = cam(...marks[0][0]), point = v => [o[0] + n[0] * (v - dot(o, n)), o[1] + n[1] * (v - dot(o, n))];
  return grad(id, point(lo), point(hi), marks.map(([, ...col], i) => [(t[i] - lo) / (hi - lo), ...col]).sort((p, q) => p[0] - q[0]));
}
/* an ellipse in space from its centre and two half axes, as it is seen */
const disc = (p, u, v) => { const o = cam(...p), [a, b] = [u, v].map(w => cam(...p.map((q, i) => q + w[i]))); return [o, [a[0] - o[0], a[1] - o[1]], [b[0] - o[0], b[1] - o[1]]]; };
const scaled = ([o, u, v], k, dx = 0, dy = 0) => [[o[0] + dx, o[1] + dy], u.map(x => x * k), v.map(x => x * k)];
/* its contour, a little wider on the side of the shadow */
const ringed = (e, w, dx = 0.3, dy = 0.4) => { const k = 1 - w / max(hypot(...e[1]), 1); const [o, u, v] = scaled(e, k, -dx, -dy); return ovalPath(...e) + ovalPath(o, u, v.map(x => -x)); };
const onOval = (e, t) => [e[0][0] + e[1][0] * cos(t) + e[2][0] * sin(t), e[0][1] + e[1][1] * cos(t) + e[2][1] * sin(t)];
/* the side of a cylinder that goes from one disc to an equal one */
function hull(e0, e1) {
  const d = [e1[0][0] - e0[0][0], e1[0][1] - e0[0][1]], n = [-d[1], d[0]], s = atan2(dot(e0[2], n), dot(e0[1], n)), q = onOval(e0, s + PI / 2), way = dot([q[0] - e0[0][0], q[1] - e0[0][1]], d) < 0 ? 1 : -1;
  const half = (e, from) => Array.from({ length: 15 }, (_, i) => onOval(e, from + (way * PI * i) / 14)), first = half(e0, s), last = half(e1, s + PI);
  return { d: shape([...first, ...last]), first, last, sides: [[first[0], last.at(-1)], [first.at(-1), last[0]]] };
}
/* the outline of a solid with no hollows, from all its points */
function wrap(pts) {
  const p = [...pts].sort((a, b) => a[0] - b[0] || a[1] - b[1]), turn = (o, a, b) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
  const half = list => { const h = []; for (const q of list) { while (h.length > 1 && turn(h.at(-2), h.at(-1), q) <= 0) h.pop(); h.push(q); } return h.slice(0, -1); };
  return [...half(p), ...half([...p].reverse())];
}
/* lines on a surface: place(u, v) is a point in space, tone(u, v) how dark it is there */
const lines = (place, n, tone, m = 26) => Array.from({ length: n }, (_, j) => Array.from({ length: m }, (_, i) => { const u = i / (m - 1), v = (j + 0.5) / n; return [...cam(...place(u, v)), tone(u, v)]; }));

/* ---- the body is one side view, pulled along x ---- */
const TOP = spline([[0, 35], [3, 43], [13, 48], [56, 56], [104, 67], [131, 80], [149, 100], [163, 112], [184, 118], [218, 119], [262, 117], [278, 108], [284, 90]], 4);
const LOW = [[284, 22], [277, 9], [7, 9], [0, 16]], HALF = 150, EDGE = 6;
const zTop = y => { const i = max(1, TOP.findIndex(p => p[0] >= y)), [a, b] = [TOP[i - 1], TOP[i]]; return lerp(a[1], b[1], (y - a[0]) / (b[0] - a[0] || 1)); };
const inset = (pts, d) => pts.map((p, i) => { const a = pts[(i + pts.length - 1) % pts.length], b = pts[(i + 1) % pts.length], l = hypot(b[0] - a[0], b[1] - a[1]) || 1; return [p[0] + ((b[1] - a[1]) / l) * d, p[1] - ((b[0] - a[0]) / l) * d]; });
const pulled = (profile, x0, x1) => shape(at([...profile.map(([y, z]) => [x0, y, z]), ...profile.map(([y, z]) => [x1, y, z]).reverse()]));
const flat = (profile, x) => at(profile.map(([y, z]) => [x, y, z]));

function body() {
  let b = '';
  const seen = TOP.filter(([y]) => y <= 264), top = inset([...TOP, ...LOW], EDGE).slice(0, TOP.length).filter(([y]) => y < 281), inner = [[9, 9], [5, 17], ...top, [284, 86], ...LOW.slice(0, 2)], front = [[7, 9], [0, 16], ...seen], x = HALF - EDGE;
  for (const [u, v] of [[-132, 262], [132, 262], [-132, 18], [132, 18]]) { const h = hull(disc([u, v, 0], [11, 0, 0], [0, 11, 0]), disc([u, v, 11], [11, 0, 0], [0, 11, 0])); b += fill(h.d, 'hero-k3'); }
  b += fill(pulled(front, -HALF, x), across('shell', [[[0, 7, 9], 'hero-r5'], [[0, 0, 18], 'hero-r4'], [[0, 0, 28], 'hero-r3'], [[0, 0, 36], 'hero-r2'], [[0, 4, 44], 'hero-r1'], [[0, 18, 49], 'hero-r2'], [[0, 104, 67], 'hero-r2'], [[0, 138, 86], 'hero-r2'], [[0, 157, 108], 'hero-r1'], [[0, 176, 117], 'hero-r2'], [[0, 214, 119], 'hero-r3'], [[0, 262, 117], 'hero-r4']]));
  // the side, in the shade, and the round edge that takes the light
  b += fill(shape(flat(inner, HALF)), grad('side', cam(HALF, 10, 40), cam(HALF, 284, 50), [[0, 'hero-r3'], [0.4, 'hero-r4'], [1, 'hero-r5']]));
  b += fill(shape([...flat(front, x), ...flat([[9, 9], [5, 17], ...top, [284, 86]], HALF).reverse()]), across('edge', [[[0, 7, 9], 'hero-r5'], [[0, 0, 20], 'hero-r4'], [[0, 5, 44], 'hero-r2'], [[0, 60, 56], 'hero-r3'], [[0, 130, 80], 'hero-r3'], [[0, 158, 109], 'hero-r1'], [[0, 200, 118], 'hero-r3'], [[0, 250, 118], 'hero-r4']]));
  const place = (u, v) => { const y = lerp(14, 336, v) - u * 58; return [HALF, y, lerp(27, 112, u)]; };
  b += ink([engrave(lines(place, 40, (u, v) => { const [, y, z] = place(u, v); return y < 9 || y > 278 || z > zTop(max(2, min(276, y))) - 10 ? 0 : 0.12 + 0.5 * (y / 284) + 0.22 * (1 - u); }), { w: 1, gain: 1.25, step: 8 })], 'hero-r6');
  // a band of chrome along the base, and two screws
  const strip = (z0, z1) => shape(at([[HALF, 7, z0], [HALF, 281, z0], [HALF, 281, z1], [HALF, 7, z1]]));
  b += fill(strip(16.4, 22.4), 'hero-ink') + fill(strip(17.6, 21.2), 'hero-s3') + fill(strip(19.8, 21.2), 'hero-s1');
  for (const [y, z] of [[30, 38], [256, 100]]) { const e = disc([HALF, y, z], [0, 5, 0], [0, 0, 5]); b += fill(ovalPath(...e), 'hero-s3') + ink([ringed(e, 1.1), brush([onOval(e, 0.7), onOval(e, 0.7 + PI)], { w: 1.3, a: 1, b: 1 })]); }
  const o = { wob: 0.25, step: 11 };
  b += ink([
    brush(flat(seen, -HALF), { w: 2.3, ...o }), brush(at([[-HALF, 0, 36], [-HALF, 0, 16], [-HALF + 1, 7, 9]]), { w: 2.3, ...o }), brush(at([[-HALF, 7, 8.6], [HALF - 4, 7, 8.6]]), { w: 3, ...o }),
    brush(flat(top.filter(([y]) => y < 262), HALF), { w: 1.1, ...o }), brush(flat(seen, x + 2), { w: 2.1, a: 1, ...o }), brush(at([[x + 2, 0, 35], [x + 2, 0, 16], [x + 4, 8, 9]]), { w: 1.8, a: 1, b: 1, ...o }),
    brush(at([[HALF, 8, 8.8], [HALF, 277, 8.8]]), { w: 3, ...o }), brush(at([[HALF, 277, 9], [HALF, 284, 22], [HALF, 284, 90]]), { w: 2.4, ...o }), brush(at([[-HALF + 6, 0.5, 15], [x - 4, 0.5, 15]]), { w: 0.9, ...o }),
  ]);
  // the name, on the front
  const n0 = cam(-34, 0, 19.5), n1 = cam(-24, 0, 19.5), n2 = cam(-34, 0, 9.5), m = [n1[0] - n0[0], n1[1] - n0[1], n2[0] - n0[0], n2[1] - n0[1]].map(v => (v / 10).toFixed(4)).join(' ');
  const name = (dx, dy, col) => `<g transform="matrix(${m} ${(n0[0] + dx).toFixed(1)} ${(n0[1] + dy).toFixed(1)})"><text font-size="17" font-weight="800" letter-spacing="1.1" text-anchor="middle" font-family="${c('mono')}" fill="${c(col)}">pathotypr</text></g>`;
  b += name(0.9, 1.2, 'hero-r6') + name(0, 0, 'hero-p1');
  return b;
}
/* the hole where the keys are */
function well() {
  const x = 137, y0 = 17, y1 = 133, rim = TOP.filter(([y]) => y > y0 && y < y1), edge = [[y0, zTop(y0)], ...rim, [y1, zTop(y1)]], deep = 27, hole = shape(at([...edge.map(([y, z]) => [-x, y, z]), ...edge.map(([y, z]) => [x, y, z]).reverse()]));
  const inside = fill(shape(at([...edge.map(([y, z]) => [-x, y, z]), ...edge.map(([y, z]) => [-x, y, z - deep]).reverse()])), grad('wall', cam(-x, y0, 40), cam(-x, y1, 70), [[0, 'hero-r5'], [1, 'hero-r4']]))
    + fill(shape(at([[-x, y1, zTop(y1)], [x, y1, zTop(y1)], [x, y1, zTop(y1) - deep], [-x, y1, zTop(y1) - deep]])), across('back', [[[0, y1, zTop(y1)], 'hero-r4'], [[0, y1, zTop(y1) - deep], 'hero-k3']]));
  return `<g${clip('well', hole)}>${fill(hole, 'hero-k3')}${inside}</g>` + ink([brush(at(edge.map(([y, z]) => [-x, y, z])), { w: 1.7 }), brush(at([[-x, y1, zTop(y1)], [x, y1, zTop(y1)]]), { w: 1.9 }), brush(at(edge.map(([y, z]) => [x, y, z])), { w: 1.9 }), brush(at([[-x, y0, zTop(y0)], [x, y0, zTop(y0)]]), { w: 1.7 })]) + ink([brush(at([[-x + 6, y0 - 2.4, zTop(y0) - 0.6], [x - 20, y0 - 2.4, zTop(y0) - 0.6]]), { w: 1.3, a: 0, b: 0 })], 'hero-r1');
}

/* ---- the shadows on the table, to the right and to the back ---- */
function ground(rods) {
  // it fades with the distance to the side of the machine, so it has no edge at the far end
  const [near, back, far] = [[150, 160, 0], [150, 300, 0], [240, 160, 0]].map(p => cam(...p)), d = hypot(back[0] - near[0], back[1] - near[1]), n = [-(back[1] - near[1]) / d, (back[0] - near[0]) / d], reach = dot([far[0] - near[0], far[1] - near[1]], n);
  const fade = grad('far', near, [near[0] + n[0] * reach, near[1] + n[1] * reach], [[0, 'hero-shadow', 0.9], [0.5, 'hero-shadow', 0.45], [1, 'hero-shadow', 0]]);
  let b = fill(soft(at([[-140, -14, 0], [60, -16, 0], [168, -10, 0], [176, 60, 0], [178, 200, 0], [176, 300, 0], [120, 300, 0], [120, 20, 0], [-140, 20, 0]])), 'hero-shadow', ' opacity=".8"') + fill(shape(at([[150, 8, 0], [240, 66, 0], [240, 318, 0], [150, 300, 0]])), fade);
  b += ink([engrave(lines((u, v) => [lerp(152, 262, u), lerp(20, 318, v), 0], 30, (u, v) => (1 - u) * 0.75 + 0.12 * sin(v * 19)), { w: 1.1, gain: 1.3, step: 11 })], 'hero-line');
  for (const [pts, r] of rods) { const m = spline(pts, 5).map(([x, y]) => [x + 5, y + r * 0.95]); b += fill(tube(m, (_, i) => r * 0.95 * Math.sqrt(max(0, 1 - (max(0, 3 - min(i, m.length - 1 - i)) / 3) ** 2))), 'hero-shadow', ' opacity=".85"'); }
  return b;
}

/* ---- the carriage: roller, knobs, lever and paper ---- */
const ROLL = { y: 250, z: 163, r: 20 };
function carriage(paper) {
  let b = '<g class="carriage">';
  const o = { wob: 0.2, step: 12 };
  // the plate behind the paper
  const rest = (x, t) => [x, lerp(270, 291, t), lerp(166, 224, t)], corner = s => Array.from({ length: 7 }, (_, i) => { const a = (i / 6) * (PI / 2); return s < 0 ? [-132 + 12 * (1 - cos(a)), 0.8 + 0.2 * sin(a)] : [120 + 12 * sin(a), 0.8 + 0.2 * cos(a)]; });
  const plate = [[-132, 0], ...corner(-1), ...corner(1), [132, 0]].map(([x, t]) => rest(x, t));
  shade = clip('plate', shape(at(plate)));
  b += fill(shape(at(plate)), across('rest', [[rest(0, 0), 'hero-r4'], [rest(0, 0.55), 'hero-r3'], [rest(0, 1), 'hero-r2']])) + ink([engrave(lines((u, v) => rest(lerp(-130, 130, u), lerp(0.02, 0.75, v)), 13, (u, v) => 0.75 - v * 0.7), { w: 1.2, gain: 1.6, step: 10 })], 'hero-r6') + ink([brush(at(plate), { w: 2.2, wob: 0.2, step: 4 }), brush(at([rest(-122, 0.88), rest(122, 0.88)]), { w: 0.9, ...o })]) + paper.shadow();
  // the knob on the left, and the two end plates
  const knob = (x0, x1, r) => {
    const e = x => disc([x, ROLL.y, ROLL.z], [0, r, 0], [0, 0, r]), h = hull(e(x0), e(x1)), [a, z] = [cam(x0, ROLL.y, ROLL.z + r), cam(x0, ROLL.y, ROLL.z - r)];
    let k = fill(h.d, grad(`knob${x0 < 0 ? 0 : 1}`, a, z, [[0, 'hero-k2'], [0.2, 'hero-k1'], [0.5, 'hero-k2'], [1, 'hero-k3']]));
    const ribs = []; for (let i = 0; i <= 20; i++) { const t = rad(-20 + i * 11.5), p = [ROLL.y - r * cos(t), ROLL.z + r * sin(t)]; ribs.push(brush(at([[x0 + 3, ...p], [x1 - 3, ...p]]), { w: 1.3, a: 1, b: 1, wob: 0 })); }
    k += ink(ribs) + ink([...h.sides.map(s => brush(s, { w: 2.2, a: 1, b: 1 })), brush(h.first, { w: 2, a: 1, b: 1 })]);
    if (x1 > 0) { const cap = e(x1); k += fill(ovalPath(...cap), 'hero-k2') + ink([ringed(cap, 1.7)]) + fill(ovalPath(...scaled(cap, 0.66)), grad('cap', onOval(cap, 2.4), onOval(cap, 5.5), [[0, 'hero-s1'], [0.5, 'hero-s2'], [1, 'hero-s4']])) + ink([ringed(scaled(cap, 0.66), 1.2), ringed(scaled(cap, 0.2), 1.1)]); }
    return k;
  };
  const side = spline([[222, 124], [221, 148], [230, 176], [249, 189], [269, 181], [283, 158], [286, 124]], 5);
  const end = (x0, x1, id) => fill(pulled(side, x0, x1), across(`${id}a`, [[[0, 222, 124], 'hero-r4'], [[0, 222, 152], 'hero-r2'], [[0, 240, 184], 'hero-r1'], [[0, 262, 185], 'hero-r2']])) + fill(shape(flat(side, x1)), grad(`${id}b`, cam(x1, 230, 180), cam(x1, 280, 126), [[0, 'hero-r3'], [1, 'hero-r5']])) + ink([brush(flat(side, x0), { w: 2, wob: 0.15, step: 4 }), brush([...flat(side, x1), flat(side, x1)[0]], { w: 1.8, wob: 0.15, step: 4 })]);
  b += knob(-187, -161, 15) + end(-161, -153, 'l');
  // the gap under the bed, and the bed with its scale
  b += fill(shape(at([[-146, 219, 119], [146, 219, 119], [146, 219, 124], [-146, 219, 124]])), 'hero-ink');
  const bed = [[-166, 221], [166, 221], [166, 290]];
  b += fill(shape(at([[-166, 221, 141], [166, 221, 141], [166, 290, 141], [-166, 290, 141]])), 'hero-s4');
  b += fill(shape(at([[-166, 221, 122], [166, 221, 122], [166, 221, 141], [-166, 221, 141]])), across('bed', [[[0, 221, 141], 'hero-s1'], [[0, 221, 135], 'hero-s2'], [[0, 221, 128], 'hero-s3'], [[0, 221, 122], 'hero-s4']])) + fill(shape(at([[166, 221, 122], [166, 290, 122], [166, 290, 141], [166, 221, 141]])), 'hero-s4');
  const ticks = []; for (let i = 0; i <= 60; i++) ticks.push(brush(at([[-158 + i * 5.27, 220.6, 139.5], [-158 + i * 5.27, 220.6, i % 10 ? (i % 5 ? 136.4 : 135) : 131.5]]), { w: i % 10 ? 0.9 : 1.4, a: 1, b: 1, wob: 0 }));
  b += ink(ticks) + ink([brush(at([[-166, 221, 141], [166, 221, 141]]), { w: 1.6, ...o }), brush(at([[-166, 221, 121.6], [166, 221, 121.6]]), { w: 3.2, ...o }), brush(at([[-166, 221, 141], [-166, 221, 122]]), { w: 1.8 }), brush(at([[166, 221, 141], [166, 221, 122]]), { w: 1.5 }), brush(at([[166, 221, 141], [166, 290, 141], [166, 290, 122], [166, 221, 122]]), { w: 1.7 })]);
  // the roller
  const e = x => disc([x, ROLL.y, ROLL.z], [0, ROLL.r, 0], [0, 0, ROLL.r]), h = hull(e(-153), e(153)), skin = t => [ROLL.y - ROLL.r * cos(rad(t)), ROLL.z + ROLL.r * sin(rad(t))];
  b += fill(h.d, across('roll', [[[0, ...skin(-55)], 'hero-k3'], [[0, ...skin(-10)], 'hero-k3'], [[0, ...skin(28)], 'hero-k2'], [[0, ...skin(52)], 'hero-k1'], [[0, ...skin(70)], 'hero-k2'], [[0, ...skin(118)], 'hero-k3']])) + ink(h.sides.map(s => brush(s, { w: 2.2, ...o }))) + ink([brush(at([[-148, ...skin(47)], [148, ...skin(47)]]), { w: 1.5, a: 0, b: 0, wob: 0.1 }), brush(at([[-140, ...skin(38)], [-96, ...skin(38)]]), { w: 1, a: 0, b: 0 })], 'hero-s2');
  b += paper.sheet();
  // the bar that holds the paper, with its two small rollers
  const by = 227.5, bz = 187;
  b += ink([brush(at([[-149, by, bz], [149, by, bz]]), { w: 5, a: 1, b: 1, wob: 0 })]) + ink([brush(at([[-148, by, bz + 0.4], [148, by, bz + 0.4]]), { w: 2.9, a: 1, b: 1, wob: 0, vary: 0 })], 'hero-s2') + ink([brush(at([[-146, by, bz + 1.1], [146, by, bz + 1.1]]), { w: 1, a: 1, b: 1, wob: 0 })], 'hero-s1');
  for (const x of [-52, 52]) { const r = v => disc([v, by, bz], [0, 6.4, 0], [0, 0, 6.4]), g = hull(r(x - 9), r(x + 9)); b += fill(g.d, across(`small${x > 0 ? 1 : 0}`, [[[x, by - 6, bz - 3], 'hero-k3'], [[x, by - 5, bz + 3.5], 'hero-k1'], [[x, by, bz + 6.4], 'hero-k2']])) + ink([...g.sides.map(s => brush(s, { w: 1.4, a: 1, b: 1 })), brush(g.first, { w: 1.3, a: 1, b: 1 })]) + fill(ovalPath(...r(x + 9)), 'hero-k2') + ink([ringed(r(x + 9), 1.2)]); }
  b += end(153, 161, 'r') + knob(161, 189, 17);
  // the lever that sends the carriage back
  const lever = spline([[-158, 238, 184], [-168, 220, 191], [-182, 196, 195], [-198, 172, 194], [-207, 156, 191]], 5), n = lever.length - 1, wide = i => 3.4 + 3.6 * (i / n) ** 2.2, L = at(lever), up = L.map(([x, y], i) => [x, y - wide(i)]), dn = L.map(([x, y], i) => [x, y + wide(i)]);
  const tip = L.at(-1), nose = Array.from({ length: 9 }, (_, i) => { const a = -PI / 2 - (PI * i) / 8; return [tip[0] + 6 * cos(a), tip[1] + 7 * sin(a)]; }), whole = [...up, ...nose, ...dn.reverse()];
  const pin = disc([-159, 237, 188], [6, 0, 0], [0, 6, 0]);
  b += `<g class="lever" data-o="${pin[0].map(v => v.toFixed(1))}">` + fill(shape(whole.map(([x, y]) => [x + 0.6, y + 3])), 'hero-s4') + fill(shape(whole), grad('lever', up[n >> 1], [up[n >> 1][0] + 2, up[n >> 1][1] + 13], [[0, 'hero-s1'], [0.4, 'hero-s2'], [1, 'hero-s3']])) + ink([brush([...whole, whole[0]], { w: 1.9, a: 1, b: 1, wob: 0.15, step: 4 }), brush([...dn].map(([x, y]) => [x + 0.6, y + 3]), { w: 2.2, wob: 0.15, step: 5 })]) + '</g>';
  b += fill(ovalPath(...pin), 'hero-s1') + ink([ringed(pin, 1.3), ringed(scaled(pin, 0.4), 1)]);
  return `${b}</g>`;
}

/* ---- the paper, with what pathotypr said of one of the invented genomes ---- */
const CURVE = spline([[231.4, 154], [229.6, 160], [229.8, 168], [233, 184], [241, 212], [251, 246], [263, 282], [277, 316], [294, 346], [310, 363]], 3), WIDE = 88;
const reached = n => CURVE.slice(1, n + 1).reduce((l, p, i) => l + hypot(p[0] - CURVE[i][0], p[1] - CURVE[i][1]), 0), LENGTH = reached(CURVE.length);
/* a point of the paper: u from its middle, s from its top */
function onPaper(u, s) {
  let left = LENGTH - s; for (let i = 1; i < CURVE.length; i++) { const l = hypot(CURVE[i][0] - CURVE[i - 1][0], CURVE[i][1] - CURVE[i - 1][1]); if (left <= l || i === CURVE.length - 1) { const t = left / l; return [u, lerp(CURVE[i - 1][0], CURVE[i][0], t), lerp(CURVE[i - 1][1], CURVE[i][1], t)]; } left -= l; }
}
const pose = (u, s) => { const o = cam(...onPaper(u, s)), a = cam(...onPaper(u + 10, s)), d = cam(...onPaper(u, s + 6)), z = cam(...onPaper(u, s - 6)); return `matrix(${[(a[0] - o[0]) / 10, (a[1] - o[1]) / 10, (d[0] - z[0]) / 12, (d[1] - z[1]) / 12].map(v => v.toFixed(4)).join(' ')} ${o[0].toFixed(1)} ${o[1].toFixed(1)})`; };
/* the lines of the sheet: what they say, where, and how. The lineage has the colour of the bacteria */
const ROWS_OF_PAPER = [['sample', 40, 15.5, 'hero-type', 400], ['label', 74, 13, 'hero-type', 400, 'lineage'], ['lineage', 108, 40, 'bug', 800], ['label', 134, 13, 'hero-type', 400, 'resistance'], ['drug', 157, 25, 'hero-ink', 800]];
const PRINT = LENGTH - 44; // the letters come out here, over the bar that holds the sheet
const paper = said => ({
  shadow: () => `<g${shade}><g class="sheet">${fill(shape(at([...CURVE.slice(8).map(([y, z]) => [-WIDE + 12, y + 9, z - 5]), ...CURVE.slice(8).map(([y, z]) => [WIDE + 12, y + 9, z - 5]).reverse()])), 'hero-r6', ' opacity=".5"')}</g></g>`,
  sheet: () => {
    const word = (u, s, t, size, colour, weight, big) => `<g transform="${pose(u, s)}"><text class="typed" data-s="${s}" font-size="${size}" font-family="${c('mono')}" fill="${c(colour)}"${weight !== 400 ? ` font-weight="${weight}"` : ''}${big ? ' letter-spacing="-1"' : ''}>${esc(t)}</text></g>`, p = s => onPaper(0, s);
    let b = fill(pulled(CURVE, -WIDE, WIDE), across('paper', [[p(LENGTH), 'hero-p1'], [p(70), 'hero-p1'], [p(26), 'hero-p2'], [p(0), 'hero-p3']]));
    b += ink([engrave(lines((u, v) => onPaper(lerp(-WIDE + 1, WIDE - 1, u), lerp(1, 34, v)), 10, (u, v) => (1 - v) * 0.5 + 0.34 * u - 0.08), { w: 1, gain: 1.4, step: 14 })], 'hero-p4');
    b += ink([brush(at([onPaper(-WIDE, 0), onPaper(WIDE, 0)]), { w: 2, wob: 0.4, step: 14 }), brush(flat(CURVE, -WIDE), { w: 1.7, wob: 0.3, step: 12 }), brush(flat(CURVE, WIDE), { w: 2.5, wob: 0.3, step: 12 })]);
    b += ROWS_OF_PAPER.map(([key, s, size, colour, weight, fixed]) => word(key === 'lineage' ? -71 : -70, s, fixed || said[key], size, colour, weight, key === 'lineage')).join('') + `<g class="rule">${ink([brush(at([onPaper(-70, 50), onPaper(70, 50)]), { w: 1.3, wob: 0.25, step: 14 })])}</g><g class="hem" opacity="0">${ink([brush(at([[-WIDE, ...CURVE[0]], [WIDE, ...CURVE[0]]]), { w: 2, wob: 0.3, step: 14 })])}</g>`;
    // the sheet comes from behind the roller, and it is darker where it turns around it. The shade stays when the sheet moves
    const [l, r] = [cam(-WIDE - 30, CURVE[0][0], CURVE[0][1] - 1), cam(WIDE + 30, CURVE[0][0], CURVE[0][1] - 1)], slot = clip('slot', shape([l, r, [r[0] + 60, -700], [l[0] - 60, -700]]));
    const near = fill(pulled(CURVE.filter((_, i) => LENGTH - reached(i) > LENGTH - 64), -WIDE + 0.6, WIDE - 0.8), across('turn', [[p(LENGTH), 'hero-s4', 0.5], [p(LENGTH - 14), 'hero-s4', 0.27], [p(LENGTH - 34), 'hero-s4', 0.1], [p(LENGTH - 62), 'hero-s4', 0]])) + `<g opacity=".5">${ink([engrave(lines((u, v) => onPaper(lerp(-WIDE + 1, WIDE - 1, u), lerp(LENGTH - 22, LENGTH - 2, v)), 6, (u, v) => 0.25 + v * 0.5), { w: 1, gain: 1.4, step: 16 })], 'hero-s4')}</g>`;
    return `<g${slot}><g class="sheet">${b}</g><g class="turn">${near}</g></g>`;
  },
});

/* ---- what is on the top: the type bars, the two spools and the ribbon ---- */
function works(strand) {
  let b = '';
  const o = { wob: 0.15, step: 10 };
  // the shade that the carriage throws on the body
  b += ink([engrave(lines((u, v) => [lerp(-146, 142, u), lerp(219, 196, v), 119], 8, (u, v) => 0.95 - v * 0.95), { w: 1.5, gain: 1.8, step: 12, order: [0.05, 0.3, 0.15, 0.4] })], 'hero-r6');
  // the basket: a comb of steel and the type bars in a fan
  const arc = (rx, ry, y0, z, n = 40) => Array.from({ length: n + 1 }, (_, i) => { const a = PI + (PI * i) / n, y = y0 + ry * sin(a); return [rx * cos(a), y, typeof z === 'number' ? z : z(y)]; });
  const rim = arc(86, 72, 218, zTop), under = arc(83, 69, 218, y => zTop(y + 2) - 11), hole = shape(at(rim));
  b += fill(hole, grad('pit', cam(0, 146, 97), cam(0, 218, 119), [[0, 'hero-k2'], [0.45, 'hero-k3'], [1, 'hero-k3']])) + `<g${clip('pit-in', hole)}>` + fill(shape(at([...rim, ...under.slice().reverse()])), grad('lip', cam(-80, 200, 110), cam(80, 200, 110), [[0, 'hero-r5'], [0.5, 'hero-r6'], [1, 'hero-r4']]));
  const bars = 25, dark = [], light = [], heads = [], shine = [];
  for (let i = 0; i < bars; i++) {
    const a = PI + rad(5) + (rad(170) * i) / (bars - 1), spot = (rx, ry, dz) => { const y = 218 + ry * sin(a); return [rx * cos(a), y, dz === null ? 104 : zTop(y) - dz]; };
    const p = spot(31, 21, null), q = spot(66, 53, 9), t = spot(76, 62, 6.5), to = f => q.map((v, j) => lerp(v, t[j], f));
    dark.push(brush(at([p, q]), { w: 3.6, a: 1, b: 1, wob: 0 }), brush(at([q, t]), { w: 7, a: 1, b: 1, wob: 0, vary: 0 })); light.push(brush(at([p, q]), { w: 1.8, a: 1, b: 1, wob: 0 })); heads.push(brush(at([to(0.1), to(0.88)]), { w: 4.6, a: 1, b: 1, wob: 0, vary: 0 })); shine.push(brush(at([to(0.2), to(0.8)]).map(([x, y]) => [x - 0.9, y - 0.5]), { w: 1.4, a: 1, b: 1, wob: 0 }));
  }
  b += ink(dark, 'hero-ink') + ink(light, 'hero-s3') + ink(heads, 'hero-s2') + ink(shine, 'hero-s1') + '</g>';
  const comb = arc(36, 25, 219, 105, 20), heart = arc(15, 9, 219, 105, 20);
  b += fill(shape(at([...comb, ...heart.slice().reverse()])), grad('seg', cam(-36, 219, 105), cam(36, 219, 105), [[0, 'hero-s1'], [0.4, 'hero-s2'], [1, 'hero-s4']])) + ink([brush(at(comb), { w: 1.7, a: 1, b: 1 }), brush(at(heart), { w: 1.4, a: 1, b: 1 }), ...Array.from({ length: 21 }, (_, i) => { const a = PI + rad(9) + (rad(162) * i) / 20; return brush(at([[21 * cos(a), 219 + 13.4 * sin(a), 105], [34 * cos(a), 219 + 23.4 * sin(a), 105]]), { w: 1, a: 1, b: 1, wob: 0 }); })]);
  b += ink([brush(at(rim), { w: 2.4, a: 1, b: 1, ...o })]) + ink([brush(at(arc(89, 75, 218, y => zTop(y) + 0.2)), { w: 1.4, a: 0, b: 0.2, ...o })], 'hero-r1');
  // the spools
  const spool = x => {
    const y = 194, base = 119, r = 30, e = (R, z) => disc([x, y, z], [R, 0, 0], [0, R, 0]);
    let s = fill(ovalPath(...scaled(e(r + 3, base), 1, 5, 3)), 'hero-r6', ' opacity=".55"');
    const low_ = hull(e(r, base + 1), e(r, base + 4)), pack = hull(e(r - 5, base + 4), e(r - 5, base + 14)), lid = hull(e(r, base + 14), e(r, base + 17)), face = e(r, base + 17), k = x < 0 ? 0 : 1;
    const l = onOval(face, PI), q = onOval(face, 0);
    s += fill(low_.d, grad(`low${k}`, l, q, [[0, 'hero-s2'], [1, 'hero-s4']])) + ink([brush(low_.first, { w: 2, a: 1, b: 1, ...o }), ...low_.sides.map(v => brush(v, { w: 1.6, a: 1, b: 1 }))]);
    s += fill(pack.d, grad(`pack${k}`, onOval(e(r - 5, base), PI), onOval(e(r - 5, base), 0), [[0, 'hero-k2'], [0.25, 'hero-k1'], [0.6, 'hero-k2'], [1, 'hero-k3']])) + ink(Array.from({ length: 4 }, (_, i) => brush(pack.first.map(([X, Y]) => [X, Y - 2 - i * 2.1]), { w: 0.9, a: 0.6, b: 0.6 })));
    s += fill(lid.d, 'hero-s4') + ink([brush(lid.first, { w: 1.8, a: 1, b: 1, ...o }), ...lid.sides.map(v => brush(v, { w: 1.6, a: 1, b: 1 }))]);
    s += fill(ovalPath(...face), grad(`lid${k}`, onOval(face, 2.3), onOval(face, 5.4), [[0, 'hero-s1'], [0.42, 'hero-s2'], [0.7, 'hero-s3'], [1, 'hero-s2']])) + ink([ringed(face, 1.7)]) + ink([ringed(scaled(face, 0.9), 0.7, 0, 0)], 'hero-s4');
    s += `<g class="spool" data-uv="${[...face[1], ...face[2]].map(q => ((q * 17.5) / r).toFixed(2))}">`; for (let i = 0; i < 5; i++) { const a = 0.5 + (i * 2 * PI) / 5, h = disc([x + 17.5 * cos(a), y + 17.5 * sin(a), base + 17], [5.6, 0, 0], [0, 5.6, 0]); s += `<g data-a="${a.toFixed(3)}">${fill(ovalPath(...h), 'hero-k3') + ink([ringed(h, 1.1, -0.5, -0.5)], 'hero-s4')}</g>`; } s += '</g>';
    const nut = hull(e(8, base + 17), e(8, base + 23)), cap = e(8, base + 23);
    s += fill(nut.d, grad(`nut${k}`, nut.sides[0][0], nut.sides[1][0], [[0, 'hero-r4'], [0.7, 'hero-r2'], [1, 'hero-r3']])) + fill(ovalPath(...cap), 'hero-r1') + ink([brush(nut.first, { w: 1.6, a: 1, b: 1 }), ...nut.sides.map(v => brush(v, { w: 1.4, a: 1, b: 1 })), ringed(cap, 1.2), ringed(scaled(cap, 0.35), 0.9)]);
    return s;
  };
  // the ribbon goes from one spool to the other in front of the roller
  const band = pts => { const p = spline(pts, 6), hi = at(p.map(([x, y, z]) => [x, y, z + 5.5])), mid = at(p), lo = at(p.map(([x, y, z]) => [x, y, z - 5.5])); return fill(shape([...hi, ...mid.reverse()]), 'hero-k2') + fill(shape([...at(p), ...lo.reverse()]), 'hero-r3') + ink([brush(hi, { w: 1.3, a: 1, b: 1, ...o }), brush(at(p.map(([x, y, z]) => [x, y, z - 5.5])), { w: 1.7, a: 1, b: 1, ...o })]); };
  const right = band([[13, 226.4, 158], [30, 225, 157], [70, 222, 143], [106, 215, 129.5]]), left = band([[-106, 215, 129.5], [-70, 222, 143], [-30, 225, 157], [-13, 226.4, 158]]);
  b += left + right + band([[-13, 226.4, 158], [0, 226.6, 158.2], [13, 226.4, 158]]) + spool(112) + strand + spool(-112);
  // the guide, and the bar that writes
  for (const x of [-15, 15]) b += ink([brush(at([[x, 225, 128], [x, 225, 166]]), { w: 6, a: 1, b: 1, wob: 0, vary: 0 })]) + ink([brush(at([[x, 225, 129], [x, 225, 165]]), { w: 3.6, a: 1, b: 1, wob: 0, vary: 0 })], 'hero-s2') + ink([brush(at([[x - 0.8, 225, 130], [x - 0.8, 225, 164]]), { w: 1, a: 1, b: 1, wob: 0 })], 'hero-s1');
  const arm = [[1.5, 206, 104], [1, 214, 128], [0, 222.5, 151]];
  b += `<g class="arm" data-o="${cam(...arm[0]).map(v => v.toFixed(1))}">` + ink([brush(at(arm), { w: 6.4, a: 1, b: 0.9, wob: 0, vary: 0 })]) + ink([brush(at(arm), { w: 3.8, a: 1, b: 0.9, wob: 0, vary: 0 })], 'hero-s2') + ink([brush(at(arm.map(([x, y, z]) => [x - 0.9, y, z])), { w: 1.1, a: 1, b: 1, wob: 0 })], 'hero-s1');
  const head = at([[-7, 222, 150], [7, 222, 150], [7, 223, 164], [-7, 223, 164]]), top = at([[-7, 223, 164], [7, 223, 164], [7, 227, 165], [-7, 227, 165]]), sideways = at([[7, 222, 150], [7, 226, 151], [7, 227, 165], [7, 223, 164]]);
  b += fill(shape(sideways), 'hero-s4') + fill(shape(top), 'hero-s1') + fill(shape(head), grad('head', head[0], head[2], [[0, 'hero-s3'], [1, 'hero-s1']])) + ink([...[[0, 1], [1, 2], [2, 3], [3, 0]].map(([i, j]) => brush([head[i], head[j]], { w: 1.6, a: 1, b: 1, step: 3, wob: 0 })), ...[[0, 3], [3, 2], [2, 1]].map(([i, j]) => brush([top[i], top[j]], { w: 1.3, a: 1, b: 1, step: 3, wob: 0 })), ...[[0, 1], [1, 2]].map(([i, j]) => brush([sideways[i], sideways[j]], { w: 1.4, a: 1, b: 1, step: 3, wob: 0 }))]) + '</g>';
  return b;
}

/* ---- the keys ---- */
const ROWS = ['TCAGGACT', 'CGTACGTA', 'GATTACAC'];
function keys() {
  let b = ''; const list = [];
  ROWS.forEach((row, r) => [...row].forEach((letter, i) => list.push({ letter, x: -113.5 + i * 32.4 + [4, -3, 3][r], y: 55 + r * 31.5, z: [62, 71, 83][r] })));
  for (const { letter, x, y, z } of list.reverse()) {
    const R = 13.4, tilt = rad(13), e = (rr, up) => disc([x, y - up * sin(tilt), z + up * cos(tilt)], [rr, 0, 0], [0, rr * cos(tilt), rr * sin(tilt)]);
    const foot = e(R, 0), face = e(R, 6), side = hull(foot, face), stem = at([[x, y + 5, z - 26], [x, y, z]]);
    let g = fill(tube(stem, () => 2), 'url(#hero-stem)');
    g += fill(side.d, 'hero-keyside') + ink([brush([side.last.at(-1), ...side.first, side.last[0]], { w: 2, a: 1, b: 1, wob: 0.1, step: 4 })]);
    g += fill(ovalPath(...face), 'url(#hero-ring)') + ink([ringed(face, 1.5)]) + fill(ovalPath(...scaled(face, 0.8)), 'hero-w2') + fill(ovalPath(...scaled(face, 0.74, 0.7, 0.9)), 'hero-w1') + ink([ringed(scaled(face, 0.8), 0.9, -0.4, -0.5)], 'hero-s4');
    const [o, u, v] = face, m = [u[0] / R, u[1] / R, -v[0] / R, -v[1] / R].map(q => q.toFixed(3)).join(' ');
    g += `<g transform="matrix(${m} ${o[0].toFixed(1)} ${o[1].toFixed(1)})"><text y="5.9" text-anchor="middle" font-size="16.6" font-weight="800" font-family="${c('round')}" fill="${c(PAIR_INK[letter])}">${letter}</text></g>`;
    b += `<g class="key" data-k="${letter}">${g}</g>`;
  }
  // the long one
  const bar = (up, grow = 0) => { const p = [], y = 27, r = 7 + grow; for (let i = 0; i <= 10; i++) { const a = PI / 2 + (PI * i) / 10; p.push([-74 + r * cos(a), y + r * sin(a), 51 + up]); } for (let i = 0; i <= 10; i++) { const a = -PI / 2 + (PI * i) / 10; p.push([74 + r * cos(a), y + r * sin(a), 51 + up]); } return at(p); };
  const lo = bar(0), hi = bar(7), long = wrap([...lo, ...hi]);
  b += fill(shape(long), 'hero-keyside') + fill(shape(hi), 'hero-w2') + fill(shape(bar(7, -1.8)), 'hero-w1') + ink([brush([...long, long[0], long[1]], { w: 2, a: 1, b: 1, wob: 0.1, step: 3 }), brush([...hi, hi[0], hi[1]], { w: 1.3, a: 1, b: 1, wob: 0.1, step: 3 })]);
  return b;
}

/* ---- the bacilli, and the DNA that goes into the machine ---- */
function bacillus(id, pts, r, beads) {
  const mid = spline(pts, 2.2), len = [0]; mid.slice(1).forEach((p, i) => len.push(len[i] + hypot(p[0] - mid[i][0], p[1] - mid[i][1])));
  const L = len.at(-1), normal = i => { const a = mid[max(0, i - 1)], q = mid[min(mid.length - 1, i + 1)], d = hypot(q[0] - a[0], q[1] - a[1]); return [-(q[1] - a[1]) / d, (q[0] - a[0]) / d]; };
  // round ends, and a body that is never quite straight
  const half = (i, k = 1) => { const e = min(len[i], L - len[i]), cap = e < r ? Math.sqrt(max(0, 1 - ((r - e) / r) ** 2)) : 1; return r * k * cap * (1 + 0.045 * sin(len[i] / 17 + r) + 0.03 * sin(len[i] / 7.3)); };
  const side = (k, way) => mid.map((p, i) => { const n = normal(i), h = half(i) * k * way; return [p[0] + n[0] * h, p[1] + n[1] * h]; }), skin = k => trace([...side(k, 1), ...side(k, -1).reverse()], { close: true });
  const m = mid.length >> 1, n = normal(m), hi = [mid[m][0] - n[0] * r, mid[m][1] - n[1] * r], lo = [mid[m][0] + n[0] * r, mid[m][1] + n[1] * r];
  let b = fill(skin(1.13), 'hero-b1') + ink([brush([...side(1.13, 1), ...side(1.13, -1).reverse(), side(1.13, 1)[0], side(1.13, 1)[1]], { w: 1.9, a: 1, b: 1, wob: 0.2, step: 4.5 })]);
  b += fill(skin(0.9), grad(`rod${id}`, hi, lo, [[0.04, 'hero-b2'], [0.3, 'hero-b2'], [0.62, 'hero-b3'], [0.94, 'hero-b4']])) + ink([brush([...side(0.9, 1), ...side(0.9, -1).reverse(), side(0.9, 1)[0], side(0.9, 1)[1]], { w: 0.9, a: 1, b: 1, wob: 0.1, step: 4.5 })], 'hero-b5');
  // rings of shade around the body
  const rings = []; for (let s = r * 0.8; s < L - r * 0.6; s += 5.2) { const i = len.findIndex(v => v >= s), p = mid[i], q = normal(i), t = [q[1], -q[0]]; rings.push(Array.from({ length: 9 }, (_, j) => { const f = lerp(0.05, 0.86, j / 8), h = half(i) * f, bow = 3.2 * (1 - f * f); return [p[0] + q[0] * h + t[0] * bow, p[1] + q[1] * h + t[1] * bow, f * 0.95 - 0.08]; })); }
  b += ink([engrave(rings, { w: 1.25, gain: 1.3, step: 3 })], 'hero-b5');
  for (const [s, f, q] of beads) { const i = len.findIndex(v => v >= s * L), [x, y] = mid[i], w = normal(i), o = [x + w[0] * r * f, y + w[1] * r * f]; b += fill(ovalPath(o, [q, 0], [0, q]), 'hero-b4') + ink([ringed([o, [q, 0], [0, q]], 0.9, 0.2, 0.2)], 'hero-b5') + fill(ovalPath([o[0] - q * 0.3, o[1] - q * 0.32], [q * 0.3, 0], [0, q * 0.3]), 'hero-b1'); }
  const from = 0.12, to = 0.8, light = side(0.52, -1).slice(round(mid.length * from), round(mid.length * to));
  return b + ink([brush(light, { w: r * 0.24, a: 0.1, b: 0.1, wob: 0.2, step: 9, reach: 40 })], 'hero-b1') + ink([brush(side(0.78, 1).slice(round(mid.length * 0.2), round(mid.length * 0.75)), { w: 1.2, a: 0, b: 0, step: 9 })], 'hero-b2');
}
/* one bacillus alone, for another drawing: its shades and its body */
export function rod(id, points, r, beads = [[0.24, 0, 1.9], [0.44, -0.1, 2.4], [0.62, 0.08, 2.1], [0.8, 0, 1.8]]) {
  defs = ''; const body = bacillus(id, points, r, beads);
  return { defs, body };
}
/* the one of the button under the machine */
export function bug() {
  restart(3);
  const b = rod('key', [[7, 27], [28, 17], [52, 20], [76, 9]], 7);
  return `<svg class="bug" viewBox="0 0 84 36" aria-hidden="true"><defs>${b.defs}</defs>${b.body}</svg>`;
}
/* said: what pathotypr answered for each invented genome. The first one is on the paper when the page opens */
export function hero(said) {
  defs = `<linearGradient id="hero-ring" x1="0" y1="0" x2="1" y2="1"><stop offset="0" stop-color="${c('hero-s1')}"/><stop offset=".5" stop-color="${c('hero-s2')}"/><stop offset="1" stop-color="${c('hero-s4')}"/></linearGradient>`;
  restart(7);
  defs += `<linearGradient id="hero-stem" x1="0" y1="0" x2="0" y2="1"><stop offset=".3" stop-color="${c('hero-s4')}"/><stop offset="1" stop-color="${c('hero-k3')}"/></linearGradient>`;
  const beads = [[0.28, 0, 2.1], [0.46, -0.1, 2.6], [0.65, 0.08, 2.3], [0.83, 0, 1.9]], rods = [[[[70, 411], [104, 402], [144, 406], [186, 424]], 8.2], [[[34, 429], [78, 423], [124, 431], [172, 450]], 9], [[[86, 459], [126, 451], [170, 454], [220, 447]], 8]];
  const line = `<g class="strand">${strand().layers.map(([col, d]) => fill(d, col)).join('')}</g>`;
  const b = ground(rods) + body() + carriage(paper(said[0])) + works(line) + well() + keys() + rods.map(([p, r], i) => bacillus(i, p, r, beads)).join('');
  // how the parts move on the screen: the sheet for each unit of its length, and the carriage for each unit to the right
  const way = (p, q, n) => p.map((v, i) => ((v - q[i]) / n).toFixed(4)), sheet = way(cam(...onPaper(0, PRINT)), cam(...onPaper(0, PRINT - 100)), 100), slide = way(cam(100, ROLL.y, ROLL.z), cam(0, ROLL.y, ROLL.z), 100);
  return figure({ id: 'hero', w: W, h: H, title: `A typewriter with the keys A, C, G and T. The DNA of a bacillus goes in and the paper says lineage ${said[0].lineage}, resistance to ${said[0].drug}`, cls: 'hero-art', defs, body: `<g transform="translate(0 ${DOWN})" data-sheet="${sheet}" data-slide="${slide}" data-print="${PRINT.toFixed(0)}" data-length="${LENGTH.toFixed(0)}" data-said="${esc(JSON.stringify(said))}">${b}</g>` });
}
