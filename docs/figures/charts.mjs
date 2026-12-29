/* The charts: every number comes from docs/data or from benchmarks, none is written here. Each mark is a small
   drawing of what it counts, and its length or its place is the exact number. enter() says how a mark gets there. */
import { text, rect, path, figure, c, car, enter, esc, monoWidth } from './kit.mjs';
import { brush, oval, random, restart, trace } from './ink.mjs';
import { bush, circle, pen, sketch, strokes } from './sketch.mjs';
import { at, fill, letters, piece, shape, TW, X as LEFT } from './marker.mjs';

const { PI, max, min } = Math;
const tip = (s, g, way = '') => `<g data-tip="${esc(s)}"${way}>${g}</g>`, moves = (way, g) => `<g${way}>${g}</g>`;
/* what comes out from behind an axis is not seen before it */
const behind = (id, x, w, h) => `<clipPath id="${id}-axis"><rect x="${x - 1.2}" y="0" width="${w + 12}" height="${h}"/></clipPath>`, out = (id, g) => `<g clip-path="url(#${id}-axis)">${g}</g>`;
const comma = x => Number(x).toLocaleString('en-GB');
const COLOUR = { train: 'train', predict: 'predict', classify: 'classify', 'split-fastq': 'split', match: 'match' };

/* a rod from x0 to x1 exactly, cut between a and b */
const half = (x0, x1, r, x) => (x < x0 + r ? Math.sqrt(max(0, r * r - (x0 + r - x) ** 2)) : x > x1 - r ? Math.sqrt(max(0, r * r - (x - x1 + r) ** 2)) : r);
const rod = (x0, x1, y, r, a = x0, b = x1) => {
  const h = x => half(x0, x1, r, x), xs = new Set([a, b]);
  for (let i = 0; i <= 10; i++) for (const x of [x0 + r - r * Math.cos((i / 10) * PI / 2), x1 - r + r * Math.cos((i / 10) * PI / 2)]) if (x > a && x < b) xs.add(x);
  const list = [...xs].sort((p, q) => p - q); return [...list.map(x => [x, y - h(x)]), ...list.reverse().map(x => [x, y + h(x)])];
};
const shine = (x0, x1, y, r) => fill(brush([[x0 + r * 0.9, y - r * 0.42], [min(x1 - r, x0 + r + 30), y - r * 0.46]], { w: 2, a: 0.4, b: 0.2, wob: 0 }), 'shine', ' opacity=".6"');
const under = (p, x0, x1, y, r) => p.shade(strokes((u, v) => [x0 + r * 0.7 + u * (x1 - x0 - 1.4 * r), y + r * (0.2 + v * 0.62)], 3, (u, v) => 0.18 + v * 0.34 + u * 0.2), { w: 1, step: 9 });
const edge = (pts, w = 1.6) => fill(brush([...pts, pts[0], pts[1]], { w, a: 1, b: 1, wob: 0.16, vary: 0.22, step: 4 }), 'ink');
const axes = (x, top, right, low) => fill(brush([[x, top], [x, low + 1]], { w: 1.8, a: 0.6, b: 1, wob: 0.15 }) + brush([[x - 0.6, low], [right, low]], { w: 1.8, a: 1, b: 0.6, wob: 0.15 }), 'ink');
/* a bar with corners, in ink */
const bar = (x0, x1, y, h, colour) => { const p = pen(); p.flat([[x0, y], [x1, y], [x1, y + h], [x0, y + h]], { fill: colour, w: 1.6 }); p.shade(strokes((u, v) => [x0 + 4 + u * (x1 - x0 - 8), y + h * (0.6 + v * 0.36)], 3, (u, v) => 0.2 + v * 0.34 + u * 0.2), { w: 1, step: 9 }); return p.done() + fill(brush([[x0 + 5, y + 4], [min(x1 - 6, x0 + 44), y + 4]], { w: 2, a: 0.4, b: 0.2, wob: 0 }), 'shine', ' opacity=".6"'); };

/* ---- mixture: the share of reads with the change at each marker, in four samples ---- */
function flask(x, y, h, share, when) { // a tube with the two strains, each one with its real share
  const w = 19, r = w / 2, low = y + h, body = [[x, y], [x + w, y], ...oval([x + r, low - r], [r, 0], [0, r], 0, PI, 10)], level = y + 9, line = low - (low - level) * share, p = pen();
  const half = v => (v > low - r ? Math.sqrt(max(0, r * r - (v - low + r) ** 2)) : r), part = (a, b) => { const ys = Array.from({ length: 13 }, (_, i) => a + ((b - a) * i) / 12); return [...ys.map(v => [x + r - half(v), v]), ...ys.reverse().map(v => [x + r + half(v), v])]; };
  p.fill(body).open(enter('fill', when, { time: 800, x: x + r, y: low })).fill(part(level, share ? line : low), 'l4'); if (share) p.fill(part(line, low), 'l2');
  p.shade(strokes((u, v) => [x + w * (0.62 + v * 0.26), level + 2 + u * (h - 20)], 3, (u, v) => 0.3 + v * 0.35), { w: 1 }).end().line([[x, y], ...oval([x + r, low - r], [r, 0], [0, r], PI, 0, 12), [x + w, y]], 1.7, { a: 1, b: 1, step: 3 }).line([[x, level], [x + w, level]], 1.1, { a: 1, b: 1 });
  return p.round(oval([x + r, y], [r + 2, 0], [0, 2.4], 0, 2 * PI, 22), { w: 1.4, step: 2.4 }).done() + fill(brush([[x + 4.4, level + 5], [x + 4.4, low - 14]], { w: 2, a: 0.4, b: 0.3, wob: 0 }), 'shine', ' opacity=".6"');
}
export function mixture(data) {
  restart(900);
  const pw = 372, ph = 188, left = 54, top = 92, gapX = 62, gapY = 112, W = left + 2 * pw + gapX + 16;
  // `single_lineage` is what the program says now: one lineage explains every marker the
  // sample could read, which is not the same as there being one strain.
  const states = { single_lineage: ['green', 'green-bg'], clonal: ['green', 'green-bg'], possible_mixture: ['amber', 'amber-bg'], mixture: ['red', 'red-bg'] };
  let b = '';
  data.runs.forEach((run, i) => {
    const x0 = left + (i % 2) * (pw + gapX), y0 = top + Math.floor(i / 2) * (ph + gapY), when = i * 380;
    const X = p => x0 + (p / data.bases) * pw, Y = v => y0 + ph - (v / 100) * ph;
    b += flask(x0 + 3, y0 - 72, 56, run.share / 100, when) + text(x0 + 36, y0 - 51, run.share ? `${run.share}% of the reads from L2` : 'Only L4', { size: 17, weight: 700 });
    const state = run.summary.mixture;
    if (!states[state]) throw new Error(`the program answered ${state}, and the figure has no colour for it`);
    const [ink, bg] = states[state], w = monoWidth(state, 13) + 24, p = pen();
    b += moves(enter('stamp', when + 1150, { x: x0 + pw - w / 2, y: y0 - 26 }), p.flat([[x0 + pw - w, y0 - 39], [x0 + pw, y0 - 39], [x0 + pw, y0 - 14], [x0 + pw - w, y0 - 14]], { fill: bg, w: 1.5 }).done() + text(x0 + pw - w / 2, y0 - 22, state, { size: 13, weight: 700, font: 'mono', anchor: 'middle', fill: ink }));
    b += text(x0 + 36, y0 - 27, `Called: ${run.summary.major_lineage === 'Unclassified' ? 'no lineage' : run.summary.major_lineage}`, { size: 13.5, fill: 'mute' });
    b += rect(x0, Y(100), pw, Y(95) - Y(100), { r: 0, fill: 'green-bg' });
    for (const v of [25, 50, 75, 100]) b += path(`M${x0} ${Y(v)} H${x0 + pw}`, { stroke: 'line', sw: 1 });
    if (i % 2 === 0) for (const v of [0, 25, 50, 75, 100]) b += text(x0 - 10, Y(v) + 4.4, `${v}%`, { size: 12, anchor: 'end', fill: 'mute' });
    b += axes(x0, Y(100) - 8, x0 + pw + 4, Y(0));
    run.counts.forEach(([ref, alt], j) => {
      const [pos, where] = data.panel[j], group = where.split(';')[0], share = (100 * alt) / (ref + alt);
      b += tip(`${where}, position ${comma(pos)}|${alt} of ${ref + alt} reads with the change, ${share.toFixed(1)}%`, `<circle cx="${X(pos).toFixed(1)}" cy="${Y(share).toFixed(1)}" r="5" fill="${c(group === 'L4' || group === 'L2' ? group.toLowerCase() : 'tile')}" stroke="${c('ink')}" stroke-width="1.2"/>`, enter('rise', when + 250 + ((pos / data.bases) * 420), { far: Y(0) - Y(share) }));
    });
  });
  const H = top + 2 * ph + gapY + 46;
  [['L4', 'l4'], ['L2', 'l2'], ['L1 and L3', 'tile']].forEach(([g, col], i) => { b += `<circle cx="${left + 6 + i * 116}" cy="${H - 12}" r="5.6" fill="${c(col)}" stroke="${c('ink')}" stroke-width="1.2"/>` + text(left + 19 + i * 116, H - 7.5, `${g} markers`, { size: 13.5, fill: 'ink-soft' }); });
  b += rect(left + 392, H - 19, 22, 14, { r: 2, fill: 'green-bg', stroke: 'green-line', sw: 1 }) + text(left + 421, H - 7.5, '95% or more: the marker is present', { size: 13.5, fill: 'ink-soft' });
  return figure({ id: 'mixture', w: W, h: H, title: 'One strain, or two: the same panel read in four samples. Each dot is a marker and its height is the share of the reads with the change', body: b });
}

/* ---- the 100 votes: a wood where each tree has the colour of its vote ---- */
const TREE = 16; // the time from one tree to the next
export function votes(row) {
  restart(1000);
  const [name, first, share, margin, other] = row, rnd = random(7);
  const list = [[first, Math.round(share * 100)], ...other.split(',').filter(Boolean).map(s => { const [l, v] = s.split(':'); return [l, Math.round(v * 100)]; })];
  const tree = (k, n) => {
    const rx = 12.6 + (k % 2) * 0.8, ry = 11.8 - (k % 2) * 0.5, y = -18, crown = bush(0, y, rx, ry, n, 0.17), p = pen(), q = pen(), m = k % 2 ? -1 : 1;
    p.lines([[[-10, 5.8], [-3, 5.2]], [[2, 6.6], [12, 5.6]], [[5, 8.2], [10, 7.8]]], 1, { a: 0.3, b: 0.3 }).fill([[-3.8, 5.4], [-2.2, 0], [-1.9, -9], [1.9, -9], [2.2, 0], [3.8, 5.4]]).line([[-4, 5.4], [-2.2, 0.6], [-1.9, -8]], 1.4).line([[4, 5.4], [2.2, 0.6], [1.9, -8]], 1.7).shade(strokes((u, v) => [-0.4 + v * 2.2, -6 + u * 9], 2, () => 0.8), { w: 0.9 });
    q.shade(Array.from({ length: 5 }, (_, i) => oval([0.6, y + 0.4], [rx * (0.94 - i * 0.13), 0], [0, ry * (0.94 - i * 0.13)], -0.35, 1.95, 12).map(([u, v], j, l) => [u, v, 0.95 - i * 0.13 - Math.abs(j / (l.length - 1) - 0.5) * 0.7])), { w: 1.15, step: 2.2 });
    const leaf = (u, v, r, from = 0.15, to = PI - 0.15) => q.line(oval([u, v], [r, 0], [0, r * 0.8], from, to, 8), 1.1, { a: 0.4, b: 0.4, step: 1.8 });
    leaf(-3.6 * m, y - 3.4, 3.3); leaf(3.2 * m, y - 0.6, 2.9); leaf(-3 * m, y + 3.8, 2.7);
    const light = fill(shape(bush(-rx * 0.36, y - ry * 0.42, 4.4, 3.2, 5, 0.2)), 'shine', ' opacity=".34"');
    return `<symbol id="votes-${k}" overflow="visible">${p.done()}<path d="${trace(crown, { close: true, smooth: false })}"/>${light}${q.done()}${fill(brush([...crown, crown[1]], { w: 1.5, a: 1, b: 1, wob: 0.1, step: 2.4 }), 'ink')}</symbol>`;
  };
  const defs = [7, 8, 7, 9].map((n, k) => tree(k, n)).join(''), one = (x, y, l, k) => `<use href="#votes-${k}" x="${x.toFixed(1)}" y="${y.toFixed(1)}" fill="${c(l.toLowerCase())}"/>`;
  const x0 = 28, y0 = 78, dx = 33, dy = 33, wide = x0 * 2 + 9.5 * dx; let i = 0, b = text(0, 16, `The 100 votes for ${name}`, { size: 17, weight: 700 }) + rect(0, 32, wide, y0 + 9 * dy - 32 + 22, { r: 14, fill: 'ml-bg' });
  for (const [l, n] of list) for (let k = 0; k < n; k++, i++) { const x = x0 + ((i % 10) + (Math.floor(i / 10) % 2) / 2) * dx + (rnd() - 0.5) * 3, y = y0 + Math.floor(i / 10) * dy + (rnd() - 0.5) * 2; b += tip(`Tree ${i + 1}|votes ${l}`, one(x, y, l, Math.floor(rnd() * 4)), enter('grow', i * TREE, { x, y: y + 5 })); }
  const x = wide + 32; let so = 0;
  list.forEach(([l, n], k) => { so += n; b += moves(enter('show', so * TREE + 150), one(x + 13, 82 + k * 44, l, k) + text(x + 40, 72 + k * 44, `${n} ${n === 1 ? 'tree says' : 'trees say'} ${l}`, { size: 16, weight: k ? 400 : 700 })); });
  const y = 76 + list.length * 44 + 14;
  b += moves(enter('show', so * TREE + 420), text(x, y, `Confidence ${(+share).toFixed(2)}`, { size: 16, weight: 700 }) + text(x, y + 19, 'the share of the winner', { size: 13.5, fill: 'mute' }));
  b += moves(enter('show', so * TREE + 680), text(x, y + 50, `Margin ${(+margin).toFixed(2)}`, { size: 16, weight: 700 }) + text(x, y + 69, `${(+share).toFixed(2)} \u2212 ${(+other.split(',')[0].split(':')[1]).toFixed(2)}, the first and the second`, { size: 13.5, fill: 'mute' }));
  return figure({ id: 'votes', w: 652, h: y0 + 9 * dy + 24, title: `The 100 votes for ${name}`, body: b, defs });
}

/* ---- match: a strip of DNA for each genome, full as far as its score ---- */
export function scores(list, kmers) {
  restart(1100);
  const best = max(...list.map(r => +r[1])), x0 = 86, w = 520, W = 760, h = 27;
  let b = text(0, 16, `The ${comma(kmers)} k-mers of sample_B, looked up in three genomes`, { size: 17, weight: 700 });
  list.forEach(([name, value], i) => {
    const y = 42 + i * 52, top = +value === best, e = x0 + w * value, p = pen(), col = top ? 'match' : 'border', when = i * 420, time = 300 + 900 * value;
    p.flat([[x0, y], [x0 + 5, y - 6], [x0 + w + 5, y - 6], [x0 + w, y]], { w: 1.2 }).flat([[x0 + w, y], [x0 + w + 5, y - 6], [x0 + w + 5, y + h - 6], [x0 + w, y + h]], { w: 1.2 }).fill([[x0, y], [x0 + w, y], [x0 + w, y + h], [x0, y + h]]);
    p.open(' clip-path="url(#scores-axis)"').open(enter('slide', when, { far: x0 - e - 3, time })).fill([[x0, y], [e, y], [e, y + h], [x0, y + h]], col).shade(strokes((u, v) => [x0 + 3 + u * (e - x0 - 6), y + h * (0.62 + v * 0.34)], 3, (u, v) => 0.2 + v * 0.34 + u * 0.2), { w: 1, step: 10 }).line([[e, y - 1], [e, y + h + 1]], 2.4, { a: 1, b: 1, wob: 0 }).end().end();
    for (let k = 1; k < 26; k++) p.line([[x0 + k * 20, y + 1], [x0 + k * 20, y + h - 1]], 0.9, { a: 1, b: 1, wob: 0 });
    p.lines([[[x0, y], [x0 + w, y]], [[x0 + w, y], [x0 + w, y + h]], [[x0 + w, y + h], [x0, y + h]], [[x0, y + h], [x0, y]]], 1.7, { a: 0.9, b: 0.9 });
    b += text(x0 - 14, y + 18, name, { size: 14, font: 'mono', anchor: 'end', weight: top ? 700 : 400 }) + tip(`${name}|${(value * 100).toFixed(2)}% of the k-mers of the reads`, p.done()) + moves(enter('show', when + time - 150), text(x0 + w + 17, y + (top ? 12 : 19), value, { size: 16, weight: top ? 700 : 400 }) + (top ? text(x0 + w + 17, y + 29, 'closest', { size: 13.5, fill: 'mute' }) : '')) + (top ? moves(enter('stamp', list.length * 420 + 900, { x: x0 + w + 103, y: y + 11 }), sketch('first', x0 + w + 103, y + 11, 0.6, { ink: 'ut-ink' })) : '');
  });
  const y = 42 + list.length * 52 + 2;
  b += rect(x0, y, 15, 15, { r: 2, fill: 'match', stroke: 'ink', sw: 1.2 }) + rect(x0 + 18, y, 15, 15, { r: 2, fill: 'border', stroke: 'ink', sw: 1.2 }) + text(x0 + 42, y + 12.4, 'k-mers of the reads that the genome has', { size: 13.5, fill: 'ink-soft' }) + rect(x0 + 330, y, 15, 15, { r: 2, fill: 'surface', stroke: 'ink', sw: 1.2 }) + text(x0 + 354, y + 12.4, 'k-mers that it does not have', { size: 13.5, fill: 'ink-soft' });
  return figure({ id: 'scores', w: W, h: y + 20, title: 'match: the share of the k-mers that each genome has', body: b, defs: behind('scores', x0, w, y) });
}

/* ---- time and memory of each command, both on their own logarithmic scale. The train of each line is at its number ---- */
export const seconds = s => `${s.toFixed(s < 10 ? 2 : 1)} s`;
export const memory = m => (m >= 1000 ? `${(m / 1000).toFixed(1)} GB` : `${Math.round(m)} MB`);
export function speed(data) {
  restart(1200);
  const rows = data.real, top = 66, dy = 42, H = top + rows.length * dy + 30, x1 = 236, pw = 290, x2 = x1 + pw + 76;
  const axis = (x, lo, hi, ticks, name, pic) => {
    const place = v => x + ((Math.log10(v) - Math.log10(lo)) / (Math.log10(hi) - Math.log10(lo))) * pw;
    return [place, sketch(pic, x + 21, 22, 0.56, { ink: 'ink' }) + text(x + 53, 28, name, { size: 18, weight: 700 }) + ticks.map(([v, l]) => path(`M${place(v).toFixed(1)} ${top - 6} V${H - 28}`, { stroke: 'line', sw: 1 }) + text(place(v), H - 9, l, { size: 12.5, anchor: 'middle', fill: 'mute' })).join('')];
  };
  const [T, a] = axis(x1, 0.05, 200, [[0.1, '0.1 s'], [1, '1 s'], [10, '10 s'], [100, '100 s']], 'Time', 'clock');
  const [M, d] = axis(x2, 10, 10000, [[10, '10 MB'], [100, '100 MB'], [1000, '1 GB'], [10000, '10 GB']], 'Memory', 'chip');
  let b = a + d;
  rows.forEach((r, i) => {
    const y = top + 14 + i * dy, col = COLOUR[r.command];
    b += rect(0, y - 11, 6, 32, { r: 3, fill: col }) + text(17, y + 1, r.command, { size: 14.5, font: 'mono', weight: 650 }) + text(17, y + 18, r.what, { size: 13, fill: 'mute' });
    for (const [place, v, l, x] of [[T, r.seconds, seconds(r.seconds), x1], [M, r.mb, memory(r.mb), x2]]) {
      const e = place(v), time = (e - x) * 5; let sleepers = ''; for (let s = x + 5; s < e - 12; s += 9) sleepers += `M${s.toFixed(1)} ${y - 1.6}v7.2`;
      b += (sleepers ? path(sleepers, { stroke: 'edge', sw: 1.6 }) : '') + path(`M${x} ${y} H${e.toFixed(1)} M${x} ${y + 4} H${e.toFixed(1)}`, { stroke: 'border', sw: 1 }) + tip(`${r.command}, ${r.what}|${l}`, `<g transform="translate(${e.toFixed(1)} ${y + 2}) scale(1.12)">${car(col, true)}</g>`, enter('run', 0, { far: x - e + 9, time })) + moves(enter('show', time), text(e + 17, y + 6.8, l, { size: 14, weight: 650 }));
    }
  });
  return figure({ id: 'speed', w: x2 + pw + 48, h: H, title: 'Time and memory of each command with real M. tuberculosis data', body: b });
}

export function fastlin(rows) {
  restart(1300);
  const W = 760, x0 = 128, w = 520, top = 5, place = v => x0 + (v / top) * w, end = 218;
  let b = sketch('clock', 20, 20, 0.5, { ink: 'ink' }) + text(48, 25, 'Seconds for one sample', { size: 17, weight: 700 });
  for (const v of [1, 2, 3, 4, 5]) b += path(`M${place(v)} 50 V${end}`, { stroke: 'line', sw: 1 });
  for (const v of [0, 1, 2, 3, 4, 5]) b += text(place(v), end + 19, v, { size: 12.5, anchor: 'middle', fill: 'mute' });
  rows.forEach((r, i) => {
    const y = 58 + i * 80;
    b += text(x0 - 13, y + 27, r.sample, { size: 14, anchor: 'end', font: 'mono', weight: 600 }) + text(x0 - 13, y + 45, `${Math.round(r.fastq_size_mb)} MB`, { size: 13, anchor: 'end', fill: 'mute' });
    [['pathotypr', r.pathotypr_time_s, 'split', r.pathotypr_rss_mb], ['fastlin', r.fastlin_time_s, 'border', r.fastlin_rss_mb]].forEach(([n, v, col, mb], k) => { b += out('fastlin', tip(`${n}, ${r.sample}|${v.toFixed(2)} s, ${mb} MB of memory`, bar(x0, place(v), y + k * 33, 26, col), enter('run', 0, { far: x0 - place(v) - 2, time: v * 480 }))) + moves(enter('show', v * 480), text(place(v) + 11, y + k * 33 + 18, `${v.toFixed(2)} s`, { size: 14, weight: 650 })); });
  });
  b += fill(brush([[x0, 48], [x0, end]], { w: 1.8, a: 0.8, b: 0.8, wob: 0.15 }), 'ink');
  b += rect(x0, end + 38, 15, 15, { r: 2, fill: 'split', stroke: 'ink', sw: 1.2 }) + text(x0 + 24, end + 50.4, `pathotypr, ${rows[0].pathotypr_rss_mb} MB of memory`, { size: 13.5, fill: 'ink-soft' }) + rect(x0 + 256, end + 38, 15, 15, { r: 2, fill: 'border', stroke: 'ink', sw: 1.2 }) + text(x0 + 280, end + 50.4, `fastlin, ${rows[0].fastlin_rss_mb} MB of memory`, { size: 13.5, fill: 'ink-soft' });
  return figure({ id: 'fastlin', w: W, h: end + 58, title: 'pathotypr and fastlin with the same reads', body: b, defs: behind('fastlin', x0, w, end) });
}

export function training(rows) {
  restart(1400);
  const W = 760, x0 = 62, w = 540, y0 = 40, h = 240, H = y0 + h + 54;
  const X = v => x0 + 14 + ((Math.log10(v) - Math.log10(30)) / (Math.log10(4000) - Math.log10(30))) * (w - 14), Y = v => y0 + h - ((Math.log10(v) + 2) / 3) * h;
  let b = text(0, 16, 'Seconds, with short invented sequences', { size: 17, weight: 700 });
  for (const v of [0.01, 0.1, 1, 10]) b += (v > 0.01 ? path(`M${x0} ${Y(v)} H${x0 + w}`, { stroke: 'line', sw: 1 }) : '') + text(x0 - 10, Y(v) + 4.4, v, { size: 12.5, anchor: 'end', fill: 'mute' });
  for (const r of rows) b += text(X(r.n_genomes), y0 + h + 20, comma(r.n_genomes), { size: 12.5, anchor: 'middle', fill: 'mute' });
  b += axes(x0, y0 - 6, x0 + w + 6, y0 + h) + text(x0 + w / 2, H - 9, 'Genomes', { size: 13.5, anchor: 'middle', fill: 'mute' });
  for (const [k, [key, pic]] of [['train', 'forest'], ['predict', 'ballot']].entries()) {
    const v = r => r[`${key}_time_s`], z = rows.at(-1), y = Y(v(z)), when = r => k * 350 + (1200 * (X(r.n_genomes) - X(rows[0].n_genomes))) / (X(z.n_genomes) - X(rows[0].n_genomes));
    b += path(rows.map((r, i) => `${i ? 'L' : 'M'}${X(r.n_genomes).toFixed(1)} ${Y(v(r)).toFixed(1)}`).join(' '), { stroke: key, sw: 6, extra: ` stroke-linejoin="round"${enter('draw', k * 350, { time: 1200 })}` });
    for (const r of rows) b += tip(`${key}, ${comma(r.n_genomes)} genomes|${v(r).toFixed(3)} s`, `<circle cx="${X(r.n_genomes).toFixed(1)}" cy="${Y(v(r)).toFixed(1)}" r="6.4" fill="${c('surface')}" stroke="${c('ink')}" stroke-width="2.6"/>`, enter('pop', when(r), { x: X(r.n_genomes), y: Y(v(r)) }));
    b += moves(enter('show', when(z) + 150), text(X(z.n_genomes) + 18, y - 1, key, { size: 15, font: 'mono', weight: 650 }) + text(X(z.n_genomes) + 18, y + 17, `${v(z).toFixed(2)} s`, { size: 14, fill: 'ink-soft' }) + sketch(pic, X(z.n_genomes) + 122, y + 2, 0.62, { ink: 'ml-ink' }));
  }
  return figure({ id: 'training', w: W, h: H, title: 'Training and prediction time as the number of genomes grows', body: b });
}

/* ---- lof: how often one base lost in a gene is seen, as the reads get deeper ---- */
export function lofDepth(data) {
  restart(1700);
  const W = 760, x0 = 58, w = 496, y0 = 46, h = 226, H = y0 + h + 60;
  const depths = [...new Set(data.runs.map(r => r.depth))].sort((a, b) => a - b), last = depths.at(-1);
  const X = v => x0 + ((v - depths[0]) / (last - depths[0])) * w, Y = v => y0 + h - (v / 100) * h;
  const share = r => (100 * r.found) / r.genes;
  let b = text(0, 16, 'Of 100 genes with one base lost, how many come out as frameshift', { size: 17, weight: 700 });
  for (const v of [0, 25, 50, 75, 100]) b += (v ? path(`M${x0} ${Y(v)} H${x0 + w + 6}`, { stroke: 'line', sw: 1 }) : '') + text(x0 - 10, Y(v) + 4.4, `${v}%`, { size: 12.5, anchor: 'end', fill: 'mute' });
  for (const v of depths) b += text(X(v), y0 + h + 20, `${v}x`, { size: 12.5, anchor: 'middle', fill: 'mute' });
  b += axes(x0, y0 - 6, x0 + w + 10, y0 + h) + text(x0 + w / 2, H - 25, 'Reads at each base of the genome', { size: 13.5, anchor: 'middle', fill: 'mute' });
  const kinds = [[0, 'lof', 'perfect reads', ''], [max(...data.runs.map(r => r.errors)), 'ink-soft', `${(100 * max(...data.runs.map(r => r.errors))).toFixed(1)}% of the bases wrong`, ' stroke-dasharray="9 6"']];
  kinds.forEach(([errors, colour, say, dash], k) => {
    const rows = data.runs.filter(r => r.errors === errors).sort((a, b) => a.depth - b.depth), end = rows.at(-1);
    const when = r => k * 320 + (1100 * (X(r.depth) - x0)) / w;
    b += path(rows.map((r, i) => `${i ? 'L' : 'M'}${X(r.depth).toFixed(1)} ${Y(share(r)).toFixed(1)}`).join(' '), { stroke: colour, sw: 5, extra: ` stroke-linejoin="round"${dash}${enter('draw', k * 320, { time: 1100 })}` });
    for (const r of rows) b += tip(`${r.depth}x, ${errors ? 'with errors' : 'perfect reads'}|${r.found} of ${r.genes} genes, ${share(r).toFixed(1)}%`,
      `<circle cx="${X(r.depth).toFixed(1)}" cy="${Y(share(r)).toFixed(1)}" r="6.2" fill="${c(k ? 'surface' : colour)}" stroke="${c(k ? colour : 'ink')}" stroke-width="2.6"/>`, enter('pop', when(r), { x: X(r.depth), y: Y(share(r)) }));
    b += moves(enter('show', when(end) + 150), text(X(end.depth) + 15, Y(share(end)) + (k ? 20 : -24), say, { size: 14, weight: 650, fill: k ? 'ink-soft' : 'ink' })
      + text(X(end.depth) + 15, Y(share(end)) + (k ? 37 : -7), `${share(end).toFixed(1)}%`, { size: 14, fill: 'mute' }));
  });
  b += text(0, H - 6, `${data.samples} samples at each depth, ${data.genes.length} genes in each, reads of ${data.read_length} bases, in the genome of the ancestor.`, { size: 13, fill: 'mute' });
  return figure({ id: 'depth', w: W, h: H, title: 'How often lof sees one base lost, as the reads get deeper', body: b });
}

/* ---- what is in the published panels: a bacillus for each lineage, a capsule for each drug ---- */
export function lineages(panel) {
  restart(1500);
  const g = panel.lineage.groups, most = max(...g.map(x => x[1])), x0 = 46, w = 452, r = 9.6, dy = 28.4, rnd = random(3); let b = '';
  g.forEach(([name, n], i) => {
    const y = 14 + i * dy, x1 = x0 + (n / most) * w, all = rod(x0, x1, y, r), p = pen(); p.fill(all, name.toLowerCase()); under(p, x0, x1, y, r);
    const dots = max(2, Math.round((x1 - x0) / 27)), gap = (x1 - x0 - 1.6 * r) / dots; for (let k = 0; k < dots; k++) p.dot(x0 + 0.8 * r + (k + 0.5 + (rnd() - 0.5) * 0.55) * gap, y - 1 + (rnd() - 0.5) * 5, 1.1 + rnd() * 1.1);
    b += text(x0 - 11, y + 5.2, name, { size: 15, weight: 700, anchor: 'end' }) + out('lineages', tip(`${name}|${n} markers`, p.done() + shine(x0, x1, y, r) + edge(all), enter('slide', i * 60, { far: x0 - x1 - 2, time: 450 + 700 * (n / most) }))) + moves(enter('show', i * 60 + 300 + 700 * (n / most)), text(x1 + 10, y + 5.2, n, { size: 14.5, fill: 'ink-soft' }));
  });
  return figure({ id: 'lineages', w: 540, h: 14 + (g.length - 1) * dy + 16, title: `The ${comma(panel.lineage.total)} markers of the lineage panel`, body: b, defs: behind('lineages', x0, w, 14 + g.length * dy) });
}
const DRUGS = { EMB: 'Ethambutol', DLM: 'Delamanid', RIF: 'Rifampicin', ETH: 'Ethionamide', INH: 'Isoniazid', BDQ_CFZ: 'Bedaquiline, clofazimine', STR: 'Streptomycin', FQ: 'Fluoroquinolones', PZA: 'Pyrazinamide', LZD: 'Linezolid', KAN: 'Kanamycin', CAP: 'Capreomycin' };
export function drugs(panel) {
  restart(1600);
  const kept = panel.resistance.drugs.filter(([d]) => DRUGS[d]), sum = (o, ...k) => k.reduce((a, x) => a + (o[x] || 0), 0), most = max(...kept.map(([, o]) => sum(o, 1, 2, 3, 4, 5)));
  const x0 = 178, w = 306, r = 9.6, dy = 29.6, parts = [['Resistance', 'red', [1, 2]], ['Uncertain', 'amber-line', [3]], ['Not associated', 'tile', [4, 5]]]; let b = '';
  ['Resistance, grades 1 and 2', 'Uncertain, grade 3', 'Not associated, 4 and 5'].forEach((s, i) => { const x = [0, 208, 360][i], all = rod(x, x + 22, 10, 7); b += fill(shape(all), parts[i][1]) + edge(all, 1.4) + text(x + 29, 14.8, s, { size: 13, fill: 'ink-soft' }); });
  kept.forEach(([d, o], i) => {
    const y = 46 + i * dy, total = sum(o, 1, 2, 3, 4, 5), x1 = x0 + (total / most) * w, all = rod(x0, x1, y, r); let x = x0, g = '', cuts = '';
    for (const [n, col, k] of parts) { const v = sum(o, ...k), e = min(x1, x + (v / most) * w); if (v) g += tip(`${DRUGS[d]}|${comma(v)} markers: ${n.toLowerCase()}`, fill(shape(rod(x0, x1, y, r, x, e)), col)); if (v && e < x1 - 0.5 && e > x0 + 0.5) cuts += brush([[e, y - half(x0, x1, r, e)], [e, y + half(x0, x1, r, e)]], { w: 1.4, a: 1, b: 1, wob: 0 }); x = e; }
    const p = pen(); under(p, x0, x1, y, r);
    b += text(x0 - 11, y + 5, DRUGS[d], { size: 14.5, anchor: 'end' }) + out('drugs', moves(enter('slide', i * 60, { far: x0 - x1 - 2, time: 450 + 700 * (total / most) }), `${g}<g pointer-events="none">${p.done()}${fill(cuts, 'ink')}${shine(x0, x1, y, r)}${edge(all)}</g>`)) + moves(enter('show', i * 60 + 300 + 700 * (total / most)), text(x1 + 9, y + 5, comma(total), { size: 14, fill: 'ink-soft' }));
  });
  return figure({ id: 'drugs', w: 540, h: 46 + (kept.length - 1) * dy + 16, title: 'The markers of the resistance panel, by drug and WHO grade', body: b, defs: behind('drugs', x0, w, 46 + kept.length * dy) });
}

/* ---- k-mers and boxes, with the real rule of the program ---- */
const CODE = { A: 0, C: 1, G: 2, T: 3 }, PAIR = { A: 'T', C: 'G', G: 'C', T: 'A' };
export const box = kmer => {
  const back = [...kmer].reverse().map(b => PAIR[b]).join(''), chosen = kmer <= back ? kmer : back;
  return { chosen, number: [...chosen.slice(-10)].reduce((n, b) => n * 4 + CODE[b], 0), turned: chosen !== kmer };
};
/* an open box with its number. (x, y) is its front, at the top left */
function crate(x, y, number) {
  const w = 104, h = 31, d = 15, s = 13, p = pen('ml-ink');
  const t = 4.4, inside = [[x + t + 2.4, y - 2.8], [x + s + 1.6, y - d + 2.8], [x + w + s - t - 2.4, y - d + 2.8], [x + w - 1.6, y - 2.8]];
  p.flat([[x, y], [x + s, y - d], [x + w + s, y - d], [x + w, y]], { w: 1.5 }).fill(inside, 'ml-ink');
  p.flat([[x + w, y], [x + w + s, y - d], [x + w + s, y + h - d], [x + w, y + h]], { w: 1.5 }).shade(strokes((u, v) => [x + w + 1.5 + v * (s - 3), y - v * d + 3 + u * (h - 6)], 4, () => 0.7), { w: 1 });
  return p.flat([[x, y], [x + w, y], [x + w, y + h], [x, y + h]], { w: 1.8 }).done() + text(x + w / 2, y + 21, comma(number), { size: 16, font: 'mono', weight: 700, anchor: 'middle' });
}
export function boxes(sequence) {
  restart(1700);
  const k = 21, n = 4, xb = 596, dy = 50, head = s => text(0, s[1], s[0], { size: 15.5, weight: 700 }), row = s => [...s].map((x, i) => [x, i]);
  let strand = piece(32, 26) + letters(row(sequence), 50), words = '', b = head(['The genome', 16]) + head(['Its k-mers, one for each position', 92]) + text(xb + 52, 92, 'The box', { size: 15.5, weight: 700, anchor: 'middle' });
  for (let i = 0; i < n; i++) {
    const kmer = sequence.slice(i, i + k), { chosen, number, turned } = box(kmer), y = 118 + i * dy, cells = [...chosen].map((x, j) => [x, i + j]), end = at(i + k) - LEFT + 12, cut = i + k - 10, when = 200 + i * 430;
    words += moves(enter('down', when, { far: 30 - y }), piece(y, 25, { from: i, to: i + k, torn: [false, false], line: 'ml-ink', face: 'ml-bg', top: 'surface' }) + `<rect x="${at(cut)}" y="${y + 1}" width="${10 * TW - 1}" height="23.4" fill="${c('train')}"/>` + letters(cells.slice(0, k - 10), y + 17, 13, 'ml-ink') + letters(cells.slice(k - 10), y + 17, 13, 'shine').replace('<text ', '<text font-weight="700" '));
    b += moves(enter('show', when + 520), (turned ? text(end + 11, y + 16.8, 'other strand', { size: 13, fill: 'mute' }) : '') + path(`M${turned ? end + 98 : end + 14} ${y + 12.5} H${xb - 21}`, { stroke: 'border', sw: 2, extra: ' stroke-dasharray="0.1 7" stroke-linecap="round"' }) + path(`M${xb - 18} ${y + 7} l8 5.5 l-8 5.5`, { stroke: 'border', sw: 2.2, extra: ' stroke-linecap="round" stroke-linejoin="round"' })) + moves(enter('pop', when + 700, { x: xb + 56, y: y + 14 }), crate(xb, y - 1, number));
  }
  b += `<g transform="translate(${12 - LEFT} 0)">${strand}${words}</g>` + rect(1, 118 + n * dy - 3, 15, 15, { r: 2, fill: 'train', stroke: 'ink', sw: 1.2 }) + text(24, 118 + n * dy + 9.4, 'The last ten bases choose the box. There are 1,048,576 boxes, one for each word of ten bases.', { size: 13.5, fill: 'ink-soft' });
  return figure({ id: 'boxes', w: xb + 122, h: 118 + n * dy + 18, title: 'From a genome to the numbers that the trees read', body: b });
}
