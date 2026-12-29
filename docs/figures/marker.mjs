/* The bases around one marker: the reference, the sample, and what pathotypr looks for in it. The page draws it at
   each step of a real case and build.mjs draws the figures with it, so the two cannot differ. What each step adds
   (the sample, the words, the marks and the answer) says how it comes in, for js/motion.js. */
import { text, figure, c, enter } from './kit.mjs';
import { brush, oval, ovalPath, restart, trace } from './ink.mjs';

export const KIND = { present: ['green', 'green-bg'], absent: ['blue', 'blue-bg'], undetermined: ['amber', 'amber-bg'] };
export const NAME = { present: 'Present', absent: 'Absent', undetermined: 'Undetermined' };
export const fill = (d, colour, extra = '') => `<path d="${d}" fill="${c(colour)}"${extra}/>`;
export const shape = pts => trace(pts, { close: true, smooth: false });
export const sides = (pts, w = 1.6) => pts.map((q, i) => brush([q, pts[(i + 1) % pts.length]], { w, a: 0.85, b: 0.85, wob: 0.18, step: 12 })).join('');

/* a tick or a cross in thick ink */
const tick = (x, y, k) => brush([[x - 11.5 * k, y + 0.5 * k], [x - 3.4 * k, y + 9 * k]], { w: 6.4 * k, a: 0.75, b: 1, wob: 0.1 }) + brush([[x - 4.4 * k, y + 9.6 * k], [x + 12.4 * k, y - 9.6 * k]], { w: 6.4 * k, a: 1, b: 0.6, wob: 0.1 });
const cross = (x, y, k) => brush([[x - 9.4 * k, y - 9.4 * k], [x + 9.4 * k, y + 9.4 * k]], { w: 6.4 * k, a: 0.7, b: 0.8, wob: 0.1 }) + brush([[x + 9.4 * k, y - 9.4 * k], [x - 9.4 * k, y + 9.4 * k]], { w: 6.4 * k, a: 0.8, b: 0.6, wob: 0.1 });
/* an answer: the last stop of a line, with its sign inside */
export function stop(kind, x, y, r = 28) {
  const [col, bg] = KIND[kind], k = r / 28, w = 5.2 * k, round = oval([x, y], [r + 0.4, 0], [0, r + 0.4], 0, 2 * Math.PI, 40);
  return fill(ovalPath([x, y], [r, 0], [0, r]), bg, ' class="face"') + fill(ovalPath([x, y], [r, 0], [0, r]) + ovalPath([x + 0.2, y + 0.3], [r - w, 0], [0, w - r]), col) + fill(brush([...round, round[1]], { w: 1.7, a: 1, b: 1, wob: 0.28, vary: 0.24, step: 6 }), 'ink')
    + (kind === 'undetermined' ? text(x, y + 11.8 * k, '?', { size: 33 * k, weight: 800, anchor: 'middle', font: 'round', fill: col }) : fill((kind === 'present' ? tick : cross)(x, y, k), col));
}

export const X = 152, TW = 15.4, at = i => X + i * TW, mid = i => at(i) + TW / 2;
const WIDE = 716, MARK = 15;
export const letters = (list, y, size = 13, colour = 'ink') => `<text x="${list.map(([, i]) => mid(i).toFixed(1)).join(' ')}" y="${y}" font-size="${size}" font-family="${c('mono')}" text-anchor="middle" fill="${c(colour)}">${list.map(([b]) => b).join('')}</text>`;
/* a piece of DNA with a cell for each base. An end is torn when the piece goes on */
export function piece(y, h, { from = 0, to = 31, torn = [true, true], line = 'ink-soft', face = 'surface', top = 'tile' } = {}) {
  const l = at(from) - (torn[0] ? 6 : 0), r = at(to) + (torn[1] ? 6 : 0), end = (x, s, yes) => (yes ? [[x, y], [x + s * 4, y + h * 0.2], [x - s, y + h * 0.44], [x + s * 4.5, y + h * 0.7], [x, y + h]] : [[x, y], [x, y + h]]);
  const a = end(l, -1, torn[0]), b = end(r, 1, torn[1]), up = [[l, y], [l + 4, y - 5], [r + 4, y - 5], [r, y]];
  const open = (p, w) => p.slice(1).map((q, i) => brush([p[i], q], { w, a: 0.9, b: 0.9, wob: 0.1, step: 8 })).join('');
  let cells = ''; for (let i = from + 1; i < to; i++) cells += brush([[at(i), y + 1], [at(i), y + h - 1]], { w: 0.7, a: 1, b: 1, wob: 0, step: 30 });
  return fill(shape(up), top) + fill(shape([...a.slice().reverse(), ...b]), face) + fill(cells, line, ' opacity=".55"') + fill(open(up, 1.1) + open([up[3], up[0]], 1.5) + open([[l, y + h], [r, y + h]], 2) + open(a, 1.3) + open(b, 1.3), line);
}
/* the base that matters, in front of its strip */
function tile(i, y, h, s, { back = 'surface', line = 'ink', ink = 'ink', out = 4.5 } = {}) {
  const l = at(i) - 1.3, r = at(i + s.length) + 1.3, q = [[l, y - out], [r, y - out], [r, y + h + out], [l, y + h + out]];
  return fill(shape(q.map(([a, b]) => [a + 1.5, b + 2.4])), line) + fill(shape(q), back) + fill(sides(q, 1.9), line) + [...s].map((ch, j) => text(mid(i + j), y + h / 2 + 5.7, ch === '-' ? '\u2013' : ch, { size: 16, weight: 700, font: 'mono', anchor: 'middle', fill: ink })).join('');
}
/* the place of something that is not there */
const place = (l, r, y, h, line = 'border') => `<path d="M${l} ${y} H${r} V${y + h} H${l} Z" fill="none" stroke="${c(line)}" stroke-width="1.5" stroke-dasharray="4.5 3.6" stroke-linecap="round"/>`;

/* data: one case of examples.json. show: what is drawn at this step. `narrow` is for a phone: only the 17 bases in the
   middle, and the names above the strips. */
export function panel(data, show = {}) {
  restart(300);
  const reads = data.kind === 'reads', snp = data.ref.length === data.alt.length, f = data.found, lost = data.bases[0] === '.', both = !reads && f.ref > 0 && f.alt > 0;
  const sure = { back: 'green', line: 'green', ink: 'on' }, same = { back: 'blue', line: 'blue', ink: 'on' }, second = { back: 'red', line: 'red', ink: 'on', out: 2 };
  const thin = !!show.narrow, first = thin ? 7 : 0, last = thin ? 24 : 31, R = at(last), H = 25, h = 21, y1 = thin ? 54 : 40, y2 = thin ? 111 : 93, y3 = show.sample ? (thin ? 168 : 148) : thin ? 111 : 96, step = thin ? 48 : 37;
  const label = (y, s, small) => (thin ? text(at(first) + 1, y - 27.5, s, { size: 13, fill: 'ink-soft' }) : text(X - 17, y - (small ? 5.5 : 0), s, { size: 14, anchor: 'end', fill: 'ink-soft' }) + (small ? text(X - 17, y + 8.5, small, { size: 12, anchor: 'end', fill: 'mute' }) : ''));
  const other = lost ? [] : [...data.bases].flatMap((b, i) => (b !== data.window[i] && i !== MARK && b !== '-' ? [i] : []));
  let b = '', signs = ''; const put = (set, way, at, g, o) => (g ? `<g${enter(way, at, { set, ...o })}>${g}</g>` : '');
  // two columns join the rows: the marker, and a second change if there is one
  if (show.words) { const end = y3 + 3 * step + h + 6; b += put('words', 'show', 0, `<rect x="${at(MARK) - 1}" y="${y1}" width="${TW + 2}" height="${end - y1}" fill="${c('floor')}"/>`); if (show.sample) b += put('sample', 'show', 200, other.map(i => `<rect x="${at(i)}" y="${y2}" width="${TW}" height="${end - y2}" fill="${c('red-bg')}"/>`).join('')); }
  // the reference, with a flag on the marker
  const n = data.pos.toLocaleString('en-GB'), px = at(MARK) + (TW * data.ref.length) / 2, w = n.length * 7.6 + 21;
  signs += fill(brush([[px, y1 - 4], [px, 3]], { w: 2.2, a: 1, b: 0.8, wob: 0.15, step: 9 }), 'ink') + fill(`M${px} 3.5 H${px + w} l-7 9.5 l7 9.5 H${px} Z`, 'gt-ink') + text(px + 8, 17.8, n, { size: 13, weight: 700, fill: 'on' }) + label(y1 + 17.5, 'Reference');
  b += piece(y1, H) + letters([...data.window].map((x, i) => [x, i]).filter(([, i]) => i < MARK || i >= MARK + data.ref.length), y1 + 17) + tile(MARK, y1, H, data.ref);
  // the sample
  if (show.sample) {
    signs += put('sample', 'show', 0, label(y2 + 17.5, reads ? 'Its reads' : 'Your genome')); let g = '';
    if (lost) g += place(at(0) - 6, at(31) + 6, y2, H) + text((at(0) + at(31)) / 2, y2 + 17.6, reads ? 'no read here' : 'this region is not in the genome', { size: 14, weight: 650, anchor: 'middle', fill: 'mute' });
    else {
      const own = data.bases.slice(MARK, MARK + data.ref.length), changed = own !== data.ref;
      g += piece(y2, H) + letters([...data.bases].map((x, i) => [x, i]).filter(([, i]) => (i < MARK || i >= MARK + data.ref.length) && !other.includes(i)), y2 + 17) + other.map(i => tile(i, y2, H, data.bases[i], second)).join('');
      g += both ? tile(MARK, y2 + 13.6, 17, data.ref, { ...same, out: 1 }) + tile(MARK, y2 - 6.4, 17, data.alt, { ...sure, out: 1 }) : tile(MARK, y2, H, own, changed ? sure : same);
      if (both) signs += put('sample', 'show', 200, text(R + 14, y2 + 17, 'two copies', { size: 13, fill: 'mute' }));
    }
    b += put('sample', 'come', 0, g, { far: -36 });
  }
  // the two k-mers and the two anchors. A deletion moves the k-mers one base, so their first cell is found, not assumed
  let skip = 0; while (!data.window.endsWith(data.words.ref.slice(0, 31 - skip))) skip++;
  const after = MARK + data.ref.length, said = { ref: data.ref, alt: data.alt.padEnd(data.ref.length, '-') };
  if (show.words) [['alt', `k-mer with ${data.alt}`], ['ref', `k-mer with ${data.ref}`], ['left', 'left anchor'], ['right', 'right anchor']].forEach(([key, name], i) => {
    const y = y3 + i * step, side = key === 'left' || key === 'right', from = key === 'right' ? after : side ? 0 : skip, to = key === 'left' ? MARK : 31, off = side && !snp, count = f[key];
    const missed = show.marks && !off && !count, look = missed ? { line: 'border', face: 'surface', top: 'floor' } : { line: 'gt-ink', face: 'gt-bg', top: 'surface' };
    const allele = side ? '' : said[key], cells = Array.from({ length: to - from }, (_, j) => from + j), base = p => (!side && p >= MARK && p < after ? allele[p - MARK] : data.window[p]), wrong = missed && !lost ? cells.filter(p => base(p) !== data.bases[p]) : [];
    let t = put('words', 'show', i * 130 + 160, label(y + 15.5, name, side ? '30 bases' : '31 bases')), g = piece(y, h, { from, to, torn: [key === 'left', key === 'right' || skip > 0], ...look });
    g += letters(cells.filter(p => (side || p < MARK || p >= after) && !wrong.includes(p)).map(p => [base(p), p]), y + 15, 12.5, missed ? 'mute' : 'gt-ink');
    if (side) {
      // the base that the anchor reads, beside it
      const reading = show.marks && !off && (reads ? count > 0 : count === 1), next = f[`${key}_read`] ? data.alt : data.ref;
      g += reading ? put('marks', 'pop', i * 110 + 60, tile(MARK, y, h, next, { ...(next === data.alt ? sure : same), out: 1.5 }), { x: mid(MARK), y: y + h / 2 }) : off ? '' : place(at(MARK) + 1.6, at(MARK + 1) - 1.6, y + 0.5, h - 1, look.line) + (show.marks ? '' : text(mid(MARK), y + 15.6, '?', { size: 13, weight: 700, anchor: 'middle', fill: 'gt-ink' }));
    } else g += tile(MARK, y, h, allele, missed && wrong.some(p => p >= MARK && p < after) ? { line: 'red', ink: 'red', out: 3 } : missed ? { line: 'border', ink: 'mute', out: 3 } : { line: 'gt-ink', out: 3 });
    // where the sample is different, the word breaks
    for (const p of wrong) if (side || p < MARK || p >= after) {
      const l = at(p) - 0.6, r = at(p + 1) + 0.6, zig = x => [[x, y - 8], [x - 2.6, y + 4], [x + 2.6, y + 12], [x - 1, y + h + 4]];
      g += put('marks', 'shake', i * 110, fill(shape([...zig(l), ...zig(r).reverse()]), 'red-bg') + fill([l, r].map(x => brush(zig(x), { w: 1.8, a: 0.8, b: 0.8, wob: 0, step: 4 })).join(''), 'red') + text(mid(p), y + 15.4, base(p), { size: 14, weight: 700, font: 'mono', anchor: 'middle', fill: 'red' }));
    }
    const rx = R + 22; let m = '';
    if (off) t += text(rx - 8, y + 15.4, 'not used', { size: 13, fill: 'mute' });
    else if (show.marks && !reads) m += fill((count ? tick : cross)(rx, y + h / 2, 0.62), count ? 'green' : 'red') + (count > 1 ? text(rx + 14, y + 15.4, 'twice', { size: 13.5, weight: 650 }) : '');
    else if (show.marks) {
      m += count ? '' : fill(cross(rx - 1, y + h / 2, 0.55), 'red'); let bricks = '';
      for (let k = 0; k < count; k++) bricks += `M${(R + 14 + (k % 6) * 6.6).toFixed(1)} ${(y + (h - Math.ceil(count / 6) * 4.5) / 2 + 0.7 + Math.floor(k / 6) * 4.5).toFixed(1)}h5.2v3h-5.2z`;
      m += (bricks ? fill(bricks, 'gt-ink') : '') + text(count ? R + 60 : rx + 13, y + 15.6, count, { size: 14.5, weight: 700 });
    }
    t += put('marks', 'pop', i * 110 + 60, m, { x: rx, y: y + h / 2 });
    b += put('words', 'down', i * 130, off ? `<g opacity="0.42">${g}</g>` : g, { far: y1 - y }); signs += off ? `<g opacity="0.42">${t}</g>` : t;
  });
  if (show.words && show.marks && reads) signs += put('marks', 'show', 0, text(R + 14, y3 - 12, 'reads', { size: 13, fill: 'mute' }));
  let end = show.words ? y3 + 3 * step + h + 8 : show.sample ? y2 + H + 8 : y1 + H + 8;
  if (show.answer) {
    const [kind, why] = data.answer, [ink, bg] = KIND[kind], y = y3 + 4 * step - (thin ? 12 : 1), l = thin ? at(first) - 4 : X - 6, r = thin ? R + 78 : R + 6, q = [[l + 30, y], [r, y], [r, y + 46], [l + 30, y + 46]], tells = kind === 'absent' ? 'it has no row in the tables' : kind === 'present' ? 'evidence' : 'reason', from = l + 68 + { present: 84, absent: 78, undetermined: 141 }[kind];
    const x = thin ? l + 68 : from, low = thin ? 38 : 29; // on a phone the reason goes below the answer
    signs += put('answer', 'come', 0, fill(shape(q), bg) + fill(sides(q, 1.7), 'ink') + text(l + 68, y + (thin ? 20 : 30), NAME[kind], { size: thin ? 17 : 19, weight: 700, fill: ink }) + text(x, y + low, tells, { size: 14, fill: 'ink-soft' }) + (why ? text(x + (tells === 'evidence' ? 64 : 50), y + low, why, { size: 14, font: 'mono', weight: 600 }) : ''), { far: -26 }) + put('answer', 'stamp', 230, stop(kind, l + 30, y + 23, 27), { x: l + 30, y: y + 23 });
    end = y + 54;
  }
  // the strips fade at both sides, because they go on
  const id = `case-${show.id || 'x'}`, l = at(first) - 4, r = R + 4, fade = [[0, 0], [0.07, 1], [0.93, 1], [1, 0]].map(([o, v]) => `<stop offset="${o}" stop-color="#fff" stop-opacity="${v}"/>`).join('');
  const defs = thin ? `<linearGradient id="${id}-fade">${fade}</linearGradient><mask id="${id}-mask" maskUnits="userSpaceOnUse" x="${l}" y="0" width="${r - l}" height="600"><rect x="${l}" y="0" width="${r - l}" height="600" fill="url(#${id}-fade)"/></mask>` : '';
  const body = thin ? `<g transform="translate(${(6 - at(first)).toFixed(1)} 0)"><g mask="url(#${id}-mask)">${b}</g>${signs}</g>` : b + signs;
  return figure({ id, w: thin ? R - at(first) + 88 : WIDE, h: show.tall ? (thin ? 404 : 349) : end, title: `The bases of the marker at ${data.pos}`, body, defs });
}
