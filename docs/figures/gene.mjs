/* How lof reads one gene: the anchors along it, and the two readings that check each other. The numbers come from
   the invented genomes of docs/data/examples.json, so the drawing says what pathotypr said of them. */
import { text, path, figure, c, enter, monoWidth } from './kit.mjs';
import { brush, restart } from './ink.mjs';
import { fill, shape, sides } from './marker.mjs';

const W = 760, LEFT = 120, RIGHT = 690;
const comma = x => Number(x).toLocaleString('en-GB');

/* the number and the title of a part */
const badge = (n, y, title) => `<circle cx="11" cy="${y - 5}" r="11" fill="${c('lof-bg')}" stroke="${c('lof')}" stroke-width="2"/>`
  + text(11, y, String(n), { size: 13.5, weight: 700, anchor: 'middle', fill: 'lof' }) + text(30, y, title, { size: 16.5, weight: 700 });
/* a box with square corners, drawn in ink */
const box = (x, y, w, h, { face = 'surface', line = 'ink', sw = 1.7 } = {}) => {
  const q = [[x, y], [x + w, y], [x + w, y + h], [x, y + h]];
  return fill(shape(q), face) + fill(sides(q, sw), line);
};
/* one base, in its cell */
const cell = (x, y, w, h, base, { face = 'surface', line = 'ink', ink = 'ink' } = {}) =>
  box(x, y, w, h, { face, line, sw: 1.4 }) + text(x + w / 2, y + h / 2 + 5.4, base, { size: 14, weight: 700, font: 'mono', anchor: 'middle', fill: ink });
/* the place of a base that is not there */
const label = (y, s, small) => text(LEFT - 14, y, s, { size: 13.5, anchor: 'end', fill: 'ink-soft' }) + (small ? text(LEFT - 14, y + 16, small, { size: 12.5, anchor: 'end', fill: 'mute' }) : '');
/* the verdict of the table, in its frame, and what it means */
function says(x, y, word, colour, after) {
  const w = monoWidth(word, 13.5) + 22;
  return box(x, y - 13, w, 26, { face: `${colour}-bg`, line: colour, sw: 1.5 })
    + text(x + w / 2, y + 4.8, word, { size: 13.5, weight: 700, font: 'mono', anchor: 'middle', fill: colour })
    + text(x + w + 12, y + 4.8, after, { size: 13.5, fill: 'ink-soft' });
}

export function gene(data) {
  restart(1800);
  const { start, end, step, anchors, inner, bases, lost, codons, stop, stopCodon } = data;
  const size = end - start + 1, px = (RIGHT - LEFT) / size, wide = 21 * px; // one anchor is 21 bases wide, to scale
  const X = p => LEFT + (p - start) * px;
  let b = '', signs = '';

  /* ---- 1. the anchors along the gene ---- */
  signs += badge(1, 15, 'The anchors along the gene');
  const bar = 48, h = 30;
  b += box(LEFT, bar, RIGHT - LEFT, h, { face: 'soft' });
  // the two anchors outside the gene, which hold the coding sequence between them
  for (const side of [0, 1]) {
    const x = side ? RIGHT : LEFT - wide;
    b += box(x, bar + 5, wide, h - 10, { face: 'tile', line: 'border', sw: 1.3 });
    signs += text(x + wide / 2, bar + h + 17, 'flank', { size: 11.5, anchor: 'middle', fill: 'mute' });
  }
  // every anchor inside the gene: one every `step` bases, and one more flush with its end
  const places = inner.map((p, i) => [X(p), i]);
  for (const [x, i] of places) b += `<g${enter('pop', 40 + i * 24)}>${box(x, bar + 5, wide, h - 10, { face: 'lof', line: 'ink', sw: 1.3 })}</g>`;
  // the pair that the close-up shows
  const [p1, p2] = anchors.map(X), mark = [[p1 - 2.4, bar + 1], [p2 + wide + 2.4, bar + 1], [p2 + wide + 2.4, bar + h - 1], [p1 - 2.4, bar + h - 1]];
  signs += fill(sides(mark, 2.4), 'ink') + text((p1 + p2 + wide) / 2, bar - 9, 'this pair', { size: 12.5, weight: 650, anchor: 'middle', fill: 'ink-soft' });
  signs += text(LEFT - wide, bar - 9, `${data.name}, ${comma(size)} bases`, { size: 13.5, weight: 700 });
  signs += text(LEFT - wide, bar + h + 38, `${inner.length} anchors inside this gene, one every ${step} bases. Each one is 21 bases that are in the reference once.`, { size: 13.5, fill: 'ink-soft' })
    + text(LEFT - wide, bar + h + 58, 'The two outside the gene hold the coding sequence between them.', { size: 13.5, fill: 'ink-soft' });

  /* ---- 2. the distance between two anchors ---- */
  signs += badge(2, 178, 'What the distance says');
  const gap = anchors[1] - (anchors[0] + 21), cw = (RIGHT - LEFT - 2 * 150) / gap, aw = 150; // the bases between the two anchors, one cell each
  const left = [...bases].slice(21, 21 + gap), hole = lost - (anchors[0] + 21);
  const rows = [['Reference', `${comma(anchors[1] - anchors[0])} bases apart`, 206, null], [data.genome, `${comma(anchors[1] - anchors[0] - 1)} bases apart`, 264, hole]];
  for (const [name, far, y, missing] of rows) {
    signs += label(y + 18, name, far);
    let g = box(LEFT, y, aw, h, { face: 'lof', line: 'ink', sw: 1.4 }) + text(LEFT + aw / 2, y + h / 2 + 4.6, 'anchor, 21 bases', { size: 12.5, weight: 650, anchor: 'middle', fill: 'on' });
    let x = LEFT + aw;
    left.forEach((base, i) => {
      if (i === missing) return; // the base is not there, and the two sides come together
      g += cell(x, y, cw, h, base, i === hole && missing === null ? { face: 'red-bg', line: 'red', ink: 'red' } : {});
      x += cw;
    });
    g += box(x, y, aw, h, { face: 'lof', line: 'ink', sw: 1.4 }) + text(x + aw / 2, y + h / 2 + 4.6, 'anchor, 21 bases', { size: 12.5, weight: 650, anchor: 'middle', fill: 'on' });
    b += `<g${enter('come', missing === null ? 0 : 160, { far: -30 })}>${g}</g>`;
    // the reference says where the two anchors are; in the genome they are one base closer
    if (missing === null) signs += text(LEFT + aw / 2, y - 8, comma(anchors[0]), { size: 12, font: 'mono', anchor: 'middle', fill: 'mute' })
      + text(x + aw / 2, y - 8, comma(anchors[1]), { size: 12, font: 'mono', anchor: 'middle', fill: 'mute' });
  }
  const join = LEFT + aw + hole * cw;
  signs += fill(shape([[join, 264 + h + 1], [join + 7, 264 + h + 12], [join - 7, 264 + h + 12]]), 'red')
    + text(join, 264 + h + 30, 'one base gone', { size: 12.5, weight: 650, anchor: 'middle', fill: 'red' });
  signs += `<g${enter('show', 420)}>${says(LEFT, 344, 'frameshift', 'red', 'one base less, and one is not a multiple of three')}</g>`;

  /* ---- 3. the protein between the two flanks ---- */
  signs += badge(3, 396, 'What the protein says');
  const pb = 426, ph = 28, pw = (RIGHT - LEFT) / codons;
  signs += label(pb + 18, data.other[0], data.other[1]);
  b += `<g${enter('slide', 60, { far: -(RIGHT - LEFT), time: 700 })}>${box(LEFT, pb, stop * pw, ph, { face: 'lof' })}</g>`;
  b += path(`M${LEFT + stop * pw} ${pb} h${(codons - stop) * pw} v${ph} h${-(codons - stop) * pw} Z`, { stroke: 'border', sw: 1.5, extra: ' stroke-dasharray="5 4" stroke-linecap="round"' });
  signs += text(LEFT + stop * pw + (codons - stop) * pw / 2, pb + ph / 2 + 5, 'never read', { size: 13, anchor: 'middle', fill: 'mute' });
  // the stop codon, at its place
  const sx = LEFT + (stop - 1) * pw;
  signs += `<g${enter('stamp', 500, { x: sx + pw / 2, y: pb + ph / 2 })}>${fill(brush([[sx + pw / 2, pb - 26], [sx + pw / 2, pb + ph + 6]], { w: 2.2, a: 0.9, b: 0.8, wob: 0.12, step: 9 }), 'red')
    + box(sx - 34, pb - 48, 68 + pw, 24, { face: 'red-bg', line: 'red', sw: 1.5 }) + text(sx + pw / 2, pb - 31, `${stopCodon} at ${stop}`, { size: 13, weight: 700, font: 'mono', anchor: 'middle', fill: 'red' })}</g>`;
  for (const n of [1, 50, 100, codons]) signs += text(LEFT + (n - 0.5) * pw, pb + ph + 18, String(n), { size: 11.5, anchor: 'middle', fill: 'mute' });
  signs += `<g${enter('show', 620)}>${says(LEFT, pb + 66, 'premature_stop', 'red', `the protein ends at codon ${stop} of ${codons}`)}</g>`;
  signs += text(LEFT, pb + 100, 'The two readings have to agree. When they do not, the row says conflict and nothing is called.', { size: 13.5, fill: 'ink-soft' });

  return figure({ id: 'lof', w: W, h: pb + 116, title: 'How lof reads one gene: the anchors along it, the distance between two of them, and the protein between its flanks', body: b + signs });
}
