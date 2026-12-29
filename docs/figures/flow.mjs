/* The two flow charts: how classify and split-fastq decide one marker. They are drawn as the metro map. A question
   is a card with its picture, Yes and No are the lines that leave it, and an answer is the last stop of a line.
   The lines are under the cards, so a train goes from one to the next as in a tunnel (js/home.js). */
import { text, path, track, figure, c } from './kit.mjs';
import { brush, oval, restart, trace } from './ink.mjs';
import { KIND, NAME, stop } from './marker.mjs';
import { sketch } from './sketch.mjs';

const { PI } = Math;
/* the four columns and the five rows */
const [A, B, C, D] = [115, 296, 484, 665], ROW = [46, 182, 298, 414, 530], CW = 214, CH = 78, R = 28;

const corners = (x, y, w, h, r) => [[x + r, y + r, PI], [x + w - r, y + r, 1.5 * PI], [x + w - r, y + h - r, 0], [x + r, y + h - r, 0.5 * PI]].flatMap(([a, b, from]) => oval([a, b], [r, 0], [0, r], from, from + PI / 2, 5));
const ink = (pts, w = 1.9, o = {}) => brush([...pts, pts[0], pts[1]], { w, a: 1, b: 1, wob: 0.28, vary: 0.24, step: 6, ...o });
/* a card: its picture at the left and its words at the right */
function card(cx, cy, w, pic, lines, { h = CH, side = 68, colour = 'gt' } = {}) {
  const x = cx - w / 2, y = cy - h / 2, r = 12, all = corners(x, y, w, h, r), left = [...corners(x, y, w, h, r).slice(0, 6), [x + side, y], [x + side, y + h], ...corners(x, y, w, h, r).slice(18)];
  return `<path class="face" d="${trace(all, { close: true, smooth: false })}" fill="${c('surface')}"/><path d="${trace(left, { close: true, smooth: false })}" fill="${c(`${colour}-bg`)}"/><path d="${ink(all)}${brush([[x + side, y], [x + side, y + h]], { w: 1.2, a: 1, b: 1, wob: 0.2 })}" fill="${c('ink')}"/>`
    + sketch(pic, x + side / 2, cy, 0.62, { ink: `${colour}-ink`, back: `${colour}-bg` }) + lines.map((s, i) => text(x + side + 10, cy + 5.8 + (i - (lines.length - 1) / 2) * 20, s, { size: 16.5, weight: 700 })).join('');
}
const question = (id, num, lines, pic, cx, cy) => `<g data-n="${id}">${card(cx, cy, CW, pic, lines)}<circle cx="${cx - CW / 2 + 3}" cy="${cy - CH / 2 + 3}" r="12" fill="${c('surface')}" stroke="${c('ink')}" stroke-width="3"/>${text(cx - CW / 2 + 3, cy - CH / 2 + 7.6, num, { size: 13, weight: 700, anchor: 'middle' })}</g>`;
function answer(id, kind, code, cx, cy) {
  return `<g data-n="${id}"><g data-part="stop" style="transform-origin:${cx}px ${cy}px">${stop(kind, cx, cy, R)}</g>${text(cx, cy + R + 20, NAME[kind], { size: 15.5, weight: 700, anchor: 'middle', fill: KIND[kind][0] })}${text(cx, cy + R + 35, code, { size: 11.2, font: 'mono', anchor: 'middle', fill: 'ink-soft' })}</g>`;
}
/* a line between two of them. kind: y, n or '' when there is no question; the sign stands at (x, y) and points along the line */
function line(id, points, kind = '', x = 0, y = 0, to = 'down') {
  const colour = kind === 'y' ? 'green' : kind === 'n' ? 'red' : 'border', word = kind === 'y' ? 'Yes' : 'No', w = kind === 'y' ? 39 : 34;
  const board = { down: `M${x - w / 2} ${y - 13} h${w} v15.5 l${-w / 2} 10.5 l${-w / 2} -10.5 Z`, right: `M${x - w / 2 - 2} ${y - 11} h${w - 6} l10 11 l-10 11 h${6 - w} Z`, left: `M${x + w / 2 + 2} ${y - 11} h${6 - w} l-10 11 l10 11 h${w - 6} Z` }[to];
  const shift = { down: [0, 0.6], right: [-3.6, 4.8], left: [3.6, 4.8] }[to];
  return `<g data-e="${id}">${path(track(points, 16), { stroke: colour, sw: 7 })}${kind ? `<path d="${board}" fill="${c(colour)}" stroke="${c('page')}" stroke-width="2.2" stroke-linejoin="round" paint-order="stroke"/>${text(x + shift[0], y + shift[1] + (to === 'down' ? 1.6 : 0), word, { size: 14, weight: 700, anchor: 'middle', fill: 'on' })}` : `<path d="M${x - 3} ${y - 3.4} l3.6 3.4 l-3.6 3.4" fill="none" stroke="${c('page')}" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/>`}</g>`;
}
/* the lines that most questions have */
const down = (id, kind, x, i, end = ROW[i + 1] - CH / 2) => { const from = ROW[i] + CH / 2; return line(id, [[x, from], [x, end]], kind, x, (from + end) / 2 + 0.5); };
const right = (id, kind, x, i, to) => line(id, [[x + CW / 2, ROW[i]], [to - R, ROW[i]]], kind, (x + CW / 2 + to - R) / 2, ROW[i], 'right');
/* the first row is the same in the two charts: the marker, what pathotypr does with it, and the first question */
const first = (lines, pic) => [line('start-box', [[104, ROW[0]], [129, ROW[0]]], '', 116.5, ROW[0]) + line('box-1', [[C - CW / 2 - 25, ROW[0]], [C - CW / 2, ROW[0]]], '', C - CW / 2 - 12.5, ROW[0]),
  `<g data-n="start"><path class="face" d="${trace(corners(4, ROW[0] - CH / 2, 100, CH, 12), { close: true, smooth: false })}" fill="${c('gt-bg')}"/>${sketch('marker', 54, ROW[0] - 7, 0.62, { ink: 'gt-ink', back: 'gt-bg' })}${text(54, ROW[0] + 33, 'A marker', { size: 14.5, weight: 700, anchor: 'middle' })}</g>`
  + `<g data-n="box">${card((129 + C - CW / 2 - 25) / 2, ROW[0], C - CW / 2 - 25 - 129, pic, lines)}</g>`];
/* a bigger drawing in the empty corner */
const scene = (name, x, y, k) => `<g class="scene">${sketch(name, x + 50 * k, y + 38 * k, k, { ink: 'gt-ink', back: 'gt-bg' })}</g>`;
const fork = ROW[0] + CH / 2 + 24;

export function flowAssembly() {
  restart(700);
  const [before, start] = first(['Two k-mers and', 'two anchors'], 'words'), body = before
    + line('1-n', [[C, ROW[0] + CH / 2], [C, ROW[1] - CH / 2]], 'n', C, fork + 8) + line('1-y', [[C - 58, ROW[0] + CH / 2], [C - 58, fork], [A, fork], [A, ROW[1] - CH / 2]], 'y', 270, fork, 'left')
    + right('2-n', 'n', A, 1, B) + down('2-y', 'y', A, 1) + right('3-n', 'n', A, 2, B) + down('3-y', 'y', A, 2, ROW[3] - R + 4)
    + right('4-y', 'y', C, 1, D) + down('4-n', 'n', C, 1) + right('5-y', 'y', C, 2, D) + down('5-n', 'n', C, 2) + right('6-y', 'y', C, 3, D) + down('6-n', 'n', C, 3, ROW[4] - R) + start
    + question(1, 1, ['Does an anchor', 'read it?'], 'anchor', C, ROW[0]) + question(2, 2, ['Do both', 'agree?'], 'agree', A, ROW[1]) + question(3, 3, ['Is it the', 'change?'], 'change', A, ROW[2])
    + question(4, 4, ['Are both', 'k-mers there?'], 'words', C, ROW[1]) + question(5, 5, ['Only with', 'the change?'], 'with', C, ROW[2]) + question(6, 6, ['Only', 'without it?'], 'without', C, ROW[3])
    + answer('disagree', 'undetermined', 'anchors_disagree', B, ROW[1]) + answer('absent-a', 'absent', 'no row', B, ROW[2]) + answer('present-a', 'present', 'kmer or *_anchor', A, ROW[3] + 4)
    + answer('both', 'undetermined', 'ambiguous_both_alleles', D, ROW[1]) + answer('present-k', 'present', 'kmer', D, ROW[2]) + answer('absent-k', 'absent', 'no row', D, ROW[3]) + answer('lost', 'undetermined', 'not_found', C, ROW[4])
    + scene('boat', 181, 414, 0.95);
  return figure({ id: 'flow-assembly', w: 746, h: 604, title: 'How classify reads one marker in an assembly', cls: 'flow', body: `<g transform="translate(5 7)">${body}</g>` });
}
export function flowReads() {
  restart(800);
  const gutter = 358, join = 224, end = ROW[2] - CH / 2;
  const [before, start] = first(['Count the reads', 'of its two k-mers'], 'abacus'), body = before
    + line('1-n', [[C, ROW[0] + CH / 2], [C, ROW[1] - CH / 2]], 'n', C, fork + 8) + line('6-y', [[C - CW / 2, ROW[4]], [gutter, ROW[4]], [gutter, join], [A, join], [A, end]], 'y', 262, join, 'left') + line('1-y', [[C - 58, ROW[0] + CH / 2], [C - 58, fork], [A, fork], [A, end]], 'y', 270, fork, 'left')
    + right('2-n', 'n', A, 2, B) + down('2-y', 'y', A, 2, ROW[3] - R + 4)
    + right('3-y', 'y', C, 1, D) + down('3-n', 'n', C, 1) + right('4-n', 'n', C, 2, D) + down('4-y', 'y', C, 2) + right('5-n', 'n', C, 3, D) + down('5-y', 'y', C, 3) + right('6-n', 'n', C, 4, D) + start
    + question(1, 1, ['10 reads', 'or more?'], 'pile', C, ROW[0]) + question(2, 2, ['95%', 'with it?'], 'level', A, ROW[2])
    + question(3, 3, ['Read by a', 'neighbour?'], 'neighbour', C, ROW[1]) + question(4, 4, ['A unique', 'anchor?'], 'unique', C, ROW[2]) + question(5, 5, ['10 reads on', 'one side?'], 'side', C, ROW[3]) + question(6, 6, ['Do both sides', 'agree?'], 'agree', C, ROW[4])
    + answer('absent-s', 'absent', 'no row', B, ROW[2]) + answer('present', 'present', 'kmer or *_anchor', A, ROW[3] + 4)
    + answer('absent-n', 'absent', 'no row', D, ROW[1]) + answer('repeat', 'undetermined', 'no_unique_anchor', D, ROW[2]) + answer('few', 'undetermined', 'low_depth, not_found', D, ROW[3]) + answer('disagree', 'undetermined', 'anchors_disagree', D, ROW[4])
    + text(A + 22, join - 18, 'now with the reads of the anchor', { size: 13, fill: 'mute' }) + scene('pileup', 8, 508, 0.96);
  return figure({ id: 'flow-reads', w: 746, h: 620, title: 'How split-fastq reads one marker in the reads', cls: 'flow', body: `<g transform="translate(5 7)">${body}</g>` });
}
