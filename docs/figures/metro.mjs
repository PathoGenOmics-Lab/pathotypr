/* The five commands as the lines of a metro map. A station where two lines stop is a step the two commands share. */
import { text, rect, path, track, chip, figure, c, car, CAR } from './kit.mjs';
import { LINES, STATIONS } from './stations.mjs';
import { sketch } from './sketch.mjs';

const [T, P, C, S, M] = Object.keys(LINES);
const ENDS = [
  { x: 84, y: 176, on: [T], name: 'Known genomes', small: 'FASTA with the lineage', pic: 'known', zone: 'ml-ink' },
  { x: 850, y: 176, on: [T], name: 'Model', chip: 'model.pathotypr.zst', big: 1, pic: 'jar', zone: 'ml-ink' },
  { x: 1060, y: 272, on: [P], name: 'Lineage and confidence', chip: 'predictions.tsv', big: 1, right: 1, pic: 'table', zone: 'ml-ink' },
  { x: 84, y: 497, tall: 16, on: [P, C], name: 'Your genomes', small: 'FASTA', pic: 'genome', zone: 'ink' },
  { x: 84, y: 680, tall: 16, on: [S, M], name: 'Your reads', small: 'FASTQ', pic: 'reads', zone: 'ink' },
  { x: 1338, y: 513, tall: 16, on: [C, S], name: 'Summary', chip: '_summary.tsv', big: 1, pic: 'table', zone: 'gt-ink' },
  { x: 922, y: 825, on: [M], name: 'Closest genome', chip: 'match.tsv', big: 1, pic: 'first', zone: 'ut-ink' },
];
const ROUTES = {
  train: track([[84, 176], [850, 176]]),
  predict: track([[84, 489], [176, 489], [176, 192], [576, 192], [576, 272], [1060, 272]]),
  classify: track([[84, 505], [1338, 505]]),
  'split-fastq': track([[84, 672], [196, 672], [196, 521], [1338, 521]]),
  match: track([[84, 688], [176, 688], [176, 825], [922, 825]]),
};
const ARROWS = { train: [[232, 176, 0], [575, 176, 0]], predict: [[176, 340, -90], [232, 192, 0], [690, 272, 0]], classify: [[232, 505, 0], [1140, 505, 0]], 'split-fastq': [[196, 596, -90], [232, 521, 0], [1140, 521, 0]], match: [[176, 756, 90], [232, 825, 0], [625, 825, 0]] };
const ZONES = [['ml', 212, 14, 740, 322, 'Machine learning'], ['gt', 212, 348, 1060, 306, 'Genotyping'], ['ut', 212, 666, 640, 232, 'Utilities']];
const zoneOf = s => (s.n < 5 ? 'ml-ink' : s.n < 13 ? 'gt-ink' : 'ut-ink');
const W = 1400, H = 912, K = 0.84;

/* a train has three cars. The page moves it along its line */
const train = (key, x, y) => `<g class="train end" data-lines="${key}" data-train="${key}">${[0, 1, 2].map(i => `<g transform="translate(${x - i * CAR} ${y})">${car(LINES[key].colour, !i)}</g>`).reverse().join('')}</g>`;

const name = (x, y, s, small, anchor = 'middle') => text(x, y, s, { size: 15, weight: 700, anchor }) + (small ? text(x, y + 16.5, small, { size: 12.5, anchor, fill: 'mute' }) : '');
const dots = d => path(d, { stroke: 'ink-soft', sw: 3.2, extra: ' stroke-dasharray="0.1 7.5" stroke-linecap="round"' });

export function metro(logo = '') {
  let b = ZONES.map(([k, x, y, w, h, title]) => rect(x, y, w, h, { r: 16, fill: `${k}-bg` }) + text(x + 18, y + 25, title, { size: 15, weight: 700, fill: `${k}-ink` })).join('');
  const of = (lines, g, at = '') => `<g class="end" data-lines="${lines}"${at ? ` data-at="${at}"` : ''}>${g}</g>`;
  // what the genotyping and the matching also need
  const feeder = (x, y0, y1, title, small) => dots(`M${x} ${y0} V${y1}`) + `<circle cx="${x}" cy="${y0}" r="7" fill="${c('surface')}" stroke="${c('ink')}" stroke-width="3"/>` + text(x + 15, y0 + 1, title, { size: 13.5, weight: 700 }) + text(x + 15, y0 + 17, small, { size: 12.5, fill: 'mute' });
  b += of('classify split-fastq', feeder(300, 590, 540, 'Panel and reference', 'TSV and FASTA')) + of('match', feeder(520, 872, 846, 'Candidate genomes', 'one FASTA')) + of('train predict', dots('M850 196 V254'));
  for (const [key, d] of Object.entries(ROUTES)) b += `<g class="ln" data-line="${key}">${path(d, { stroke: LINES[key].colour, sw: 11, extra: ' class="way" stroke-linejoin="round" stroke-linecap="round"' })}${ARROWS[key].map(([x, y, a]) => `<path transform="translate(${x} ${y}) rotate(${a})" d="M-2.5 -3.4 L1.5 0 L-2.5 3.4" fill="none" stroke="${c('page')}" stroke-width="1.9" stroke-linecap="round" stroke-linejoin="round"/>`).join('')}</g>`;
  for (const [key, x, y] of [[T, 144, 176], [P, 144, 489], [C, 144, 505], [S, 144, 672], [M, 144, 688]]) b += train(key, x, y);
  for (const e of ENDS) {
    const tall = e.tall || 0, r = e.big ? 17 : 12, up = e.y - tall / 2 - (e.big ? 5 : 0);
    let g = tall ? `<rect x="${e.x - r}" y="${e.y - tall / 2 - r}" width="${2 * r}" height="${tall + 2 * r}" rx="${r}" fill="${c('surface')}" stroke="${c('ink')}" stroke-width="${e.big ? 5 : 4.5}"/>` : `<circle cx="${e.x}" cy="${e.y}" r="${r}" fill="${c('surface')}" stroke="${c('ink')}" stroke-width="${e.big ? 5 : 4.5}"/>`;
    if (e.big) g += tall ? `<rect x="${e.x - 6}" y="${e.y - tall / 2 - 6}" width="12" height="${tall + 12}" rx="6" fill="${c('ink')}"/>` : `<circle cx="${e.x}" cy="${e.y}" r="6.5" fill="${c('ink')}"/>`;
    if (e.right) g += name(e.x + 30, e.y - 2, e.name, '', 'start') + chip(e.x + 30, e.y + 17, e.chip) + sketch(e.pic, e.x + 62, e.y - 54, K, { ink: e.zone });
    else g += name(e.x, up - 40, e.name, e.small) + (e.chip ? chip(e.x, up - 25, e.chip, { anchor: 'middle' }) : '') + sketch(e.pic, e.x, up - 89, K, { ink: e.zone });
    b += of(e.on.join(' '), g, e.big ? 'last' : 'first');
  }
  for (const s of STATIONS) {
    const shared = s.on.length > 1, r = 14, reach = shared ? 8 : 0;
    let g = shared ? `<rect x="${s.x - r}" y="${s.y - 8 - r}" width="${2 * r}" height="${16 + 2 * r}" rx="${r}" fill="${c('surface')}" stroke="${c('ink')}" stroke-width="3.6"/>` : `<circle cx="${s.x}" cy="${s.y}" r="${r}" fill="${c('surface')}" stroke="${c('ink')}" stroke-width="3.6"/>`;
    g += text(s.x, s.y + 4.6, s.n, { size: 13, weight: 700, anchor: 'middle' });
    // the picture and the name go together, over the line or under it
    if (s.up) g += name(s.x, 513 - 58 + (s.y - 513) + (shared ? 4 : s.n === 10 ? 12 : 12), s.name, s.small) + sketch(s.pic, s.x, s.y - reach - 98, K, { ink: zoneOf(s) });
    else g += name(s.x, s.y + reach + 35, s.name, s.small) + (s.n === 4 ? sketch(s.pic, s.x - 74, s.y - 43, K, { ink: zoneOf(s) }) : sketch(s.pic, s.x, s.y + reach + 91, K, { ink: zoneOf(s) }));
    b += `<g class="st" data-st="${s.n}" data-lines="${s.on.join(' ')}" tabindex="0">${g}</g>`;
  }
  // the names of the lines
  const lx = 1012, ly = 690;
  b += text(lx, ly, 'Lines', { size: 15, weight: 700 });
  const does = { train: 'Learns from known genomes', predict: 'Lineage, with a trained model', classify: 'Markers in an assembly', 'split-fastq': 'Markers in the reads', match: 'Closest genome to the reads' };
  Object.entries(LINES).forEach(([key, l], i) => { const y = ly + 28 + i * 29; b += `<g class="lg" data-line="${key}">${path(`M${lx + 4} ${y} h62`, { stroke: l.colour, sw: 9, extra: ' stroke-linecap="round"' })}<g transform="translate(${lx + 54} ${y})">${car(l.colour, true)}</g><g transform="translate(${lx + 54 - CAR} ${y})">${car(l.colour, false)}</g>${text(lx + 84, y + 4.5, l.name, { size: 13, font: 'mono', weight: 600 })}${text(lx + 180, y + 4.5, does[key], { size: 13, fill: 'ink-soft' })}</g>`; });
  b += `<rect x="${lx + 23}" y="${ly + 166}" width="24" height="34" rx="12" fill="${c('surface')}" stroke="${c('ink')}" stroke-width="3.2"/>` + text(lx + 84, ly + 180, 'A long station is a step', { size: 13, fill: 'ink-soft' }) + text(lx + 84, ly + 196, 'that two commands share.', { size: 13, fill: 'ink-soft' });
  if (logo) b += `<g transform="translate(1098 14) scale(.6)">${logo}</g>`;
  return figure({ id: 'metro', w: W, h: H, title: 'pathotypr as a metro map: five commands, five lines', cls: 'metro', body: b });
}
