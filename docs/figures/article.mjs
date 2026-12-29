/* The article about pathotypr, for the part that says how to cite it: its first page over two more, a ribbon with the
   colours of the lab, and one of the bacilli of the first drawing. It is made with the same ink. */
import { c, esc } from './kit.mjs';
import { brush, engrave, random, restart, trace } from './ink.mjs';
import { rod } from './hero.mjs';

const W = 226, H = 296; // the sheet
const fill = (d, colour, extra = '') => `<path d="${d}" fill="${c(colour)}"${extra}/>`, flat = pts => trace(pts, { close: true, smooth: false });
const ink = (list, colour = 'hero-ink') => fill(list.join(''), colour);
const edge = (pts, w = 1.7) => pts.map((p, i) => brush([p, pts[(i + 1) % pts.length]], { w, a: 0.75, b: 0.75, wob: 0.22, step: 12 }));
const word = (x, y, s, size, { weight = 400, font = 'sans', colour = 'hero-ink', end = false } = {}) => `<text x="${x}" y="${y}" font-size="${size}" font-weight="${weight}"${end ? ' text-anchor="end"' : ''} font-family="${c(font)}" fill="${c(colour)}">${esc(s)}</text>`;
/* lines of small print, each one a stroke that is never the same */
const print = (x, y, w, n, gap = 7, last = 0.6) => { const luck = random(n * 17 + Math.round(x)); return Array.from({ length: n }, (_, i) => brush([[x, y + i * gap], [x + w * (i === n - 1 ? last : 0.94 + luck() * 0.06), y + i * gap]], { w: 2.3, a: 0.8, b: 0.8, wob: 0.18, vary: 0.35 })); };

export function article() {
  restart(29);
  const place = { back: [54, 34, 7], middle: [48, 30, 2], front: [42, 26, -3.5] }, turn = ([x, y, angle]) => `transform="translate(${x} ${y}) rotate(${angle} ${W / 2} ${H / 2})"`;
  const sheet = [[0, 0], [W, 0], [W, H], [0, H]], under = (where, colour) => {
    const right = Array.from({ length: 24 }, (_, i) => { const t = 6 + i * 12; return [[W - 15, t, 0.2], [W - 8, t - 1.4, 0.55], [W - 1.5, t - 2.6, 0.75]]; });
    return `<g ${turn(where)}>${fill(flat(sheet), colour)}${ink([engrave(right, { w: 1.1, gain: 1.4, step: 4 })])}${ink(edge(sheet, 1.5))}</g>`;
  };
  // the first page: its corner turns up
  const page = [[0, 0], [W, 0], [W, H - 40], [W - 34, H], [0, H]], curl = [[W, H - 40], [W - 13, H - 35], [W - 27, H - 27], [W - 33, H - 14], [W - 34, H]];
  const body = rod('art', [[26, 203], [66, 186], [112, 193], [158, 176], [200, 177]], 11.5, [[0.22, 0, 2.8], [0.42, -0.1, 3.5], [0.62, 0.08, 3.1], [0.82, 0, 2.6]]);
  const frame = [[18, 152], [W - 18, 152], [W - 18, 224], [18, 224]];
  let front = fill(flat(page), 'hero-p1');
  front += word(18, 25, 'Emerg Infect Dis. 2026;32(11)', 8.6, { colour: 'hero-type' }) + word(W - 18, 25, '1913', 8.6, { colour: 'hero-type', end: true }) + ink([brush([[18, 32], [W - 18, 32]], { w: 1, a: 0.8, b: 0.8, wob: 0.1 })]);
  front += ['Alignment-Free Tool', 'for Assemblies and Reads', 'in Genomic Surveillance', 'of Tuberculosis'].map((s, i) => word(18, 52 + i * 17, s, 14.6, { weight: 800, font: 'round' })).join('');
  front += word(18, 122, 'Ruiz-Rodriguez P, Coscollá M', 9.8, { weight: 600, colour: 'hero-type' }) + ink(print(18, 134, W - 36, 2, 7, 0.72), 'hero-p4');
  front += fill(flat(frame), 'hero-p2') + ink([engrave(Array.from({ length: 11 }, (_, i) => { const y = 157 + i * 6.2; return [[20, y, 0.5], [34, y, 0.24], [50, y, 0], [W - 50, y, 0], [W - 32, y, 0.26], [W - 20, y, 0.55]]; }), { w: 0.9, gain: 1.2, step: 6 })], 'hero-p4') + ink(edge(frame, 1));
  front += fill(trace([[34, 212], [70, 200], [116, 207], [162, 190], [204, 190], [206, 196], [164, 198], [118, 214], [72, 209], [38, 218]], { close: true }), 'hero-p3') + body.body;
  front += ink([...print(18, 235, 90, 8, 7, 0.55), ...print(118, 235, 90, 5, 7, 0.86)], 'hero-p4');
  // the corner
  front += fill(trace([[W, H - 40], ...curl.slice(1, 4), [W - 34, H]], { close: true }), 'hero-p3');
  front += ink([engrave(Array.from({ length: 7 }, (_, i) => { const t = (i + 0.6) / 7; return [[W - 30 + t * 27, H - 9 - t * 30, 0.75], [W - 29 + t * 18, H - 15 - t * 21, 0.35], [W - 28 + t * 12, H - 20 - t * 14, 0]]; }), { w: 1.1, gain: 1.5, step: 3 })]);
  front += ink([...edge(page, 1.9), brush(curl, { w: 1.5, a: 0.7, b: 0.7, step: 4 })]);
  // the ribbon, with its two points at the end
  const band = (x, w, colour) => fill(flat([[x, 0], [x + w, 0], [x + w, 66], [x, 66]]), colour), tip = [[0, 0], [24, 0], [24, 66], [12, 55], [0, 66]];
  const ribbon = `<g class="ribbon"><g transform="translate(58 ${H + 18}) rotate(5)"><clipPath id="ribbon-end"><path d="${flat(tip)}"/></clipPath><g clip-path="url(#ribbon-end)">${band(0, 8, 'pgo-red')}${band(8, 8, 'pgo-blue')}${band(16, 8, 'pgo-green')}</g>${ink([engrave(Array.from({ length: 9 }, (_, i) => [[1 + i * 2.8, 16, 0.95], [1 + i * 2.8, 28, 0.5], [1 + i * 2.8, 38, 0.1]]), { w: 1.2, gain: 1.4, step: 5 })])}${ink(edge(tip, 1.5))}</g></g>`;
  const shadow = `<g transform="translate(11 13)" opacity=".6">${[place.back, place.middle, place.front].map(p => `<path ${turn(p)} d="${flat(sheet)}" fill="${c('hero-shadow')}"/>`).join('')}</g>`;
  return `<svg class="article" viewBox="0 0 330 392" aria-hidden="true"><defs>${body.defs}</defs>${shadow}${under(place.back, 'hero-p3')}${under(place.middle, 'hero-p2')}${ribbon}<g class="front"><g ${turn(place.front)}>${front}</g></g></svg>`;
}
