/* The pieces every figure is drawn with. A colour is always the name of a CSS variable, so the figure in the
   page follows the light, dark and colour-blind buttons; standalone() writes the same figure with fixed colours. */

/* The bacteria of the first page wear the colour of their lineage, and these are the shades of one colour: the name,
   how much there is of the colour, and what it is mixed with. The page mixes them again when another genome goes in. */
export const SHADES = [['hero-b1', 14, '#ffffff'], ['hero-b2', 58, '#ffffff'], ['hero-b3', 94, '#ffffff'], ['hero-b4', 66, '#0c0820'], ['hero-b5', 34, '#0c0820']];
const mix = (a, share, b) => `#${[1, 3, 5].map(i => Math.round((parseInt(a.slice(i, i + 2), 16) * share + parseInt(b.slice(i, i + 2), 16) * (100 - share)) / 100).toString(16).padStart(2, '0')).join('')}`;
/* the lineages have the colours of the R package mycolorsTB */
const L3 = '#8a0bd2';

const common = {
  bug: L3, ...Object.fromEntries(SHADES.map(([k, share, other]) => [k, mix(L3, share, other)])), shine: '#ffffff',
  sans: '-apple-system, BlinkMacSystemFont, "Segoe UI", "Helvetica Neue", Helvetica, Arial, sans-serif',
  round: 'ui-rounded, "SF Pro Rounded", "Arial Rounded MT Bold", Nunito, "Helvetica Neue", Arial, sans-serif',
  mono: 'ui-monospace, "SF Mono", Menlo, Consolas, "Liberation Mono", monospace',
};
export const THEMES = {
  light: {
    ...common, page: '#ffffff', surface: '#ffffff', floor: '#eef1f6', soft: '#f6f7f9', tile: '#e6e9ef', line: '#e2e6ec', edge: '#cfd5de', border: '#8f98a7',
    ink: '#1b1f27', 'ink-soft': '#454d5b', mute: '#5f6776', on: '#ffffff', blue: '#305595', 'blue-bg': '#e8eef8', 'blue-line': '#9fb3d4',
    red: '#c01718', 'red-bg': '#fdeeee', new: '#f7c3c3', green: '#3c5824', 'green-bg': '#e9f1e1', 'green-line': '#a3bb8c', amber: '#8a5a00', 'amber-bg': '#fff1cf', 'amber-line': '#d9b458',
    train: '#36499f', predict: '#9e68ae', classify: '#266f30', split: '#69aa77', match: '#d58207', lof: '#d91454', 'lof-bg': '#fdeaf0', 'ml-bg': '#eceff9', 'gt-bg': '#e9f2e7', 'ut-bg': '#fbf0dc', 'ml-ink': '#36499f', 'gt-ink': '#266f30', 'ut-ink': '#8a5a00',
    'logo-red': '#a20d00', 'hero-ink': '#20141a', 'hero-type': '#5d6678', 'hero-r1': '#ea6450', 'hero-r2': '#cd2f1b', 'hero-r3': '#ae1b0b', 'hero-r4': '#891104', 'hero-r5': '#620a02', 'hero-r6': '#420502', 'hero-s1': '#fbfcfe', 'hero-s2': '#d3d9e4', 'hero-s3': '#99a4b8', 'hero-s4': '#5b667c', 'hero-k1': '#6d788f', 'hero-k2': '#363d4d', 'hero-k3': '#181c26', 'hero-p1': '#ffffff', 'hero-p2': '#eef1f6', 'hero-p3': '#d5dbe6', 'hero-p4': '#aab4c5', 'hero-w1': '#ffffff', 'hero-w2': '#dfe4ed', 'hero-keyside': '#7c879d', 'hero-shadow': '#c5ccd8', 'hero-line': '#8d98ab', 'hero-a': '#266f30', 'hero-c': '#305595', 'hero-g': '#1b1f27', 'hero-t': '#c01718', l1: '#ff3091', l2: '#001aff', l3: L3, l4: '#ff0000', l5: '#995200', l6: '#1eb040', l7: '#fbff00', l8: '#ff9d00', l9: '#37ff30', l10: '#8fbda1', a1: '#d1ae00', a2: '#8ef5c8', a3: '#73c2ff', a4: '#ff9cdb',
  },
  dark: {
    ...common, page: '#10141c', surface: '#171d28', floor: '#202837', soft: '#1e2532', tile: '#2f394b', line: '#2b3444', edge: '#414d63', border: '#6d7a92',
    ink: '#eef2f8', 'ink-soft': '#c3cbd9', mute: '#a0abbe', on: '#10141c', blue: '#94b5f0', 'blue-bg': '#22314d', 'blue-line': '#5675ab',
    red: '#ff8f8b', 'red-bg': '#432326', new: '#8a2f33', green: '#a9cf86', 'green-bg': '#283a20', 'green-line': '#678a4b', amber: '#f0c264', 'amber-bg': '#43351a', 'amber-line': '#94742f',
    train: '#5067bf', predict: '#c27fbf', classify: '#2c7536', split: '#6fb07d', match: '#dc8818', lof: '#dd3e66', 'lof-bg': '#3b1d28', 'ml-bg': '#1b2338', 'gt-bg': '#1a2a20', 'ut-bg': '#2d2417', 'ml-ink': '#a9b7f2', 'gt-ink': '#9bd3a4', 'ut-ink': '#f0c264',
    'logo-red': '#e2493c', 'hero-ink': '#090b11', 'hero-type': '#566073', 'hero-r1': '#ea705d', 'hero-r2': '#c93a28', 'hero-r3': '#a82414', 'hero-r4': '#841608', 'hero-r5': '#5b0c03', 'hero-r6': '#390502', 'hero-s1': '#eef2f8', 'hero-s2': '#c3cbd9', 'hero-s3': '#8a96ac', 'hero-s4': '#4e596f', 'hero-k1': '#68748c', 'hero-k2': '#333b4c', 'hero-k3': '#141821', 'hero-p1': '#f1f4f9', 'hero-p2': '#dde3ec', 'hero-p3': '#c0c9d7', 'hero-p4': '#95a1b5', 'hero-w1': '#f4f6fa', 'hero-w2': '#cfd6e2', 'hero-keyside': '#6c788f', 'hero-shadow': '#06080d', 'hero-line': '#2c3547', 'hero-a': '#2f8a3c', 'hero-c': '#3f6fc0', 'hero-g': '#1b1f27', 'hero-t': '#cf2a28', l1: '#ff5ba8', l2: '#5468ff', l3: '#a64be6', l4: '#ff5a50', l5: '#b56a17', l6: '#1eb040', l7: '#e6ea1c', l8: '#f59a0c', l9: '#37e030', l10: '#8fbda1', a1: '#d1ae00', a2: '#7fe0b6', a3: '#6bb6f0', a4: '#f593d0',
  },
};
/* Yes, No and not read for a reader who does not tell red from green. The five lines pass that test already. */
export const SAFE = {
  light: { red: '#b84a00', 'red-bg': '#fdf0e3', new: '#ffcb85', green: '#0a62b0', 'green-bg': '#e3eefa', 'green-line': '#8bb5de', amber: '#101318', 'amber-bg': '#e4e4df', 'amber-line': '#a5a59c' },
  dark: { red: '#f59a48', 'red-bg': '#3a2614', new: '#8a4a10', green: '#6fb3ff', 'green-bg': '#17304d', 'green-line': '#3f74ad', amber: '#ffffe6', 'amber-bg': '#45453d', 'amber-line': '#8d8d7e' },
};

export const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
export const c = name => `var(--${name})`;
const n = x => +Number(x).toFixed(2);

export function text(x, y, s, { size = 14, weight = 400, anchor = 'start', fill = 'ink', font = 'sans', extra = '' } = {}) {
  return `<text x="${n(x)}" y="${n(y)}" font-size="${size}"${weight !== 400 ? ` font-weight="${weight}"` : ''}${anchor !== 'start' ? ` text-anchor="${anchor}"` : ''} fill="${c(fill)}"${font !== 'sans' ? ` font-family="${c(font)}"` : ''}${extra}>${esc(s)}</text>`;
}
export const rect = (x, y, w, h, { r = 8, fill = 'surface', stroke = '', sw = 1.5, extra = '' } = {}) => `<rect x="${n(x)}" y="${n(y)}" width="${n(w)}" height="${n(h)}" rx="${r}" fill="${fill === 'none' ? 'none' : c(fill)}"${stroke ? ` stroke="${c(stroke)}" stroke-width="${sw}"` : ''}${extra}/>`;
export const path = (d, { stroke = 'ink', sw = 2, fill = 'none', extra = '' } = {}) => `<path d="${d}" fill="${fill === 'none' ? 'none' : c(fill)}"${stroke ? ` stroke="${c(stroke)}" stroke-width="${sw}"` : ''}${extra}/>`;

/* a line that turns with round corners, through the points given */
export function track(points, radius = 26) {
  let d = `M${points[0]}`;
  for (let i = 1; i < points.length - 1; i++) {
    const [a, b, e] = [points[i - 1], points[i], points[i + 1]];
    const toward = (p, q) => { const l = Math.hypot(q[0] - p[0], q[1] - p[1]), t = Math.min(radius, l / 2) / l; return [n(p[0] + (q[0] - p[0]) * t), n(p[1] + (q[1] - p[1]) * t)]; };
    d += ` L${toward(b, a)} Q${b} ${toward(b, e)}`;
  }
  return `${d} L${points.at(-1)}`;
}
export const monoWidth = (s, size = 12) => String(s).length * size * 0.602;

/* one car of a train, seen from above. The first one has a window at the front */
export const CAR = 18.5;
export const car = (colour, first) => `<rect x="-8.6" y="-7.4" width="17.2" height="14.8" rx="${first ? 5.4 : 3.6}" fill="${c(colour)}" stroke="${c('ink')}" stroke-width="1.7"/><rect x="-5.6" y="-4.6" width="${first ? 6.4 : 11.2}" height="9.2" rx="2" fill="${c('surface')}" opacity=".32"/><path d="M-3.4 -2.2 h${first ? 3 : 6.8} M-3.4 2.2 h${first ? 3 : 6.8}" stroke="${c('surface')}" stroke-width="1.3" stroke-linecap="round"/>${first ? `<path d="M3.4 -4.6 Q6.6 0 3.4 4.6 L1.7 3.6 Q3.6 0 1.7 -3.6 Z" fill="${c('surface')}"/>` : ''}`;
/* how a mark comes into its place when its figure gets to the screen (js/motion.js): the way, when it starts, how far
   it is then, how long it takes, the point it grows from, and the step of the marker it belongs to */
export const enter = (way, at, { far = 0, time = 0, x, y = 0, set = '' } = {}) => ` data-in="${way}" data-at="${Math.round(at)}"${far ? ` data-far="${n(far)}"` : ''}${time ? ` data-time="${Math.round(time)}"` : ''}${set ? ` data-set="${set}"` : ''}${x === undefined ? '' : ` style="transform-origin:${n(x)}px ${n(y)}px"`}`;

/* a small label with a frame, as the names of files */
export function chip(x, y, s, { size = 12, fill = 'surface', stroke = 'edge', ink = 'ink-soft', anchor = 'start', h = 21 } = {}) {
  const w = monoWidth(s, size) + 14, left = anchor === 'middle' ? x - w / 2 : anchor === 'end' ? x - w : x;
  return rect(left, y - h / 2, w, h, { r: 5, fill, stroke, sw: 1.2 }) + text(left + w / 2, y + size * 0.36, s, { size, font: 'mono', fill: ink, anchor: 'middle' });
}

export function figure({ id, w, h, title, desc = '', body, cls = '', defs = '' }) {
  return { id, w, h, title, desc, svg: `<svg xmlns="http://www.w3.org/2000/svg" class="fig ${cls}" viewBox="0 0 ${w} ${h}" role="img" aria-labelledby="${id}-t" font-family="${c('sans')}"><title id="${id}-t">${esc(title)}</title>${defs ? `<defs>${defs}</defs>` : ''}${body}</svg>` };
}
/* the figure as a file of its own, with a background and fixed colours */
export function standalone(fig, mode, safe = false) {
  const colours = { ...THEMES[mode], ...(safe ? SAFE[mode] : {}) };
  const margin = 24;
  const missing = new Set();
  const svg = fig.svg
    .replace(/var\(--([\w-]+)\)/g, (_, k) => { if (!(k in colours)) missing.add(k); return String(colours[k]).includes('"') ? esc(colours[k]).replace(/&quot;/g, "'") : colours[k]; })
    .replace(/ (class|style|data-[\w-]+|tabindex)="[^"]*"/g, '')
    .replace(/<a [^>]*>|<\/a>/g, '')
    .replace(/viewBox="[^"]*"/, `width="${fig.w + 2 * margin}" height="${fig.h + 2 * margin}" viewBox="${-margin} ${-margin} ${fig.w + 2 * margin} ${fig.h + 2 * margin}"`)
    .replace(/(<\/title>)/, `$1<rect x="${-margin}" y="${-margin}" width="${fig.w + 2 * margin}" height="${fig.h + 2 * margin}" fill="${colours.page}"/>`);
  if (missing.size) throw new Error(`${fig.id}: colours without a value: ${[...missing]}`);
  return `${svg}\n`;
}
