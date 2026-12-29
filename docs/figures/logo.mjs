/* The logo of pathotypr as a piece of an SVG: the drawing of logo/pathotypr.svg, with the black that follows the theme. */
import { readFileSync } from 'node:fs';
const source = readFileSync(new URL('../../logo/pathotypr.svg', import.meta.url), 'utf8');
const paths = [...source.matchAll(/<path\b([^>]*)\/>/g)].map(m => {
  const d = m[1].match(/\sd="([^"]+)"/)[1], fill = m[1].match(/fill:(#[0-9a-f]+)/)?.[1] || '#000000';
  return { d, red: fill !== '#000000' };
});
const draw = list => list.map(p => `<path d="${p.d}" fill="var(--${p.red ? 'logo-red' : 'ink'})"/>`).join('');
/* the box of the logo, in the units of the file */
export const LOGO = { box: [16, 12, 480.5, 178], svg: draw(paths) };
