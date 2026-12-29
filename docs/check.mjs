#!/usr/bin/env node
/* Checks the built site: node docs/check.mjs [folder]. It stops with an error if a link goes nowhere, an option of
   a command is missing or wrong, a number is not the one in data/, the app has no button with that name, the reference
   is not the one of CITATION.cff, or a word that we do not use got in. */
import { existsSync, readdirSync, readFileSync, statSync } from 'node:fs';
import { dirname, join, normalize, relative, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url)), site = resolve(process.argv[2] || join(here, '..', 'site'));
const problems = [], bad = (where, what) => problems.push(`${where}: ${what}`);
const walk = d => readdirSync(d).flatMap(f => { const p = join(d, f); return statSync(p).isDirectory() ? walk(p) : [p]; });
const files = walk(site), pages = files.filter(f => f.endsWith('.html')), html = new Map(pages.map(p => [p, readFileSync(p, 'utf8')]));
const name = p => relative(site, p), json = p => JSON.parse(readFileSync(join(here, p), 'utf8'));
const plain = s => s.replace(/<(script|style)[\s\S]*?<\/\1>/g, ' ').replace(/<[^>]+>/g, '').replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&quot;/g, '"').replace(/&amp;/g, '&');

/* links, pictures and the parts of a page */
const ids = new Map([...html].map(([p, s]) => { const all = [...s.matchAll(/\sid="([^"]+)"/g)].map(m => m[1]), twice = all.filter((x, i) => all.indexOf(x) !== i); if (twice.length) bad(name(p), `the id ${twice[0]} is there twice`); return [p, new Set(all)]; }));
let links = 0;
const follow = (from, base, url) => {
  if (/^(https?:|mailto:|data:)/.test(url)) return;
  links++;
  const [path, hash] = url.split('#'); let to = path ? normalize(join(base, decodeURIComponent(path))) : from;
  if (path && (path.endsWith('/') || path === '.' || path === './' || path === '..' || (existsSync(to) && statSync(to).isDirectory()))) to = join(to, 'index.html');
  if (!existsSync(to)) return bad(name(from), `${url} goes nowhere`);
  if (hash && ids.has(to) && !ids.get(to).has(hash)) bad(name(from), `${url} has no part with that name`);
};
for (const [p, s] of html) { for (const m of s.matchAll(/\s(?:href|src)="([^"]+)"/g)) follow(p, dirname(p), m[1].replace(/&amp;/g, '&').replace(/^\/pathotypr\//, name(p) === '404.html' ? './' : '$&')); for (const m of s.matchAll(/url=([^"]+)"/g)) follow(p, dirname(p), m[1]); }
for (const [p, s] of html) for (const m of s.matchAll(/content="https:\/\/pathogenomics-lab\.github\.io\/pathotypr\/([^"]+\.\w+)"/g)) follow(p, site, m[1]);
const { STATIONS } = await import('./figures/stations.mjs');
for (const s of STATIONS) follow(join(site, 'index.html'), site, s.to);
const search = readFileSync(join(site, 'js/search-index.js'), 'utf8');
for (const m of search.matchAll(/"u":"([^"]+)"/g)) follow(join(site, 'index.html'), site, m[1]);
if (/aria-label|href=|<\/|class=/.test(search)) bad('js/search-index.js', 'has pieces of HTML in the text');

/* the options of each command: all of them, with the value that --help gives */
const help = json('data/help.json').commands;
for (const [cmd, { options }] of Object.entries(help)) {
  const page = html.get(join(site, cmd, 'index.html')), part = page.slice(page.indexOf('id="options"')), rows = [...part.slice(0, part.indexOf('</table>')).matchAll(/<tr><td>([\s\S]*?)<\/td><td>([\s\S]*?)<\/td>/g)].map(m => [plain(m[1]), plain(m[2])]);
  const said = new Map(rows.map(([o, v]) => [o.match(/--([\w-]+)/)[1], [o, v]])), rest = plain(part);
  for (const [o, { short, default: value }] of Object.entries(options)) {
    if (o === 'help') continue;
    const row = said.get(o);
    if (!row) { if (!rest.includes(`--${o}`)) bad(cmd, `--${o} is not explained`); continue; }
    if (short && !row[0].includes(`-${short},`)) bad(cmd, `-${short} is not next to --${o}`);
    if (value && row[1] !== value) bad(cmd, `--${o} is ${value} in the program and ${row[1]} in the page`);
  }
  for (const o of said.keys()) if (!options[o]) bad(cmd, `the program has no --${o}`);
}
/* the commands that a reader can copy */
const blocks = [...html].flatMap(([p, s]) => [...s.matchAll(/<pre[^>]*>(?:<button.*?<\/button>)?<code>([\s\S]*?)<\/code>/g)].map(m => [name(p), plain(m[1])]));
blocks.push(['js/home.js', readFileSync(join(site, 'js/home.js'), 'utf8').replace(/\\\\ ?\\n/g, ' ').replace(/\$\{[^}]+\}/g, 'x')]);
let commands = 0;
for (const [p, text] of blocks) for (const m of text.replace(/\\\n/g, ' ').matchAll(/pathotypr (train|predict|classify|split-fastq|match|lof)([^\n`']*)/g)) {
  commands++;
  const o = help[m[1]].options, short = Object.values(o).map(x => x.short).filter(Boolean);
  for (const f of m[2].matchAll(/\s--([\w-]+)/g)) if (!o[f[1]]) bad(p, `${m[1]} has no --${f[1]}`);
  for (const f of m[2].matchAll(/\s-([a-z])(?=\s)/g)) if (!short.includes(f[1])) bad(p, `${m[1]} has no -${f[1]}`);
}
for (const m of readFileSync(join(site, 'js/home.js'), 'utf8').matchAll(/\s--([a-z][\w-]+)/g)) if (!Object.values(help).some(x => x.options[m[1]])) bad('js/home.js', `no command has --${m[1]}`);

/* every part that moves has its way in js/motion.js */
const motion = readFileSync(join(site, 'js/motion.js'), 'utf8'), ways = list => new Set([...motion.slice(motion.indexOf(`const ${list} = {`)).split('\n};')[0].matchAll(/^  '?([\w-]+)'?: /gm)].map(m => m[1]));
for (const [list, key, extra] of [['PARTS', 'part', []], ['WAYS', 'in', ['draw']]]) {
  const known = ways(list), used = new Set([...html.values()].flatMap(s => [...s.matchAll(new RegExp(`\\sdata-${key}="([^"]+)"`, 'g'))].map(m => m[1])));
  for (const w of used) if (!known.has(w) && !extra.includes(w)) bad('js/motion.js', `${list} has no way for ${w}`);
  for (const w of known) if (!used.has(w)) bad('js/motion.js', `no drawing uses ${w} of ${list}`);
}

/* the names of the windows, boxes and buttons of the desktop app */
const app = plain(['index.html', ...readdirSync(join(here, '../frontend/js')).map(f => `js/${f}`)].map(f => readFileSync(join(here, '../frontend', f), 'utf8')).join('\n')).replace(/\s+/g, ' '), named = s => [...s.matchAll(/<b>([\s\S]*?)<\/b>/g)].map(m => plain(m[1])).filter(x => !x.includes('${'));
const gui = html.get(join(site, 'gui/index.html')), text = gui.slice(gui.indexOf('id="data"'), gui.indexOf('id="build"')).replace(/<div class="note[^"]*"><p><b>[\s\S]*?<\/b>/g, ''), builder = readFileSync(join(site, 'js/home.js'), 'utf8');
for (const [where, names] of [['gui', named(text)], ['js/home.js', [...named(builder.slice(builder.indexOf('const save ='), builder.indexOf('const state ='))), 'Lineage Markers', 'DR Markers', 'Predict', 'Classify', 'Match Ref', 'Split FASTQ', 'Train Model']]]) for (const x of names) if (!app.includes(x)) bad(where, `the app has nothing called ${x}`);

/* the reference is the one of CITATION.cff, in every page and in the four formats that can be copied */
const cff = readFileSync(join(here, '../CITATION.cff'), 'utf8').split('preferred-citation:')[1], field = k => cff.match(new RegExp(`^  ${k}: "?([^"\\n]+)"?$`, 'm'))[1];
const place = `${field('year')};${field('volume')}(${field('issue')}):${field('start')}-${field('end')}`, cited = `${field('title')}. Emerg Infect Dis. ${place}. doi:${field('doi')}`;
const facts = [...['title', 'year', 'volume', 'issue', 'start', 'end', 'doi'].map(field), ...[...cff.matchAll(/family-names: (.+)/g)].map(m => m[1])];
for (const [p, s] of html) {
  const t = plain(s); if (s.includes('class="foot"') && !t.includes(cited)) bad(name(p), `the reference is not the one of CITATION.cff: ${cited}`);
  for (const m of t.matchAll(/\d{4};\d+\(\d+\):[\d-]+/g)) if (m[0] !== place) bad(name(p), `the reference says ${m[0]}, and it is ${place}`);
}
for (const p of ['index.html', 'citation/index.html']) {
  const formats = blocks.filter(([q, t]) => q === name(join(site, p)) && t.includes(field('doi')));
  if (formats.length !== 4) bad(p, `the reference has ${formats.length} formats, not 4`);
  for (const [, t] of formats) for (const x of facts) if (!new RegExp(`(?<!\\w)${x.replace(/[.()/]/g, '\\$&')}(?!\\w)`, 'i').test(t.replace(/\s+/g, ' ').replace("{\\'a}", 'á'))) bad(p, `"${x}" is not in ${t.slice(0, 40)}`);
}

/* words */
for (const f of files.filter(f => /\.(html|js|svg|css)$/.test(f) && !/assets/.test(f))) {
  const s = readFileSync(f, 'utf8');
  if (/[\u2013\u2014]|&[mn]dash;/.test(s)) bad(name(f), 'has a long dash');
  if (/adapt/i.test(s)) bad(name(f), 'says "adapt": write "associated"');
  if (/undefined|NaN|\{\{/.test(f.endsWith('.js') ? '' : s)) bad(name(f), 'has a piece that was not written');
}

/* numbers that are written by hand in the text */
const panel = json('data/panel.json'), speed = json('data/speed.json').real, comma = n => n.toLocaleString('en-US'), all = [...html.values()].map(plain).join(' ');
for (const m of all.matchAll(/([\d,]{5,}) markers/g)) if (![panel.lineage.total, panel.resistance.total].map(comma).includes(m[1])) bad('the pages', `${m[1]} markers is not in data/panel.json`);
for (const m of all.matchAll(/_v(\d+\.\d+\.\d+)\.(?:tsv|pathotypr)/g)) if (m[1] !== panel.version) bad('the pages', `${m[0]} is not the version of data/panel.json`);
for (const m of all.matchAll(/records\/(\d+)\/files(?!\/MTB)/g)) if (+m[1] !== panel.record) bad('the pages', `${m[0]} is not the record of data/panel.json`);
const big = speed.find(r => r.what === '8.5 million reads'), first = plain(html.get(join(site, 'index.html')));
if (!first.includes(`takes ${big.seconds.toFixed(1)} seconds and ${big.mb} MB`)) bad('index.html', 'the time of split-fastq is not the one in data/speed.json');

if (problems.length) { console.error(problems.join('\n')); console.error(`${problems.length} problems`); process.exit(1); }
console.log(`${pages.length} pages, ${links} links and ${commands} commands are right`);
