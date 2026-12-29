#!/usr/bin/env node
/* The pictures of the desktop app in docs/img/app/. The app is a page (frontend/) and an engine in Rust. This script shows
   the real page in a browser, and answers for the engine with the files that pathotypr wrote for the invented genomes.

     python3 docs/tools/make_examples.py target/release/pathotypr /tmp/work     # writes the genomes and their results
     node docs/tools/app_pictures.mjs /tmp/work                                  # shows the app at http://localhost:8010/

   Open each view in a window of 1200 x 800, wait until the title says "ready", and save the picture at double size:
     /?view=load   /?view=run   /?view=table   /?view=lineages   /?view=resistance   /?view=gene        and the same with &theme=dark */
import { createServer } from 'node:http';
import { readFileSync, statSync } from 'node:fs';
import { extname, join, normalize } from 'node:path';
import { fileURLToPath } from 'node:url';

const FRONT = fileURLToPath(new URL('../../frontend/', import.meta.url)), WORK = join(process.argv[2] || '', 'app'), PORT = process.env.PORT || 8010;
const TYPES = { '.html': 'text/html', '.css': 'text/css', '.js': 'text/javascript', '.svg': 'image/svg+xml', '.png': 'image/png', '.webp': 'image/webp' };
if (!statSync(join(WORK, 'results'), { throwIfNoEntry: false })) { console.error('Give the folder that make_examples.py wrote'); process.exit(1); }

/* in the page, before the app starts: the calls that the engine answers */
function engine() {
  const HOME = '/Users/lab/tb/', on = {}, at = p => `/work/${String(p).replace(HOME, '')}`, ask = new URLSearchParams(location.search);
  try { localStorage.clear(); localStorage.setItem('pathotypr-theme', ask.get('theme') || 'light'); } catch { /* private window */ }
  const text = async p => { const r = await fetch(at(p)); if (!r.ok) throw new Error(`no file ${p}`); return r.text(); }, emit = (n, payload) => (on[n] || []).forEach(f => f({ payload }));
  const name = p => p.split('/').pop().replace(/\.\w+$/, ''), wait = ms => new Promise(o => setTimeout(o, ms)), $ = (s, e = document) => e.querySelector(s), $$ = (s, e = document) => [...e.querySelectorAll(s)];
  const calls = {
    get_version: async () => (await fetch('/version')).text(), get_system_usage: () => ({ cpu_percent: 3.1, memory_percent: 0.6, memory_mb: 148, memory_rss_bytes: 155189248 }), read_text_file: a => text(a.path),
    read_fasta_range: async a => { const all = (await text(a.path)).split('>').filter(Boolean).map(r => [r.split(/\s/)[0], r.split('\n').slice(1).join('')]), [n, s] = all.find(r => r[0] === a.recordName) || all[0]; return { path: a.path, record_name: n, start: a.start, end: Math.min(a.end, s.length), total_length: s.length, sequence: s.slice(a.start - 1, a.end) }; },
    run_classify: ({ params: p }) => { const sets = p.marker_files.map((f, i) => ({ name: name(f), path: `${p.output_prefix}_${i + 1}_${name(f)}.tsv` })); emit('progress-complete', {}); return { success: true, message: 'Classification completed successfully!', output_path: sets[0].path, extra: { output_sets: sets } }; },
  };
  let drop;
  window.__TAURI__ = {
    core: { invoke: async (c, a) => { if (!calls[c]) throw new Error(`the script has no ${c}`); return calls[c](a); } },
    dialog: { open: async () => null, save: async () => `${HOME}results/december`, ask: async () => true },
    fs: { stat: async p => ({ size: +(await fetch(at(p), { method: 'HEAD' })).headers.get('content-length') }) },
    window: { getCurrentWindow: () => ({ onDragDropEvent: async f => { drop = f; } }) },
    event: { listen: async (n, f) => { (on[n] ||= []).push(f); return () => {}; } },
  };
  /* what a person does in the window */
  const put = async (target, files) => { const box = $(`.panel.active .dropzone[data-target="${target}"]`); box.scrollIntoView({ block: 'center' }); await wait(60); const b = box.getBoundingClientRect(); await drop({ payload: { type: 'drop', paths: files.map(f => HOME + f), position: { x: b.x + b.width / 2, y: b.y + b.height / 2 } } }); await wait(200); };
  const show = (e, y) => { const s = $('.panel-scroll'); s.scrollTop += e.getBoundingClientRect().top - s.getBoundingClientRect().top - y; };
  const button = (box, t) => $$('button', box).find(b => b.offsetParent && b.textContent.trim().endsWith(t)), title = (box, t) => $$('*', box).filter(e => e.offsetParent && !e.children.length && e.textContent.trim() === t).at(-1);
  const pick = async (box, s, find) => { const e = $(s, box); e.value = [...e.options].find(find).value; e.dispatchEvent(new Event('change', { bubbles: true })); await wait(600); };
  const walk = async view => {
    if (view === 'load') return;
    $('.nav-item[data-panel=classify]').click(); await wait(200);
    await put('classify-markers', ['lineage_markers.tsv', 'dr_markers.tsv']); await put('classify-reference', ['invented_reference.fasta']);
    await put('classify-input', Array.from({ length: 12 }, (_, i) => `genomes/sample_${String(i + 1).padStart(2, '0')}.fasta`)); await put('classify-gff', ['annotation.gff']);
    const o = $('#classify-output'); o.value = `${HOME}results/december`; o.dispatchEvent(new Event('change', { bubbles: true }));
    if (view === 'run') return show($('[data-target="classify-input"]').closest('.card'), 16);
    $('#btn-run').click(); await wait(1500);
    if (view === 'table') { button($('.panel.active'), 'View Results')?.click(); await wait(900); return show($('#classify-results .results-viewer') || $('#classify-results'), 14); }
    const charts = $('#classify-visualization'); button($('.panel.active'), 'Visualize').click(); await wait(1200);
    if (view === 'lineages') return show(charts, 14);
    $$('#classify-results .result-tab')[1].click(); await wait(1200);
    if (view === 'resistance') return show(title(charts, 'Resistance matrix'), 40);
    await pick(charts, '.viz-track-sample-select', x => /sample_06/.test(x.value)); await pick(charts, '.viz-track-gff-field-select', x => x.value === 'gene'); await pick(charts, '.viz-track-mutation-select', x => /geneI/.test(x.textContent));
    const [from, to] = $$('input[type=number]', charts).filter(e => e.offsetParent).slice(-2); from.value = 3925; to.value = 3961; button(charts, 'Apply').click(); await wait(900);
    show(title(charts, 'Genomic Track'), 18);
  };
  addEventListener('load', async () => {
    const still = document.createElement('style'); still.textContent = '[class*=toast], [class*=confetti] { display: none !important; }'; document.head.append(still);
    await document.fonts.ready; await wait(700); await walk(ask.get('view') || 'load'); await wait(900); document.title = 'ready';
  });
}

const { version } = JSON.parse(readFileSync(new URL('../../src-tauri/tauri.conf.json', import.meta.url), 'utf8'));
createServer((q, a) => {
  const path = decodeURIComponent(new URL(q.url, 'http://x').pathname), work = path.startsWith('/work/'), file = normalize(join(work ? WORK : FRONT, work ? path.slice(6) : path === '/' ? 'index.html' : path));
  if (path === '/version') return a.end(version);
  if (!file.startsWith(normalize(work ? WORK : FRONT)) || !statSync(file, { throwIfNoEntry: false })?.isFile()) return a.writeHead(404).end();
  let body = readFileSync(file); if (path === '/') body = Buffer.from(body.toString().replace('<script type="module" src="js/main.js">', m => `<script>(${engine})()</script>${m}`));
  a.writeHead(200, { 'Content-Type': `${TYPES[extname(file)] || 'text/plain'}; charset=utf-8`, 'Content-Length': body.length }); a.end(q.method === 'HEAD' ? undefined : body);
}).listen(PORT, '127.0.0.1', () => console.log(`The app is at http://localhost:${PORT}/?view=lineages`));
