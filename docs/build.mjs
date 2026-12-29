#!/usr/bin/env node
/* Builds the site: node docs/build.mjs [folder]. It needs Node and nothing else.
   pages/ has the text, figures/ draws every figure, data/ has the numbers, css/ and js/ are copied. */
import { cpSync, existsSync, mkdirSync, readFileSync, readdirSync, rmSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { esc, SAFE, SHADES, standalone, THEMES } from './figures/kit.mjs';
import { metro } from './figures/metro.mjs';
import { LINES, STATIONS } from './figures/stations.mjs';
import { flowAssembly, flowReads } from './figures/flow.mjs';
import { panel } from './figures/marker.mjs';
import { trail } from './figures/steps.mjs';
import { gene } from './figures/gene.mjs';
import * as charts from './figures/charts.mjs';
import { bug, hero } from './figures/hero.mjs';
import { article } from './figures/article.mjs';
import { LOGO } from './figures/logo.mjs';
import { inline, markdown } from './markdown.mjs';

const here = dirname(fileURLToPath(import.meta.url)), out = resolve(process.argv[2] || join(here, '..', 'site'));
const read = p => readFileSync(join(here, p), 'utf8'), json = p => JSON.parse(read(p));
const write = (p, s) => { mkdirSync(dirname(join(out, p)), { recursive: true }); writeFileSync(join(out, p), s); };
const URL_BASE = 'https://pathogenomics-lab.github.io/pathotypr/', REPO = 'https://github.com/PathoGenOmics-Lab/pathotypr';

const examples = json('data/examples.json'), panels = json('data/panel.json'), times = json('data/speed.json');
const synthetic = json('../benchmarks/results.json'), against = json('../benchmarks/results_comparison.json'), depth = json('../benchmarks/results_lof_depth.json');

/* ---- figures ---- */
for (const [key, c] of Object.entries(examples.cases)) {
  const end = trail(c).at(-1).answer;
  if (JSON.stringify(end) !== JSON.stringify(c.answer)) throw new Error(`the chart ends at ${end} for the case ${key}, and pathotypr said ${c.answer}`);
}
/* The first page types what pathotypr said of five invented genomes, and it opens with the first one.
   The lineage and the bacteria have the colour of the lineage in mycolorsTB */
const said = examples.first_page.slice(0, 5).map(([sample, path, drug]) => ({ sample, lineage: path.split(';').at(-1), colour: THEMES.light[path.split(';')[0].toLowerCase()], drug: drug.replace('Resistant: ', '').replace('No resistance markers found', 'no markers found') }));
if (said.some(x => !x.colour || !/^([A-Z,]+|no markers found)$/.test(x.drug))) throw new Error(`the paper of the first page has no place for ${JSON.stringify(said)}`);
if (said[0].colour !== THEMES.light.bug) throw new Error('the bacteria of the drawing are not of the lineage that the paper says');
const full = { sample: 1, words: 1, marks: 1, answer: 1 };
const figures = Object.fromEntries([
  metro(LOGO.svg), flowAssembly(), flowReads(), hero(said),
  panel(examples.cases.word, { words: 1, id: 'kmers' }), panel(examples.cases.neighbour, { ...full, id: 'neighbour' }), panel(examples.cases.lost, { ...full, id: 'lost' }),
  charts.mixture(examples.mixture), charts.votes(examples.tables.predictions.rows[2]), charts.scores(examples.match, examples.tables.match.rows[0][3]),
  gene(examples.genes.figure), charts.lofDepth(depth),
  charts.speed(times), charts.fastlin(against), charts.training(synthetic), charts.lineages(panels), charts.drugs(panels), charts.boxes(examples.cases.word.window),
].map(f => [f.id.replace('case-', ''), f]));

/* ---- the menu ---- */
const MENU = [
  ['Start', [['getting-started', 'Your first run'], ['installation', 'Installation'], ['gui', 'Desktop app']]],
  ['Commands', [['train', 'train', 'train'], ['predict', 'predict', 'predict'], ['classify', 'classify', 'classify'], ['split-fastq', 'split-fastq', 'split'], ['match', 'match', 'match'], ['lof', 'lof', 'lof'], ['interpret', 'interpret', 'interpret']]],
  ['Files', [['input-formats', 'Files you give'], ['marker_format', 'Marker panel'], ['output-files', 'Files you get']]],
  ['More', [['algorithms', 'How it works'], ['benchmarks', 'Speed'], ['faq', 'Questions'], ['citation', 'Cite']]],
];
const ORDER = MENU.flatMap(([, l]) => l), TOP = [['getting-started', 'Start'], ['gui', 'App'], ['classify', 'Commands'], ['output-files', 'Files'], ['algorithms', 'How it works', 1], ['benchmarks', 'Speed', 1], ['faq', 'Questions'], ['citation', 'Cite']];
const SECTION = p => (/^(getting-started|installation)$/.test(p) ? 'getting-started' : /^(train|predict|classify|split-fastq|match|lof|interpret)$/.test(p) ? 'classify' : /^(input-formats|marker_format|output-files)$/.test(p) ? 'output-files' : p);

/* ---- the pieces a page can ask for ---- */
const dataTable = (t, { only, rows } = {}) => {
  const keep = only ? only.map(n => { const i = t.head.indexOf(n); if (i < 0) throw new Error(`no column ${n}`); return i; }) : t.head.map((_, i) => i);
  return `<div class="table data"><table><thead><tr>${keep.map(i => `<th>${esc(t.head[i])}</th>`).join('')}</tr></thead><tbody>${(rows ? t.rows.slice(0, rows) : t.rows).map(r => `<tr>${keep.map(i => `<td>${esc(r[i] || '')}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`;
};
const frame = (id, caption, root, wide = true) => {
  const f = figures[id]; if (!f) throw new Error(`no figure ${id}`);
  const svg = f.svg.replace('class="fig ', `class="fig${wide && f.w > 560 ? ' wide' : ''} `).replace('<svg ', `<svg style="max-width:${Math.round(f.w * 1.12)}px" `);
  return `<figure class="pic" id="figure-${id}"><div class="frame">${svg}</div><figcaption><span>${inline(caption || '')}</span><span class="tools"><button type="button" class="zoom-button">Zoom</button><a href="${root}figures/${id}.svg" download>SVG</a><a href="${root}figures/${id}-dark.svg" download>Dark SVG</a></span></figcaption></figure>`;
};
const AREAS = [['train', 1.8, 28.5, 32.3, 70], ['predict', 34.5, 28.5, 16.2, 70], ['split-fastq', 52.3, 12.5, 15, 86], ['classify', 67.8, 12.5, 15.2, 86], ['match', 84.5, 12.5, 14.4, 86]];
const scheme = root => `<figure class="pic" id="figure-scheme"><div class="frame"><div class="scheme"><img class="only-light" src="${root}assets/scheme.svg" width="1575" height="600" alt="The five commands of pathotypr in three groups. Machine learning: train builds a random forest and predict gives a lineage. Genotyping: split-fastq reads FASTQ and classify reads genomes. Utilities: match finds the closest reference."><img class="only-dark" src="${root}assets/scheme-dark.webp" width="1800" height="686" alt="" loading="lazy">${AREAS.map(([k, x, y, w, h]) => `<a href="${root}${k}/" aria-label="${k}" title="${k}" style="left:${x}%;top:${y}%;width:${w}%;height:${h}%"></a>`).join('')}</div></div><figcaption><span>Click on a command to open its page.</span><span class="tools"><button type="button" class="zoom-button">Zoom</button><a href="${root}assets/scheme.svg" download>SVG</a></span></figcaption></figure>`;

function pieces(root) {
  return what => {
    const [name, ...rest] = what.split('|'), [kind, id, ...more] = name.trim().split(/\s+/), caption = rest.join('|').trim();
    if (kind === 'figure') return frame(id, caption, root);
    if (kind === 'table') { const o = Object.fromEntries(more.map(x => x.split('='))); if (!examples.tables[id]) throw new Error(`no table ${id}`); return dataTable(examples.tables[id], { only: o.only?.split(','), rows: +o.rows || 0 }); }
    if (kind === 'app') return id ? appShot(id, caption, root) : tour(root);
    if (kind === 'downloads') return downloads(root, id !== 'only');
    if (kind === 'scheme') return scheme(root);
    if (kind === 'metro') return metroBox(root);
    if (kind === 'follow') return followBox();
    if (kind === 'maker') return makerBox();
    // what was done to each invented gene, beside the two answers
    if (kind === 'lof-cases') return dataTable({ head: ['What was done to the gene', 'From the assembly', 'From the reads'], rows: examples.genes.cases });
    if (kind === 'mixture-table') return dataTable({ head: ['Reads of L2', 'lineage:count', 'major_lineage', 'mixture', 'mixture_evidence'], rows: examples.mixture.runs.map(r => [`${r.share}%`, ...['lineage:count', 'major_lineage', 'mixture', 'mixture_evidence'].map(k => r.summary[k])]) });
    throw new Error(`no piece ${kind}`);
  };
}
const metroBox = root => `<figure class="pic" id="figure-metro"><div class="card metro-box"><div class="metro-lines"><span>Show a line:</span>${Object.entries(LINES).map(([k, l]) => `<button type="button" data-line="${k}" aria-pressed="false" style="--c:var(--${l.colour})">${k}</button>`).join('')}</div><div class="metro-scroll" tabindex="0" role="region" aria-label="Metro map of the five commands">${figures.metro.svg}</div><div class="stop" aria-live="polite" data-root="${root}"><span class="num">1</span><div><h3>${STATIONS[0].name}</h3><p>${STATIONS[0].say} <a href="${root}${STATIONS[0].to}">Read more</a></p><span class="lines">train, predict</span></div><div class="walk"><button type="button" class="step-button" data-go="-1" disabled>Back</button><button type="button" class="step-button main" data-go="1">Next stop</button></div></div></div><figcaption><span>Click on a station, or on a line to see its way alone.</span><span class="tools"><button type="button" class="zoom-button">Zoom</button><a href="${root}figures/metro.svg" download>SVG</a><a href="${root}figures/metro-dark.svg" download>Dark SVG</a></span></figcaption></figure>`;
const followBox = () => `<div class="card" id="follow"><div class="tabs" role="tablist" aria-label="What you have"><button type="button" role="tab" data-kind="assembly" aria-controls="follow-panel" aria-selected="true">An assembly, classify</button><button type="button" role="tab" data-kind="reads" aria-controls="follow-panel" aria-selected="false" tabindex="-1">Reads, split-fastq</button></div><div id="follow-panel" role="tabpanel" aria-label="A marker, step by step"><div class="follow-top" role="group" aria-label="Examples"></div><div class="follow"><div class="chart" data-kind="assembly">${figures['flow-assembly'].svg}</div><div class="chart" data-kind="reads" hidden>${figures['flow-reads'].svg}</div><div><div class="say" aria-live="polite"></div><div class="bases">${figures.neighbour.svg.replace(/case-neighbour/g, 'case-first')}</div><div class="walk"><button type="button" class="step-button" data-go="-1">Back</button><button type="button" class="step-button main" data-go="1">Next step</button><button type="button" class="step-button" data-go="end">Show the answer</button><span></span></div></div></div></div></div>`;
/* The desktop app. The pictures are made with tools/app_pictures.mjs. A ring shows where to click: left, top, width and height in % */
const TOUR = [
  ['load', 'Load the panels', 'One button downloads the lineage panel, the reference and the model for <i>M. tuberculosis</i>. Another one brings the resistance panel.', [50.6, 37.4, 16.6, 7.7]],
  ['run', 'Drop your files and press Run', 'Genomes or reads, one or many. A genome with several contigs goes in a Sample List. Then choose where to save the results.', [87.2, 91.9, 11.6, 7.4]],
  ['lineages', 'See the lineages', 'How many genomes there are of each one. The complete table is there too, with filters.'],
  ['resistance', 'See the resistance', 'A row for each sample and a column for each drug, with the grades of the WHO catalogue.'],
  ['gene', 'Go to the gene', 'With an annotation file, look at a change in the sequence, in its gene and in the protein.'],
];
const SHOT = { load: 'The first window of the app, with the button Load MTB Data', run: 'Classify with twelve genomes ready, and the button Run', table: 'The table of results, with a search box, quick filters and a filter for each column', lineages: 'The charts of the lineages of twelve genomes', resistance: 'A table with a row for each sample and a column for each drug. The cells are red when the sample is resistant', gene: 'The viewer of one change: the bases of the reference and of the sample, the gene and the amino acids' };
const both = (name, alt, root) => ['light', 'dark'].map(t => `<img class="only-${t}" src="${root}img/app/${name}-${t}.webp" width="1800" height="1200" alt="${t === 'light' ? esc(alt) : ''}" loading="lazy">`).join('');
const windowOf = (inner, extra = '') => `<div class="window"${extra}><p class="bar" aria-hidden="true"><i></i><i></i><i></i><span>Pathotypr</span></p>${inner}</div>`;
const appShot = (name, caption, root) => `<figure class="pic shot">${windowOf(both(name, SHOT[name], root))}<figcaption><span>${inline(caption)}</span><span class="tools"><button type="button" class="zoom-button">Zoom</button></span></figcaption></figure>`;
const tour = root => `<div class="app-tour"><div class="tour" role="tablist" aria-orientation="vertical" aria-label="The app, step by step">${TOUR.map(([k, title, say], i) => `<button type="button" role="tab" id="tour-${k}" aria-controls="screen-${k}" aria-selected="${!i}"${i ? ' tabindex="-1"' : ''}><i>${i + 1}</i><b>${title}</b><span>${say}</span></button>`).join('')}</div><figure class="pic shot">${windowOf(TOUR.map(([k, , , ring], i) => `<div class="screen" id="screen-${k}" role="tabpanel" aria-labelledby="tour-${k}"${i ? ' hidden' : ''}>${both(k, SHOT[k], root)}${ring ? `<span class="ring" style="left:${ring[0]}%;top:${ring[1]}%;width:${ring[2]}%;height:${ring[3]}%"></span>` : ''}</div>`).join(''))}<figcaption><span>These genomes are invented.</span><span class="tools"><button type="button" class="zoom-button">Zoom</button></span></figcaption></figure></div>`;
/* the files of the last release. js/live.js writes the address and the size of each one */
const FILES = [['mac', 'Mac, Apple chip', 'dmg', '_aarch64.dmg'], ['mac', 'Mac, Intel chip', 'dmg', '_x64.dmg'], ['windows', 'Windows 10 or 11', 'exe', '_x64-setup.exe'], ['linux', 'Debian or Ubuntu', 'deb', '_amd64.deb'], ['linux', 'Fedora or Red Hat', 'rpm', '.x86_64.rpm'], ['linux', 'Other Linux', 'AppImage', '_amd64.AppImage']];
const downloads = (root, more) => `<div class="downloads">${FILES.map(([on, name, kind, end]) => `<a href="${REPO}/releases/latest" rel="noopener" data-file="${end}" data-on="${on}" data-kind="${kind}">${ICON.down}<span><b>${name}</b><small>${kind}</small></span></a>`).join('')}</div>${more ? `<p class="small"><span data-version="Version #. "></span>The first time you open it, your computer asks if you trust it. <a href="${root}installation/#first-launch">What to do then</a></p>` : ''}`;
/* how to cite: the article, and the formats of the page citation */
const cite = () => `<div class="cite"><a class="article-link" href="https://doi.org/10.3201/eid3211.261074" rel="noopener" aria-label="Read the paper in Emerging Infectious Diseases">${article()}</a><div>${markdown(read('pages/citation.md').match(/:::switch[\s\S]*?\n:::\n/)[0], {})}<p class="cite-more"><a class="main-button" href="https://doi.org/10.3201/eid3211.261074" rel="noopener">Read the paper</a> <a href="citation/#methods">A sentence for your methods</a></p><p>Did you use our panels or our model? They have <a href="citation/#data">a DOI of their own</a>. Please cite them too.</p></div></div>`;
/* who makes it, and the numbers that the browser reads when the page opens (js/live.js) */
const COUNTERS = [['stars', `${REPO}/stargazers`, 'stars on GitHub', '# stars on GitHub'], ['app', `${REPO}/releases`, 'downloads of the app', '# downloads of the desktop app, all the versions'], ['conda', 'https://anaconda.org/bioconda/pathotypr', 'downloads with conda', '# downloads of the conda package'], ['panels', 'https://doi.org/10.5281/zenodo.19210043', 'downloads of the panels', '# downloads of the marker panels and the model from Zenodo']];
const strip = () => `<div class="strip"><div class="wrap"><p class="by"><img src="img/logo_pathogenomics.svg" width="92" height="92" alt=""><span>Made by the <b>PathoGenOmics Lab</b><br>I2SysBio, University of Valencia-CSIC<br><a href="#cite">How to cite it</a></span></p>${COUNTERS.map(([k, to, what, say]) => `<a class="counter" href="${to}" rel="noopener" data-live="${k}" data-say="${say}"><span class="wheels" aria-hidden="true"></span><span>${what}</span></a>`).join('')}</div></div>`;
const ways = () => `<div class="ways"><a class="way main" href="#app">${ICON.window}<span><b>Get the desktop app</b><small>Mac, Windows and Linux</small></span></a><a class="way" href="#start">${ICON.terminal}<span><b>Use the command line</b><small>One line with conda</small></span></a></div>`;
/* the typewriter, with two keys of its own: one asks for another genome and the round one stops the machine */
const heroBox = () => `${figures.hero.svg}<div class="machine-keys" hidden><button type="button" class="round-key" id="machine-stop"><svg viewBox="0 0 20 20" aria-hidden="true"><path class="is-on" d="M5.5 4h3v12h-3zM11.5 4h3v12h-3z"/><path class="is-off" d="M6.5 3.6 16 10l-9.5 6.4z"/></svg></button><button type="button" class="big-key" id="machine-next">${bug()}<span>Type another genome</span></button><p class="only-heard" role="status"></p></div>`;
const makerBox = () => `<div class="card maker" id="maker"><div><h3><i>1</i>What do you have?</h3><div data-step="have"></div></div><div><h3><i>2</i>What do you want to know?</h3><div data-step="want"></div></div><div class="out"><h3><i>3</i>Run this</h3><div data-step="out" aria-live="polite"><noscript>Open the page of each command to see how to run it.</noscript></div></div></div>`;

const speedRows = times.real.map(r => `| \`${r.command}\` | ${r.what} | ${charts.seconds(r.seconds)} | ${charts.memory(r.mb)} |`).join('\n');

/* ---- the frame of every page ---- */
const HEAD_SCRIPT = `{const g=k=>{try{return localStorage.getItem(k)}catch{return null}},d=document.documentElement.dataset;d.theme=g("pathotypr-theme")||(matchMedia("(prefers-color-scheme: dark)").matches?"dark":"light");d.colours=g("pathotypr-colours")||"all";d.wait=""}`;
const icon = (body, line = true) => `<svg class="icon" viewBox="0 0 24 24" ${line ? 'fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"' : 'fill="currentColor"'} aria-hidden="true">${body}</svg>`;
const ICON = {
  github: icon('<path d="M12 0C5.37 0 0 5.37 0 12c0 5.31 3.435 9.795 8.205 11.385.6.105.825-.255.825-.57 0-.285-.015-1.23-.015-2.235-3.015.555-3.795-.735-4.035-1.41-.135-.345-.72-1.41-1.23-1.695-.42-.225-1.02-.78-.015-.795.945-.015 1.62.87 1.845 1.23 1.08 1.815 2.805 1.305 3.495.99.105-.78.42-1.305.765-1.605-2.67-.3-5.46-1.335-5.46-5.925 0-1.305.465-2.385 1.23-3.225-.12-.3-.54-1.53.12-3.18 0 0 1.005-.315 3.3 1.23.96-.27 1.98-.405 3-.405s2.04.135 3 .405c2.295-1.56 3.3-1.23 3.3-1.23.66 1.65.24 2.88.12 3.18.765.84 1.23 1.905 1.23 3.225 0 4.605-2.805 5.625-5.475 5.925.435.375.81 1.095.81 2.22 0 1.605-.015 2.895-.015 3.3 0 .315.225.69.825.57A12.02 12.02 0 0 0 24 12c0-6.63-5.37-12-12-12z"/>', false),
  eye: icon('<path d="M2 12s3.6-6.5 10-6.5S22 12 22 12s-3.6 6.5-10 6.5S2 12 2 12z"/><circle cx="12" cy="12" r="3"/>'),
  down: icon('<path d="M12 3.5v11M7 10l5 5 5-5M4 20.5h16"/>'),
  window: icon('<rect x="2.5" y="4" width="19" height="16" rx="2.5"/><path d="M2.5 9h19M6 6.5h.01M9 6.5h.01"/>'), terminal: icon('<rect x="2.5" y="4" width="19" height="16" rx="2.5"/><path d="m7 9.5 3 2.8-3 2.8M12.5 15.5H17"/>'),
};
const logo = `<svg viewBox="${LOGO.box.join(' ')}" width="116" height="43" role="img" aria-label="pathotypr">${LOGO.svg}</svg>`;
const top = (root, path) => `<a class="skip" href="#content">Go to the text</a>
<header class="topbar"><div class="wrap"><a class="brand" href="${root || './'}">${logo}</a><nav aria-label="Main">${TOP.map(([p, t, wide]) => `<a href="${root}${p}/"${wide ? ' class="wide-only"' : ''}${path && SECTION(path) === p ? ' aria-current="true"' : ''}>${t}</a>`).join('')}</nav><a class="theme github" href="${REPO}" rel="noopener" data-live="stars" data-say="The code on GitHub, # stars" aria-label="The code on GitHub">${ICON.github}<span class="number"></span></a><button type="button" class="theme look" id="look" aria-label="Search"><svg viewBox="0 0 16 16" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" aria-hidden="true"><circle cx="6.6" cy="6.6" r="4.8"/><path d="M10.4 10.4 L14.4 14.4"/></svg><span>Search</span> <kbd>/</kbd></button><button type="button" class="theme" id="colours" aria-pressed="false" aria-label="Colour-blind colours" title="Colours for colour-blind readers">${ICON.eye}<span>Colour-blind</span></button><button type="button" class="theme" id="theme">Dark</button></div></header>`;
const foot = root => `<footer class="foot"><div class="wrap"><div><h2>Cite pathotypr</h2><p>Ruiz-Rodriguez P, Coscollá M. Alignment-Free Tool for Assemblies and Reads in Genomic Surveillance of Tuberculosis. <i>Emerg Infect Dis</i>. 2026;32(11):1913-1918. <a href="https://doi.org/10.3201/eid3211.261074" rel="noopener">doi:10.3201/eid3211.261074</a></p></div><div><h2>Links</h2><p><a href="${REPO}" rel="noopener">Code on GitHub</a><br><a href="${REPO}/releases/latest" rel="noopener">Download the desktop app</a><br><a href="https://doi.org/10.5281/zenodo.19210043" rel="noopener">Marker panels and model on Zenodo</a><br><a href="${REPO}/issues" rel="noopener">Report a problem</a></p><p>Free software, AGPL-3.0.</p></div><div><img src="${root}img/logo_pathogenomics.svg" width="96" height="96" alt="PathoGenOmics Lab" loading="lazy"><h2>Who makes it</h2><p>Paula Ruiz-Rodriguez and Mireia Coscollá, PathoGenOmics Lab, I2SysBio (University of Valencia-CSIC).</p></div></div></footer>`;
const page = ({ path, title, description, body, scripts = '', root = path ? '../' : '' }) => {
  const home = path === '', name = home ? 'pathotypr: lineages and resistance of a genome, from assemblies or reads' : `${title} | pathotypr`;
  return `<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>${esc(name)}</title>
<meta name="description" content="${esc(description)}">
<link rel="canonical" href="${URL_BASE}${path ? `${path}/` : ''}">
<meta property="og:title" content="${esc(name)}"><meta property="og:description" content="${esc(description)}"><meta property="og:type" content="website"><meta property="og:url" content="${URL_BASE}${path ? `${path}/` : ''}">
<meta property="og:image" content="${URL_BASE}img/share.png"><meta property="og:image:width" content="1200"><meta property="og:image:height" content="630"><meta property="og:image:alt" content="The logo of pathotypr and a typewriter that writes the lineage and the resistance of a sample"><meta name="twitter:card" content="summary_large_image">
<link rel="icon" href="${root}assets/favicon.png" type="image/png">
<link rel="stylesheet" href="${root}css/site.css">
<script>${HEAD_SCRIPT}</script>
<noscript><style>.switch .panel[hidden], :root .window .screen[hidden] { display: block; } .tour [aria-selected=false] span { display: inline !important; } .strip .wheels, .maker, .copy { display: none; } .app-tour { align-items: start; }</style></noscript>
<script defer src="${root}js/site.js" data-root="${root}"></script>
<script type="module" src="${root}js/live.js"></script>${/class="fig /.test(body) ? `\n<script type="module" src="${root}js/motion.js"></script>` : ''}${scripts}
</head>
<body>
${top(root, path)}
${body}
${foot(root)}
</body>
</html>
`;
};
/* links of a page start at the root of the site: [classify](/classify/#annotation) */
const rooted = (html, root) => html.replace(/(href|src)="\/(?!\/)/g, `$1="${root}`);

/* ---- write ---- */
if (existsSync(out)) rmSync(out, { recursive: true });
mkdirSync(out, { recursive: true });
const palette = (list, where) => `${where}{${Object.entries(list).map(([k, v]) => `--${k}:${v}`).join(';')}}`;
write('css/site.css', `${palette(THEMES.light, ':root')}\n@media screen{${palette(THEMES.dark, ':root[data-theme=dark]')}}\n${palette(SAFE.light, ':root[data-colours=safe]')}\n@media screen{${palette(SAFE.dark, ':root[data-theme=dark][data-colours=safe]')}}\n@supports (color: color-mix(in srgb, red, blue)){${palette(Object.fromEntries(SHADES.map(([k, share, other]) => [k, `color-mix(in srgb, var(--bug) ${share}%, ${other})`])), '.hero-box')}}\n${read('css/site.css')}`);
for (const f of readdirSync(join(here, 'js'))) write(`js/${f}`, read(`js/${f}`));
for (const f of ['kit', 'ink', 'marker', 'steps', 'stations', 'strand']) write(`js/${f}.js`, read(`figures/${f}.mjs`).replace(/from '\.\/(\w+)\.mjs'/g, "from './$1.js'"));
write('js/cases.js', `export default ${JSON.stringify(examples.cases)};\n`);
cpSync(join(here, 'img'), join(out, 'img'), { recursive: true });
for (const f of ['favicon.png', 'logo.png', 'scheme.svg', 'scheme-dark.webp']) cpSync(join(here, 'assets', f), join(out, 'assets', f));
for (const [id, f] of Object.entries(figures)) { write(`figures/${id}.svg`, standalone(f, 'light')); write(`figures/${id}-dark.svg`, standalone(f, 'dark')); }

const index = [];
const plain = html => html.replace(/<(svg|script|button)[\s\S]*?<\/\1>/g, ' ').replace(/<[^>]+>/g, ' ').replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&quot;/g, '"').replace(/&amp;/g, '&').replace(/\s+/g, ' ').trim();
for (const [path, name, colour] of ORDER) {
  const source = read(`pages/${path}.md`).replace('{{speed-rows}}', speedRows), [, front, text] = source.match(/^---\n([\s\S]*?)\n---\n([\s\S]*)$/);
  const meta = Object.fromEntries(front.split('\n').map(l => [l.slice(0, l.indexOf(':')), l.slice(l.indexOf(':') + 1).trim()]));
  const headings = [], html = markdown(text, { piece: pieces('../'), headings });
  const at = ORDER.findIndex(x => x[0] === path), [prev, next] = [ORDER[at - 1], ORDER[at + 1]];
  const side = `<nav class="side" id="side" aria-label="Pages">${MENU.map(([t, l]) => `<h2>${t}</h2>${l.map(([p, n, k]) => `<a href="../${p}/"${p === path ? ' aria-current="page"' : ''}>${k ? `<i style="--c:var(--${k})"></i>` : ''}${n}</a>`).join('')}`).join('')}</nav>`;
  const toc = headings.filter(h => h.level === 2);
  const edit = `<p class="edit">Something is wrong or not clear? <a href="${REPO}/edit/main/docs/pages/${path}.md" rel="noopener">Edit this page</a> or <a href="${REPO}/issues/new?template=documentation.yml" rel="noopener">tell us</a>.</p>`;
  const lines = `<div class="next">${prev ? `<a href="../${prev[0]}/"><small>Before</small>${prev[1]}</a>` : '<span></span>'}${next ? `<a href="../${next[0]}/"><small>Next</small>${next[1]}</a>` : ''}</div>`;
  const body = `<div class="wrap doc"><button type="button" class="step-button menu-button" aria-expanded="false" aria-controls="side">All the pages</button>${side}<main class="text" id="content">${colour ? `<p class="cmd"><i style="--c:var(--${colour})"></i>Command</p>` : ''}<h1>${inline(meta.title)}</h1><p class="lead">${inline(meta.lead)}</p>
${html}
${edit}
${lines}</main><aside class="toc" aria-label="On this page">${toc.length > 1 ? `<h2>On this page</h2>${toc.map(h => `<a href="#${h.id}">${esc(h.title)}</a>`).join('')}` : ''}</aside></div>`;
  const scripts = /data-line=|id="follow"|id="maker"/.test(html) ? `\n<script type="module" src="../js/home.js"></script>` : '';
  write(`${path}/index.html`, rooted(page({ path, title: meta.title.replace(/[`*]/g, ''), description: meta.lead.replace(/[`*]|\]\([^)]*\)|\[/g, ''), body, scripts }), '../'));
  // one entry of the search box for each part of the page
  const chunks = html.split(/(?=<h[23] id=|<details id=)/);
  for (const c of chunks) { const m = c.match(/^<(?:h[23]|details) id="([^"]+)"[^>]*>(?:<summary>)?([\s\S]*?)(?:<a class="anchor"[^>]*>#<\/a><\/h[23]>|<\/summary>)/); index.push({ u: `${path}/${m ? `#${m[1]}` : ''}`, p: name, t: m ? plain(m[2]) : plain(inline(meta.title)), x: (m ? '' : `${plain(inline(meta.lead))} `) + plain(m ? c.slice(m[0].length) : c).slice(0, 1500) }); }
}
const homeHtml = read('pages/index.html').replace(/\{\{(.+?)\}\}/g, (_, x) => ({ hero: heroBox, strip, ways, cite }[x.trim()]?.() ?? pieces('')(x)));
write('index.html', rooted(page({ path: '', title: 'pathotypr', description: 'Free and open-source tool that finds the lineage and the resistance markers of a genome, from an assembly or straight from the reads. No alignment. Validated on the Mycobacterium tuberculosis complex.', body: homeHtml, scripts: '\n<script type="module" src="js/typewriter.js"></script>\n<script type="module" src="js/home.js"></script>' }), ''));
write('js/search-index.js', `window.SEARCH = ${JSON.stringify(index)};\n`);

/* the addresses of the old site still work */
const MOVED = { 'feature-hashing': 'boxes', 'random-forest': 'forest', training: 'forest', prediction: 'votes', 'marker-genotyping': 'reads', 'reference-matching': 'containment', 'assembly-classification': 'marker', README: '' };
for (const [old, now] of Object.entries(MOVED)) write(`algorithms/${old}/index.html`, `<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>This page moved</title><link rel="canonical" href="${URL_BASE}algorithms/"><meta name="robots" content="noindex"><meta http-equiv="refresh" content="0; url=../${now ? `#${now}` : ''}"></head><body><p>This page moved to <a href="../${now ? `#${now}` : ''}">How it works</a>.</p></body></html>\n`);
write('404.html', page({ path: null, root: new URL(URL_BASE).pathname, title: 'Page not found', description: 'Page not found', body: `<main class="wrap" id="content" style="padding-block:3rem"><h1>This page does not exist</h1><p class="lead">The address may be old, or have a typing error. Try the search box or the <a href="${new URL(URL_BASE).pathname}">first page</a>.</p></main>` }));
write('sitemap.xml', `<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">${['', ...ORDER.map(x => `${x[0]}/`)].map(p => `<url><loc>${URL_BASE}${p}</loc></url>`).join('')}</urlset>\n`);
write('.nojekyll', '');
console.log(`${ORDER.length + 1} pages and ${Object.keys(figures).length} figures in ${out}`);
