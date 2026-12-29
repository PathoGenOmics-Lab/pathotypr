// ============================================================================
// Genome ring: the genome the tool actually looked at
// ============================================================================
//
// Gene loss reads a fixed set of genes scattered across the chromosome, and
// reports a verdict per gene and per sample. A doughnut of those verdicts says
// how the calls split; it cannot say where in the genome anything happened, nor
// where inside a gene it broke, which is what tells a frameshift at the start
// of a gene from one in the last codon.
//
// The ring is the genome at scale: the watched genes on the outside, lit where
// this run found something, and one spoke per sample carrying a break. Beside
// it, each break is drawn inside its own gene, which is the part a reader
// actually argues about.
//
// Coordinates come from the gene table the run was given and from the
// `_lof_segments.tsv` the run wrote. Without those files there is no ring, and
// the panel keeps the charts it had.

import { escapeHtml } from './utils.js';
import {
  plotHost, hidePlot, svg, tip, tableView, colIndex, cell, outputPathOf,
} from './plot-core.js';
import { readTextFile } from './tauri.js';

const W = 1180;
const CX = 320;
const CY = 322;
const R = 232;

/** Verdicts the catalogue counts as a loss of function. */
const LOST = new Set(['frameshift', 'premature_stop', 'start_lost', 'no_stop_codon', 'gene_deleted']);

/** A small TSV as objects, keyed by header. */
function tsvRows(text) {
  const lines = String(text || '').trim().split(/\r?\n/).filter(line => line.trim());
  if (lines.length < 2) return [];
  const headers = lines[0].split('\t').map(h => h.trim().toLowerCase());
  return lines.slice(1).map(line => {
    const cols = line.split('\t');
    const row = {};
    headers.forEach((h, i) => { row[h] = (cols[i] || '').trim(); });
    return row;
  });
}

/** What broke, per sample and gene, from the table on screen. */
function readVerdicts(data) {
  const headers = Array.isArray(data?.headers) ? data.headers : [];
  const rows = Array.isArray(data?.rows) ? data.rows : [];
  const iGenome = colIndex(headers, 'genome', 'sample');
  const iGene = colIndex(headers, 'gene');
  const iDrug = colIndex(headers, 'drug');
  const iVerdict = colIndex(headers, 'verdict');
  const iRule = colIndex(headers, 'resistant_by_rule');
  const iNet = colIndex(headers, 'net_change');
  if (iVerdict === -1 || iGene === -1) return null;

  const breaks = [];
  const watched = new Set();
  const samples = new Set();
  for (const row of rows) {
    const gene = cell(row, iGene);
    if (gene) watched.add(gene);
    const sample = cell(row, iGenome) || 'sample';
    samples.add(sample);
    const verdict = cell(row, iVerdict).toLowerCase();
    if (!LOST.has(verdict)) continue;
    breaks.push({
      sample,
      gene,
      drug: cell(row, iDrug),
      verdict,
      net: Number(cell(row, iNet)) || 0,
      rule: cell(row, iRule).toLowerCase() === 'yes',
    });
  }
  return { breaks, watched, samples: [...samples] };
}

/** Gene coordinates from the table the run was given. */
async function readGenes(path) {
  if (!path) return new Map();
  const out = new Map();
  try {
    const text = await readTextFile(path);
    for (const row of tsvRows(text)) {
      const start = Number(row.start);
      const end = Number(row.end);
      if (!row.gene || !Number.isFinite(start) || !Number.isFinite(end) || end <= start) continue;
      out.set(row.gene, { start, end, strand: row.strand || '+', drug: row.drug || '' });
    }
  } catch { /* no gene table to read */ }
  return out;
}

/** Where each break falls, from the segments table the run wrote beside this one. */
async function readSegments(path) {
  const segPath = String(path || '').replace(/_lof\.tsv$/i, '_lof_segments.tsv');
  if (!segPath || segPath === path) return new Map();
  const out = new Map();
  try {
    const text = await readTextFile(segPath);
    for (const row of tsvRows(text)) {
      const from = Number(row.from);
      const to = Number(row.to);
      if (!row.genome || !row.gene || !Number.isFinite(from)) continue;
      const key = `${row.genome}|${row.gene}`;
      if (!out.has(key)) out.set(key, []);
      out.get(key).push({ from, to: Number.isFinite(to) ? to : from, delta: Number(row.delta) || 0 });
    }
  } catch { /* the run wrote no segments table */ }
  return out;
}

function polar(pos, radius, genome) {
  const angle = 2 * Math.PI * (pos / genome) - Math.PI / 2;
  return [CX + radius * Math.cos(angle), CY + radius * Math.sin(angle)];
}

function arc(p0, p1, radius, width, colour, genome, opacity = 1) {
  const [x0, y0] = polar(p0, radius, genome);
  const [x1, y1] = polar(p1, radius, genome);
  const large = (p1 - p0) / genome > 0.5 ? 1 : 0;
  return `<path d="M${x0.toFixed(1)} ${y0.toFixed(1)} A${radius} ${radius} 0 ${large} 1 ${x1.toFixed(1)} ${y1.toFixed(1)}"
            fill="none" stroke="${colour}" stroke-width="${width}" opacity="${opacity}" stroke-linecap="round"/>`;
}

/**
 * Gene loss does not read lineage markers, so a break is coloured by what it
 * means instead: a call the catalogue counts as resistance, or a break in a
 * gene it does not grade.
 */
const BREAK_COLOUR = { rule: 'var(--rp-red)', plain: 'var(--rp-ink2)' };

function draw(model) {
  const { genes, breaks, watched, genome, segments } = model;
  const out = [];

  out.push(`<circle class="rp-track" cx="${CX}" cy="${CY}" r="${R}"/>`);

  const hit = new Map();
  for (const brk of breaks) {
    if (!hit.has(brk.gene)) hit.set(brk.gene, []);
    hit.get(brk.gene).push(brk);
  }

  // the watched genes, lit where this run found a break
  const labels = [];
  for (const gene of watched) {
    const coords = genes.get(gene);
    if (!coords) continue;
    const span = Math.max(coords.end - coords.start, genome * 0.0026);
    const on = hit.has(gene);
    out.push(arc(coords.start, coords.start + span, R, on ? 13 : 8,
      on ? 'var(--rp-ink)' : 'var(--rp-line)', genome, on ? 0.78 : 0.9));
    if (on) labels.push({ pos: coords.start + span / 2, gene });
  }

  // names pushed apart so none sits on another
  const sides = { r: [], l: [] };
  for (const item of labels.sort((a, b) => a.pos - b.pos)) {
    const [x, y] = polar(item.pos, R + 26, genome);
    sides[x >= CX ? 'r' : 'l'].push({ ...item, x, y });
  }
  for (const key of ['r', 'l']) {
    const items = sides[key].sort((a, b) => a.y - b.y);
    for (let i = 1; i < items.length; i += 1) {
      if (items[i].y - items[i - 1].y < 17) items[i].y = items[i - 1].y + 17;
    }
    for (const item of items) {
      const [ax, ay] = polar(item.pos, R + 9, genome);
      const lx = CX + (key === 'r' ? 1 : -1) * (Math.abs(item.x - CX) + 10);
      out.push(`<path class="rp-leader" d="M${ax.toFixed(1)} ${ay.toFixed(1)} L${lx.toFixed(1)} ${item.y.toFixed(1)}"/>`);
      out.push(`<text class="rp-ring-gene" x="${(lx + (key === 'r' ? 6 : -6)).toFixed(1)}" y="${(item.y + 3.5).toFixed(1)}"
                 text-anchor="${key === 'r' ? 'start' : 'end'}">${escapeHtml(item.gene)}</text>`);
    }
  }

  // the scale
  const step = genome > 3e6 ? 1e6 : 5e5;
  for (let pos = 0; pos < genome; pos += step) {
    const [x0, y0] = polar(pos, R - 20, genome);
    const [x1, y1] = polar(pos, R - 9, genome);
    const [tx, ty] = polar(pos, R - 32, genome);
    out.push(`<line class="rp-tick" x1="${x0.toFixed(1)}" y1="${y0.toFixed(1)}" x2="${x1.toFixed(1)}" y2="${y1.toFixed(1)}"/>`);
    out.push(`<text class="rp-mb" x="${tx.toFixed(1)}" y="${(ty + 3).toFixed(1)}" text-anchor="middle">${(pos / 1e6).toFixed(0)} Mb</text>`);
  }

  // one spoke per sample carrying a break, with an arc over the gene
  const R2 = R - 54;
  out.push(`<circle class="rp-subtrack" cx="${CX}" cy="${CY}" r="${R2}"/>`);
  for (const [gene, list] of hit) {
    const coords = genes.get(gene);
    if (!coords) continue;
    list.forEach((brk, j) => {
      const colour = brk.rule ? BREAK_COLOUR.rule : BREAK_COLOUR.plain;
      const radius = R2 - 4 - j * 9;
      const segs = segments.get(`${brk.sample}|${gene}`) || [];
      const at = segs.length ? (segs[0].from + segs[0].to) / 2 : (coords.start + coords.end) / 2;
      const [x0, y0] = polar(at, radius - 7, genome);
      const [x1, y1] = polar(at, radius + 7, genome);
      const facts = [`${brk.sample}: ${gene} ${brk.verdict.replace(/_/g, ' ')}`,
        brk.net ? `${brk.net > 0 ? '+' : ''}${brk.net} bp` : '',
        brk.rule ? `counts as resistance to ${brk.drug}` : `${brk.drug || 'no drug'}, not a graded call`]
        .filter(Boolean);
      out.push(`<g class="rp-sample" tabindex="0" aria-label="${escapeHtml(facts.join('. '))}">${tip(facts.join(' · '))}
        <line x1="${x0.toFixed(1)}" y1="${y0.toFixed(1)}" x2="${x1.toFixed(1)}" y2="${y1.toFixed(1)}"
              stroke="${colour}" stroke-width="4" stroke-linecap="round"/>
        ${arc(coords.start, Math.max(coords.end, coords.start + genome * 0.0036), radius - 11, 4, colour, genome, 0.9)}
      </g>`);
    });
  }

  const resistant = new Set(breaks.filter(b => b.rule).map(b => b.sample));
  out.push(`<text class="rp-hero" x="${CX}" y="${CY + 2}" text-anchor="middle">${resistant.size}</text>`);
  out.push(`<text class="rp-hero-sub" x="${CX}" y="${CY + 24}" text-anchor="middle">of ${model.sampleCount} samples carry a loss</text>`);
  out.push(`<text class="rp-hero-sub" x="${CX}" y="${CY + 40}" text-anchor="middle">the catalogue counts as resistance</text>`);

  // where inside the gene each break fell
  const LX = 672;
  const LY = 80;
  out.push(`<text class="rp-section" x="${LX}" y="${LY - 22}">AND WHERE INSIDE THE GENE IT BROKE</text>`);
  let i = 0;
  const listed = [];
  for (const [gene, list] of [...hit.entries()].sort((a, b) => b[1].length - a[1].length || a[0].localeCompare(b[0]))) {
    const coords = genes.get(gene);
    for (const brk of [...list].sort((a, b) => a.sample.localeCompare(b.sample, undefined, { numeric: true }))) {
      const segs = segments.get(`${brk.sample}|${gene}`) || [];
      if (!coords || !segs.length) continue;
      const y = LY + i * 27;
      const colour = brk.rule ? BREAK_COLOUR.rule : BREAK_COLOUR.plain;
      out.push(`<text class="rp-gene" x="${LX}" y="${y + 4}" font-size="12">${escapeHtml(gene)}</text>`);
      out.push(`<circle cx="${LX + 78}" cy="${y}" r="5" fill="${colour}"/>`);
      out.push(`<text class="rp-name" x="${LX + 90}" y="${y + 4}" text-anchor="start">${escapeHtml(brk.sample)}</text>`);
      const bx = LX + 230;
      const bw = 150;
      out.push(`<rect class="rp-cds" x="${bx}" y="${y - 5}" width="${bw}" height="10" rx="3"/>`);
      for (const seg of segs) {
        const frac = Math.min(Math.max(((seg.from + seg.to) / 2 - coords.start) / (coords.end - coords.start), 0), 1);
        out.push(`<rect x="${(bx + frac * bw - 2.5).toFixed(1)}" y="${y - 10}" width="5" height="20" rx="2"
                   fill="${colour}" stroke="${colour}" stroke-width="1"/>`);
        out.push(`<text class="rp-faint" x="${bx + bw + 12}" y="${y + 4}">${seg.delta > 0 ? '+' : ''}${seg.delta} bp, ${(frac * 100).toFixed(0)}% in</text>`);
        listed.push([gene, brk.sample, `${seg.delta > 0 ? '+' : ''}${seg.delta} bp`,
          `${(frac * 100).toFixed(0)}% into the gene`, brk.rule ? `resistance to ${brk.drug}` : 'not a graded call']);
      }
      i += 1;
    }
  }

  const ly = CY + R + 46;
  out.push(`<circle cx="7" cy="${ly - 4}" r="5" fill="${BREAK_COLOUR.rule}"/>`
    + `<text class="rp-legend-text" x="20" y="${ly}">a loss the catalogue counts as resistance</text>`
    + `<circle cx="297" cy="${ly - 4}" r="5" fill="${BREAK_COLOUR.plain}"/>`
    + `<text class="rp-legend-text" x="310" y="${ly}">a break in a gene it does not grade</text>`);
  out.push(`<text class="rp-legend-text" x="0" y="${ly + 19}">`
    + `<tspan class="rp-legend-strong">Outer band:</tspan> the genes the run reads, lit where it found a break. `
    + `<tspan class="rp-legend-strong">Inner spokes:</tspan> one per sample, over the gene it broke.</text>`);

  const height = Math.max(CY + R + 78, LY + i * 27 + 40);
  return {
    markup: svg(W, height, out.join(''), { label: 'The genome, with the watched genes and the breaks this run found' }),
    listed,
  };
}

/**
 * Draw the ring for a gene loss table.
 * Needs the gene table and the segments file; returns false without them.
 */
export function renderGenomeRing(toolId, data, context) {
  const model = readVerdicts(data);
  if (!model || !model.breaks.length) {
    hidePlot(toolId, 'genome-ring');
    return false;
  }

  const path = outputPathOf(toolId);
  Promise.all([readGenes(context?.genesPath), readSegments(path)]).then(([genes, segments]) => {
    if (outputPathOf(toolId) !== path) return;
    if (!genes.size) {
      hidePlot(toolId, 'genome-ring');
      return;
    }
    // The gene table gives coordinates, not the length of the chromosome, so
    // the ring closes a little past the farthest gene and says no size.
    const far = Math.max(...[...genes.values()].map(g => g.end));
    const genome = Math.ceil(far / 1e5) * 1e5;

    const slot = plotHost(toolId, 'genome-ring', { title: 'The genome the tool actually looked at' });
    if (!slot) return;
    const { markup, listed } = draw({
      genes,
      breaks: model.breaks,
      watched: model.watched,
      genome,
      sampleCount: model.samples.length,
      segments,
    });
    slot.body.innerHTML = markup;
    const sub = slot.host.querySelector('.result-plot-sub');
    sub.innerHTML = `The <strong>${model.watched.size}</strong> genes it watches, spread over the `
      + `chromosome, and the <strong>${model.breaks.length}</strong> `
      + `${model.breaks.length === 1 ? 'break' : 'breaks'} this run found, each at its real position.`;
    sub.classList.remove('hidden');
    slot.foot.innerHTML = tableView('Break by break',
      ['Gene', 'Sample', 'Change', 'Where', 'Call'], listed);
  }).catch(() => hidePlot(toolId, 'genome-ring'));

  return true;
}
