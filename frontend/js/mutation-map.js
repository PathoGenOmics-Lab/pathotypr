// ============================================================================
// Mutation map: what the resistance actually is, gene by gene
// ============================================================================
//
// A doughnut of marker calls says how many rows fell in each category. Nobody
// treats a patient with that. What a resistance table is read for is: which
// gene, which change, in which sample, and how confident the catalogue is.
//
// So each gene is drawn as its own small panel: the coding sequence as a bar, a
// stem where the change falls, the mutation named above it and the samples that
// carry it as dots below, in their lineage colour. A change several samples
// share is one stem with several dots, not the same label repeated.
//
// The genes the catalogue files under OTHER (efflux pumps, PPE) are grouped
// apart: they are not a drug call, and counting them as resistance inflates it.

import { escapeHtml } from './utils.js';
import { parseDrPath, GRADE, drugLabel as catalogueDrugLabel } from './dr-insights.js';
import {
  plotHost, hidePlot, lineageColour, darken, svg, tip, tableView,
  colIndex, cell, outputPathOf, siblingPath,
} from './plot-core.js';
import { readTextFile } from './tauri.js';

/** Names the catalogue writes as a pair, which the drug table does not carry. */
const EXTRA_DRUG_NAMES = {
  INH_ETH: 'Isoniazid / ethionamide',
  BDQ_CFZ: 'Bedaquiline / clofazimine',
  AMI_KAN: 'Amikacin / kanamycin',
  AMI_KAN_CAP: 'Amikacin / kanamycin / capreomycin',
  OTHER: 'Other (efflux, PPE)',
};

/** The drug a reader knows, falling back to the pair names above. */
function drugLabel(code) {
  const known = catalogueDrugLabel(code);
  if (known && known !== code) return known;
  return EXTRA_DRUG_NAMES[code] || code;
}

const PANEL_W = 560;
const PANEL_H = 116;
const GAP = 12;
const WIDTH = 1180;

/** Genes in the order a report reads them, the first-line drugs first. */
const GENE_ORDER = [
  'rpoB', 'rpoA', 'rpoC', 'katG', 'inhA', 'fabG1', 'ahpC', 'embB', 'embA', 'embC',
  'pncA', 'rpsA', 'panD', 'rpsL', 'rrs', 'gid', 'gyrA', 'gyrB',
  'rrl', 'rplC', 'Rv0678', 'pepQ', 'atpE', 'ddn', 'fbiA', 'fbiB', 'fbiC', 'fgd1',
  'ethA', 'ethR', 'tlyA', 'eis', 'thyA', 'folC', 'ribD',
];

/**
 * Every graded change in the table, one entry per gene and mutation.
 * Only grades 1 and 2 are drawn: those are the calls the summary acts on.
 */
function readTable(data) {
  const headers = Array.isArray(data?.headers) ? data.headers : [];
  const rows = Array.isArray(data?.rows) ? data.rows : [];
  if (!rows.length) return null;

  const iGenome = colIndex(headers, 'genome', 'sample', 'file');
  const iPath = colIndex(headers, 'lineage', 'lineage_path');
  const iPos = colIndex(headers, 'snpreference', 'snpgenome', 'pos', 'position');
  const iStart = colIndex(headers, 'gene_start');
  const iEnd = colIndex(headers, 'gene_end');
  const iAa = colIndex(headers, 'aa_pos');
  if (iPath === -1) return null;

  const genes = new Map();
  let uncertain = 0;
  let graded = 0;

  for (const row of rows) {
    const call = parseDrPath(cell(row, iPath));
    if (!call) continue;
    graded += 1;
    if (call.verdict !== GRADE.RESISTANT) {
      if (call.verdict === GRADE.UNCERTAIN) uncertain += 1;
      continue;
    }
    const gene = call.gene || call.markerName || 'unnamed';
    if (!genes.has(gene)) {
      genes.set(gene, { gene, drug: call.drug, start: null, end: null, changes: new Map() });
    }
    const entry = genes.get(gene);
    const start = Number(cell(row, iStart));
    const end = Number(cell(row, iEnd));
    if (Number.isFinite(start) && start > 0 && Number.isFinite(end) && end > start) {
      entry.start = entry.start === null ? start : Math.min(entry.start, start);
      entry.end = entry.end === null ? end : Math.max(entry.end, end);
    }

    const mutation = call.mutation || call.markerName || '(change)';
    if (!entry.changes.has(mutation)) {
      entry.changes.set(mutation, {
        mutation,
        grade: call.grade,
        drug: call.drug,
        pos: Number(cell(row, iPos)) || 0,
        aa: Number(cell(row, iAa)) || null,
        samples: [],
      });
    }
    const change = entry.changes.get(mutation);
    const sample = (iGenome === -1 ? '' : cell(row, iGenome)) || 'sample';
    if (!change.samples.some(s => s.name === sample)) {
      change.samples.push({ name: sample, lineage: '' });
    }
    change.samples.sort((a, b) => a.name.localeCompare(b.name, undefined, { numeric: true }));
  }

  if (!genes.size) return { genes: [], graded, uncertain };

  const list = [...genes.values()].map(entry => ({
    ...entry,
    changes: [...entry.changes.values()].sort((a, b) => a.pos - b.pos),
  }));
  list.sort((a, b) => {
    const ra = GENE_ORDER.indexOf(a.gene);
    const rb = GENE_ORDER.indexOf(b.gene);
    return (ra === -1 ? 99 : ra) - (rb === -1 ? 99 : rb) || a.gene.localeCompare(b.gene);
  });
  return { genes: list, graded, uncertain };
}

/** The lineage of each sample, from the lineage set of the same run. */
async function sampleLineages(path, sets) {
  const out = new Map();
  const other = (sets || []).find(set => set.path && set.path !== path);
  if (!other) return out;
  for (const candidate of [siblingPath(other.path, '_summary.tsv'), other.path]) {
    if (!candidate) continue;
    try {
      const text = await readTextFile(candidate);
      const lines = String(text || '').trim().split(/\r?\n/);
      if (lines.length < 2) continue;
      const headers = lines[0].split('\t').map(h => h.trim().toLowerCase());
      const gi = headers.indexOf('genome');
      const mi = headers.indexOf('major_lineage');
      if (gi === -1 || mi === -1) continue;
      for (const line of lines.slice(1)) {
        const cols = line.split('\t');
        const label = String(cols[mi] || '').trim();
        // The resistance summary reuses the column for a sentence.
        if (/resistan|uncertain|found/i.test(label)) return out;
        if (cols[gi]) out.set(String(cols[gi]).trim(), label);
      }
      if (out.size) return out;
    } catch { /* that set cannot be read from here */ }
  }
  return out;
}

function drawGene(entry, x, y, scaled) {
  const out = [];
  const barX = x + 2;
  const barW = PANEL_W - 86;
  const barY = y + 84;
  const length = scaled ? entry.end - entry.start + 1 : 0;

  out.push(`<text class="rp-gene" x="${x + 2}" y="${y + 15}">${escapeHtml(entry.gene)}</text>`);
  out.push(`<text class="rp-gene-drug" x="${x + 12 + 8.2 * entry.gene.length}" y="${y + 15}">${escapeHtml(drugLabel(entry.drug))}</text>`);
  if (scaled) {
    out.push(`<text class="rp-faint" x="${x + PANEL_W - 76}" y="${barY + 4}">${(length / 1000).toFixed(1)} kb</text>`);
  }
  out.push(`<rect class="rp-cds" x="${barX}" y="${barY - 6}" width="${barW}" height="12" rx="3"/>`);

  let last = -1e9;
  for (const change of entry.changes) {
    const frac = scaled
      ? Math.min(Math.max((change.pos - entry.start) / length, 0), 1)
      : (entry.changes.length === 1 ? 0.5 : entry.changes.indexOf(change) / (entry.changes.length - 1) * 0.84 + 0.08);
    const anchor = barX + frac * barW;
    const names = change.samples.map(s => s.name).join(', ');
    const wide = Math.max(7.6 * change.mutation.length, 6.4 * names.length, 20 * change.samples.length) + 14;
    const sx = Math.max(anchor, last + wide / 2 + 6);
    last = sx + wide / 2;

    out.push(`<line class="rp-stem" x1="${anchor.toFixed(1)}" y1="${barY - 7}" x2="${sx.toFixed(1)}" y2="${y + 56}"/>`);
    change.samples.forEach((sample, j) => {
      const colour = lineageColour(sample.lineage);
      const dx = sx + (j - (change.samples.length - 1) / 2) * 19;
      const facts = [`${sample.name}: ${entry.gene} ${change.mutation}`,
        drugLabel(change.drug), `WHO grade ${change.grade}`];
      if (sample.lineage) facts.splice(1, 0, sample.lineage);
      out.push(`<g class="rp-sample" tabindex="0" aria-label="${escapeHtml(facts.join('. '))}">${tip(facts.join(' · '))}
        <circle cx="${dx.toFixed(1)}" cy="${y + 54}" r="7" fill="${colour}" stroke="${darken(colour)}" stroke-width="1.5"/>
      </g>`);
    });
    out.push(`<text class="rp-mut" x="${sx.toFixed(1)}" y="${y + 38}" text-anchor="middle">${escapeHtml(change.mutation)}</text>`);
    out.push(`<text class="rp-name" x="${sx.toFixed(1)}" y="${barY + 20}" text-anchor="middle">${escapeHtml(names)}</text>`);
  }
  return out.join('');
}

function draw(model) {
  const drugGenes = model.genes.filter(g => g.drug !== 'OTHER');
  const otherGenes = model.genes.filter(g => g.drug === 'OTHER');
  const cols = 2;
  const out = [];
  let y = 8;

  const block = (list, top) => {
    list.forEach((entry, i) => {
      const x = (i % cols) * (PANEL_W + 56);
      const yy = top + Math.floor(i / cols) * (PANEL_H + GAP);
      const scaled = entry.start !== null && entry.end !== null && entry.end > entry.start;
      out.push(drawGene(entry, x, yy, scaled));
    });
    return top + Math.ceil(list.length / cols) * (PANEL_H + GAP);
  };

  y = block(drugGenes, y);
  if (otherGenes.length) {
    out.push(`<line class="rp-bracket" x1="0" y1="${y + 4}" x2="${WIDTH}" y2="${y + 4}"/>`);
    out.push(`<text class="rp-section" x="0" y="${y + 24}">GENES THE CATALOGUE FILES UNDER "OTHER": EFFLUX PUMPS AND PPE, NOT A DRUG CALL</text>`);
    y = block(otherGenes, y + 36);
  }
  return svg(WIDTH, y + 8, out.join(''), {
    label: `Resistance mutations drawn on ${model.genes.length} genes`,
  });
}

function subtitle(model, anyScaled) {
  const changes = model.genes.reduce((n, g) => n + g.changes.length, 0);
  const parts = [`<strong>${changes}</strong> ${changes === 1 ? 'change' : 'changes'} the catalogue grades 1 or 2,`
    + ` in <strong>${model.genes.length}</strong> ${model.genes.length === 1 ? 'gene' : 'genes'}`];
  if (model.uncertain) parts.push(`${model.uncertain} further markers are graded uncertain and are not drawn`);
  const tail = anyScaled
    ? 'Each bar is the gene, drawn to scale.'
    : 'Without a GFF the bars carry no scale: the order of the changes is real, the spacing is not.';
  return `${parts.join('. ')}. ${tail}`;
}

function render(toolId, model) {
  const slot = plotHost(toolId, 'mutation-map', {
    title: 'What the resistance actually is, gene by gene',
  });
  if (!slot) return false;
  const anyScaled = model.genes.some(g => g.start !== null && g.end !== null && g.end > g.start);
  slot.body.innerHTML = draw(model);
  const sub = slot.host.querySelector('.result-plot-sub');
  sub.innerHTML = subtitle(model, anyScaled);
  sub.classList.remove('hidden');

  const rows = [];
  for (const gene of model.genes) {
    for (const change of gene.changes) {
      rows.push([gene.gene, change.mutation, drugLabel(change.drug), `grade ${change.grade}`,
        change.samples.map(s => s.name).join(', ')]);
    }
  }
  slot.foot.innerHTML = tableView('Change by change',
    ['Gene', 'Change', 'Drug', 'Catalogue', 'Samples'], rows);
  return true;
}

/**
 * Draw the mutation map for a resistance table.
 * Returns false when the table carries no graded change, so the caller keeps
 * whatever it would have drawn.
 */
export function renderMutationMap(toolId, data, context) {
  const model = readTable(data);
  if (!model || !model.genes.length) {
    hidePlot(toolId, 'mutation-map');
    return false;
  }
  if (!render(toolId, model)) return false;

  // Colour the dots by lineage once the lineage set of this run can be read.
  const path = outputPathOf(toolId);
  sampleLineages(path, context?.outputSets).then(lineages => {
    if (!lineages.size || outputPathOf(toolId) !== path) return;
    let changed = false;
    for (const gene of model.genes) {
      for (const change of gene.changes) {
        for (const sample of change.samples) {
          const lineage = lineages.get(sample.name);
          if (lineage && lineage !== sample.lineage) {
            sample.lineage = lineage;
            changed = true;
          }
        }
      }
    }
    if (changed) render(toolId, model);
  }).catch(() => { /* the map stands without lineage colours */ });

  return true;
}
