// ============================================================================
// Gene Loss visualization
// ============================================================================
//
// The generic charts count one category per sample, which says nothing useful
// about a table that holds one row per gene and per genome. What a reader of
// this table wants is two things: how many genes came out as what, and, drug by
// drug, how many samples carry a loss of function the catalogue counts as
// resistance. So: one doughnut of verdicts, and one small doughnut per drug.

import { setToolChart } from './state.js';

/** The verdicts the catalogue counts as a loss of function. */
const LOST = new Set(['frameshift', 'premature_stop', 'start_lost', 'no_stop_codon', 'gene_deleted']);
/** Read, and the gene is whole. */
const INTACT = new Set(['no_length_change', 'length_only_no_change', 'in_frame_indel']);

/** One colour per verdict: the broken ones warm, the whole ones cool, the rest grey. */
const VERDICT_COLOUR = {
  frameshift: '#dc2626',
  premature_stop: '#ea580c',
  start_lost: '#b91c1c',
  no_stop_codon: '#f97316',
  gene_deleted: '#7f1d1d',
  in_frame_indel: '#6366f1',
  no_length_change: '#14b8a6',
  length_only_no_change: '#5eead4',
  conflict: '#f59e0b',
  undetermined: '#a1a1aa',
};
/** The three answers a drug can have in a sample. Red and teal, never red and green. */
const CALL = {
  resistance: { label: 'Loss of function', colour: '#dc2626' },
  none: { label: 'No loss of function', colour: '#14b8a6' },
  unread: { label: 'Could not be read', colour: '#a1a1aa' },
};

const text = (row, idx) => (idx === -1 ? '' : String(row?.[idx] ?? '').trim());
const column = (headers, name) => headers.findIndex(h => String(h || '').trim().toLowerCase() === name);

/**
 * What the table says, gene by gene and drug by drug.
 *
 * A sample counts as resistant for a drug when any gene of that drug lost its
 * function and the catalogue grades that gene 1 or 2, which is what the program
 * writes in `resistant_by_rule`. A sample whose genes for a drug were all
 * unreadable is not "no resistance": it is unread, and it is counted apart.
 */
export function readGeneLossTable(data) {
  const headers = Array.isArray(data?.headers) ? data.headers : [];
  const rows = Array.isArray(data?.rows) ? data.rows : [];
  const col = {
    genome: column(headers, 'genome'),
    gene: column(headers, 'gene'),
    drug: column(headers, 'drug'),
    verdict: column(headers, 'verdict'),
    rule: column(headers, 'resistant_by_rule'),
  };
  if (col.verdict === -1 || rows.length === 0) return null;

  const verdicts = new Map();
  const drugs = new Map();   // drug -> Map(sample -> call)
  const genomes = new Set();
  const brokenGenes = new Map();
  let lost = 0;
  let byRule = 0;

  for (const row of rows) {
    const verdict = text(row, col.verdict).toLowerCase();
    if (!verdict) continue;
    verdicts.set(verdict, (verdicts.get(verdict) || 0) + 1);

    const sample = text(row, col.genome) || 'sample';
    genomes.add(sample);
    const isLost = LOST.has(verdict);
    const isRule = text(row, col.rule).toLowerCase() === 'yes';
    if (isLost) {
      lost += 1;
      const gene = text(row, col.gene) || '(gene)';
      brokenGenes.set(gene, (brokenGenes.get(gene) || 0) + 1);
    }
    if (isRule) byRule += 1;

    const drug = text(row, col.drug);
    if (!drug || drug === '.') continue;
    // A row can carry several drugs, as the catalogue writes them: BDQ_CFZ.
    for (const one of drug.split(/[,;_]/).map(d => d.trim()).filter(Boolean)) {
      if (!drugs.has(one)) drugs.set(one, new Map());
      const samples = drugs.get(one);
      const now = isRule ? 'resistance' : INTACT.has(verdict) ? 'none' : 'unread';
      const before = samples.get(sample);
      // Resistance wins over anything, and a gene that was read wins over one
      // that was not: a drug is only "could not be read" when none of its genes
      // in that sample was.
      if (before === 'resistance' || (before === 'none' && now === 'unread')) continue;
      samples.set(sample, now);
    }
  }

  const order = Object.keys(VERDICT_COLOUR);
  const verdictEntries = [...verdicts.entries()].sort((a, b) => {
    const ia = order.indexOf(a[0]);
    const ib = order.indexOf(b[0]);
    return (ia === -1 ? 99 : ia) - (ib === -1 ? 99 : ib) || b[1] - a[1];
  });

  const drugEntries = [...drugs.entries()]
    .map(([drug, samples]) => {
      const counts = { resistance: 0, none: 0, unread: 0 };
      for (const call of samples.values()) counts[call] += 1;
      return { drug, counts, samples: samples.size };
    })
    .sort((a, b) => b.counts.resistance - a.counts.resistance || a.drug.localeCompare(b.drug));

  return {
    rows: rows.length,
    genomes: genomes.size,
    lost,
    byRule,
    verdicts: verdictEntries,
    drugs: drugEntries,
    brokenGenes: [...brokenGenes.entries()].sort((a, b) => b[1] - a[1] || a[0].localeCompare(b[0])),
    samplesWithRule: new Set(
      rows.filter(row => text(row, col.rule).toLowerCase() === 'yes').map(row => text(row, col.genome) || 'sample')
    ).size,
  };
}

const themeText = () => (document.documentElement.getAttribute('data-theme') === 'dark' ? '#e7e9ea' : '#18181b');

/** A doughnut in the house style: no legend of its own, counts and share in the tooltip. */
function doughnut(canvas, labels, values, colours, { cutout = '62%' } = {}) {
  const total = values.reduce((a, b) => a + b, 0);
  return new Chart(canvas.getContext('2d'), {
    type: 'doughnut',
    data: { labels, datasets: [{ data: values, backgroundColor: colours, borderColor: 'transparent', borderWidth: 0, hoverOffset: 6 }] },
    options: {
      locale: 'en-US',
      responsive: true,
      maintainAspectRatio: true,
      cutout,
      animation: { duration: 350 },
      plugins: {
        legend: { display: false },
        tooltip: {
          backgroundColor: 'rgba(0,0,0,0.85)',
          titleColor: '#fff',
          bodyColor: '#fff',
          titleFont: { size: 13, weight: '600' },
          bodyFont: { size: 12 },
          padding: 12,
          cornerRadius: 8,
          callbacks: {
            label: ctx => {
              const value = values[ctx.dataIndex] || 0;
              const pct = total > 0 ? ((value / total) * 100).toFixed(1) : '0.0';
              return ` ${ctx.label}: ${value} (${pct}%)`;
            },
          },
        },
      },
    },
  });
}

const pretty = v => v.replace(/_/g, ' ');

/** The line above the charts: what the run found, in words. */
function headline(summary) {
  const { samplesWithRule, genomes, byRule, lost } = summary;
  if (samplesWithRule > 0) {
    return `<strong>${samplesWithRule} of ${genomes} ${genomes === 1 ? 'sample' : 'samples'}</strong> carry a loss of function the catalogue counts as resistance`
      + ` (${byRule} gene ${byRule === 1 ? 'call' : 'calls'} of ${lost} broken genes in all).`;
  }
  if (lost > 0) {
    return `No loss of function in a gene the catalogue grades 1 or 2. ${lost} broken ${lost === 1 ? 'gene was' : 'genes were'} found in genes it does not grade.`;
  }
  return 'No gene lost its function in any sample.';
}

/**
 * Draws the whole panel. Returns false when the table is not a gene loss table,
 * so the caller can fall back to the generic charts.
 */
export function renderGeneLossCharts(toolId, data) {
  const panel = document.getElementById(`${toolId}-visualization`);
  if (!panel || typeof window.Chart !== 'function') return false;
  const summary = readGeneLossTable(data);
  if (!summary) return false;

  const content = panel.querySelector('.visualization-content');
  const note = content?.querySelector('.lof-headline');
  if (note) note.innerHTML = headline(summary);

  // 1. every gene of every sample, by what it came out as
  const main = document.getElementById(`${toolId}-donut-chart`);
  if (main) {
    const labels = summary.verdicts.map(([v]) => pretty(v));
    const values = summary.verdicts.map(([, n]) => n);
    const colours = summary.verdicts.map(([v]) => VERDICT_COLOUR[v] || '#a1a1aa');
    setToolChart(toolId, 'donut', doughnut(main, labels, values, colours));
    const legend = document.getElementById(`${toolId}-chart-legend`);
    if (legend) {
      legend.innerHTML = summary.verdicts.map(([v, n]) => `
        <div class="legend-item">
          <span class="legend-color" style="background:${VERDICT_COLOUR[v] || '#a1a1aa'}"></span>
          <span class="legend-label">${pretty(v)}</span>
          <span class="legend-value">${n}</span>
        </div>`).join('');
    }
  }

  // 2. one doughnut per drug, over samples and not over rows
  const grid = document.getElementById(`${toolId}-drug-charts`);
  if (grid) {
    grid.innerHTML = summary.drugs.map(({ drug, samples }, i) => `
      <figure class="lof-drug-card">
        <figcaption>
          <span class="lof-drug-name">${drug}</span>
          <span class="lof-drug-count">${samples} ${samples === 1 ? 'sample' : 'samples'}</span>
        </figcaption>
        <div class="lof-drug-canvas"><canvas id="${toolId}-drug-${i}" aria-label="${drug} results"></canvas></div>
      </figure>`).join('');
    summary.drugs.forEach(({ drug, counts }, i) => {
      const canvas = document.getElementById(`${toolId}-drug-${i}`);
      if (!canvas) return;
      const keys = Object.keys(CALL).filter(k => counts[k] > 0);
      const chart = doughnut(canvas, keys.map(k => CALL[k].label), keys.map(k => counts[k]), keys.map(k => CALL[k].colour), { cutout: '55%' });
      setToolChart(toolId, `drug-${i}`, chart);
      canvas.closest('.lof-drug-card')?.classList.toggle('has-resistance', counts.resistance > 0);
      canvas.title = `${drug}: ${counts.resistance} with a loss of function, ${counts.none} without, ${counts.unread} not read`;
    });
    const drugLegend = document.getElementById(`${toolId}-drug-legend`);
    if (drugLegend) {
      drugLegend.innerHTML = Object.values(CALL).map(c => `
        <div class="legend-item">
          <span class="legend-color" style="background:${c.colour}"></span>
          <span class="legend-label">${c.label}</span>
        </div>`).join('');
      drugLegend.classList.toggle('hidden', summary.drugs.length === 0);
    }
    const empty = document.getElementById(`${toolId}-drug-empty`);
    if (empty) {
      empty.classList.toggle('hidden', summary.drugs.length > 0);
      empty.textContent = 'The gene table carries no drug column, so there is nothing to show by drug.';
    }
  }

  // 3. the genes that broke most often, in words rather than a third chart
  const genes = document.getElementById(`${toolId}-broken-genes`);
  if (genes) {
    const top = summary.brokenGenes.slice(0, 8);
    genes.innerHTML = top.length
      ? `<h4>Genes that lost their function</h4><div class="lof-gene-chips">${top.map(([gene, n]) =>
        `<span class="lof-gene-chip">${gene}<b>${n}</b></span>`).join('')}</div>`
      : '';
    genes.classList.toggle('hidden', top.length === 0);
  }

  panel.style.setProperty('--lof-text', themeText());
  return true;
}
