// ============================================================================
// What the run found, above its table
// ============================================================================
//
// A run used to end in a table of rows and a button called Visualize. The
// answer was in there, but it was never said: the reader had to read the table
// or open the plots to find out how it went. This writes it where the run ends,
// in one sentence and four figures, and leaves the table underneath for the
// reader who wants the evidence.

import { colIndex, cell } from './plot-core.js';

const LOST_FUNCTION = new Set(['frameshift', 'premature_stop', 'start_lost', 'no_stop_codon', 'gene_deleted']);
const NOT_A_CALL = new Set(['', '.', 'unclassified', 'none', 'no resistance markers found']);

const count = (rows, read) => {
  const tally = new Map();
  rows.forEach(row => {
    const key = read(row);
    if (key === null || key === undefined || key === '') return;
    tally.set(key, (tally.get(key) || 0) + 1);
  });
  return [...tally.entries()].sort((a, b) => b[1] - a[1] || String(a[0]).localeCompare(String(b[0])));
};
const sum = (rows, idx) => rows.reduce((acc, row) => acc + (Number.parseInt(cell(row, idx), 10) || 0), 0);
const plural = (n, one, many = `${one}s`) => `${n} ${n === 1 ? one : many}`;
const only = (n, one, many = `${one}s`) => (n === 1 ? one : many);

/** A table of one row per sample, as `classify` and `split-fastq` summarise a run. */
function fromSummary(headers, rows) {
  const call = colIndex(headers, 'major_lineage');
  if (call === -1) return null;
  const unread = colIndex(headers, 'undetermined');
  const mix = colIndex(headers, 'mixture');
  const samples = rows.length;

  // A resistance panel answers in the same column, in words: "Resistant: INH".
  const resistant = rows.filter(row => /^resistant/i.test(cell(row, call)));
  const isResistancePanel = resistant.length > 0
    || rows.some(row => /no resistance markers found/i.test(cell(row, call)));

  const tiles = [{ value: samples, label: only(samples, 'sample') }];
  let line;

  if (isResistancePanel) {
    const drugs = new Set();
    resistant.forEach(row => cell(row, call).replace(/^resistant:\s*/i, '').split(/[,;]/)
      .map(d => d.trim()).filter(Boolean).forEach(d => drugs.add(d)));
    const named = [...drugs].sort();
    line = resistant.length
      ? `<b>${resistant.length} of ${samples}</b> ${only(resistant.length, 'sample carries', 'samples carry')} a resistance marker${named.length ? `, for ${named.join(', ')}` : ''}.`
      : `No resistance marker was found in ${plural(samples, 'sample')}.`;
    tiles.push({ value: resistant.length, label: 'with a marker', kind: resistant.length ? 'alert' : 'calm' });
    if (named.length) tiles.push({ value: named.length, label: only(named.length, 'drug'), kind: 'alert', title: named.join(', ') });
  } else {
    const calls = count(rows, row => {
      const value = cell(row, call);
      return NOT_A_CALL.has(value.toLowerCase()) ? null : value;
    });
    const unclassified = rows.filter(row => NOT_A_CALL.has(cell(row, call).toLowerCase())).length;
    const top = calls[0];
    // "Most of them L4" is only true where L4 really holds most of them. With
    // one sample on each lineage there is no most, and saying it would be a
    // headline the table contradicts two lines below.
    const majority = top && top[1] > 1 && (calls.length === 1 || top[1] > calls[1][1]);
    line = top
      ? `<b>${plural(samples, 'sample')}</b> read into <b>${plural(calls.length, 'lineage')}</b>${
        calls.length === 1 ? `, all of them ${top[0]}`
          : majority ? `, most of them ${top[0]}`
            : calls.length === samples ? ', one each' : ''}.`
      : `No lineage was called in ${plural(samples, 'sample')}.`;
    if (top) {
      tiles.push({
        value: top[0],
        label: calls.length === 1 ? 'the only call' : majority ? `most called, ${top[1]} of ${samples}` : `one of ${plural(calls.length, 'call')}`,
        kind: 'call',
      });
    }
    if (unclassified) tiles.push({ value: unclassified, label: 'without a lineage', kind: 'warn' });
  }

  if (mix !== -1) {
    const mixed = rows.filter(row => /mixture/i.test(cell(row, mix))).length;
    if (mixed) tiles.push({ value: mixed, label: `${only(mixed, 'looks', 'look')} like more than one strain`, kind: 'warn' });
  }
  if (unread !== -1) {
    const total = sum(rows, unread);
    if (total) tiles.push({ value: total, label: `${only(total, 'marker')} could not be read`, kind: 'warn' });
  }
  return { line, tiles };
}

/** One row per gene and per genome, as `lof` writes it. */
function fromGeneLoss(headers, rows) {
  const verdict = colIndex(headers, 'verdict');
  const rule = colIndex(headers, 'resistant_by_rule');
  if (verdict === -1 || rule === -1) return null;

  const samples = new Set(rows.map(row => cell(row, colIndex(headers, 'genome')) || 'sample'));
  const broken = rows.filter(row => LOST_FUNCTION.has(cell(row, verdict).toLowerCase()));
  const byRule = rows.filter(row => cell(row, rule).toLowerCase() === 'yes');
  const withRule = new Set(byRule.map(row => cell(row, colIndex(headers, 'genome')) || 'sample'));
  const unread = rows.filter(row => cell(row, verdict).toLowerCase() === 'undetermined').length;

  const line = withRule.size
    ? `<b>${withRule.size} of ${samples.size}</b> ${only(withRule.size, 'sample carries', 'samples carry')} a loss of function the catalogue counts as resistance.`
    : broken.length
      ? `${plural(broken.length, 'gene')} lost ${only(broken.length, 'its', 'their')} function, none of them in a gene the catalogue grades 1 or 2.`
      : `No gene lost its function in ${plural(samples.size, 'sample')}.`;

  const tiles = [
    { value: samples.size, label: only(samples.size, 'sample') },
    { value: rows.length, label: `${only(rows.length, 'gene')} read` },
    // Red is kept for the call that matters, which is the rule being met.
    { value: broken.length, label: 'lost their function' },
  ];
  if (byRule.length) tiles.push({ value: byRule.length, label: 'count as resistance', kind: 'alert' });
  if (unread) tiles.push({ value: unread, label: 'could not be read', kind: 'warn' });
  return { line, tiles };
}

/** One row per sequence, as `predict` writes it. */
function fromPredictions(headers, rows) {
  const call = colIndex(headers, 'Predicted_Lineage', 'predicted_lineage');
  const conf = colIndex(headers, 'Confidence', 'confidence');
  if (call === -1) return null;
  const calls = count(rows, row => cell(row, call) || null);
  const numbers = rows.map(row => Number.parseFloat(cell(row, conf))).filter(Number.isFinite);
  const low = numbers.filter(v => v < 0.7).length;
  const top = calls[0];
  return {
    line: top
      ? `<b>${plural(rows.length, 'sequence')}</b> predicted into <b>${plural(calls.length, 'lineage')}</b>, most of them ${top[0]}.`
      : `Nothing was predicted.`,
    tiles: [
      { value: rows.length, label: only(rows.length, 'sequence') },
      ...(top ? [{ value: top[0], label: `most common call, ${top[1]} of ${rows.length}`, kind: 'call' }] : []),
      ...(numbers.length ? [{ value: (numbers.reduce((a, b) => a + b, 0) / numbers.length).toFixed(2), label: 'mean confidence' }] : []),
      ...(low ? [{ value: low, label: `under 0.70`, kind: 'warn' }] : []),
    ],
  };
}

/** One row per query, as `match` writes it. */
function fromMatch(headers, rows) {
  const best = colIndex(headers, 'Best_Match_Reference', 'best_match_reference');
  const share = colIndex(headers, 'Shared_Kmer_Fraction', 'shared_kmer_fraction');
  if (best === -1) return null;
  const first = rows[0];
  const value = Number.parseFloat(cell(first, share));
  const name = cell(first, best).split(/\s+/)[0];
  return {
    line: rows.length === 1
      ? `The closest genome is <b>${name}</b>${Number.isFinite(value) ? `, sharing ${(value * 100).toFixed(1)}% of the k-mers of the reads` : ''}.`
      : `<b>${plural(rows.length, 'query')}</b> matched against the candidates.`,
    tiles: [
      { value: rows.length, label: only(rows.length, 'query', 'queries') },
      { value: name, label: 'closest genome', kind: 'call' },
      ...(Number.isFinite(value) ? [{ value: `${(value * 100).toFixed(1)}%`, label: 'of its k-mers shared' }] : []),
    ],
  };
}

/** A detail table of marker rows: say what it holds rather than guess at samples. */
function fromMarkerRows(headers, rows) {
  const genome = colIndex(headers, 'genome');
  const lineage = colIndex(headers, 'lineage');
  if (genome === -1 || lineage === -1) return null;
  const samples = new Set(rows.map(row => cell(row, genome)).filter(Boolean));
  const calls = count(rows, row => cell(row, lineage) || null);
  return {
    line: `<b>${plural(rows.length, 'marker')}</b> present in <b>${plural(samples.size, 'sample')}</b>. The summary beside this file holds the call of each one.`,
    tiles: [
      { value: samples.size, label: only(samples.size, 'sample') },
      { value: rows.length, label: `${only(rows.length, 'marker')} present` },
      ...(calls[0] ? [{ value: calls[0][0], label: `most markers, ${calls[0][1]} of ${rows.length}`, kind: 'call' }] : []),
    ],
  };
}

/**
 * What to say about the table on screen. Returns null where the table is not
 * one this knows how to read, and then nothing is drawn: a wrong headline is
 * worse than none.
 */
export function describeRun(data) {
  const headers = Array.isArray(data?.headers) ? data.headers : [];
  const rows = Array.isArray(data?.rows) ? data.rows : [];
  if (headers.length === 0 || rows.length === 0) return null;
  return fromGeneLoss(headers, rows)
    || fromSummary(headers, rows)
    || fromPredictions(headers, rows)
    || fromMatch(headers, rows)
    || fromMarkerRows(headers, rows);
}

/** Draws it at the head of the results viewer, or takes it away. */
export function renderRunSummary(viewer, toolId, data) {
  if (!viewer) return;
  let box = viewer.querySelector('.run-summary');
  const said = describeRun(data);
  if (!said) { box?.remove(); return; }

  if (!box) {
    box = document.createElement('section');
    box.className = 'run-summary';
    box.innerHTML = '<p class="run-summary-line"></p><div class="run-summary-tiles"></div>';
    viewer.querySelector('.results-viewer-header')?.after(box);
  }
  box.querySelector('.run-summary-line').innerHTML = said.line;
  box.querySelector('.run-summary-tiles').innerHTML = said.tiles.map(t => `
    <div class="run-tile${t.kind ? ` run-tile-${t.kind}` : ''}"${t.title ? ` title="${String(t.title).replace(/"/g, '&quot;')}"` : ''}>
      <b>${t.value}</b><span>${t.label}</span>
    </div>`).join('');

  // The plots answer the next question, so the way to them is here rather than
  // below the table the reader has not scrolled yet.
  // The Visualize button is revealed a few lines after this runs, so what is
  // asked here is whether the panel has one at all, not whether it is up yet.
  const button = document.getElementById(`${toolId}-visualize-btn`);
  let link = box.querySelector('.run-summary-plots');
  if (button) {
    if (!link) {
      link = document.createElement('button');
      link.type = 'button';
      link.className = 'run-summary-plots';
      link.textContent = 'See the plots';
      link.addEventListener('click', () => document.getElementById(`${toolId}-visualize-btn`)?.click());
      box.append(link);
    }
  } else {
    link?.remove();
  }
}
