// ============================================================================
// Lineage tree: every lineage of the complex, and where this run landed
// ============================================================================
//
// The generic doughnut answered "how many markers fell in each label", which
// comes out in near-equal slices however the samples sort, and says nothing
// about what a reader of a genotyping run wants: which lineage each sample is,
// how deep the markers resolve it, and which samples carry resistance.
//
// So the panel draws the complex itself. The topology is the one the lab's own
// 26,814-genome phylogeny gives, written once here as a cladogram: it is a
// fixed schematic of the complex, not a tree estimated from this run, and the
// branch lengths carry no meaning. Samples hang on the tip their markers read,
// grouped by the deepest sublineage those markers support.
//
// Lineages the run did not see stay on the tree, greyed: a surveillance run is
// as much about what is absent as about what is there.

import { escapeHtml } from './utils.js';
import {
  plotHost, hidePlot, lineageColour, darken, labelSvg, labelText,
  svg, tip, legend, tableView, colIndex, cell, outputPathOf, siblingPath,
} from './plot-core.js';
import { readTextFile } from './tauri.js';

/** The complex, as the lab's phylogeny resolves it. Tips are drawn in this order. */
const TOPOLOGY = '(L8,((L5,((A1,(L10,(L9,L6))),(A2,(A3,A4)))),(L1,(L7,((L3,L2),L4)))))';

const ROW = 62;
const TOP = 76;
const TREE_X0 = 18;
const TREE_X1 = 232;
const LABEL_X = 248;
const LANE_X = 332;
const WIDTH = 1010;
const DOT = 8.5;
const STEP = 21;

// ---------------------------------------------------------------------------
// the fixed tree
// ---------------------------------------------------------------------------
function parseNewick(text) {
  let i = 0;
  function node() {
    if (text[i] === '(') {
      i += 1;
      const children = [node()];
      while (text[i] === ',') {
        i += 1;
        children.push(node());
      }
      i += 1;
      return { children };
    }
    const m = /^[A-Za-z0-9_.]+/.exec(text.slice(i));
    i += m[0].length;
    return { name: m[0] };
  }
  return node();
}

function tipsOf(node, out = []) {
  if (node.name) out.push(node.name);
  else node.children.forEach(child => tipsOf(child, out));
  return out;
}

function depths(node, d = 0, acc = {}) {
  if (node.name) acc[node.name] = d;
  else node.children.forEach(child => depths(child, d + 1, acc));
  return acc;
}

// ---------------------------------------------------------------------------
// reading the table
// ---------------------------------------------------------------------------

/** A marker path such as `L4;L4.4;L4.4.1` split into its labels. */
function pathLabels(value) {
  return String(value || '').split(';').map(s => s.trim()).filter(Boolean);
}

/**
 * Samples out of whichever lineage table is on screen.
 *
 * classify shows one row per marker (`genome`, `lineage`), split-fastq shows
 * the per-sample summary (`genome`, `major_lineage`, `lineage:count`), and a
 * single-sample detail table names no genome at all, in which case the file
 * stands for the sample. Returns null when this is not a lineage table.
 */
export function readLineageTable(data, fallbackName = '') {
  const headers = Array.isArray(data?.headers) ? data.headers : [];
  const rows = Array.isArray(data?.rows) ? data.rows : [];
  if (!rows.length) return null;

  const iGenome = colIndex(headers, 'genome', 'sample', 'file');
  const iMajor = colIndex(headers, 'major_lineage');
  const iCounts = colIndex(headers, 'lineage:count');
  const iMix = colIndex(headers, 'mixture');
  const iMixWhy = colIndex(headers, 'mixture_evidence');
  const iUndet = colIndex(headers, 'undetermined');
  const iPath = colIndex(headers, 'lineage', 'lineage_path');

  // The summary table: one row per sample, already counted.
  if (iMajor !== -1 && iCounts !== -1) {
    const out = [];
    for (const row of rows) {
      const name = cell(row, iGenome) || fallbackName || 'sample';
      const major = cell(row, iMajor);
      // A resistance summary reuses these columns, with a sentence where the
      // lineage would be. That table is not a lineage table.
      if (/resistan|uncertain/i.test(major)) return null;
      const counts = new Map();
      for (const piece of cell(row, iCounts).split(/\s+/)) {
        const at = piece.lastIndexOf(':');
        if (at > 0) counts.set(piece.slice(0, at), Number(piece.slice(at + 1)) || 0);
      }
      if (!major && counts.size === 0) continue;
      out.push(buildSample(name, major, counts, {
        mixture: cell(row, iMix),
        evidence: cell(row, iMixWhy),
        unread: Number(cell(row, iUndet)) || 0,
      }));
    }
    return out.length ? out : null;
  }

  // The detail table: one row per marker read.
  if (iPath === -1) return null;
  const perSample = new Map();
  for (const row of rows) {
    const label = cell(row, iPath);
    if (!label) continue;
    // A resistance path carries the drug and the WHO grade; it is not a lineage.
    if (/\b[1-5]\)\s/.test(label) || /-R;/.test(label)) return null;
    const name = (iGenome === -1 ? '' : cell(row, iGenome)) || fallbackName || 'sample';
    if (!perSample.has(name)) perSample.set(name, new Map());
    const counts = perSample.get(name);
    counts.set(label, (counts.get(label) || 0) + 1);
  }
  if (!perSample.size) return null;

  const out = [];
  for (const [name, counts] of perSample) {
    out.push(buildSample(name, '', counts, {}));
  }
  return out;
}

/** One sample: its lineage, the deepest label its markers support, and how it was read. */
function buildSample(name, major, counts, extra) {
  let best = major;
  if (!best) {
    // The lineage is the first label of the best supported path.
    let top = 0;
    for (const [label, n] of counts) {
      const root = pathLabels(label)[0];
      if (!root) continue;
      if (n > top) {
        top = n;
        best = root;
      }
    }
  }
  // The deepest label the markers agree on, preferring the better supported
  // path where two run to the same depth.
  let deepest = '';
  let deepRank = [-1, -1];
  for (const [label, n] of counts) {
    const parts = pathLabels(label);
    if (parts[0] !== best || parts.length < 2) continue;
    const rank = [parts.length, n];
    if (rank[0] > deepRank[0] || (rank[0] === deepRank[0] && rank[1] > deepRank[1])) {
      deepRank = rank;
      deepest = parts[parts.length - 1];
    }
  }
  const read = [...counts.values()].reduce((a, b) => a + b, 0);
  return {
    name,
    lineage: best || '',
    deepest,
    path: [...counts.keys()],
    read,
    unread: extra.unread || 0,
    mixed: String(extra.mixture || '').toLowerCase() === 'mixture',
    evidence: extra.evidence || '',
    resistant: null,   // filled in from the resistance summary when there is one
  };
}

// ---------------------------------------------------------------------------
// what the files beside this one add
// ---------------------------------------------------------------------------

/** `Resistant: EMB,INH` in a resistance summary means those drugs, graded 1 or 2. */
function drugsFromSummaryLine(text) {
  const m = /^\s*resistant:\s*(.+)$/i.exec(String(text || '').split(';')[0] || '');
  if (!m) return [];
  // The catalogue files efflux pumps and PPE genes under OTHER, which is not a
  // drug, so it never makes a sample "resistant" on its own.
  return m[1].split(',').map(d => d.trim()).filter(d => d && d.toUpperCase() !== 'OTHER');
}

/**
 * Read the mixture column and the resistance calls from the files the run wrote
 * beside this one. Returns what it could read; missing files are not an error.
 */
async function sidecars(path, sets) {
  const out = { mixture: new Map(), resistance: new Map() };

  // A summary table carries the mixture column itself, and split-fastq writes
  // its per-sample detail as <prefix>_<sample>_mutations.tsv, whose summary is
  // named after the prefix alone and cannot be derived from here. Only a
  // classify detail table has a summary to look for beside it.
  const summaryPath = /(_summary|_mutations)\.tsv$/i.test(path)
    ? ''
    : siblingPath(path, '_summary.tsv');
  if (summaryPath && summaryPath !== path) {
    try {
      const text = await readTextFile(summaryPath);
      for (const row of tsvRows(text)) {
        if (row.mixture) out.mixture.set(row.genome, { mixed: row.mixture.toLowerCase() === 'mixture', evidence: row.mixture_evidence || '' });
      }
    } catch { /* no summary beside this table */ }
  }

  // The resistance set of the same run, when classify was given both panels.
  const other = (sets || []).find(set => !samePath(set.path, path));
  if (other) {
    const otherSummary = siblingPath(other.path, '_summary.tsv');
    for (const candidate of [otherSummary, other.path]) {
      if (!candidate) continue;
      try {
        const text = await readTextFile(candidate);
        const rows = tsvRows(text);
        if (!rows.length || !('major_lineage' in rows[0])) continue;
        let any = false;
        for (const row of rows) {
          const drugs = drugsFromSummaryLine(row.major_lineage);
          if (drugs.length) any = true;
          out.resistance.set(row.genome, drugs);
        }
        if (out.resistance.size) {
          out.hasResistancePanel = true;
          if (!any) out.allSusceptible = true;
          break;
        }
      } catch { /* that set is not readable from here */ }
    }
  }
  return out;
}

function samePath(a, b) {
  return String(a || '').replace(/\\/g, '/') === String(b || '').replace(/\\/g, '/');
}

/** A small TSV as objects, keyed by header. */
function tsvRows(text) {
  const lines = String(text || '').trim().split(/\r?\n/).filter(line => line.trim());
  if (lines.length < 2) return [];
  const headers = lines[0].split('\t').map(h => h.trim());
  return lines.slice(1).map(line => {
    const cols = line.split('\t');
    const row = {};
    headers.forEach((h, i) => { row[h] = (cols[i] || '').trim(); });
    return row;
  });
}

// ---------------------------------------------------------------------------
// drawing
// ---------------------------------------------------------------------------
function draw(samples) {
  const root = parseNewick(TOPOLOGY);
  const known = tipsOf(root);
  const dep = depths(root);
  const maxDepth = Math.max(...Object.values(dep));

  const byLineage = new Map();
  for (const sample of samples) {
    const key = sample.lineage || 'unassigned';
    if (!byLineage.has(key)) byLineage.set(key, []);
    byLineage.get(key).push(sample);
  }
  // A label the fixed tree does not carry still gets a row, at the bottom.
  const extra = [...byLineage.keys()].filter(key => !known.includes(key)).sort();
  const tips = [...known, ...extra];

  const y = {};
  tips.forEach((name, i) => { y[name] = TOP + i * ROW; });
  const height = TOP + tips.length * ROW + 58;
  const out = [];

  // branches
  (function branch(node, d = 0) {
    if (node.name) {
      const x = TREE_X0 + (TREE_X1 - TREE_X0) * (dep[node.name] / maxDepth);
      out.push(`<line class="rp-branch" x1="${x.toFixed(0)}" y1="${y[node.name]}" x2="${TREE_X1}" y2="${y[node.name]}"/>`);
      return { y: y[node.name], x };
    }
    const kids = node.children.map(child => branch(child, d + 1));
    const ys = kids.map(k => k.y);
    const x = TREE_X0 + (TREE_X1 - TREE_X0) * (d / maxDepth);
    out.push(`<line class="rp-branch" x1="${x.toFixed(0)}" y1="${Math.min(...ys)}" x2="${x.toFixed(0)}" y2="${Math.max(...ys)}"/>`);
    kids.forEach(k => out.push(`<line class="rp-branch" x1="${x.toFixed(0)}" y1="${k.y}" x2="${k.x.toFixed(0)}" y2="${k.y}"/>`));
    return { y: (Math.min(...ys) + Math.max(...ys)) / 2, x };
  })(root);

  out.push(`<text class="rp-axis" x="${WIDTH - 6}" y="${TOP - 32}" text-anchor="end">samples</text>`);

  let anyResistance = false;
  let anyMixed = false;

  for (const name of tips) {
    const here = (byLineage.get(name) || []).slice().sort((a, b) =>
      String(a.deepest).localeCompare(String(b.deepest)) || a.name.localeCompare(b.name));
    const colour = lineageColour(name);
    const yy = y[name];
    const on = here.length > 0;

    out.push(`<circle class="rp-tip-dot" cx="${TREE_X1 + 10}" cy="${yy}" r="${on ? 6 : 4}"
      fill="${on ? colour : 'none'}" stroke="${on ? darken(colour) : 'var(--rp-muted)'}" stroke-width="1.5"/>`);
    out.push(`<text class="${on ? 'rp-tip' : 'rp-tip-off'}" x="${LABEL_X}" y="${yy + 4}">${escapeHtml(name)}</text>`);

    if (!on) {
      out.push(`<text class="rp-faint" x="${LANE_X}" y="${yy + 4}">not in this run</text>`);
      continue;
    }

    // Samples of a lineage sit in groups, one per deepest sublineage read.
    const groups = new Map();
    for (const sample of here) {
      const key = sample.deepest || '';
      if (!groups.has(key)) groups.set(key, []);
      groups.get(key).push(sample);
    }

    let x = LANE_X;
    for (const [label, members] of groups) {
      const named = members.filter(s => (s.resistant && s.resistant.length) || s.mixed);
      const nameText = named.map(s => s.name).join(', ');
      const width = Math.max(members.length * STEP, labelText(label).length * 8 + 14, nameText.length * 6.4);
      const left = x;

      members.forEach((sample, j) => {
        const cx = left + STEP * j + STEP / 2;
        const drugs = sample.resistant || [];
        const facts = [`${sample.name}: ${labelText(sample.lineage)}`];
        if (sample.deepest) facts.push(labelText(sample.deepest));
        facts.push(`${sample.read} markers read`);
        if (sample.unread) facts.push(`${sample.unread} unread`);
        if (drugs.length) facts.push(`resistant to ${drugs.join(', ')}`);
        if (sample.mixed) facts.push(`more than one strain${sample.evidence ? ` (${sample.evidence})` : ''}`);

        out.push(`<g class="rp-sample" tabindex="0" role="listitem" aria-label="${escapeHtml(facts.join('. '))}">${tip(facts.join(' · '))}
          <circle cx="${cx.toFixed(1)}" cy="${yy}" r="${DOT}" fill="${colour}"
                  stroke="${darken(colour)}" stroke-width="1.5"/>`);
        if (sample.mixed) {
          anyMixed = true;
          out.push(`<path d="M${cx.toFixed(1)} ${yy - DOT} A${DOT} ${DOT} 0 0 0 ${cx.toFixed(1)} ${yy + DOT} Z"
                     fill="${darken(colour, 0.4)}"/>`);
        }
        if (drugs.length) {
          anyResistance = true;
          out.push(`<path class="rp-collar" d="M${(cx - DOT).toFixed(1)} ${yy - 7} A 11 11 0 0 1 ${(cx + DOT).toFixed(1)} ${yy - 7}"/>`);
        }
        out.push('</g>');
      });

      if (label) {
        out.push(`<text class="rp-group" x="${(left + width / 2).toFixed(1)}" y="${yy - 20}" text-anchor="middle">${labelSvg(label)}</text>`);
        out.push(`<line class="rp-bracket" x1="${left + 3}" y1="${yy - 15}" x2="${(left + width - 3).toFixed(1)}" y2="${yy - 15}"/>`);
      }
      if (named.length) {
        out.push(`<text class="rp-name" x="${(left + width / 2).toFixed(1)}" y="${yy + 24}" text-anchor="middle">${escapeHtml(nameText)}</text>`);
      }
      x = left + width + 22;
    }
    out.push(`<text class="rp-count" x="${WIDTH - 6}" y="${yy + 4}" text-anchor="end">${here.length}</text>`);
  }

  const legendY = TOP + tips.length * ROW + 8;
  const keys = [];
  if (anyResistance) {
    keys.push(`<circle cx="9" cy="${legendY}" r="${DOT}" fill="var(--rp-ink2)"/>
               <path class="rp-collar" d="M0.5 ${legendY - 7} A 11 11 0 0 1 17.5 ${legendY - 7}"/>
               <text class="rp-legend-text" x="26" y="${legendY + 4}">carries a resistance marker</text>`);
  }
  if (anyMixed) {
    const x = anyResistance ? 232 : 0;
    keys.push(`<circle cx="${x + 9}" cy="${legendY}" r="${DOT}" fill="var(--rp-ink2)"/>
               <path d="M${x + 9} ${legendY - DOT} A${DOT} ${DOT} 0 0 0 ${x + 9} ${legendY + DOT} Z" fill="var(--rp-ink)"/>
               <text class="rp-legend-text" x="${x + 26}" y="${legendY + 4}">more than one strain in the tube</text>`);
  }
  const x3 = (anyResistance ? 232 : 0) + (anyMixed ? 268 : 0);
  keys.push(`<circle cx="${x3 + 6}" cy="${legendY}" r="4" fill="none" stroke="var(--rp-muted)" stroke-width="1.5"/>
             <text class="rp-legend-text" x="${x3 + 20}" y="${legendY + 4}">lineage of the complex this run did not see</text>`);
  out.push(keys.join(''));

  return { markup: svg(WIDTH, height, out.join(''), {
    label: `Cladogram of the complex with ${samples.length} samples placed on their lineage`,
  }) };
}

// ---------------------------------------------------------------------------
// the panel
// ---------------------------------------------------------------------------
function headline(samples) {
  const lineages = new Set(samples.map(s => s.lineage).filter(Boolean));
  const resistant = samples.filter(s => s.resistant && s.resistant.length);
  const mixed = samples.filter(s => s.mixed);
  const parts = [`<strong>${samples.length} ${samples.length === 1 ? 'sample' : 'samples'}</strong>`
    + ` read into <strong>${lineages.size} ${lineages.size === 1 ? 'lineage' : 'lineages'}</strong>`];
  if (resistant.length) {
    parts.push(`<strong class="rp-red">${resistant.length}</strong>`
      + ` ${resistant.length === 1 ? 'carries' : 'carry'} a resistance marker`);
  }
  if (mixed.length) {
    parts.push(`<strong class="rp-warn">${mixed.length}</strong>`
      + ` ${mixed.length === 1 ? 'looks' : 'look'} like more than one strain`);
  }
  return `${parts.join(', ')}.`;
}

function render(toolId, samples) {
  const slot = plotHost(toolId, 'lineage-tree', {
    title: 'Every lineage of the complex, and where this run landed',
  });
  if (!slot) return false;

  const { markup } = draw(samples);
  slot.body.innerHTML = markup;
  slot.host.querySelector('.result-plot-sub').innerHTML = headline(samples);
  slot.host.querySelector('.result-plot-sub').classList.remove('hidden');

  const rows = samples.slice().sort((a, b) =>
    String(a.lineage).localeCompare(String(b.lineage)) || a.name.localeCompare(b.name))
    .map(s => [
      s.name,
      labelText(s.lineage),
      labelText(s.deepest) || '-',
      s.mixed ? 'more than one strain' : 'one strain',
      (s.resistant && s.resistant.length) ? s.resistant.join(', ') : (s.resistant ? 'none found' : 'not tested here'),
      s.read,
      s.unread || 0,
    ]);
  slot.foot.innerHTML = tableView('Sample by sample',
    ['Sample', 'Lineage', 'Deepest sublineage', 'Strains', 'Resistance', 'Markers read', 'Unread'], rows);
  return true;
}

/**
 * Draw the tree for whatever lineage table the tool is showing.
 * Returns false when this table is not a lineage table, so the caller can fall
 * back to the generic charts.
 */
export function renderLineageTree(toolId, data, context) {
  const path = outputPathOf(toolId);
  const fallbackName = path.split(/[\\/]/).pop().replace(/\.tsv$/i, '');
  const samples = readLineageTable(data, fallbackName);
  if (!samples || !samples.length) {
    hidePlot(toolId, 'lineage-tree');
    return false;
  }
  if (!render(toolId, samples)) return false;

  // What the sibling files add: whether a sample is mixed, and what it resists.
  const token = path;
  sidecars(path, context?.outputSets).then(extra => {
    if (outputPathOf(toolId) !== token) return;     // the panel moved on
    let changed = false;
    for (const sample of samples) {
      const mix = extra.mixture.get(sample.name);
      if (mix && mix.mixed !== sample.mixed) {
        sample.mixed = mix.mixed;
        sample.evidence = mix.evidence;
        changed = true;
      }
      if (extra.resistance.has(sample.name)) {
        sample.resistant = extra.resistance.get(sample.name);
        changed = true;
      }
    }
    if (changed) render(toolId, samples);
  }).catch(() => { /* the plot stands on the table alone */ });

  return true;
}
