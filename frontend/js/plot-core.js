// ============================================================================
// Shared pieces for the result plots
// ============================================================================
//
// The three result plots (lineage tree, mutation map, genome ring) are drawn as
// plain SVG rather than with the chart library: none of them is a bar, a line
// or a doughnut, and all three need labels placed against real coordinates.
//
// Everything here is theme-aware through CSS variables, so a plot follows the
// app's light and dark surfaces without being redrawn.

import { lineageColors } from './config.js';
import { escapeHtml } from './utils.js';

/** Where a plot lives inside a tool's visualization panel. */
export function plotHost(toolId, key, { title = '', subtitle = '' } = {}) {
  const panel = document.getElementById(`${toolId}-visualization`);
  const content = panel?.querySelector('.visualization-content');
  if (!content) return null;

  let host = content.querySelector(`.result-plot[data-plot="${key}"]`);
  if (!host) {
    host = document.createElement('figure');
    host.className = 'result-plot';
    host.dataset.plot = key;
    host.innerHTML = `
      <figcaption class="result-plot-head">
        <h4 class="result-plot-title"></h4>
        <p class="result-plot-sub"></p>
      </figcaption>
      <div class="result-plot-body"></div>
      <div class="result-plot-foot"></div>`;
    content.prepend(host);
  }
  host.querySelector('.result-plot-title').textContent = title;
  const sub = host.querySelector('.result-plot-sub');
  sub.textContent = subtitle;
  sub.classList.toggle('hidden', !subtitle);
  host.classList.remove('hidden');
  return {
    host,
    body: host.querySelector('.result-plot-body'),
    foot: host.querySelector('.result-plot-foot'),
  };
}

/** Take a plot off the screen without disturbing the rest of the panel. */
export function hidePlot(toolId, key) {
  const panel = document.getElementById(`${toolId}-visualization`);
  panel?.querySelector(`.result-plot[data-plot="${key}"]`)?.remove();
}

/** The app's own lineage colour, or a neutral grey for a label it does not know. */
export function lineageColour(lineage) {
  return lineageColors[String(lineage || '').trim()] || '#a1a1aa';
}

/**
 * A darker step of the same hue, for the outline of a mark.
 * Several lineage colours are very light (L7 yellow, A2 aqua), and a fill alone
 * would disappear against the light surface.
 */
export function darken(hex, k = 0.62) {
  const m = /^#?([0-9a-f]{6})$/i.exec(String(hex || ''));
  if (!m) return '#52525b';
  const n = parseInt(m[1], 16);
  const r = Math.round(((n >> 16) & 255) * k);
  const g = Math.round(((n >> 8) & 255) * k);
  const b = Math.round((n & 255) * k);
  return `#${((1 << 24) + (r << 16) + (g << 8) + b).toString(16).slice(1)}`;
}

/** Species names the marker paths carry, written the way a paper writes them. */
const SPECIES = {
  M_bovis: 'M. bovis',
  M_caprae: 'M. caprae',
  M_microti: 'M. microti',
  M_orygis: 'M. orygis',
  M_pinnipedii: 'M. pinnipedii',
  M_africanum: 'M. africanum',
  M_canettii: 'M. canettii',
  M_mungi: 'M. mungi',
  M_suricattae: 'M. suricattae',
};

/** True when a label is a species name rather than a sublineage code. */
export function isSpecies(label) {
  return Object.prototype.hasOwnProperty.call(SPECIES, String(label || '').trim());
}

/** A label as it should read: species in italics, sublineages as they come. */
export function labelSvg(label, cls = '') {
  const key = String(label || '').trim();
  if (isSpecies(key)) {
    return `<tspan class="${cls} rp-species">${escapeHtml(SPECIES[key])}</tspan>`;
  }
  return `<tspan class="${cls}">${escapeHtml(key)}</tspan>`;
}

/** Plain text of the same label, for a tooltip or a table cell. */
export function labelText(label) {
  const key = String(label || '').trim();
  return SPECIES[key] || key;
}

/** An SVG element that scales with its container. */
export function svg(width, height, inner, { label = '' } = {}) {
  return `<svg class="rp-svg" viewBox="0 0 ${width} ${height}" width="100%"
               preserveAspectRatio="xMinYMin meet" role="img"
               aria-label="${escapeHtml(label)}">${inner}</svg>`;
}

/** A hover tooltip for a mark, which keyboard focus shows too. */
export function tip(text) {
  return `<title>${escapeHtml(text)}</title>`;
}

/** The legend of a plot: a mark, a name, and nothing that depends on colour alone. */
export function legend(items) {
  return `<ul class="rp-legend">${items.map(item => `
    <li class="rp-legend-item">
      <span class="rp-legend-mark">${item.mark}</span>
      <span class="rp-legend-label">${escapeHtml(item.label)}</span>
    </li>`).join('')}</ul>`;
}

/**
 * The table view every plot ships with, so no value is reachable only by
 * hovering a mark. Collapsed by default: the plot is the thing being read.
 */
export function tableView(caption, headers, rows) {
  if (!rows.length) return '';
  return `
    <details class="rp-table">
      <summary>${escapeHtml(caption)}</summary>
      <div class="rp-table-scroll">
        <table>
          <thead><tr>${headers.map(h => `<th scope="col">${escapeHtml(h)}</th>`).join('')}</tr></thead>
          <tbody>${rows.map(row => `<tr>${row.map(cell =>
            `<td>${escapeHtml(String(cell ?? ''))}</td>`).join('')}</tr>`).join('')}</tbody>
        </table>
      </div>
    </details>`;
}

/** Column index by name, case and spacing ignored. */
export function colIndex(headers, ...names) {
  const want = names.map(n => n.toLowerCase().replace(/[\s_:]/g, ''));
  return (headers || []).findIndex(h =>
    want.includes(String(h || '').trim().toLowerCase().replace(/[\s_:]/g, '')));
}

/** A cell as trimmed text. */
export function cell(row, idx) {
  return idx === -1 ? '' : String(row?.[idx] ?? '').trim();
}

/**
 * The file this table was read from, so a plot can look for the files the tool
 * writes beside it (`_summary.tsv`, `_segments.tsv`).
 */
export function outputPathOf(toolId) {
  const viewer = document.getElementById(`${toolId}-results`);
  return String(viewer?.dataset?.outputPath || '');
}

/** Replace the tail of an output path, the way the tool names its siblings. */
export function siblingPath(path, suffix) {
  const base = String(path || '').replace(/\.tsv$/i, '');
  return base ? `${base}${suffix}` : '';
}
