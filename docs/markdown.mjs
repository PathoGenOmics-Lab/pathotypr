/* The small Markdown of these pages: titles, lists, tables, code, notes, switches and the {{pieces}} of build.mjs. */
import { esc } from './figures/kit.mjs';

const slug = s => s.toLowerCase().replace(/<[^>]+>|&[a-z]+;/g, '').replace(/`/g, '').replace(/[^\p{L}\p{N}\s_-]/gu, '').trim().replace(/\s+/g, '-');

export function inline(s) {
  const kept = [];
  const keep = html => `\u0001${kept.push(html) - 1}\u0001`;
  return s
    .replace(/`([^`]+)`/g, (_, x) => keep(`<code>${esc(x)}</code>`))
    .replace(/<\/?[a-z][^>]*>/gi, x => keep(x))
    .replace(/&(?![a-z]+;)/g, '&amp;').replace(/</g, '&lt;')
    .replace(/\[([^\]]+)\]\(([^)\s]+)\)/g, (_, t, u) => `${keep(`<a href="${esc(u)}"${/^https?:/.test(u) ? ' rel="noopener"' : ''}>`)}${t}${keep('</a>')}`)
    .replace(/\*\*([^*]+)\*\*/g, '<b>$1</b>').replace(/\*([^*]+)\*/g, '<i>$1</i>').replace(/\bk-mers?\b/g, '<span class="nb">$&</span>')
    .replace(/\u0001(\d+)\u0001/g, (_, i) => kept[i]);
}

export function code(text, lang) {
  let html = esc(text);
  if (lang === 'bash') {
    if (/^\s*#/m.test(text)) throw new Error(`The terminal of a Mac does not take a comment that is pasted. Write it outside the command:\n${text}`);
    html = html.replace(/(^|\s)(--?[a-zA-Z][\w-]*)/g, '$1<span class="f">$2</span>').replace(/^(\s*)(pathotypr)\b/gm, '$1<span class="p">$2</span>');
  }
  if (lang !== 'prose') html = html.replace(/^.+$/gm, '<i>$&</i>'); // each line is a box, so that it can go below the button
  return `<div class="code"><pre${lang === 'prose' ? ' class="prose"' : ''} tabindex="0"><button type="button" class="copy">Copy</button><code>${html}</code></pre></div>`;
}

const cells = l => l.trim().replace(/^\||\|$/g, '').split(/(?<!\\)\|/).map(x => x.trim().replace(/\\\|/g, '|'));
function table(rows) {
  const head = cells(rows[0]), right = cells(rows[1]).map(x => /-:$/.test(x)), td = (t, x, i) => `<${t}${right[i] ? ' class="n"' : ''}>${inline(x)}</${t}>`;
  return `<div class="table"><table><thead><tr>${head.map((x, i) => td('th', x, i)).join('')}</tr></thead><tbody>${rows.slice(2).map(r => `<tr>${cells(r).map((x, i) => td('td', x, i)).join('')}</tr>`).join('')}</tbody></table></div>`;
}

let count = 0;
export function markdown(source, { piece, headings = [] }) {
  const lines = source.split('\n'), out = [];
  const inner = text => markdown(text, { piece, headings });
  /* the lines of a block that closes with the same number of colons */
  const block = (i, fence) => { const body = []; while (i < lines.length && lines[i].trim() !== fence) body.push(lines[i++]); return [body, i + 1]; };
  let i = 0;
  while (i < lines.length) {
    const l = lines[i]; let m;
    if (!l.trim()) i++;
    else if ((m = l.match(/^```(\w*)/))) { const body = []; i++; while (!/^```/.test(lines[i])) body.push(lines[i++]); i++; out.push(code(body.join('\n'), m[1])); }
    else if ((m = l.match(/^(:{3,})(note|warn|switch)\s*(.*)$/))) {
      const [body, next] = block(i + 1, m[1]); i = next;
      if (m[2] === 'switch') {
        const parts = []; for (const x of body) { const t = x.match(/^=== (.+)/); if (t) parts.push([t[1], []]); else if (parts.length) parts.at(-1)[1].push(x); }
        const id = `s${++count}`;
        out.push(`<div class="switch"><div class="tabs" role="tablist">${parts.map(([t], k) => `<button type="button" role="tab" id="${id}-${k}" aria-controls="${id}-p${k}" aria-selected="${!k}"${k ? ' tabindex="-1"' : ''}>${inline(t)}</button>`).join('')}</div>${parts.map(([, b], k) => `<div class="panel" role="tabpanel" id="${id}-p${k}" aria-labelledby="${id}-${k}"${k ? ' hidden' : ''}>${inner(b.join('\n'))}</div>`).join('')}</div>`);
      } else out.push(`<div class="note${m[2] === 'warn' ? ' warn' : ''}">${inner(m[3] ? [`<b>${m[3]}</b> ${body[0] || ''}`, ...body.slice(1)].join('\n') : body.join('\n'))}</div>`);
    } else if ((m = l.match(/^(#{2,4}) (.+?)(?:\s*\{#([\w-]+)((?: [\w-]+)*)\})?$/))) {
      const level = m[1].length, id = m[3] || slug(m[2]), old = (m[4] || '').trim().split(' ').filter(Boolean).map(x => `<span id="${x}"></span>`).join(''); // {#name old-name}: links to the old name still work
      headings.push({ level, id, title: m[2].replace(/[`*]/g, ''), at: out.length });
      out.push(`<h${level} id="${id}">${old}${inline(m[2])}<a class="anchor" href="#${id}" aria-label="Link to this part">#</a></h${level}>`); i++;
    } else if ((m = l.match(/^\{\{(.+)\}\}$/))) { out.push(piece(m[1])); i++; }
    else if (/^\|/.test(l)) { const rows = []; while (i < lines.length && /^\|/.test(lines[i])) rows.push(lines[i++]); out.push(table(rows)); }
    else if ((m = l.match(/^(?:- |\d+\. )/))) {
      const ordered = /^\d/.test(l), items = [], start = ordered ? /^\d+\. / : /^- /;
      while (i < lines.length && (start.test(lines[i]) || /^ {2,}\S/.test(lines[i]))) { if (start.test(lines[i])) items.push(lines[i].replace(start, '')); else items[items.length - 1] += ` ${lines[i].trim()}`; i++; }
      out.push(`<${ordered ? 'ol' : 'ul'}>${items.map(x => `<li>${inline(x)}</li>`).join('')}</${ordered ? 'ol' : 'ul'}>`);
    } else if ((m = l.match(/^\?\? (.+?)(?:\s*\{#([\w-]+)\})?$/))) {
      const body = []; i++; while (i < lines.length && (/^ {2}/.test(lines[i]) || (!lines[i].trim() && /^ {2}/.test(lines[i + 1] || '')))) body.push(lines[i++].slice(2));
      const id = m[2] || slug(m[1]); headings.push({ level: 9, id, title: m[1].replace(/[`*]/g, ''), at: out.length });
      out.push(`<details id="${id}"><summary>${inline(m[1])}</summary>${inner(body.join('\n'))}</details>`);
    } else if (/^<(?!\/?(?:b|i|a|code|span|small|kbd)\b)/.test(l)) { const body = []; while (i < lines.length && lines[i].trim()) body.push(lines[i++]); out.push(body.join('\n')); }
    else { const body = []; while (i < lines.length && lines[i].trim() && !/^(#{2,4} |```|:::|\||- |\d+\. |\{\{|\?\? )/.test(lines[i])) body.push(lines[i++]); out.push(`<p>${inline(body.join(' '))}</p>`); }
  }
  return out.join('\n');
}
