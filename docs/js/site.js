/* What every page has: the two colour buttons, the search box, copy, switches, zoom and the labels of the charts. */
(() => {
  const root = document.currentScript.dataset.root, html = document.documentElement, $ = (s, e = document) => e.querySelector(s), $$ = (s, e = document) => [...e.querySelectorAll(s)];
  const keep = (k, v) => { try { localStorage.setItem(k, v); } catch { /* private window */ } };
  const make = (tag, attributes = {}, inner = '') => { const e = document.createElement(tag); for (const [k, v] of Object.entries(attributes)) e.setAttribute(k, v); e.innerHTML = inner; return e; };

  const theme = $('#theme'), colours = $('#colours');
  const show = () => { theme.textContent = html.dataset.theme === 'dark' ? 'Light' : 'Dark'; colours.setAttribute('aria-pressed', html.dataset.colours === 'safe'); };
  theme.onclick = () => { html.dataset.theme = html.dataset.theme === 'dark' ? 'light' : 'dark'; keep('pathotypr-theme', html.dataset.theme); show(); };
  colours.onclick = () => { html.dataset.colours = html.dataset.colours === 'safe' ? 'all' : 'safe'; keep('pathotypr-colours', html.dataset.colours); show(); };
  show();

  /* copy */
  document.addEventListener('click', async e => {
    const b = e.target.closest('.copy'); if (!b) return;
    const text = $('code', b.closest('.code')).textContent;
    try { await navigator.clipboard.writeText(text); } catch { const t = make('textarea'); t.value = text; document.body.append(t); t.select(); document.execCommand('copy'); t.remove(); }
    b.textContent = 'Copied'; setTimeout(() => { b.textContent = 'Copy'; }, 1500);
  });

  /* switches */
  const choose = tab => { for (const t of $$('[role=tab]', tab.parentElement)) { const on = t === tab; t.setAttribute('aria-selected', on); t.tabIndex = on ? 0 : -1; const p = document.getElementById(t.getAttribute('aria-controls')); if (p) p.hidden = !on; } };
  for (const list of $$('.switch > .tabs, .tour')) list.addEventListener('click', e => { const t = e.target.closest('[role=tab]'); if (t) choose(t); });
  /* the arrows move between the tabs of any group */
  document.addEventListener('keydown', e => { const t = e.target.closest?.('[role=tab]'), d = { ArrowRight: 1, ArrowLeft: -1, ArrowDown: 1, ArrowUp: -1 }[e.key]; if (!t || !d || (/Up|Down/.test(e.key) && !t.closest('.tour'))) return; e.preventDefault(); const all = $$('[role=tab]', t.parentElement), n = all[(all.indexOf(t) + d + all.length) % all.length]; n.click(); n.focus(); });

  /* zoom */
  const zoom = make('dialog', { class: 'zoom', 'aria-label': 'Figure' }, '<button type="button" class="step-button">Close</button><div></div>'); document.body.append(zoom);
  $('button', zoom).onclick = () => zoom.close(); zoom.onclick = e => { if (e.target === zoom) zoom.close(); }; zoom.onclose = () => { if (zoom.open) return; document.body.append(tip); $('div', zoom).replaceChildren(); };
  document.addEventListener('click', e => {
    const b = e.target.closest('.zoom-button'); if (!b) return;
    const pic = b.closest('.pic'), img = `img.only-${html.dataset.theme === 'dark' ? 'dark' : 'light'}`, what = $(`.screen:not([hidden]) ${img}`, pic) || $(img, pic) || $('svg', pic), copy = what.cloneNode(true);
    copy.removeAttribute('style'); copy.classList.remove('only-light', 'only-dark'); copy.style.setProperty('--w', `${what.viewBox?.baseVal.width || what.getAttribute('width')}px`); $('div', zoom).replaceChildren(copy); zoom.showModal(); zoom.scrollTo(0, 0);
  });

  /* the label of a mark: its name and its number */
  const tip = make('div', { id: 'tip', role: 'status' }); document.body.append(tip);
  const point = e => {
    const mark = e.target.closest?.('[data-tip]'); if (!mark) return tip.classList.remove('on');
    if (zoom.open) zoom.append(tip); else document.body.append(tip);
    const [name, value] = mark.dataset.tip.split('|'); tip.replaceChildren(make('b'), document.createTextNode(name)); tip.firstChild.textContent = value;
    tip.classList.add('on'); const w = tip.offsetWidth, h = tip.offsetHeight;
    tip.style.left = `${Math.max(6, Math.min(innerWidth - w - 6, e.clientX - w / 2))}px`; tip.style.top = `${e.clientY - h - 14 < 4 ? e.clientY + 18 : e.clientY - h - 14}px`;
  };
  document.addEventListener('pointermove', point); document.addEventListener('pointerdown', point);

  /* menu on a phone, and the part of the page that is on the screen */
  const menu = $('.menu-button'); if (menu) menu.onclick = () => menu.setAttribute('aria-expanded', $('.side').classList.toggle('open'));
  const toc = $$('.toc a');
  if (toc.length) {
    const parts = toc.map(a => document.getElementById(decodeURIComponent(a.hash.slice(1))));
    const mark = () => { let i = parts.findLastIndex(p => p.getBoundingClientRect().top < 130); if (innerHeight + scrollY > document.body.scrollHeight - 4) i = parts.length - 1; toc.forEach((a, k) => a.classList.toggle('now', k === Math.max(i, 0))); };
    addEventListener('scroll', mark, { passive: true }); mark();
  }
  const open = () => { const d = location.hash && document.getElementById(decodeURIComponent(location.hash.slice(1))); if (d?.tagName === 'DETAILS') d.open = true; };
  addEventListener('hashchange', open); open();

  /* search */
  const box = make('dialog', { class: 'search', 'aria-label': 'Search' }, '<input type="search" placeholder="Search: --min-depth, mixture, gff, resistance" aria-label="Search the documentation" autocomplete="off" spellcheck="false"><ol></ol><p>Write a word, an option or the name of a file.</p>'); document.body.append(box);
  const input = $('input', box), list = $('ol', box), help = $('p', box); let now = 0;
  const load = () => (window.SEARCH ? Promise.resolve() : new Promise((ok, no) => { const s = make('script', { src: `${root}js/search-index.js` }); s.onload = ok; s.onerror = no; document.head.append(s); }));
  const escape = s => s.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);
  const find = q => {
    const words = q.toLowerCase().split(/\s+/).filter(Boolean); if (!words.length) return [];
    return window.SEARCH.map(d => { const t = d.t.toLowerCase(), p = d.p.toLowerCase(), x = d.x.toLowerCase(); let n = 0; for (const w of words) { const a = (t === w ? 30 : t.startsWith(w) ? 14 : t.includes(w) ? 10 : 0) + (p === w ? 8 : p.includes(w) ? 3 : 0) + Math.min(x.split(w).length - 1, 4); if (!a) return null; n += a; } return [n, d]; }).filter(Boolean).sort((a, b) => b[0] - a[0]).slice(0, 12).map(x => x[1]);
  };
  const draw = () => {
    const q = input.value.trim(), words = q.toLowerCase().split(/\s+/).filter(Boolean), hits = find(q); now = 0;
    list.innerHTML = hits.map((d, i) => { const at = Math.max(0, d.x.toLowerCase().indexOf(words[0]) - 40), cut = d.x.slice(at, at + 130), re = new RegExp(`(${words.map(w => escape(w).replace(/[.*+?^${}()|[\]\\]/g, '\\$&')).join('|')})`, 'gi'); return `<li><a href="${root}${d.u}"${i ? '' : ' class="now"'}><b>${escape(d.p === d.t ? d.t : `${d.p}: ${d.t}`)}</b>${at ? '... ' : ''}${escape(cut).replace(re, '<mark>$1</mark>')}</a></li>`; }).join('');
    help.hidden = hits.length > 0; help.textContent = q ? 'Nothing found. Try a shorter word.' : 'Write a word, an option or the name of a file.';
  };
  const search = async (q = '') => { if (!box.open) box.showModal(); input.value = q; input.focus(); await load(); draw(); };
  $('#look').onclick = () => search(); input.oninput = draw; box.onclick = e => { if (e.target === box || e.target.closest('a')) box.close(); };
  input.onkeydown = e => { const all = $$('a', list); if (e.key === 'Enter' && all[now]) { e.preventDefault(); all[now].click(); } const d = { ArrowDown: 1, ArrowUp: -1 }[e.key]; if (d && all.length) { e.preventDefault(); all[now].classList.remove('now'); now = (now + d + all.length) % all.length; all[now].classList.add('now'); all[now].scrollIntoView({ block: 'nearest' }); } };
  addEventListener('keydown', e => { if ((e.key === '/' && !/INPUT|TEXTAREA|SELECT/.test(document.activeElement.tagName)) || (e.key === 'k' && (e.metaKey || e.ctrlKey))) { e.preventDefault(); search(); } });
  const form = $('#find'); if (form) form.onsubmit = e => { e.preventDefault(); search($('input', form).value); };
})();
