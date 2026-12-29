/* The three tools of the first page: the command builder, the metro map and the marker step by step. */
import { STATIONS } from './stations.js';
import { panel } from './marker.js';
import { CASES as LIST, trail } from './steps.js';
import { CAR, car } from './kit.js';
import { calm, enter, play } from './motion.js';
import CASES from './cases.js';

const $ = (s, e = document) => e.querySelector(s), $$ = (s, e = document) => [...e.querySelectorAll(s)];
const phone = matchMedia('(max-width: 700px)');
const escape = s => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');

/* ---- the command builder ---- */
const maker = $('#maker');
if (maker) {
  const LP = 'pathotypr_lineage_markers_v1.0.2.tsv', RP = 'pathotypr_dr_markers_ancestor_v1.0.2.tsv', REF = 'MTB_ancestor_reference.fasta', MODEL = 'pathotypr_rf_model_v1.0.2.pathotypr';
  const zenodo = '<a href="https://doi.org/10.5281/zenodo.19210043">Zenodo</a>', ancestor = '<a href="https://zenodo.org/records/3497110">Zenodo, the MTBC ancestor</a>';
  const HAVE = { assembly: ['An assembly', 'FASTA, one or many contigs'], reads: ['Reads', 'FASTQ, single or paired'], known: ['Genomes with known lineage', 'FASTA with the lineage in each name'] };
  const WANT = {
    assembly: { lineage: ['Its lineage', 'and the markers that prove it'], resistance: ['Its resistance markers', 'from the WHO catalogue'], model: ['Its lineage, with a model', 'no panel and no reference needed'], broken: ['If a gene lost its function', 'a frameshift or a premature stop'] },
    reads: { lineage: ['Its lineage', 'and if there is more than one strain'], resistance: ['Its resistance markers', 'from the WHO catalogue'], closest: ['The closest genome', 'to choose a reference'], broken: ['If a gene lost its function', 'the frameshifts that a read spans'] },
    known: { train: ['Nothing yet, I want a model', 'to use later with predict'] },
  };
  const panelOf = w => (w === 'resistance' ? RP : LP);
  const RUN = {
    assembly: w => (w === 'broken' ? { page: 'lof', cmd: `pathotypr lof \\\n  -l genomes.tsv \\\n  -g genes.tsv \\\n  -r ${REF} \\\n  -o run1`, read: ['run1_lof.tsv', 'one row for each gene of each sample, with its verdict'], need: [['genomes.tsv', 'a line for each sample: its name, a tab, its FASTA'], ['genes.tsv', 'a line for each gene: name, start, end and strand'], [REF, ancestor]] }
      : w === 'model' ? { page: 'predict', cmd: `pathotypr predict \\\n  -i sample.fasta \\\n  -m ${MODEL} \\\n  -o sample_prediction.tsv`, read: ['sample_prediction.tsv', 'one row for each sequence, with the lineage and the confidence'], need: [[MODEL, zenodo]] }
      : { page: 'classify', cmd: `pathotypr classify \\\n  -l genomes.tsv \\\n  -m ${panelOf(w)} \\\n  -r ${REF} \\\n  -o ${w}`, read: [`${w}_summary.tsv`, 'one row for each sample'], need: [['genomes.tsv', 'a line for each sample: its name, a tab, its FASTA'], [panelOf(w), zenodo], [REF, ancestor]] }),
    reads: w => (w === 'broken' ? { page: 'lof', cmd: `pathotypr lof \\\n  -q sample_R1.fastq.gz sample_R2.fastq.gz \\\n  -g genes.tsv \\\n  -r ${REF} \\\n  -o run1`, read: ['run1_lof.tsv', 'one row for each gene, with its verdict'], need: [['genes.tsv', 'a line for each gene: name, start, end and strand'], [REF, ancestor]] }
      : w === 'closest' ? { page: 'match', cmd: 'pathotypr match \\\n  -i sample_R1.fastq.gz sample_R2.fastq.gz \\\n  -r genomes.fasta \\\n  -o match.tsv', read: ['match.tsv', 'the closest genome and its score'], need: [['genomes.fasta', 'your candidate genomes, all in one FASTA']] }
      : { page: 'split-fastq', cmd: `pathotypr split-fastq \\\n  -i sample_R1.fastq.gz sample_R2.fastq.gz \\\n  -m ${panelOf(w)} \\\n  -r ${REF} \\\n  -o ${w}`, read: [`${w}_summary.tsv`, 'one row for each sample'], need: [[panelOf(w), zenodo], [REF, ancestor]] }),
    known: () => ({ page: 'train', cmd: 'pathotypr train \\\n  -i labelled_genomes.fasta \\\n  -o model.pathotypr.zst', read: ['model.pathotypr.zst', 'the model that predict needs'], need: [['labelled_genomes.fasta', 'each name starts with the lineage: &gt;L4 sample_01']] }),
  };
  /* the same work in the desktop app: the window, and what to do in it */
  const save = '<b>Save As</b> asks where to save the results.', run = 'Press <b>Run</b>. When it ends, press <b>Visualize</b> to see the charts.';
  const APP = {
    assembly: w => (w === 'broken' ? null : w === 'model' ? ['Predict', ['Press <b>MTBC Model</b>. It downloads the model.', 'Drop your genomes on <b>FASTA to Classify</b>.', save, run]] : ['Classify', [`Press <b>${w === 'resistance' ? 'DR' : 'Lineage'} Markers</b>. It downloads the panel and the reference.`, 'In <b>Input Genomes</b>, choose <b>Sample List</b> and drop your list: a line for each sample, with its name, a tab and its FASTA. Complete genomes, with one sequence in each file, can go straight to <b>FASTA Files</b>.', save, run]]),
    reads: w => (w === 'broken' ? null : w === 'closest' ? ['Match Ref', ['Drop your candidate genomes, all in one FASTA, on <b>References</b>.', 'Drop your reads on <b>Input Reads</b>.', save, run]] : ['Split FASTQ', [`Press <b>${w === 'resistance' ? 'DR' : 'Lineage'} Markers</b>. It downloads the panel and the reference.`, 'Drop your files on <b>Input Reads</b>. The pairs are found by their names.', save, run]]),
    known: () => ['Train Model', ['Drop your FASTA on <b>Input Data</b>. Each name starts with the lineage: <code>&gt;L4_sample01</code>', '<b>Save As</b> asks where to save the model.', 'Press <b>Run</b>.']],
  };
  const state = { have: 'assembly', want: 'lineage', nested: false, excel: false, where: 'terminal' };
  const pick = (key, all) => Object.entries(all).map(([k, [b, s]]) => `<button type="button" class="pick" data-${key}="${k}" aria-pressed="${state[key] === k}"><b>${b}</b><small>${s}</small></button>`).join('');
  const draw = () => {
    if (!WANT[state.have][state.want]) state.want = Object.keys(WANT[state.have])[0];
    $('[data-step=have]', maker).innerHTML = pick('have', HAVE); $('[data-step=want]', maker).innerHTML = pick('want', WANT[state.have]);
    const r = RUN[state.have](state.want), nested = /classify|split/.test(r.page) && state.want === 'lineage', excel = !/train|lof/.test(r.page);
    const cmd = r.cmd + (nested && state.nested ? ' \\\n  --nested-classification' : '') + (excel && state.excel ? ' \\\n  --excel' : '');
    const coloured = escape(cmd).replace(/(\s)(--?[a-z][\w-]*)/g, '$1<span class="f">$2</span>').replace(/^pathotypr/, '<span class="p">pathotypr</span>').replace(/^.+$/gm, '<i>$&</i>');
    const tabs = `<div class="tabs" role="tablist" aria-label="Where">${[['terminal', 'In the terminal'], ['app', 'In the desktop app']].map(([k, t]) => `<button type="button" role="tab" data-where="${k}" aria-selected="${state.where === k}"${state.where === k ? '' : ' tabindex="-1"'}>${t}</button>`).join('')}</div>`;
    const where = APP[state.have](state.want);
    if (state.where === 'app' && !where) { $('[data-step=out]', maker).innerHTML = `${tabs}<p class="limits">The app you download does not have <code>lof</code> yet, because it is newer than the published version. Use the terminal, build the app from source, or <a href="lof/">read about it</a>.</p>`; return; }
    if (state.where === 'app') { const [name, steps] = where; $('[data-step=out]', maker).innerHTML = `${tabs}<ol class="steps"><li>Open the app and go to <b>${name}</b>, in the menu on the left.</li>${steps.map(x => `<li>${x}</li>`).join('')}</ol><p><a href="gui/">All about the app</a></p>`; return; }
    $('[data-step=out]', maker).innerHTML = `${tabs}<div class="code"><pre tabindex="0"><button type="button" class="copy">Copy</button><code>${coloured}</code></pre></div>
${nested ? `<label><input type="checkbox" data-option="nested"${state.nested ? ' checked' : ''}> Give the sublineage too</label>` : ''}${excel ? `<label><input type="checkbox" data-option="excel"${state.excel ? ' checked' : ''}> Write Excel files as well</label>` : ''}
<dl class="files"><dt>You need</dt><dd>${r.need.map(([f, from]) => `<code>${f}</code> (${from})`).join('<br>')}</dd><dt>Then read</dt><dd><code>${r.read[0]}</code>, ${r.read[1]}</dd></dl><p><a href="${r.page}/">All about ${r.page}</a></p>`;
  };
  maker.addEventListener('click', e => { const b = e.target.closest('.pick'); if (!b) return; const key = b.dataset.have ? 'have' : 'want'; state[key] = b.dataset[key]; draw(); $(`[data-${key}=${state[key]}]`, maker).focus(); });
  maker.addEventListener('click', e => { const b = e.target.closest('[data-where]'); if (!b) return; state.where = b.dataset.where; draw(); $(`[data-where=${state.where}]`, maker).focus(); });
  maker.addEventListener('change', e => { const o = e.target.dataset.option; if (o) { state[o] = e.target.checked; draw(); $(`[data-option=${o}]`, maker).focus(); } });
  for (const b of $$('[data-try]')) b.addEventListener('click', () => { [state.have, state.want] = b.dataset.try.split(' '); draw(); $('#start').scrollIntoView(); });
  draw();
}

/* ---- the metro map ---- */
const map = $('.metro-box');
if (map) {
  const svg = $('svg.metro', map), stop = $('.stop', map), root = stop.dataset.root; let line = null, now = 0;
  /* The trains go along their lines by themselves and stop at every station, where the drawing moves. When the reader
     opens a station, the trains of its lines go there and wait. */
  const PACE = 0.12, SLOW = 480, STOP = 1500, STAY = 9000, HOME = 60;
  const trains = $$('.train', svg).map((g, i) => {
    const key = g.dataset.train, way = $(`.ln[data-line=${key}] .way`, svg), total = way.getTotalLength(), points = Array.from({ length: Math.floor(total / 3) + 1 }, (_, k) => way.getPointAtLength(k * 3)), end = at => $(`.end[data-at=${at}][data-lines~="${key}"]`, svg);
    const nearest = s => { let best = 0, d = Infinity; points.forEach((p, k) => { const e = Math.hypot(p.x - s.x, p.y - s.y); if (e < d) { d = e; best = k * 3; } }); return best; };
    const stops = [{ l: HOME, g: end('first') }, ...STATIONS.filter(s => s.on.includes(key)).map(s => ({ l: nearest(s) + CAR, n: s.n, g: $(`.st[data-st="${s.n}"]`, svg) })), { l: total, g: end('last') }];
    return { key, cars: [...g.children].reverse(), points, stops, at: HOME, stop: 0, trip: null, back: null, until: [900, 3400, 200, 2300, 1500][i] };
  });
  const point = (t, l) => { const k = Math.max(0.4, l / 3), i = Math.min(t.points.length - 2, Math.floor(k)), a = t.points[i], b = t.points[i + 1], x = Math.min(1, k - i); return [a.x + (b.x - a.x) * x, a.y + (b.y - a.y) * x]; };
  const place = (t, l) => { t.at = l; t.cars.forEach((car, i) => { const s = l - i * CAR, [x, y] = point(t, s), [u, v] = point(t, s + 5), [q, r] = point(t, s - 5); car.setAttribute('transform', `translate(${x.toFixed(2)} ${y.toFixed(2)}) rotate(${((Math.atan2(v - r, u - q) * 180) / Math.PI).toFixed(1)})`); }); };
  const fade = (t, v) => { for (const car of t.cars) if (v < 1) car.setAttribute('opacity', v.toFixed(2)); else car.removeAttribute('opacity'); };
  /* from one stop to another: it starts slowly, goes at its pace and stops slowly */
  const go = (t, stop, called) => { const from = t.at, to = t.stops[stop].l, d = Math.abs(to - from), time = called ? Math.min(1700, 420 + d * 1.9) : d / PACE + SLOW; t.trip = { from, to, time, soft: Math.min(0.5, called ? 0.5 : SLOW / time), start: clock, called }; t.stop = stop; t.back = null; fade(t, 1); };
  const soft = (x, r) => { const v = 1 / (1 - r); return x >= 1 ? 1 : x < r ? (v * x * x) / (2 * r) : x < 1 - r ? v * (x - r / 2) : 1 - (v * (1 - x) ** 2) / (2 * r); };
  let clock = 0, last = 0, frame = 0, going = false, seen = false;
  const tick = dt => {
    clock += dt;
    for (const t of trains) {
      if (t.trip) {
        const { from, to, time, soft: r, start, called } = t.trip, x = (clock - start) / time; place(t, from + (to - from) * soft(x, r));
        if (x >= 1) { const g = t.stops[t.stop].g; t.trip = null; t.until = clock + (called ? STAY : STOP); if (!line || g.classList.contains('on')) play(g); }
      } else if (t.back !== null) { // from the last stop to the first one
        const x = (clock - t.back) / 380; if (x < 1) fade(t, 1 - x); else { if (t.at !== HOME) { place(t, HOME); t.stop = 0; if (!line || line === t.key) play(t.stops[0].g); } fade(t, Math.min(1, x - 1)); if (x > 2) { t.back = null; t.until = clock + 1100; } }
      } else if (going && clock > t.until) { if (t.stop === t.stops.length - 1) t.back = clock; else go(t, t.stop + 1); }
    }
  };
  const loop = time => { tick(last ? Math.min(50, time - last) : 0); last = time; frame = seen && (going || trains.some(t => t.trip || t.back !== null)) ? requestAnimationFrame(loop) : 0; };
  const wake = () => { if (!frame && seen) { last = 0; frame = requestAnimationFrame(loop); } };
  const ride = (key, s) => { const t = trains.find(x => x.key === key), i = t.stops.findIndex(x => x.n === s.n); if (calm.matches) { t.stop = i; return place(t, t.stops[i].l); } go(t, i, true); wake(); };
  new IntersectionObserver(([e]) => { seen = e.isIntersecting; wake(); }).observe(svg);
  const button = document.createElement('button'); button.type = 'button';
  const set = on => { going = on; button.textContent = on ? 'Stop the trains' : 'Run the trains'; wake(); };
  button.onclick = () => set(!going);
  const motion = () => { if (calm.matches) { button.remove(); set(false); for (const t of trains) { t.trip = t.back = null; fade(t, 1); } } else { $('.tools', map.closest('.pic')).prepend(button); set(true); } };
  calm.addEventListener('change', motion); motion();
  const along = () => STATIONS.filter(s => !line || s.on.includes(line));
  const show = (s, focus, still) => {
    const all = along(); now = Math.max(0, all.indexOf(s)); const x = all[now];
    for (const g of $$('.st', svg)) g.classList.toggle('now', +g.dataset.st === x.n);
    $('.num', stop).textContent = x.n; $('div', stop).innerHTML = `<h3>${x.name}</h3><p>${x.say} <a href="${root}${x.to}">Read more</a></p><span class="lines">${x.on.join(', ')}</span>`;
    if (!still) for (const key of line ? [line] : x.on) ride(key, x);
    $('[data-go="-1"]', stop).disabled = !now; $('[data-go="1"]', stop).disabled = now === all.length - 1;
    if (focus) { const scroll = $('.metro-scroll', map), at = (x.x / 1400) * svg.getBoundingClientRect().width; if (scroll.scrollWidth > scroll.clientWidth) scroll.scrollTo({ left: at - scroll.clientWidth / 2, behavior: calm.matches ? 'auto' : 'smooth' }); }
  };
  const choose = key => {
    line = line === key ? null : key; svg.classList.toggle('some', !!line);
    for (const g of $$('.ln', svg)) g.classList.toggle('on', g.dataset.line === line);
    for (const g of $$('.st, .end', svg)) g.classList.toggle('on', !!line && g.dataset.lines.split(' ').includes(line));
    for (const b of $$('.metro-lines button', map)) b.setAttribute('aria-pressed', b.dataset.line === line);
    show(along()[0], !!line);
  };
  $('.metro-lines', map).onclick = e => { const b = e.target.closest('button'); if (b) choose(b.dataset.line); };
  svg.addEventListener('click', e => { const s = e.target.closest('.st'), l = e.target.closest('.ln, .lg'); if (s) { const x = STATIONS.find(y => y.n === +s.dataset.st); if (line && !x.on.includes(line)) choose(line); show(x); } else if (l) choose(l.dataset.line); });
  svg.addEventListener('keydown', e => { const s = e.target.closest('.st'); if (s && /^(Enter| )$/.test(e.key)) { e.preventDefault(); s.dispatchEvent(new MouseEvent('click', { bubbles: true })); } });
  for (const g of $$('.st', svg)) { g.setAttribute('role', 'button'); g.setAttribute('aria-label', `Station ${g.dataset.st}: ${STATIONS.find(y => y.n === +g.dataset.st).name}`); }
  for (const l of $$('.ln, .lg', svg)) l.style.cursor = 'pointer';
  $('.walk', stop).onclick = e => { const d = +e.target.dataset?.go; if (d) show(along()[now + d], true); };
  show(STATIONS[0], false, true);
}

/* ---- a marker, step by step ---- */
const follow = $('#follow');
if (follow) {
  let kind = 'assembly', key = 'neighbour', at = 0, steps = [], ready = false;
  /* on a phone the chart is bigger than its window, so it moves to the question that is open */
  const look = (chart, id) => {
    const g = $(`[data-n="${id}"]`, chart); if (!g || (chart.scrollWidth <= chart.clientWidth + 1 && chart.scrollHeight <= chart.clientHeight + 1)) return;
    const a = g.getBoundingClientRect(), b = chart.getBoundingClientRect();
    chart.scrollTo({ left: chart.scrollLeft + a.x - b.x + (a.width - b.width) / 2, top: chart.scrollTop + a.y - b.y + (a.height - b.height) / 2, behavior: ready && !calm.matches ? 'smooth' : 'auto' });
  };
  /* a train of the command goes from the last question to the next one. It is under the cards, so it comes out of one
     and gets into another, and each line and each card lights when the train is there. A small window goes with it */
  const COLOUR = { assembly: 'classify', reads: 'split' }; let trip = 0;
  const light = (g, last) => { g.classList.add('on'); if (!g.dataset.n) return; if (last) g.classList.add('now'); play(g); };
  const travel = (svg, ids, now) => {
    const chart = svg.closest('.chart'), my = ++trip, way = [], marks = [], find = id => $(`[data-n="${id}"], [data-e="${id}"]`, svg); let long = 0, train = $('.rider', svg);
    const add = (x, y) => { const q = way.at(-1); if (q) long += Math.hypot(x - q[0], y - q[1]); way.push([x, y, long]); };
    for (const g of ids.map(find)) {
      if (g.dataset.n) { marks.push([long, g]); continue; }
      const line = $('path', g), total = line.getTotalLength(), n = Math.ceil(total / 5), p = l => line.getPointAtLength(l), a = p(0), b = p(1);
      if (!way.length) add(a.x - (b.x - a.x) * 37, a.y - (b.y - a.y) * 37);
      marks.push([long, g]); for (let i = 0; i <= n; i++) { const q = p((i / n) * total); add(q.x, q.y); }
    }
    if (way.length) { const [a, b] = way.slice(-2), l = Math.hypot(b[0] - a[0], b[1] - a[1]); add(b[0] + ((b[0] - a[0]) / l) * 29, b[1] + ((b[1] - a[1]) / l) * 29); }
    const end = marks.at(-1)[1], pass = s => { while (marks.length && marks[0][0] <= s) { const g = marks.shift()[1]; light(g, g === end); } };
    if (!way.length || calm.matches || !ready) { pass(Infinity); return look(chart, now); }
    if (!train) { train = document.createElementNS('http://www.w3.org/2000/svg', 'g'); train.setAttribute('class', 'rider'); train.innerHTML = `<g>${car(COLOUR[kind], false)}</g><g>${car(COLOUR[kind], true)}</g>`; $('[data-n]', svg).before(train); }
    const [back, front] = train.children, spot = s => { let i = way.findIndex(q => q[2] >= s); i = i < 1 ? 1 : i; const [a, b] = [way[i - 1], way[i]], x = (s - a[2]) / (b[2] - a[2] || 1); return [a[0] + (b[0] - a[0]) * x, a[1] + (b[1] - a[1]) * x, (Math.atan2(b[1] - a[1], b[0] - a[0]) * 180) / Math.PI]; };
    const put = (g, s) => { const [x, y, turn] = spot(s); g.setAttribute('transform', `translate(${x.toFixed(1)} ${y.toFixed(1)}) rotate(${turn.toFixed(1)})`); return [x, y]; };
    const small = chart.scrollWidth > chart.clientWidth + 1 || chart.scrollHeight > chart.clientHeight + 1, size = svg.getBoundingClientRect().width / svg.viewBox.baseVal.width;
    const from = 28, time = Math.min(2300, Math.max(460, (long - from) * 2.9)); let first = 0;
    const move = clock => {
      if (my !== trip) return; first ||= clock; const x = Math.min(1, (clock - first) / time), s = from + (long - from) * (x < 0.5 ? 2 * x * x : 1 - (2 - 2 * x) ** 2 / 2);
      put(back, s - CAR); const [u, v] = put(front, s); train.removeAttribute('visibility'); pass(s + 8);
      if (small) { chart.scrollLeft += (u * size - chart.clientWidth / 2 - chart.scrollLeft) * 0.14; chart.scrollTop += (v * size - chart.clientHeight / 2 - chart.scrollTop) * 0.14; }
      if (x < 1) requestAnimationFrame(move); else { train.setAttribute('visibility', 'hidden'); look(chart, now); }
    };
    requestAnimationFrame(move);
  };
  /* the step that is open. `was` is the one before, when the reader goes forward */
  const draw = was => {
    const s = steps[at], old = steps[was], chart = $(`.chart[data-kind=${kind}]`, follow), svg = $('svg', chart), done = old ? old.on : [];
    for (const x of $$('.chart', follow)) x.hidden = x !== chart;
    svg.classList.add('walked'); $('.rider', svg)?.setAttribute('visibility', 'hidden');
    for (const g of $$('[data-n], [data-e]', svg)) { g.classList.toggle('on', done.includes(g.dataset.n || g.dataset.e)); g.classList.remove('now'); }
    $('.say', follow).innerHTML = `<h3>${escape(s.title)}</h3><p>${escape(s.text)}</p>`;
    $('.bases', follow).innerHTML = panel(CASES[key], { ...s.show, id: 'now', tall: 1, narrow: phone.matches }).svg;
    const [back, next, end] = $$('.walk .step-button', follow); back.disabled = !at; next.disabled = end.disabled = at === steps.length - 1; $('.walk span', follow).textContent = `Step ${at + 1} of ${steps.length}`;
    if (old || !at) travel(svg, s.on.slice(done.length), s.now); else { trip++; for (const id of s.on) $(`[data-n="${id}"], [data-e="${id}"]`, svg).classList.add('on'); $(`[data-n="${s.now}"]`, svg).classList.add('now'); look(chart, s.now); }
    if (old && ready) enter($('.bases svg', follow), Object.keys(s.show).filter(k => !old.show[k]), 260).forEach(a => a.play());
  };
  const choose = k => { key = k; steps = trail(CASES[k]); at = 0; for (const b of $$('.follow-top .pick', follow)) b.setAttribute('aria-pressed', b.dataset.case === k); draw(); };
  const start = k => { kind = k; for (const t of $$('.tabs [role=tab]', follow)) { t.setAttribute('aria-selected', t.dataset.kind === k); t.tabIndex = t.dataset.kind === k ? 0 : -1; } $('.follow-top', follow).innerHTML = LIST[k].map(([id, name]) => `<button type="button" class="pick" data-case="${id}">${name}</button>`).join(''); choose(k === 'reads' ? 'r_neighbour' : 'neighbour'); };
  $('.tabs', follow).onclick = e => { const t = e.target.closest('[role=tab]'); if (t) start(t.dataset.kind); };
  $('.follow-top', follow).onclick = e => { const b = e.target.closest('.pick'); if (b) choose(b.dataset.case); };
  $('.walk', follow).onclick = e => { const d = e.target.dataset?.go; if (!d) return; const was = at; at = d === 'end' ? steps.length - 1 : Math.min(steps.length - 1, Math.max(0, at + +d)); draw(at > was ? was : -1); };
  // paper has no next step: it gets the answer
  let here = 0; addEventListener('beforeprint', () => { here = at; at = steps.length - 1; draw(); }); addEventListener('afterprint', () => { at = here; draw(); });
  start('assembly'); ready = true; phone.addEventListener('change', () => draw(-1));
}
