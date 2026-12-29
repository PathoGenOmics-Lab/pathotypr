/* The typewriter of the first page. It takes the sheet out, puts in a new one and types what pathotypr said of the
   next invented genome. Each base of the DNA that goes in presses the key with its letter. The bacteria have no
   colour while nobody knows what they are, and they take the one of their lineage when it is typed. */
import { strand } from './strand.js';

const svg = document.querySelector('.hero-art'), calm = matchMedia('(prefers-reduced-motion: reduce)');
if (svg) {
  const $$ = s => [...svg.querySelectorAll(s)], $ = s => svg.querySelector(s), numbers = s => s.split(',').map(Number), { exp, max, min, sin, cos } = Math;
  const all = $('[data-said]').dataset, said = JSON.parse(all.said), feed = numbers(all.sheet), slide = numbers(all.slide), PRINT = +all.print, LENGTH = +all.length;
  const sheets = $$('.sheet'), carriage = $('.carriage'), turn = $('.turn'), rule = $('.rule'), hem = $('.hem'), arm = $('.arm'), lever = $('.lever'), dna = $$('.strand path');
  const words = $$('.typed').map(e => ({ e, s: +e.dataset.s, size: +e.getAttribute('font-size'), label: e.textContent })), LINEAGE = 2;
  const box = svg.parentElement, stain = colour => box.style.setProperty('--bug', colour), PLAIN = '#aeb7c6'; words[LINEAGE].e.setAttribute('fill', said[0].colour);
  const keys = $$('.key').map(e => ({ e, letter: e.dataset.k, at: -1e9, y: 0 })), used = {};
  const spools = $$('.spool').map(g => ({ uv: numbers(g.dataset.uv), holes: [...g.children].map(e => ({ e, a: +e.dataset.a })) }));
  const move = (e, x, y) => e.setAttribute('transform', `translate(${x.toFixed(2)} ${y.toFixed(2)})`);

  /* what happens and when, for one sheet: [time, what, ...] in thousandths of a second */
  const OUT = 620, plan = genome => {
    const list = [], lines = words.map((w, i) => [w, i === 0 ? genome.sample : i === 2 ? genome.lineage : i === 4 ? genome.drug : w.label]); let t = OUT + 640, n = 0;
    for (const [i, [w, text]] of lines.entries()) {
      const size = i === 4 && text.length > 9 ? 13.5 : w.size, big = size > 20;
      list.push([t - 330, 'line', PRINT - w.s, i, text, size]);
      for (let k = 0; k < text.length; k++) { t += big ? 190 : 82 + ((n * 37) % 5) * 9; n++; list.push([t, 'type', i, k + 1, 22 - (k + 1) * size * 0.2]); }
      t += big ? 560 : 400; if (!i) list.push([t - 380, 'rule']);
    }
    list.push([t, 'end']); return { list, end: t + 900 };
  };

  /* where every part is now, and where it goes */
  const now = { sheet: 0, x: 0, run: 0 }, to = { sheet: 0, x: 0, run: 0 };
  let clock = 0, first = 0, current = 0, script = null, step = 0, strike = -1e9, back = -1e9, left = said.length, asked = false, state = 'rest', wait = 1500, drawn = -1;
  const letter = () => strand(now.run).letter;
  const show = (i, text, size) => { const w = words[i]; w.e.textContent = text; w.e.setAttribute('font-size', size); if (i === LINEAGE) w.e.setAttribute('fill', said[current].colour); };
  const act = ([, what, ...a]) => {
    if (what === 'line') { [to.sheet] = a; to.x = 22; back = clock; words[a[1]].full = a[2]; words[a[1]].now = a[3]; }
    if (what === 'type') { const [i, k, x] = a, w = words[i], l = letter(), same = keys.filter(q => q.letter === l), key = same[(used[l] = (used[l] || 0) + 1) * 2 % same.length]; show(i, w.full.slice(0, k), w.now); if (i === LINEAGE) stain(said[current].colour); key.at = strike = clock; to.x = x; to.run += 1; }
    if (what === 'rule') rule.style.opacity = 1;
    if (what === 'end') { to.sheet = 0; to.x = 0; }
  };
  const draw = dt => {
    const near = (k, time) => { now[k] += (to[k] - now[k]) * (1 - exp(-dt / time)); if (Math.abs(to[k] - now[k]) < 0.01) now[k] = to[k]; };
    near('x', to.x > now.x ? 85 : 26); near('run', 55); if (state !== 'out') near('sheet', state === 'in' ? 150 : 75);
    for (const s of sheets) move(s, feed[0] * now.sheet, feed[1] * now.sheet);
    hem.setAttribute('opacity', state === 'out' ? 1 : 0); turn.style.opacity = state === 'out' || now.sheet > LENGTH - 24 ? 0 : 1; move(carriage, slide[0] * now.x, slide[1] * now.x);
    for (const k of keys) { const t = clock - k.at, y = t < 45 ? (t / 45) * 5 : t < 190 ? 5 * (1 - (t - 45) / 145) ** 2 : 0; if (y !== k.y) move(k.e, 0, k.y = max(0, y)); }
    // the bar goes up, writes and falls. When nothing is written it stays up, as in the drawing
    const t = clock - strike, up = state !== 'type' ? 1 : t < 34 ? 0.12 + 0.88 * (t / 34) : t < 62 ? 1 : t < 120 ? 1 - 0.88 * ((t - 62) / 58) : 0, [ox, oy] = numbers(arm.dataset.o);
    arm.style.opacity = up > 0.3 ? 1 : 0; arm.setAttribute('transform', `translate(${ox} ${oy}) scale(1 ${max(0.12, up).toFixed(3)}) translate(${-ox} ${-oy})`);
    const b = clock - back, [lx, ly] = numbers(lever.dataset.o); lever.setAttribute('transform', `rotate(${(b < 420 ? -9 * sin((b / 420) * Math.PI) : 0).toFixed(2)} ${lx} ${ly})`);
    if (now.run !== drawn) {
      drawn = now.run; strand(now.run).layers.forEach(([, d], i) => dna[i].setAttribute('d', d));
      for (const { uv: [ux, uy, vx, vy], holes } of spools) for (const { e, a } of holes) { const z = a + now.run * 0.26, c = cos(z) - cos(a), s = sin(z) - sin(a); move(e, ux * c + vx * s, uy * c + vy * s); }
    }
  };
  const tick = dt => {
    clock += dt; const t = clock - first;
    if (state === 'rest') { if (t < wait) return draw(dt); state = 'out'; first = clock; current = (current + 1) % said.length; script = plan(said[current]); step = 0; stain(PLAIN); }
    else if (state === 'out') { const k = min(1, t / OUT); now.sheet = to.sheet = -(LENGTH + 150) * k * k * k; to.x = 22 * k; if (k === 1) { words.forEach((w, i) => show(i, '', w.size)); rule.style.opacity = 0; now.sheet = LENGTH + 4; to.sheet = PRINT - words[0].s; state = 'in'; } }
    else {
      while (step < script.list.length && script.list[step][0] <= t) { state = 'type'; act(script.list[step++]); }
      if (step === script.list.length) state = 'done';
      if (t > script.end) { state = 'rest'; first = clock; wait = 3000; left--; if (asked) tell(); if (!left) stop(); }
    }
    draw(dt);
  };

  /* the sheet that is in the machine, complete and in its place. It never stays half written */
  const settle = () => {
    if (state === 'rest') return;
    for (const [, what, , i, text, size] of script.list) if (what === 'line') show(i, text, size);
    stain(said[current].colour); rule.style.opacity = 1; to.sheet = to.x = 0; state = 'rest'; first = clock; strike = back = -1e9; for (const k of keys) k.at = -1e9;
    draw(1e4);
  };

  /* it runs only while it is on the screen, and it stops by itself after the five genomes */
  let last = 0, frame = 0, running = false, seen = false, paper = false;
  const loop = time => { frame = 0; if (paper) return; tick(last ? min(50, time - last) : 0); last = time; if (running && seen) frame = requestAnimationFrame(loop); };
  const wake = () => { if (!frame && running && seen && !paper) { last = 0; frame = requestAnimationFrame(loop); } };
  const keysBox = document.querySelector('.machine-keys'), round = keysBox.querySelector('.round-key'), big = keysBox.querySelector('.big-key'), heard = keysBox.querySelector('[role=status]');
  const label = () => { const t = running ? 'Stop the typewriter' : 'Start the typewriter'; round.title = t; round.setAttribute('aria-label', t); round.dataset.on = running; };
  const go = n => { left = n; running = true; label(); wake(); };
  const stop = () => { running = false; label(); settle(); };
  const tell = () => { const g = said[current]; asked = false; heard.textContent = `${g.sample}: lineage ${g.lineage}, resistance: ${g.drug.replace(/,/g, ', ')}`; };
  round.onclick = () => { if (running) return stop(); first = clock; wait = 0; go(said.length); };
  // the reader asks for one: it comes at once, and then the machine waits
  big.onclick = () => {
    settle(); if (!calm.matches) { asked = true; first = clock; wait = 0; return go(1); }
    current = (current + 1) % said.length; script = plan(said[current]); state = 'in'; settle(); tell();
  };
  new IntersectionObserver(([e]) => { seen = e.isIntersecting; wake(); }).observe(svg);
  const motion = () => { keysBox.hidden = false; round.hidden = calm.matches; if (calm.matches) return stop(); go(said.length); };
  calm.addEventListener('change', motion); motion();
  addEventListener('beforeprint', () => { settle(); paper = true; }); addEventListener('afterprint', () => { paper = false; wake(); });
}
