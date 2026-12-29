/* The movement of the figures. A drawing that nobody touches is complete and still: everything here starts from that
   picture and ends in it. With reduced motion nothing moves.
   A part of a small drawing (data-part) goes away from its place and comes back. A mark of a chart (data-in) comes
   into its place when the figure gets to the screen. Each way is a list: time in thousandths of a second, transform
   and opacity. */
export const calm = matchMedia('(prefers-reduced-motion: reduce)');

const sway = (d, ...angles) => [[d], ...angles.map((a, k) => [d + 190 + k * 220, `rotate(${a}deg)`]), [d + 190 + angles.length * 220]];
const PARTS = {
  'blade-a': () => [[0], [170, 'rotate(23deg)'], [330], [500, 'rotate(23deg)'], [700]],
  'blade-b': () => [[0], [170, 'rotate(-23deg)'], [330], [500, 'rotate(-23deg)'], [700]],
  bit: i => [[140 + i * 50], [330 + i * 50, `translate(${[-3, 4, 1, -4, 6][i]}px, -9px) rotate(${i % 2 ? -60 : 60}deg)`], [640 + i * 50]],
  fall: i => { const [x, y] = [[0, 17], [0, 20], [-3, 13], [-12, 13], [-18, 16]][i], d = i * 90; return [[d, 'none', 1, 'ease-in'], [d + 260, `translate(${x}px, ${y}px)`], [d + 330, `translate(${x}px, ${y + 5}px)`, 0], [d + 340, 'translateY(-15px)', 0], [d + 480, 'translateY(-15px)', 0], [d + 860]]; },
  grow: i => [[i * 130], [i * 130 + 200, 'scale(.12)'], [i * 130 + 640, 'scale(1.07)'], [i * 130 + 840]],
  vote: () => [[0], [340, 'translateY(33px)'], [350, 'translateY(-20px)', 0], [620, 'translateY(-20px)', 0], [1040]],
  check: () => [[0], [130, 'none', 0], [380, 'scale(.3)', 0], [560, 'scale(1.2)'], [700]],
  twin: () => [[0], [190, 'translateY(-34px)'], [330, 'translateY(-34px)'], [800]],
  letter: () => [[760], [900, 'scale(1.32)'], [1100]],
  lens: () => [[0], [380, 'translate(-17px, 13px)'], [1050, 'translate(18px, -15px)'], [1450]],
  drop: i => [[0], [130, 'translateY(-13px)', 0], [180 + i * 70, 'translateY(-16px)', 0, 'ease-in'], [400 + i * 70], [470 + i * 70, 'translateY(-1.6px)'], [540 + i * 70]],
  count: () => [[0], [170, 'translateY(30px)'], [280, 'translateY(30px)'], [1300]],
  hook: () => [[0], [200, 'translateY(-11px)', 1, 'ease-in'], [430, 'translateY(3px)'], [560], [750, 'rotate(6deg)'], [980, 'rotate(-4deg)'], [1180, 'rotate(2deg)'], [1360]],
  flip: i => [[i * 190, 'none', 1, 'ease-in'], [i * 190 + 150, 'scaleX(.03)', 1, 'ease-out'], [i * 190 + 340]],
  swing: i => sway(i * 150, 10, -7, 4, -2),
  node: i => [[i * 140], [i * 140 + 130, 'scale(1.6)'], [i * 140 + 330]],
  pill: () => [[600], [760, 'scale(1.16) rotate(-9deg)'], [1000]],
  other: () => [[0], [170, 'scale(.7)', 0], [380, 'scale(.7)', 0], [720, 'scale(1.06)'], [880]],
  ask: i => [[760 + i * 130], [900 + i * 130, 'scale(1.42)'], [1120 + i * 130]],
  beads: (i, far) => [[i * 110], [i * 110 + 260, `translateX(${far}px)`], [i * 110 + 430, `translateX(${far}px)`], [i * 110 + 760]],
  pull: () => [[0], [240, 'translateY(-9px)'], [560, 'translateY(-9px)'], [800]],
  leaf: () => [[0, 'none', 0], [240, 'none', 0], [250, 'none', 1, 'ease-in'], [560, 'translateY(-5px) scaleX(.02)', 1, 'ease-out'], [900, 'translateY(1px) scaleX(-1)', 1], [910, 'scaleX(-1)', 0], [920, 'none', 0]],
  beam: () => [[0], [330, 'rotate(9deg)'], [690, 'rotate(-3deg)'], [1000, 'rotate(1.6deg)'], [1260]],
  'pan-l': () => [[0], [330, 'translateY(-5.7px)'], [690, 'translateY(1.9px)'], [1000, 'translateY(-1px)'], [1260]],
  'pan-r': () => [[0], [330, 'translateY(5.7px)'], [690, 'translateY(-1.9px)'], [1000, 'translateY(1px)'], [1260]],
  flag: i => sway(i * 70, 8, -5, 3),
  ghost: () => [[0], [220, 'none', 0.15], [440], [660, 'none', 0.15], [880]],
  say: i => [[0], [140, 'scale(.6)', 0], [160 + i * 340, 'scale(.3)', 0], [420 + i * 340, 'scale(1.07)'], [560 + i * 340]],
  arrow: () => [[0], [130, 'translate(-13px, 8px)', 0], [180, 'translate(-13px, 8px)', 0], [520]],
  rise: () => [[0], [190, 'scaleY(.05)'], [1000, 'scaleY(1.02)'], [1150]],
  slide: () => [[0], [150, 'translateX(-30px)', 0], [220, 'translateX(-30px)', 0], [760]],
  arrive: i => [[0], [140, 'translateX(-22px)', 0], [170 + i * 85, 'translateX(-22px)', 0], [500 + i * 85]],
  light: () => [[0], [260, 'none', 0.2], [520], [780, 'none', 0.2], [1040]],
  ship: () => [[0], [430, 'translateY(2.2px) rotate(1.7deg)'], [930, 'translateY(-1.4px) rotate(-1.5deg)'], [1380, 'translateY(.8px) rotate(.6deg)'], [1800]],
  wave: i => [[0], [430, `translateX(${i ? -4 : 4}px)`], [930, `translateX(${i ? 4 : -4}px)`], [1380, `translateX(${i ? -2 : 2}px)`], [1800]],
  hand: () => [[0], [1300, 'rotate(360deg)']],
  core: () => [[0], [180, 'none', 0.25], [360], [540, 'none', 0.25], [720], [900, 'none', 0.25], [1080]],
  hop: () => [[0], [190, 'translateY(-7px) rotate(-2deg)'], [390], [520, 'translateY(-2.4px)'], [660]],
  lid: () => [[0], [230, 'translateY(-4px) rotate(-17deg)'], [820, 'translateY(-4px) rotate(-17deg)'], [1050]],
  row: i => [[0], [130, 'scaleX(.05)', 0], [170 + i * 170, 'scaleX(.05)', 0], [450 + i * 170]],
  rosette: () => [[0], [1300, 'rotate(360deg)']],
  stop: () => [[0], [160, 'scale(1.2)'], [330, 'scale(.96)'], [450]],
};

/* `far` is how far a mark is before it comes in, and `time` how long it takes */
const WAYS = {
  show: () => [[0, 'none', 0], [260]],
  come: far => [[0, `translateX(${far}px)`, 0, 'ease-out'], [420]],
  down: far => [[0, `translateY(${far}px)`, 0], [130, `translateY(${far}px)`, 1], [620]],
  slide: (far, time) => [[0, `translateX(${far}px)`, 1, 'cubic-bezier(.3,.7,.4,1)'], [time]],
  run: (far, time) => [[0, `translateX(${far}px)`, 1, 'linear'], [time]],
  rise: far => [[0, `translateY(${far}px)`, 1, 'cubic-bezier(.3,.7,.3,1)'], [640]],
  fill: (far, time) => [[0, 'scaleY(.02)'], [time]],
  grow: () => [[0, 'scale(0)', 1, 'ease-out'], [240, 'scale(1.1)'], [350]],
  pop: () => [[0, 'scale(0)', 1, 'ease-out'], [170, 'scale(1.22)'], [290]],
  stamp: () => [[0, 'scale(1.9)', 0, 'ease-in'], [190, 'scale(.93)'], [270, 'scale(1.03)'], [350]],
  shake: () => [[0, 'none', 0], [60, 'translateX(-2.6px)'], [130, 'translateX(2.6px)'], [200, 'translateX(-1.8px)'], [270, 'translateX(1.2px)'], [340]],
};
const run = (e, list, delay, options) => { const end = list.at(-1)[0], all = list[0][0] ? [[0], ...list] : list; return e.animate(all.map(([t, transform = 'none', opacity = 1, easing = 'ease-in-out']) => ({ offset: t / end, transform, opacity, easing })), { duration: end, delay, ...options }); };

/* the parts of a drawing, or of all the drawings inside a node */
const busy = new WeakSet();
export function play(node, wait = 0) {
  if (!node || calm.matches || busy.has(node)) return;
  const all = [...node.querySelectorAll('[data-part]')].map(e => run(e, PARTS[e.dataset.part](+e.dataset.i || 0, +e.dataset.far || 0), wait));
  if (all.length) { busy.add(node); Promise.allSettled(all.map(a => a.finished)).then(() => busy.delete(node)); }
}
/* the marks of a figure, all of them or only the ones of some steps. They wait at the start of their way until play().
   The steps of a marker go one after another, and each one takes its time */
const STEPS = [['sample', 380], ['words', 820], ['marks', 700], ['answer', 0]];
export function enter(svg, sets, wait = 0) {
  if (calm.matches) return [];
  const list = [...svg.querySelectorAll('[data-in]')].filter(e => !sets || sets.includes(e.dataset.set)), there = new Set(list.map(e => e.dataset.set)), from = {}; let t = wait;
  for (const [name, time] of STEPS) if (there.has(name)) { from[name] = t; t += time; }
  return list.map(e => {
    const { in: way, at, far, time, set } = e.dataset, options = { fill: 'backwards' }, delay = +at + (from[set] ?? wait);
    let a;
    if (way === 'draw') { const l = Math.ceil(e.getTotalLength()); a = e.animate([{ strokeDasharray: `${l}px ${l}px`, strokeDashoffset: `${l}px` }, { strokeDasharray: `${l}px ${l}px`, strokeDashoffset: '0px' }], { duration: +time, delay, easing: 'linear', ...options }); }
    else a = run(e, WAYS[way](+far || 0, +time || 700), delay, options);
    a.pause(); return a;
  });
}

/* A figure gets ready when its edge touches the screen, and it starts when a good part of it is there. While only the
   edge shows it waits: the reader is looking at something else and would not see it move.
   The ones that are on the screen when the page opens wait hidden for this file (data-wait, in site.css). If it comes
   late, the reader has seen them, so they stay as they are */
const waiting = new Map(), soon = new Map(), page = document.documentElement; let opening = true;
const start = svg => { const list = waiting.get(svg); if (!list) return; waiting.set(svg, null); watch.unobserve(svg); list.forEach(a => a.play()); wave(svg); };
const shown = svg => { const e = svg.querySelector('[data-in]'); return e && getComputedStyle(e).opacity === '1'; };
/* the drawings of a figure move one after another, from the first corner to the last */
const wave = svg => { const nodes = [...svg.querySelectorAll('[data-n], .scene')]; if (!nodes.length) return play(svg, 350); const from = svg.getBoundingClientRect(); for (const g of nodes) { const b = g.getBoundingClientRect(); play(g, 200 + ((b.y - from.y) * 2.2 + (b.x - from.x) * 0.9) * (svg.viewBox.baseVal.width / from.width)); } };
const watch = new IntersectionObserver(all => {
  for (const { target, isIntersecting, intersectionRect: { height }, boundingClientRect: whole } of all) {
    clearTimeout(soon.get(target)); if (!isIntersecting) continue;
    if (!waiting.has(target)) waiting.set(target, opening && shown(target) ? [] : enter(target));
    const part = height / whole.height;
    if (part > 0.35 || height > innerHeight * 0.4) start(target); else if (part > 0.2) soon.set(target, setTimeout(start, 1200, target));
  }
  opening = false; delete page.dataset.wait;
}, { threshold: Array.from({ length: 20 }, (_, i) => i / 20) });
for (const svg of document.querySelectorAll('.pic .frame > svg.fig')) watch.observe(svg);
const finish = () => { for (const [svg, list] of waiting) if (list) { waiting.set(svg, null); list.forEach(a => a.finish()); } };
addEventListener('beforeprint', () => { finish(); document.getAnimations().forEach(a => { if (a.effect.getComputedTiming().iterations !== Infinity) a.finish(); }); });
calm.addEventListener('change', () => { if (calm.matches) document.getAnimations().forEach(a => a.cancel()); });

/* a drawing also moves when the pointer or the keyboard gets to it */
const over = e => { const t = e.target; if (!t.closest) return; const g = t.closest('.st, .end:not(.train), .fig [data-n]') || t.closest('.drawing'); if (g && !(e.relatedTarget && g.contains(e.relatedTarget))) play(g); };
document.addEventListener('pointerover', over); document.addEventListener('focusin', over);
