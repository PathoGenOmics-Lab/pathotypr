/* The numbers that change: the stars, the downloads and the last version of the app. The browser of the reader asks
   GitHub, conda and Zenodo for them, and keeps them for one hour. When one of them does not answer, its link has no number. */
const REPO = 'PathoGenOmics-Lab/pathotypr', HOUR = 3600e3, KEY = 'pathotypr-live', $$ = (s, e = document) => [...e.querySelectorAll(s)];
const json = async (url, time = 9000) => { const r = await fetch(url, { signal: AbortSignal.timeout?.(time) }); if (!r.ok) throw new Error(`${r.status} from ${url}`); return r.json(); };
const sum = list => list.reduce((n, x) => n + x, 0), whole = x => { const n = Number(x); if (!Number.isInteger(n) || n < 0) throw new Error(`${x} is not a number`); return n; };
/* shields.io reads the same numbers. It helps when many people behind one address have asked GitHub too many times */
const badge = async path => whole((await json(`https://img.shields.io/${path}`)).value);
const conda = 'https://api.anaconda.org/package/bioconda/pathotypr';

const SOURCES = {
  stars: () => json(`https://api.github.com/repos/${REPO}`).then(r => whole(r.stargazers_count)).catch(() => badge(`github/stars/${REPO}.json`)),
  releases: () => json(`https://api.github.com/repos/${REPO}/releases?per_page=100`).then(all => { const last = all.find(r => !r.draft && !r.prerelease); return { total: whole(sum(all.flatMap(r => r.assets.map(f => f.download_count)))), tag: last.tag_name, files: last.assets.map(f => [f.name, f.size]) }; })
    .catch(async () => ({ total: await badge(`github/downloads/${REPO}/total.json`) })),
  conda: async () => whole(sum((await json(`https://img.shields.io/badge/dynamic/json.json?url=${encodeURIComponent(conda)}&query=${encodeURIComponent('$.files[*].ndownloads')}&label=conda`)).value.split(',').map(whole))),
  // Zenodo sometimes takes more than ten seconds
  panels: async () => whole((await json('https://zenodo.org/api/records/19210043', 40000)).stats.downloads),
};
/* what each number on the page needs */
const FROM = { stars: ['stars', x => x], app: ['releases', x => x.total], conda: ['conda', x => x], panels: ['panels', x => x] };

let kept = {}; try { kept = JSON.parse(localStorage.getItem(KEY)) || {}; } catch { /* private window */ }
const asked = {};
const ask = name => (asked[name] ||= (async () => {
  const old = kept[name]; if (old && Date.now() - old[0] < HOUR) return old[1];
  try { const value = await SOURCES[name](); kept[name] = [Date.now(), value]; try { localStorage.setItem(KEY, JSON.stringify(kept)); } catch { /* private window */ } return value; }
  catch (e) { if (old) return old[1]; throw e; }
})());

/* a counter with wheels, as the ones of the old machines. Each wheel turns until its number is in the window */
const wheels = (box, n) => {
  const digits = String(n), size = Math.max(4, digits.length);
  while (box.children.length < size) box.prepend(document.createElement('i'));
  [...box.children].forEach((w, i) => {
    const k = size - 1 - i, d = digits[digits.length - 1 - k]; if (d === undefined) return;
    const turns = Math.max(1, 3 - k), strip = document.createElement('span'), end = turns * 10 + +d;
    strip.textContent = ['', ...Array.from({ length: end }, (_, j) => (j + 1) % 10)].join('\n'); strip.style.transitionDuration = `${1.1 + (size - k) * 0.22}s`; w.replaceChildren(strip); strip.getBoundingClientRect(); strip.style.transform = `translateY(${-end * 1.5}em)`;
  });
};
for (const a of $$('[data-live]')) {
  const [name, pick] = FROM[a.dataset.live], box = a.querySelector('.wheels'), said = a.dataset.say; if (box) box.innerHTML = '<i></i>'.repeat(4);
  ask(name).then(pick).then(n => {
    if (n === undefined) throw new Error(`no ${name}`);
    const text = n.toLocaleString('en-US'); a.setAttribute('aria-label', said.replace('#', text)); a.title = said.replace('#', text); a.dataset.now = n;
    if (!box) { a.querySelector('.number').textContent = text; return; }
    // the wheels turn when the reader can see them
    let done = false; const turn = () => { if (!done) { done = true; wheels(box, n); } };
    new IntersectionObserver(([e], o) => { if (e.isIntersecting) { o.disconnect(); turn(); } }, { threshold: 0.6 }).observe(box); addEventListener('beforeprint', turn);
  }).catch(() => { box?.remove(); });
}

/* the buttons that download the app: the last version, the size of each file and the one for this computer first */
const downloads = $$('[data-file]');
if (downloads.length) {
  const me = navigator.userAgentData?.platform || navigator.platform || '', mine = /mac/i.test(me) ? 'mac' : /win/i.test(me) ? 'windows' : /linux/i.test(me) && !/android/i.test(navigator.userAgent) ? 'linux' : '';
  const mark = chip => { for (const b of downloads) b.classList.toggle('mine', b.dataset.on === mine && (!chip || mine !== 'mac' || /aarch64/.test(b.dataset.file) === (chip === 'arm'))); };
  mark(); navigator.userAgentData?.getHighEntropyValues?.(['architecture']).then(x => mark(x.architecture)).catch(() => {});
  ask('releases').then(({ tag, files }) => {
    if (!files) return;
    for (const b of downloads) { const f = files.find(([name]) => name.endsWith(b.dataset.file)); if (!f) continue; b.href = `https://github.com/${REPO}/releases/download/${tag}/${f[0]}`; b.querySelector('small').textContent = `${b.dataset.kind}, ${(f[1] / 1e6).toFixed(f[1] < 1e7 ? 1 : 0)} MB`; }
    for (const e of $$('[data-version]')) e.textContent = e.dataset.version.replace('#', tag.replace(/^v/, ''));
  }).catch(() => { /* the buttons go to the page of the last release */ });
}
