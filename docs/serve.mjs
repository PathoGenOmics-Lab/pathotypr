/* Builds the site and shows it on this computer, at the same path as on GitHub Pages.
   node docs/serve.mjs            or, for another port: PORT=8001 node docs/serve.mjs */
import { createServer } from 'node:http';
import { createReadStream, statSync } from 'node:fs';
import { extname, join, sep } from 'node:path';
import { fileURLToPath } from 'node:url';
import './build.mjs';

const SITE = fileURLToPath(new URL('../site', import.meta.url)), PORT = Number(process.env.PORT) || 8000;
const TYPES = { '.html': 'text/html', '.css': 'text/css', '.js': 'text/javascript', '.svg': 'image/svg+xml', '.png': 'image/png', '.webp': 'image/webp', '.xml': 'application/xml' };

createServer((request, answer) => {
  let file, folder;
  try {
    const path = decodeURIComponent(new URL(request.url, 'http://localhost').pathname).replace(/^\/pathotypr(?=\/|$)/, '');
    file = join(SITE, path, path === '' || path.endsWith('/') ? 'index.html' : '');
    const found = file.startsWith(SITE + sep) && statSync(file, { throwIfNoEntry: false });
    folder = found && found.isDirectory();
    if (!found || !found.isFile()) file = null;
  } catch { file = null; }
  if (folder) return answer.writeHead(301, { Location: request.url.replace(/([?#]|$)/, '/$1') }).end();
  answer.writeHead(file ? 200 : 404, { 'Content-Type': `${TYPES[extname(file || '404.html')] || 'text/plain'}; charset=utf-8`, 'Cache-Control': 'no-cache' });
  createReadStream(file || join(SITE, '404.html')).pipe(answer);
}).on('error', e => {
  console.error(e.code === 'EADDRINUSE' ? `Port ${PORT} is busy. Try another one: PORT=${PORT + 1} node docs/serve.mjs` : e);
  process.exit(1);
}).listen(PORT, '127.0.0.1', () => console.log(`Open http://localhost:${PORT}/pathotypr/ (Control-C stops it)`));
