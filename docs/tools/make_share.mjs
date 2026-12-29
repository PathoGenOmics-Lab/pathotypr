#!/usr/bin/env node
/* The picture that people see when somebody shares a link of the site. Build the site first, and then:

     node docs/tools/make_share.mjs > site/share.html

   Open that page in a window of 1200 x 630 and save the picture as docs/img/share.png. */
import { readFileSync } from 'node:fs';
import { LOGO } from '../figures/logo.mjs';

const machine = readFileSync(new URL('../../site/figures/hero.svg', import.meta.url), 'utf8');
console.log(`<!DOCTYPE html>
<html lang="en">
<meta charset="utf-8">
<title>pathotypr</title>
<link rel="stylesheet" href="css/site.css">
<style>
  body { width: 1200px; height: 630px; overflow: hidden; } body::before { height: 14px; }
  svg { position: absolute; } .logo { left: 72px; top: 150px; width: 482px; } .machine svg { left: 566px; top: 30px; width: 640px; height: auto; }
  p { position: absolute; left: 79px; top: 372px; margin: 0; font-size: 42px; font-weight: 650; line-height: 1.26; letter-spacing: -0.018em; }
</style>
<div class="machine">${machine}</div>
<svg class="logo" viewBox="${LOGO.box.join(' ')}">${LOGO.svg}</svg>
<p>Lineages and<br>resistance of a genome,<br>from assemblies or reads</p>
</html>`);
