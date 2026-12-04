// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Build the digital twin into ONE self-contained HTML file.
//
//   node build.mjs                      -> ../source/_static/digital_twin.html
//   node build.mjs --out some/file.html (any path)
//   node build.mjs --entry src/dev/scene_dev.js --out /tmp/x.html   (dev harness)
//   node build.mjs --no-minify          (readable bundle, for debugging)
//   node build.mjs --no-generate        (do not refresh src/scene/generated/envelopes.json first)
//
// The bundle inlines three.js, every src/ module, the stylesheet(s) imported
// from JS and data/*.json, so the page works from file://, from the docs
// site and as a published Artifact (no network requests at run time).
import { build } from 'esbuild';
import { readFile, writeFile, mkdir } from 'node:fs/promises';
import { dirname, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const args = process.argv.slice(2);
const opt = (name, fallback) => {
  const i = args.indexOf(`--${name}`);
  return i >= 0 ? args[i + 1] : fallback;
};
const entry = resolve(here, opt('entry', 'src/main.js'));
const out = resolve(opt('out', resolve(here, '../source/_static/digital_twin.html')));
const template = resolve(here, opt('template', 'template.html'));
const minify = !args.includes('--no-minify');

// The outline table of the equipment is generated (and committed); bring it up
// to date when the plant data or the equipment library changed. Without it the
// app still works: it measures at start-up what the table lacks.
if (!args.includes('--no-generate')) {
  try {
    const { ensureEnvelopes } = await import('./tools/gen_envelopes.mjs');
    await ensureEnvelopes();
  } catch (err) { console.warn(`gen_envelopes failed (the app will measure at start-up): ${err?.message ?? err}`); }
}

const result = await build({
  entryPoints: [entry],
  bundle: true,
  format: 'iife',
  target: ['es2020'],
  minify,
  legalComments: 'eof', // keeps the three.js MIT notice in the distributed file
  write: false,
  outdir: 'out',
  loader: { '.json': 'json', '.css': 'css', '.svg': 'text', '.glsl': 'text', '.txt': 'text' },
  define: { 'process.env.NODE_ENV': '"production"' },
  logLevel: 'warning',
});

let js = '';
let css = '';
for (const f of result.outputFiles) {
  if (f.path.endsWith('.css')) css += f.text;
  else js += f.text;
}
// A literal "</script>" inside the bundle would end the inline script early.
js = js.replace(/<\/script/gi, '<\\/script');
css = css.replace(/<\/style/gi, '<\\/style');

let html = await readFile(template, 'utf8');
for (const key of ['__TWIN_CSS__', '__TWIN_JS__']) {
  if (!html.includes(key)) throw new Error(`template is missing ${key}`);
}
// Function replacers: the bundle contains "$&"-like sequences.
html = html.replace('__TWIN_CSS__', () => css).replace('__TWIN_JS__', () => js);

await mkdir(dirname(out), { recursive: true });
await writeFile(out, html, 'utf8');
const kb = (n) => `${(n / 1024).toFixed(0)} kB`;
console.log(`built ${out}  (js ${kb(js.length)}, css ${kb(css.length)}, total ${kb(html.length)})`);
