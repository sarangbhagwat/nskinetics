// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// End-to-end check of the whole page in a browser (the scene has its own:
// scene_check.mjs). Needs Playwright with Chromium; it is not part of
// `npm test`.
//
//   node tests/e2e/app_check.mjs [built.html]     (default: the committed page)
//
// It asserts, with the page loaded from file:// and no network:
//   1. the app starts with no console or page error;
//   2. every workspace opens in every scenario, and its text holds no
//      undefined / NaN / null / [object Object] / unrendered {{placeholder}};
//   3. the top bar shows no selling price for a trace product;
//   4. deep links open a tour, an exercise and a glossary term;
//   5. without WebGL the page still starts and every workspace still opens;
//   6. the page makes no network request.
// Exit code 0 when all pass.
import { createRequire } from 'node:module';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { resolve } from 'node:path';

// Playwright may be installed globally (as in the cloud container) or locally.
const require = createRequire(import.meta.url);
let chromium;
for (const base of [import.meta.url, `${process.cwd()}/`, '/opt/node22/lib/node_modules/', '/usr/lib/node_modules/', '/usr/local/lib/node_modules/']) {
  try { ({ chromium } = createRequire(base.startsWith('file:') ? base : `file://${base}`)('playwright')); break; } catch (e) { /* try the next place */ }
}
if (!chromium) {
  try { ({ chromium } = require(require('node:child_process').execSync('npm root -g').toString().trim() + '/playwright')); } catch (e) { /* reported below */ }
}
if (!chromium) { console.error('Playwright is not installed: npm install -g playwright (or add it locally)'); process.exit(2); }

const file = resolve(process.argv[2] ?? fileURLToPath(new URL('../../../source/_static/digital_twin.html', import.meta.url)));
const url = pathToFileURL(file).href;
const GL = ['--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist'];
const BAD = /\bundefined\b|\bNaN\b|\[object Object\]|\{\{|\}\}|\bnull\b|\bInfinity\b/;

const results = [];
const check = (name, ok, detail = '') => {
  results.push({ name, ok });
  console.log(`${ok ? 'ok  ' : 'FAIL'} ${name}${ok || !detail ? '' : `\n       ${detail}`}`);
};

async function open(browser, { hash = '', noWebGL = false, welcome = false } = {}) {
  const ctx = await browser.newContext({ viewport: { width: 1280, height: 720 } });
  await ctx.addInitScript(({ noWebGL, welcome }) => {
    try { if (!welcome) localStorage.setItem('tw.welcome.dismissed', 'true'); } catch (e) { /* storage may be blocked */ }
    if (noWebGL) {
      const get = HTMLCanvasElement.prototype.getContext;
      HTMLCanvasElement.prototype.getContext = function (type, ...rest) {
        return /webgl/i.test(type) ? null : get.call(this, type, ...rest);
      };
    }
  }, { noWebGL, welcome });
  const page = await ctx.newPage();
  const errors = [];
  const requests = [];
  page.on('console', (m) => { if (m.type() === 'error') errors.push(m.text().slice(0, 200)); });
  page.on('pageerror', (e) => errors.push(`pageerror: ${e.message.slice(0, 200)}`));
  page.on('request', (r) => { if (!r.url().startsWith('file:') && !r.url().startsWith('blob:') && !r.url().startsWith('data:')) requests.push(r.url()); });
  await page.goto(url + hash);
  await page.waitForFunction(() => document.querySelector('#app')?.dataset.ready === 'true' && !document.getElementById('twin-boot'), null, { timeout: 120000 });
  await page.waitForTimeout(600);
  return { ctx, page, errors, requests };
}

const workspaces = (page) => page.evaluate(() => [...document.querySelectorAll('.tw-rail__tab')].map((t) => t.id));

async function walk(page, label) {
  const bad = [];
  for (const id of await workspaces(page)) {
    const t0 = Date.now();
    // A DOM click: Playwright's own click waits for the page to go quiet, which
    // a software-rendered 3D view may not do in time.
    // Clicking the tab of the open workspace closes the panel, so skip that click.
    await page.evaluate((tab) => { const t = document.getElementById(tab); if (!t.classList.contains('is-open')) t.click(); }, id);
    await page.waitForTimeout(350);
    const text = await page.evaluate((tab) => {
      const panel = document.getElementById(document.getElementById(tab).getAttribute('aria-controls'));
      return panel ? panel.innerText : null;
    }, id);
    if (process.env.TWIN_E2E_VERBOSE) console.log(`       ${label} ${id}: ${Date.now() - t0} ms`);
    if (text == null || text.trim().length < 40) bad.push(`${label} ${id}: empty`);
    else {
      // Glossary and exercises legitimately print the words "null" (hypothesis) or "undefined" nowhere; keep it strict.
      const m = text.match(BAD);
      if (m) bad.push(`${label} ${id}: "${text.slice(Math.max(0, m.index - 60), m.index + 40).replace(/\s+/g, ' ')}"`);
    }
  }
  return bad;
}

const browser = await chromium.launch({ args: GL });
try {
  // 1–3: start, all workspaces in all scenarios, trace-product prices.
  {
    const { ctx, page, errors, requests } = await open(browser);
    check('the app starts with the 3D view', await page.evaluate(() => document.querySelector('#app').dataset.scene === 'ready'));
    const scenarios = await page.evaluate(() => [...document.querySelector('.tw-select--scenario').options].map((o) => o.value));
    check('ten scenarios are offered', scenarios.length === 10, String(scenarios.length));
    const bad = [];
    const tracePriced = [];
    for (const sc of scenarios) {
      const t0 = Date.now();
      await page.selectOption('.tw-select--scenario', sc);
      await page.waitForTimeout(900);
      bad.push(...await walk(page, sc));
      const kpi = await page.evaluate(() => [...document.querySelectorAll('.tw-topbar, .tw-kpis')].map((e) => e.innerText).join('\n'));
      const m = kpi.match(BAD);
      if (m) bad.push(`${sc} top bar: "${kpi.slice(Math.max(0, m.index - 40), m.index + 30).replace(/\s+/g, ' ')}"`);
      // A selling price above 50 $/kg can only be a trace product's.
      if (process.env.TWIN_E2E_VERBOSE) console.log(`     ${sc}: ${Date.now() - t0} ms`);
      for (const t of kpi.matchAll(/MPSP[^\n]*\n\s*([\d,.]+)\s*\$\/kg/g)) if (Number(t[1].replace(/,/g, '')) > 50) tracePriced.push(`${sc}: ${t[0].replace(/\s+/g, ' ')}`);
    }
    check('every workspace renders clean text in every scenario', bad.length === 0, bad.slice(0, 6).join('\n       '));
    check('no selling price is shown for a trace product', tracePriced.length === 0, tracePriced.join('; '));
    check('no console or page error', errors.length === 0, errors.slice(0, 4).join('\n       '));
    check('no network request', requests.length === 0, requests.slice(0, 3).join(', '));
    await ctx.close();
  }
  // 4: deep links.
  for (const [hash, expectTab] of [['#tour-corn-to-ethanol', 'tw-tab-tours'], ['#exercise-ethanol-per-tonne', 'tw-tab-exercises'], ['#glossary-azeotrope', 'tw-tab-glossary']]) {
    const { ctx, page, errors } = await open(browser, { hash, welcome: true });
    const state = await page.evaluate(() => ({
      tab: document.querySelector('.tw-rail__tab[aria-selected="true"]')?.id,
      dialog: !!document.querySelector('[role="dialog"]'),
    }));
    check(`deep link ${hash} opens its workspace without the welcome dialog`, state.tab === expectTab && !state.dialog && errors.length === 0,
      `${JSON.stringify(state)} ${errors[0] ?? ''}`);
    await ctx.close();
  }
  // 5: no WebGL.
  {
    const { ctx, page, errors } = await open(browser, { noWebGL: true });
    check('without WebGL the page starts and says the 3D view is unavailable',
      await page.evaluate(() => document.querySelector('#app').dataset.scene === 'unavailable'));
    const bad = await walk(page, 'no-webgl');
    check('without WebGL every workspace still renders clean text', bad.length === 0, bad.slice(0, 6).join('\n       '));
    const real = errors.filter((e) => !/WebGL/i.test(e));
    check('without WebGL the only logged error is the missing WebGL', real.length === 0, real.slice(0, 4).join('\n       '));
    await ctx.close();
  }
} finally {
  await browser.close();
}
const failed = results.filter((r) => !r.ok).length;
console.log(`${results.length - failed} of ${results.length} checks passed`);
process.exit(failed ? 1 : 0);
