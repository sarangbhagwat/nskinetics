// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// End-to-end check of the fermentation lab in a real (headless) browser WITHOUT WebGL.
//
//   node tests/e2e/lab_check.mjs <built.html> [--shots <dir>] [--webgl]
//
// It builds nothing: it opens an already built single-file HTML, either the application
// (`node build.mjs --out app.html`) or the lab harness (`node build.mjs --entry
// src/dev/lab_dev.js --out lab.html`, opened with #no3d). Not part of `npm test`, because it
// needs Playwright with a Chromium.
//
// WebGL is switched off twice over: Chromium runs with --disable-gpu and
// --disable-software-rasterizer (and none of the SwiftShader flags), and an init script makes
// HTMLCanvasElement.getContext return null for every WebGL context type. src/main.js then
// leaves `ctx.scene = null` and the shell shows "3D view unavailable". With --webgl the same
// checks run with the 3D view present (software WebGL), where "Watch in 3D" must be enabled.
//
// What it asserts
//   1. the application starts, and says that the 3D view is unavailable;
//   2. the lab opens and shows the plant's batch; changing an input runs a new batch;
//   3. "Watch in 3D" is disabled and says that it needs the 3D view;
//   4. the lab's own playback runs with no scene: Play advances the time and the readout,
//      Pause holds it, the time slider seeks from the keyboard, Stop returns to harvest;
//   5. the number fields: "0,5" is accepted as 0.5; "abc" is rejected with a message and the
//      last valid value comes back on leaving the field; a value outside the range is held at
//      the range end, with a message;
//   6. no console error and no page error from the moment the lab opens. (At start the shell
//      itself logs why the 3D view could not be created: that one message is expected and is
//      reported, not counted.)
import fs from 'node:fs';
import path from 'node:path';
import { createRequire } from 'node:module';
import { pathToFileURL } from 'node:url';

const args = process.argv.slice(2);
const flag = (name) => args.includes(name);
const opt = (name, fallback) => { const i = args.indexOf(name); return i >= 0 ? args[i + 1] : fallback; };
const shotDir = opt('--shots', null);
const withWebGL = flag('--webgl');
const htmlPath = args.find((a, i) => !a.startsWith('--') && args[i - 1] !== '--shots');
if (!htmlPath || !fs.existsSync(htmlPath)) {
  console.error('usage: node tests/e2e/lab_check.mjs <built.html> [--shots <dir>] [--webgl]');
  process.exit(2);
}
let chromium;
try {
  ({ chromium } = createRequire(import.meta.url)('playwright'));
} catch {
  console.error('Playwright is not installed (npm i -D playwright, or put it on NODE_PATH).');
  process.exit(2);
}

let failed = 0;
function check(name, ok, detail = '') {
  if (!ok) failed += 1;
  console.log(`${ok ? 'PASS' : 'FAIL'}  ${name}${detail ? `  (${detail})` : ''}`);
}

const browser = await chromium.launch({
  args: withWebGL
    ? ['--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist', '--enable-webgl']
    : ['--disable-gpu', '--disable-software-rasterizer'],
});
const page = await browser.newPage({ viewport: { width: 1366, height: 860 } });
await page.addInitScript((noWebGL) => {
  try { localStorage.setItem('tw.welcome.dismissed', 'true'); } catch { /* no storage */ }
  if (!noWebGL) return;
  const getContext = HTMLCanvasElement.prototype.getContext;
  HTMLCanvasElement.prototype.getContext = function (type, ...rest) {
    return /webgl/i.test(String(type)) ? null : getContext.call(this, type, ...rest);
  };
}, !withWebGL);
const errors = [];
let labOpen = false;
page.on('console', (m) => { if (m.type() === 'error') errors.push({ text: m.text().slice(0, 300), lab: labOpen }); });
page.on('pageerror', (e) => errors.push({ text: `page error: ${e.message}`.slice(0, 300), lab: labOpen }));
const shot = async (name) => { if (shotDir) { fs.mkdirSync(shotDir, { recursive: true }); await page.screenshot({ path: path.join(shotDir, `${name}.png`) }); } };

const url = pathToFileURL(path.resolve(htmlPath)).href;
await page.goto(withWebGL ? url : `${url}#no3d`);
await page.waitForFunction(() => !document.getElementById('twin-boot'), null, { timeout: 60000 });
await page.waitForTimeout(500);
await page.keyboard.press('Escape');

// ---- 1. the application runs without its 3D view
const isApp = (await page.locator('#tw-tab-fermentation-lab').count()) > 0;
const webgl = await page.evaluate(() => { const c = document.createElement('canvas'); return !!(c.getContext('webgl2') || c.getContext('webgl')); });
check(withWebGL ? 'WebGL is available in this browser' : 'WebGL is not available in this browser', webgl === withWebGL);
if (isApp && !withWebGL) {
  const body = await page.locator('body').innerText();
  check('the shell says that the 3D view is unavailable', /3D view (is )?unavailable/i.test(body));
}

// ---- 2. the lab opens and has run the plant's batch
if (isApp) await page.locator('#tw-tab-fermentation-lab').click();
await page.waitForSelector('.lab-kpi', { timeout: 30000 });
labOpen = true;
await page.waitForTimeout(500);
// (compared without white space: innerText breaks lines differently as the panel reflows)
const kpis = () => page.locator('.lab-kpi').allInnerTexts().then((t) => t.join(' | ').replace(/\s+/g, ''));
const first = await kpis();
check('the lab shows the plant\'s batch', /Ethanol[\d.]+g\/L/.test(first), first.slice(0, 80));
await shot('lab_open');

// ---- 3. "Watch in 3D"
const watch = page.getByRole('button', { name: 'Watch in 3D' });
const note = page.locator('.lab-play__no3d');
if (withWebGL) {
  check('"Watch in 3D" is enabled with the 3D view present', await watch.isEnabled());
  check('no "needs the 3D view" note', !(await note.isVisible()));
} else {
  check('"Watch in 3D" is disabled', await watch.isDisabled());
  const text = (await note.isVisible()) ? await note.innerText() : '';
  check('and says that it needs the 3D view', /needs the 3D view/i.test(text), text);
  check('the explanation is tied to the button (aria-describedby)', (await watch.getAttribute('aria-describedby')) === (await note.getAttribute('id')));
}

// ---- 2b. a changed input runs a new batch
const row = (key) => page.locator(`.lab-ctl[data-key="${key}"]`);
const controlsTab = page.getByRole('tab', { name: 'Controls' });
if (await controlsTab.isVisible().catch(() => false)) await controlsTab.click();
const target = row('feeding.target_conc').locator('input.lab-ctl__num');
await target.scrollIntoViewIfNeeded();
await target.fill('180');
await target.press('Enter');
await page.waitForTimeout(500);
const second = await kpis();
check('a new glucose target runs a new batch', second !== first && /Ethanol[\d.]+g\/L/.test(second), second.slice(0, 80));
check('the batch completes', /Batch complete|Sugar left|complete/i.test(await page.locator('.lab').innerText()));

// ---- 4. playback with no scene
const time = () => page.locator('.lab-play__time').innerText();
const readout = () => page.locator('.lab-play__readout').innerText();
const hours = async () => Number((await time()).replace(/\s/g, ' ').split('/')[0]);
const atHarvest = await time();
const play = page.locator('.lab-playback').getByRole('button', { name: /^(Play|Pause)$/ });
check('Play is enabled', await play.isEnabled());
await play.click();
await page.waitForTimeout(1200);
const t1 = await hours(), r1 = await readout();
await page.waitForTimeout(1200);
const t2 = await hours(), r2 = await readout();
check('Play advances the batch time', t2 > t1 && t1 >= 0, `${t1} h, then ${t2} h`);
check('the readout follows the playhead', r1 !== r2 && /glucose/i.test(r2), r2);
check('the button now reads Pause', /Pause/.test(await play.innerText()));
await shot('lab_playing');
await play.click();
await page.waitForTimeout(300);
const t3 = await hours();
await page.waitForTimeout(700);
check('Pause holds the time', (await hours()) === t3, `${t3} h`);
const scrub = page.locator('.lab-scrub');
await scrub.focus();
for (let i = 0; i < 20; i += 1) await page.keyboard.press('ArrowRight');
await page.waitForTimeout(300);
const t4 = await hours();
check('the time slider seeks from the keyboard', t4 > t3, `${t3} h -> ${t4} h`);
await page.getByRole('button', { name: 'Stop playback' }).click();
await page.waitForTimeout(300);
check('Stop returns to harvest', (await time()) === atHarvest, await time());
// reduced motion or not, a batch can be replayed
await play.click();
await page.waitForTimeout(600);
check('and the batch plays again', (await hours()) < Number(atHarvest.replace(/\s/g, ' ').split('/')[0]));
await page.getByRole('button', { name: 'Stop playback' }).click();
if (!withWebGL) {
  // nothing the lab does may reach for the scene
  await watch.click({ force: true }).catch(() => {});
  await page.waitForTimeout(200);
}

// ---- 5. number fields
if (await controlsTab.isVisible().catch(() => false)) await controlsTab.click();
const x = row('initial.x'), xbox = x.locator('input.lab-ctl__num');
await xbox.scrollIntoViewIfNeeded();
const before = await kpis();
await xbox.fill('0,5');
await xbox.press('Enter');
await page.waitForTimeout(500);
check('"0,5" is accepted as 0.5', Number(await xbox.inputValue()) === 0.5 && (await kpis()) !== before, `field shows ${await xbox.inputValue()}`);
const last = await target.inputValue();
const msg = row('feeding.target_conc').locator('.lab-ctl__msg');
await target.scrollIntoViewIfNeeded();
await target.fill('abc');
const whileTyping = await msg.innerText();
check('"abc" is reported while it is in the field', /“abc” is not a number/.test(whileTyping) && (await target.getAttribute('aria-invalid')) === 'true', whileTyping);
const held = await kpis();
await target.press('Enter');
await page.waitForTimeout(300);
{ const now = await kpis(); check('"abc" does not reach the model', now === held, now === held ? '' : `${held} => ${now}`); }
await xbox.focus();
check('the last valid value comes back on leaving the field', (await target.inputValue()) === last, `${await target.inputValue()}`);
check('and the row says what happened', /“abc” was not a number/.test(await msg.innerText()), await msg.innerText());
await target.fill('99999');
const outside = await msg.innerText();
await target.press('Enter');
await page.waitForTimeout(400);
const shown = Number(await target.inputValue());
check('a value outside the range is announced and held at the range end', /Outside the range/.test(outside) && shown < 99999 && /held at/.test(await msg.innerText()), `${outside} -> ${shown}`);
await shot('lab_fields');

// ---- 6. errors
const boot = errors.filter((e) => !e.lab), inLab = errors.filter((e) => e.lab);
if (boot.length) console.log(`      at start, before the lab opened (${boot.length}): ${[...new Set(boot.map((e) => e.text))].join(' | ').slice(0, 300)}`);
if (!withWebGL && isApp) check('at start the only error logged is the shell\'s own report that WebGL is missing', boot.every((e) => /webgl|3d|context/i.test(e.text)), `${boot.length} message(s)`);
else check('no console error at start', boot.length === 0);
check('no console error and no page error while the lab was used', inLab.length === 0, [...new Set(inLab.map((e) => e.text))].join(' | ').slice(0, 400));

await browser.close();
console.log(failed ? `\n${failed} check(s) FAILED` : '\nall checks passed');
process.exit(failed ? 1 : 0);
