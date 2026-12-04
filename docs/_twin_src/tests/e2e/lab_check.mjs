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
//   6. a batch time that is not well defined is shown as such: scenario A as a plain batch at a
//      glucose target of 340 g/L (a stalled batch whose residual sits on a rounding boundary of
//      the harvest rule) shows a range for the batch time and the productivity, both candidate
//      harvest times with the reason, a fermentor battery given for both ends without a
//      more/less verdict, and not the sentence "this is the batch the flowsheet runs". At a
//      simulated strategy (target 330) the Plant tab prints the simulated plant's fermentors.
//      At 340.3 g/L (well defined) none of this appears;
//   7. Present opens the large view and leaving it ends Present; the line under the scenario
//      name is never clipped;
//   8. no console error and no page error from the moment the lab opens. (At start the shell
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

// ---- 6. a batch time that is not well defined
const squash = (text) => text.replace(/\s+/g, ' ');
const setField = async (key, value) => {
  if (await controlsTab.isVisible().catch(() => false)) await controlsTab.click();
  const box = row(key).locator('input.lab-ctl__num');
  await box.evaluate((e) => e.scrollIntoView({ block: 'center' }));
  await box.fill(String(value));
  await box.press('Enter');
  await page.waitForTimeout(500);
};
const plantTab = async () => {
  await page.getByRole('tab', { name: 'Plant', exact: true }).click();
  await page.waitForTimeout(400);
  return squash(await page.locator('.lab-plant').first().innerText());
};
const resetAll = page.getByRole('button', { name: /^Reset all/ });
if (await resetAll.isEnabled()) { await resetAll.click(); await page.waitForTimeout(500); }
const scenarioName = await page.locator('.lab-bar__scenario').innerText();
if (!/^A\b/.test(scenarioName)) {
  check('the page opens on scenario A (the checks of the batch time need it)', false, scenarioName);
} else {
  await setField('feeding.max_n_spikes', 0);
  await setField('feeding.target_conc', 340);
  const k = await kpis();
  check('A, plain batch, target 340: the batch time is a range, marked "not well defined"', /Batchtimeτ\d+–\d+hnotwelldefined/.test(k), k.slice(0, 120));
  const status = squash(await page.locator('.lab-status').innerText());
  const both = status.match(/The batch time is not well defined: ([\d.]+) h or (\d+)–(\d+) h\./);
  check('the status names both candidate harvest times', !!both && Number(both[1]) < 70 && Number(both[2]) > 95, both ? both[0] : status.slice(0, 160));
  check('and says why (the harvest rule rounds glucose to whole g/L; the residual sits on a rounding boundary)',
    /rounded to whole g\/L, stops falling/.test(status) && /rounding boundary/.test(status) && /fifth digit of the charge/.test(status));
  const results = squash(await page.locator('.lab-results, .lab-table').first().innerText());
  check('the productivity is a range too', /\d\.\d\d–\d\.\d\d ?τ not well defined/.test(results), results.slice(0, 200));
  const plant = await plantTab();
  check('Plant tab: the battery is given for both harvests, without a more/less verdict',
    /The fermentor battery of this batch is not well defined/.test(plant) && /\b\d or \d\b/.test(plant) && !/(more|less) installed fermentor volume/.test(plant), plant.slice(120, 420));
  check('Plant tab: no claim that this is the batch the flowsheet runs', !/this is the batch the flowsheet runs/.test(plant) && /need not be harvested when this run is/.test(plant));
  check('Plant tab: the batch line gives the candidates and a productivity range', /batch time not well defined \([\d.]+ h or \d+–\d+ h\)/.test(plant) && /\d\.\d\d–\d\.\d\d g\/L\/h/.test(plant));
  await shot('lab_batch_time_not_well_defined');
  // a simulated strategy with the same trouble: the simulated plant's own fermentors are printed
  await setField('feeding.target_conc', 330);
  const node = await plantTab();
  const sim = node.match(/The flowsheet simulation of this feeding strategy, harvested at ([\d.]+) h, has (\d+) fermentors of ([\d,]+) m³/);
  check('at a simulated strategy (target 330) the Plant tab prints the simulated plant\'s fermentors and batch time', !!sim && /This strategy ?FLOWSHEET/i.test(node), sim ? sim[0] : node.slice(120, 360));
  check('and still says that the batch time is not well defined', /not well defined/.test(node) && !/this is the batch the flowsheet runs/.test(node));
  // the control: a target off the whole numbers has one harvest time
  await setField('feeding.target_conc', 340.3);
  const k2 = await kpis();
  const status2 = squash(await page.locator('.lab-status').innerText());
  check('target 340.3: one batch time, nothing marked', /Batchtimeτ[\d.]+h/.test(k2) && !/notwelldefined/.test(k2) && !/not well defined/.test(status2), k2.slice(0, 120));
  const plant2 = await plantTab();
  check('and the Plant tab says that this is the batch the flowsheet runs', /this is the batch the flowsheet runs at this feeding strategy/.test(plant2) && !/not well defined/.test(plant2.split('Whole-plant response')[0]));
}

// ---- 7. Present takes the large view; the state line is never clipped
{
  const changed = page.locator('.lab-bar__changed');
  const fits = () => changed.evaluate((e) => e.scrollWidth <= e.clientWidth + 1 && getComputedStyle(e).textOverflow !== 'ellipsis');
  check('the line under the scenario name is shown in full', await fits(), await changed.innerText());
  await resetAll.click();
  await page.waitForTimeout(400);
  check('and in full for the plant\'s own inputs', (await fits()) && /Inputs as the plant ran it/.test(await changed.innerText()), await changed.innerText());
  const present = page.getByRole('button', { name: 'Present', exact: true });
  const labBox = () => page.locator('.lab').first().evaluate((e) => ({ w: Math.round(e.getBoundingClientRect().width), present: e.classList.contains('lab--present'), large: e.classList.contains('lab--large'), inDialog: !!e.closest('.lab-dialog') }));
  const before = await labBox();
  const canExpand = await page.locator('.lab-expand').isVisible();
  await present.click();
  await page.waitForTimeout(700);
  const on = await labBox();
  if (canExpand) {
    check('Present opens the large view', on.present && on.large && on.inDialog && on.w > 2 * before.w, `lab ${before.w} px wide in the panel, ${on.w} px presenting`);
    await shot('lab_present');
    check('the Present button is pressed', (await present.getAttribute('aria-pressed')) === 'true');
    await page.keyboard.press('Escape');
    await page.waitForTimeout(600);
    const closed = await labBox();
    check('leaving the large view ends Present', !closed.present && !closed.large && !closed.inDialog && (await present.getAttribute('aria-pressed')) === 'false', JSON.stringify(closed));
    await present.click();
    await page.waitForTimeout(600);
    await present.click();
    await page.waitForTimeout(600);
    const off = await labBox();
    check('switching Present off returns the lab to its panel', !off.present && !off.inDialog, JSON.stringify(off));
  } else {
    check('Present, where there is no large view, stays in the panel', on.present && !on.inDialog, JSON.stringify(on));
    await present.click();
    await page.waitForTimeout(300);
  }
}

// ---- 8. errors
const boot = errors.filter((e) => !e.lab), inLab = errors.filter((e) => e.lab);
if (boot.length) console.log(`      at start, before the lab opened (${boot.length}): ${[...new Set(boot.map((e) => e.text))].join(' | ').slice(0, 300)}`);
if (!withWebGL && isApp) check('at start the only error logged is the shell\'s own report that WebGL is missing', boot.every((e) => /webgl|3d|context/i.test(e.text)), `${boot.length} message(s)`);
else check('no console error at start', boot.length === 0);
check('no console error and no page error while the lab was used', inLab.length === 0, [...new Set(inLab.map((e) => e.text))].join(' | ').slice(0, 400));

await browser.close();
console.log(failed ? `\n${failed} check(s) FAILED` : '\nall checks passed');
process.exit(failed ? 1 : 0);
