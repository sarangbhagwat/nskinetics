// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// End-to-end check of the 3D scene in a real (headless) browser.
//
//   node tests/e2e/scene_check.mjs <built.html> [--shots <dir>] [--switches <n>]
//
// It builds nothing: it opens an already built single-file HTML (the app or
// the scene harness, `node build.mjs --entry src/dev/scene_dev.js --out ...`)
// and drives it through `window.__twinScene`. Not part of `npm test`, because
// it needs Playwright with a Chromium (software WebGL is enough).
//
// What it asserts
//   1. the page loads and the scene builds without console or page errors;
//   2. every unit of the data is in the scene, none as a fallback box, and in
//      every scenario no two footprints overlap and each fits its plot slot;
//   3. in every scenario every stream with two ends has a pipe that starts at
//      the source nozzle and ends at the sink nozzle, every one-ended stream
//      ends in a terminal, facility units get no pipes, and the router's own
//      test finds no pipe through a piece of equipment;
//   4. a real mouse click on a unit's (and a pipe's) screen position selects
//      it, and a click on empty ground clears the selection;
//   5. every scenario and every overlay switch runs without error and leaves
//      a drawable frame;
//   6. GPU memory (geometries, textures) is the same after N more scenario
//      switches (default 30) as before them.
// Exit code 0 when everything passes, 1 otherwise.
import { createRequire } from 'node:module';
import path from 'node:path';
import fs from 'node:fs';
import { pathToFileURL } from 'node:url';

const args = process.argv.slice(2);
const opt = (name, fallback) => { const i = args.indexOf(name); return i >= 0 ? args.splice(i, 2)[1] : fallback; };
const shotDir = opt('--shots', null);
const switches = Number(opt('--switches', 30));
const htmlPath = args[0];
if (!htmlPath || !fs.existsSync(htmlPath)) {
  console.error('usage: node tests/e2e/scene_check.mjs <built.html> [--shots <dir>] [--switches <n>]');
  process.exit(2);
}

let chromium;
try {
  ({ chromium } = createRequire(import.meta.url)('playwright'));
} catch (err) {
  console.error('Playwright is not installed (npm i -D playwright, or put it on NODE_PATH).');
  process.exit(2);
}

const PORT_TOLERANCE = 0.05;      // m, pipe end to nozzle
const OVERLAP_TOLERANCE = 0.05;   // m, footprint to footprint
const results = [];
let failed = 0;
function check(name, ok, detail = '') {
  results.push({ name, ok });
  if (!ok) failed += 1;
  console.log(`${ok ? 'PASS' : 'FAIL'}  ${name}${detail ? `  (${detail})` : ''}`);
}
const brief = (list, n = 6) => (list.length > n ? `${list.slice(0, n).join(', ')} ... +${list.length - n}` : list.join(', '));

const browser = await chromium.launch({
  args: ['--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--ignore-gpu-blocklist', '--enable-webgl'],
});
const page = await browser.newPage({ viewport: { width: 1280, height: 800 } });
// In the full app the first-run welcome dialog and the side panels cover the
// canvas: dismiss the welcome and start with both panels collapsed.
await page.addInitScript(() => {
  try {
    localStorage.setItem('tw.welcome.dismissed', 'true');
    localStorage.setItem('tw.panel.side', '{"open":false}');
    localStorage.setItem('tw.panel.inspector', '{"open":false}');
  } catch { /* storage unavailable: the harness has no welcome */ }
});
const errors = [];
page.on('console', (m) => { if (m.type() === 'error') errors.push(`console: ${m.text()}`); });
page.on('pageerror', (e) => errors.push(`page: ${e.message}`));

/** Run a function body in the page with S = scene API, C = shared context. */
const inPage = (body, arg) => page.evaluate(`(async (arg) => { const S = window.__twinScene, C = S.debug.ctx; ${body} })(${JSON.stringify(arg ?? null)})`);
const shot = async (name) => {
  if (!shotDir) return;
  fs.mkdirSync(shotDir, { recursive: true });
  await inPage('S.renderOnce();');
  await page.screenshot({ path: path.join(shotDir, `${name}.png`) });
};

try {
  // ---------------------------------------------------------------- 1. load
  const t0 = Date.now();
  await page.goto(`${pathToFileURL(path.resolve(htmlPath)).href}#bar=0`);
  await page.waitForFunction('window.__twinScene && window.__twinScene.debug', null, { timeout: 180000 });
  await inPage('await S.debug.whenIdle(); S.home({duration: 0}); S.renderOnce();');
  const first = await inPage('return {stats: S.stats(), scenarios: C.data.scenarioIds, overlays: S.debug.overlayIds, units: C.data.units.length, streams: C.data.streams.length};');
  console.log(`loaded in ${Date.now() - t0} ms; scene build ${Math.round(first.stats.build.totalMs)} ms `
    + `(measure ${Math.round(first.stats.build.measureMs)}, equipment ${Math.round(first.stats.build.equipmentMs)}); `
    + `home view ${first.stats.drawCalls} draw calls, ${first.stats.triangles} triangles`);
  check('scene builds without console or page errors', errors.length === 0, brief(errors, 3));
  await shot('home');

  // ------------------------------------------------- 2. + 3. per scenario
  const baseline = await inPage('return S.listUnits().map((u) => [u.id, u.x, u.z, u.yaw]);');
  const perScenario = `
    const t0 = performance.now();
    C.setState({scenario: arg});
    await S.debug.whenIdle();
    S.renderOnce();
    const switchMs = performance.now() - t0;
    const units = S.listUnits(), streams = S.listStreams();
    const unitIds = new Set(units.map((u) => u.id));
    const out = {count: units.length, missing: C.data.units.filter((u) => !unitIds.has(u.id)).map((u) => u.id),
      fallback: units.filter((u) => u.fallback).map((u) => u.id), overlaps: [], outOfSlot: [], place: units.map((u) => [u.id, u.x, u.z, u.yaw]),
      noPipe: [], badEnds: [], noTerminal: [], facilityPipes: [], clashes: S.debug.clashes().map((c) => c.stream + ' x ' + c.unit),
      switchMs, issues: S.debug.issues().map((i) => i.unit + ': ' + i.message), active: units.filter((u) => u.active).length, flowing: streams.filter((s) => s.flowing).length, stats: S.stats()};
    const tol = ${OVERLAP_TOLERANCE};
    for (let i = 0; i < units.length; i++) {
      const a = units[i];
      if (a.w > a.slot.w + tol || a.d > a.slot.d + tol) out.outOfSlot.push(a.id);
      for (let j = i + 1; j < units.length; j++) {
        const b = units[j];
        const ox = Math.min(a.x + a.w / 2, b.x + b.w / 2) - Math.max(a.x - a.w / 2, b.x - b.w / 2);
        const oz = Math.min(a.z + a.d / 2, b.z + b.d / 2) - Math.max(a.z - a.d / 2, b.z - b.d / 2);
        if (ox > tol && oz > tol) out.overlaps.push(a.id + ' / ' + b.id);
      }
    }
    const byId = new Map(streams.map((s) => [s.id, s]));
    const dist = (p, q) => (p && q ? Math.hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]) : Infinity);
    const unitById = new Map(C.data.units.map((u) => [u.id, u]));
    for (const s of C.data.streams) {
      const r = byId.get(s.id);
      if (s.source && s.sink) {
        if (!r) { out.noPipe.push(s.id); continue; }
        if (dist(r.start, r.sourcePort) > ${PORT_TOLERANCE} || dist(r.end, r.sinkPort) > ${PORT_TOLERANCE}) out.badEnds.push(s.id);
      } else if (s.source || s.sink) {
        if (!r) out.noPipe.push(s.id); else if (!r.terminal) out.noTerminal.push(s.id);
        else if (dist(s.source ? r.start : r.end, s.source ? r.sourcePort : r.sinkPort) > ${PORT_TOLERANCE}) out.badEnds.push(s.id);
      }
    }
    // a unit without any stream in the flowsheet (facility) must not have a pipe invented for it
    const piped = new Set();
    for (const s of C.data.streams) { if (s.source) piped.add(s.source); if (s.sink) piped.add(s.sink); }
    for (const r of streams) {
      const s = C.data.stream(r.id);
      if (!s || (s.source && !piped.has(s.source)) || (s.sink && !piped.has(s.sink))) out.facilityPipes.push(r.id);
    }
    if (streams.length > C.data.streams.length) out.facilityPipes.push('more pipes than streams');
    return out;`;
  let moved = [];
  const timings = [];
  for (const sc of first.scenarios) {
    const before = errors.length;
    const r = await inPage(perScenario, sc);
    timings.push(r.switchMs);
    const problems = [];
    if (r.count !== first.units || r.missing.length) problems.push(`units ${r.count}/${first.units} missing ${brief(r.missing)}`);
    if (r.fallback.length) problems.push(`fallback boxes: ${brief(r.fallback)}`);
    if (r.issues.length) problems.push(`scene issues: ${brief(r.issues, 3)}`);
    if (r.overlaps.length) problems.push(`overlaps: ${brief(r.overlaps)}`);
    if (r.outOfSlot.length) problems.push(`larger than slot: ${brief(r.outOfSlot)}`);
    if (r.noPipe.length) problems.push(`no pipe: ${brief(r.noPipe)}`);
    if (r.badEnds.length) problems.push(`pipe end not at nozzle: ${brief(r.badEnds)}`);
    if (r.noTerminal.length) problems.push(`no terminal: ${brief(r.noTerminal)}`);
    if (r.facilityPipes.length) problems.push(`unexpected pipes: ${brief(r.facilityPipes)}`);
    if (r.clashes.length) problems.push(`pipe through equipment: ${brief(r.clashes)}`);
    if (errors.length > before) problems.push(`errors: ${brief(errors.slice(before), 2)}`);
    if (!(r.stats.drawCalls > 0 && r.stats.triangles > 0)) problems.push('nothing drawn');
    const place = new Map(r.place.map((p) => [p[0], p]));
    moved = moved.concat(baseline.filter((p) => { const q = place.get(p[0]); return !q || q[1] !== p[1] || q[2] !== p[2] || q[3] !== p[3]; }).map((p) => `${sc}:${p[0]}`));
    check(`scenario ${sc}: ${r.count} units (${r.active} active) without overlap, pipes at their nozzles (${r.flowing} flowing)`, problems.length === 0, problems.join('; '));
  }
  check('the plot plan is identical in every scenario', moved.length === 0, brief(moved));
  console.log(`scenario switch incl. one frame: ${Math.round(timings.slice(1).reduce((a, b) => a + b, 0) / Math.max(1, timings.length - 1))} ms on average, ${Math.round(Math.max(...timings))} ms worst`);

  // ------------------------------------------------------------ 4. clicks
  await inPage('C.setState({scenario: C.data.defaultScenario ?? C.data.scenarioIds[0], overlay: "none", selection: null}); await S.debug.whenIdle(); S.home({duration: 0}); S.renderOnce();');
  /** The position of a target where a click lands on the canvas, or null. */
  const clickable = (kind, id) => inPage(`
    const p = arg.kind === 'unit' ? S.unitScreenPosition(arg.id) : S.streamScreenPosition(arg.id);
    if (!p || !p.visible) return null;
    const el = document.elementFromPoint(p.x, p.y);
    return el && el.tagName === 'CANVAS' ? p : null;`, { kind, id });
  const selection = () => inPage('return C.state.selection ? {type: C.state.selection.type, id: C.state.selection.id} : null;');
  const clicked = { unit: [], stream: [] };
  const wrong = [];
  async function clickTargets(kind, ids, max) {
    for (const id of ids) {
      if (clicked[kind].length >= max) break;
      const p = await clickable(kind, id);
      if (!p) continue;
      await page.mouse.click(p.x, p.y);
      const sel = await selection();
      if (sel?.type === kind && sel.id === id) clicked[kind].push(id); else wrong.push(`${kind} ${id} -> ${JSON.stringify(sel)}`);
    }
  }
  const allUnits = baseline.map((p) => p[0]);
  const spread = (list, n) => list.filter((_, i) => i % Math.max(1, Math.floor(list.length / n)) === 0);
  await clickTargets('unit', spread(allUnits, 40), 12);                       // from the home view
  const areas = await inPage('return C.data.areas.map((a) => ({id: a.id, units: a.units}));');
  for (const a of areas.slice(0, 6)) {                                        // and close up, small equipment included
    await inPage('S.focus({type: "area", id: arg}, {duration: 0}); S.renderOnce();', a.id);
    await clickTargets('unit', a.units, clicked.unit.length + 4);
  }
  await inPage('S.home({duration: 0}); S.renderOnce();');
  const twoEnded = await inPage('return S.listStreams().filter((s) => s.mode !== "terminal" && s.flowing).sort((a, b) => b.length - a.length).map((s) => s.id);');
  await clickTargets('stream', twoEnded, 6);
  const wrongOf = (kind) => wrong.filter((w) => w.startsWith(kind));
  check(`a click on its screen position selects a unit (${clicked.unit.length} units selected)`, clicked.unit.length >= 12 && !wrongOf('unit').length, brief(wrongOf('unit')));
  check(`a click on its screen position selects a pipe (${clicked.stream.length} pipes selected)`, clicked.stream.length >= 3 && !wrongOf('stream').length, brief(wrongOf('stream')));
  // empty ground: the first canvas point where nothing is picked
  const empty = await inPage(`
    const rect = S.debug.renderer.domElement.getBoundingClientRect();
    for (const fy of [0.9, 0.8, 0.7, 0.95]) for (const fx of [0.5, 0.2, 0.8, 0.35, 0.65]) {
      const x = rect.left + rect.width * fx, y = rect.top + rect.height * fy;
      const el = document.elementFromPoint(x, y);
      if (el && el.tagName === 'CANVAS' && !S.pick(x, y)) return {x, y};
    }
    return null;`);
  if (empty) {
    const before = await selection();
    await page.mouse.click(empty.x, empty.y);
    check('a click on empty ground clears the selection', before !== null && (await selection()) === null);
  } else check('a click on empty ground clears the selection', false, 'no empty canvas point found');
  // hover: the unit under the pointer becomes state.hover
  if (clicked.unit.length) {
    const id = clicked.unit[0];
    const p = await clickable('unit', id);
    if (p) {
      await page.mouse.move(p.x - 3, p.y - 3); await page.mouse.move(p.x, p.y);
      await page.waitForTimeout(120);
      const hover = await inPage('return C.state.hover ? C.state.hover.id : null;');
      check('moving the pointer over a unit sets the hover state', hover === id, `hover ${hover}, expected ${id}`);
      await page.mouse.move(2, 2);
    }
  }

  // ---------------------------------------------------------- 5. overlays
  const overlayProblems = [];
  for (const o of first.overlays) {
    const before = errors.length;
    const st = await inPage('C.setState({overlay: arg}); S.renderOnce(); return S.stats();', o);
    if (errors.length > before) overlayProblems.push(`${o}: ${brief(errors.slice(before), 2)}`);
    else if (!(st.drawCalls > 0 && st.triangles > 0)) overlayProblems.push(`${o}: nothing drawn`);
    await shot(`overlay_${o}`);
  }
  await inPage('C.setState({overlay: "none"}); S.renderOnce();');
  check(`every overlay switches without error (${first.overlays.join(', ')})`, overlayProblems.length === 0, overlayProblems.join('; '));

  // ------------------------------------------------------------ 6. memory
  const memory = await inPage(`
    const ids = C.data.scenarioIds;
    const snap = () => { S.renderOnce(); const m = S.debug.renderer.info.memory; return {geometries: m.geometries, textures: m.textures, programs: S.stats().programs}; };
    C.setState({scenario: ids[0]}); await S.debug.whenIdle();
    const before = snap();
    for (let i = 0; i < arg; i++) { C.setState({scenario: ids[(i + 1) % ids.length]}); await S.debug.whenIdle(); S.renderOnce(); }
    C.setState({scenario: ids[0]}); await S.debug.whenIdle();
    return {before, after: snap()};`, switches);
  check(`GPU memory is stable over ${switches} scenario switches`,
    memory.after.geometries <= memory.before.geometries && memory.after.textures <= memory.before.textures,
    `geometries ${memory.before.geometries} -> ${memory.after.geometries}, textures ${memory.before.textures} -> ${memory.after.textures}, programs ${memory.before.programs} -> ${memory.after.programs}`);

  check('no console or page errors during the whole run', errors.length === 0, brief(errors, 4));
} catch (err) {
  check('the check itself ran to the end', false, err.stack ?? String(err));
  if (errors.length) console.log(errors.slice(0, 6).join('\n'));
} finally {
  await browser.close();
}

console.log(`\n${results.length - failed} of ${results.length} checks passed`);
process.exit(failed ? 1 : 0);
