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
//   1. the page loads and the scene builds without console or page errors,
//      and the equipment library never falls back to a generic vessel;
//   2. every unit of the data is in the scene, none as a fallback box, and in
//      every scenario no two footprints overlap, each fits its plot slot, and
//      every unit that does not run (inactive or bypassed) is drawn as a
//      ghost while every unit that runs is not; every unit shows a tag of
//      its own on its label and its hover tag;
//   3. in every scenario every stream with two ends has a pipe that starts at
//      the source nozzle and ends at the sink nozzle, every one-ended stream
//      ends in a terminal, facility units get no pipes; no pipe touches
//      another pipe, a piece of equipment or the steel of a pipe way (the
//      router's own 3D test AND an independent segment-distance test here),
//      the router found a free run for every pipe, and the plot-plan rules
//      hold (separation distances, bund, loading rack, control building); the
//      tank bund holds 110 % of its largest tank of any scenario;
//   4. after focusing it, a real mouse click on EVERY unit selects it; every
//      pipe has a visible point that picks it; a click on empty ground clears
//      the selection; hovering sets the hover state;
//   5. every scenario and every overlay switch runs without error and leaves
//      a drawable frame;
//   6. GPU memory (geometries, textures) is the same after N more scenario
//      switches (default 30) as before them;
//   7. keyboard: with the canvas focused the arrow keys orbit, + and - zoom,
//      H goes home, Esc clears the selection; elsewhere the keys do nothing;
//   8. the home view fills the free viewport at several window sizes and the
//      compass and scale bar stay inside the canvas;
//   9. the documented API of this round answers (pipe legend with cues,
//      drawing notes, close-up / isolate, fermentor playback label);
//  10. at the home view, the pixels that change when a unit gets selected
//      (its lit body and its outline) pick that unit, at least 95 % of them
//      for every unit;
//  11. robustness: the frame loop sleeps while nothing moves; the flow
//      animation runs where the renderer is fast enough, and where it is not
//      arrowheads stand on the pipes instead, the view and flowStatus() say
//      so, and nothing more is drawn; a theme change is announced with
//      `scene:theme-applied` once the pipe colours are those of the new
//      theme; without WebGL the scene throws one clear error and leaves
//      nothing in the viewport;
//  12. performance where the renderer is slow (software WebGL, 1280x720),
//      from the long tasks of the main thread: (a) in the 10 s after each of
//      three scenario switches less than 2.5 s of long tasks, none over 1 s
//      later than 2 s after the switch; (b) five workspace tabs without a
//      long task over 500 ms (full app only); (c) after a 300 px pan drag
//      the scene stops asking for frames within 3 s; (d) a theme switch is
//      announced within 2 s without a long task over 1.5 s; (e) a hover pick
//      costs less than 5 ms on average over 20 points; idle draws nothing.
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
    localStorage.setItem('tw.panel.inspector.user', 'false');
  } catch { /* storage unavailable: the harness has no welcome */ }
  // long tasks of the main thread (check 12): [start, duration] in ms
  window.__longTasks = [];
  try {
    new PerformanceObserver((list) => { for (const e of list.getEntries()) window.__longTasks.push([e.startTime, e.duration]); }).observe({ entryTypes: ['longtask'] });
  } catch { /* no long-task timing in this browser */ }
});
const errors = [];
const generic = [];              // "X failed, drawing a generic vessel" warnings of the equipment library
page.on('console', (m) => {
  if (m.type() === 'error') errors.push(`console: ${m.text()}`);
  if (/failed, drawing a generic vessel/i.test(m.text())) generic.push(m.text().slice(0, 160));
});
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
      noPipe: [], badEnds: [], noTerminal: [], facilityPipes: [],
      clashes: S.debug.clashes().map((c) => c.type + ' ' + c.stream + ' x ' + (c.other ?? c.unit ?? 'steel')),
      unresolved: (S.debug.unresolved?.() ?? []).map((u) => u.stream), touching: [], notGhost: [], ghostButRuns: [],
      switchMs, issues: S.debug.issues().map((i) => (i.unit ?? i.type ?? 'site') + ': ' + i.message), active: units.filter((u) => u.active).length, flowing: streams.filter((s) => s.flowing).length, stats: S.stats()};
    // a unit that does not run in this scenario (inactive, or bypassed: the feed passes straight through) is a ghost
    for (const u of units) {
      const st = C.data.unitState(u.id, arg);
      const runs = !!st && st.active !== false && !(st.extra && st.extra.bypassed === true);
      if (!runs && !u.ghost) out.notGhost.push(u.id);
      if (runs && u.ghost) out.ghostButRuns.push(u.id);
    }
    // independent of the router: no two pipes of different streams closer than 0.9 x the sum of their radii, anywhere
    {
      const rad = new Map(streams.map((s) => [s.id, s.radius || 0.03]));
      const segs = [];
      for (const r of S.debug.routes()) for (let i = 0; i + 1 < r.points.length; i++) segs.push({ id: r.id, a: r.points[i], b: r.points[i + 1], r: rad.get(r.id) ?? 0.03 });
      const sd = (p1, q1, p2, q2) => {
        const d1 = [q1[0] - p1[0], q1[1] - p1[1], q1[2] - p1[2]], d2 = [q2[0] - p2[0], q2[1] - p2[1], q2[2] - p2[2]], r = [p1[0] - p2[0], p1[1] - p2[1], p1[2] - p2[2]];
        const dot = (u, v) => u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        const a = dot(d1, d1), e = dot(d2, d2), f = dot(d2, r), c = dot(d1, r), b = dot(d1, d2), den = a * e - b * b;
        let s, t;
        if (a < 1e-12 && e < 1e-12) return Math.hypot(...r);
        if (a < 1e-12) { s = 0; t = Math.min(1, Math.max(0, f / e)); }
        else if (e < 1e-12) { t = 0; s = Math.min(1, Math.max(0, -c / a)); }
        else {
          s = den > 1e-9 ? Math.min(1, Math.max(0, (b * f - c * e) / den)) : 0;
          t = (b * s + f) / e;
          if (t < 0) { t = 0; s = Math.min(1, Math.max(0, -c / a)); } else if (t > 1) { t = 1; s = Math.min(1, Math.max(0, (b - c) / a)); }
        }
        return Math.hypot(r[0] + d1[0] * s - d2[0] * t, r[1] + d1[1] * s - d2[1] * t, r[2] + d1[2] * s - d2[2] * t);
      };
      const seen = new Set();
      for (let i = 0; i < segs.length; i++) for (let j = i + 1; j < segs.length; j++) {
        const A = segs[i], B = segs[j];
        if (A.id === B.id) continue;
        const need = 0.9 * (A.r + B.r);
        if (Math.min(A.a[0], A.b[0]) - need > Math.max(B.a[0], B.b[0]) || Math.min(B.a[0], B.b[0]) - need > Math.max(A.a[0], A.b[0])) continue;
        if (Math.min(A.a[2], A.b[2]) - need > Math.max(B.a[2], B.b[2]) || Math.min(B.a[2], B.b[2]) - need > Math.max(A.a[2], A.b[2])) continue;
        if (sd(A.a, A.b, B.a, B.b) < need) { const k = A.id < B.id ? A.id + ' x ' + B.id : B.id + ' x ' + A.id; if (!seen.has(k)) { seen.add(k); out.touching.push(k); } }
      }
    }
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
    if (r.clashes.length) problems.push(`clashes: ${brief(r.clashes)}`);
    if (r.unresolved.length) problems.push(`no free run found for: ${brief(r.unresolved)}`);
    if (r.touching.length) problems.push(`pipes touching: ${brief(r.touching)}`);
    if (r.notGhost.length) problems.push(`not running but drawn as running: ${brief(r.notGhost)}`);
    if (r.ghostButRuns.length) problems.push(`running but ghosted: ${brief(r.ghostButRuns)}`);
    if (errors.length > before) problems.push(`errors: ${brief(errors.slice(before), 2)}`);
    if (!(r.stats.drawCalls > 0 && r.stats.triangles > 0)) problems.push('nothing drawn');
    const place = new Map(r.place.map((p) => [p[0], p]));
    moved = moved.concat(baseline.filter((p) => { const q = place.get(p[0]); return !q || q[1] !== p[1] || q[2] !== p[2] || q[3] !== p[3]; }).map((p) => `${sc}:${p[0]}`));
    check(`scenario ${sc}: ${r.count} units (${r.active} running, the rest ghosted) without overlap, ${r.flowing} flowing pipes at their nozzles, no clash, plot-plan rules hold`, problems.length === 0, problems.join('; '));
  }
  check('the equipment library never falls back to a generic vessel', generic.length === 0, brief(generic, 3));
  check('the plot plan is identical in every scenario', moved.length === 0, brief(moved));
  // one tag a unit, the same on the 3D label and the hover tag: the label, or the id where units share a label
  const tags = await inPage(`
    const shown = [...document.querySelectorAll('.tws-label.tws-unit b')].map((b) => b.textContent);
    const tips = C.data.units.map((u) => S.debug.tipFor({type: 'unit', id: u.id})?.tag);
    const count = new Map();
    for (const u of C.data.units) count.set(u.label, (count.get(u.label) ?? 0) + 1);
    const want = C.data.units.map((u) => (count.get(u.label) > 1 ? u.id : u.label ?? u.id));
    const twice = (list) => [...new Set(list.filter((t, i) => list.indexOf(t) !== i))];
    return {units: C.data.units.length, shown: shown.length, twiceShown: twice(shown), twiceTips: twice(tips),
      wrong: want.filter((t, i) => tips[i] !== t || !shown.includes(t)), shared: C.data.units.filter((u) => count.get(u.label) > 1).map((u) => u.id)};`);
  check(`every unit has a tag of its own on its 3D label and its hover tag (${tags.shown} labels; units that share a label show their id: ${brief(tags.shared) || 'none'})`,
    tags.shown === tags.units && !tags.twiceShown.length && !tags.twiceTips.length && !tags.wrong.length,
    `${tags.shown} labels for ${tags.units} units; shown twice: ${brief(tags.twiceShown)}; hover tag twice: ${brief(tags.twiceTips)}; not as expected: ${brief(tags.wrong)}`);
  // the bund of the tank farm: net capacity against the largest tank of any scenario, worked out here from the data
  const bunds = await inPage(`
    const L = S.debug.layout, out = [];
    for (const b of L.bunds ?? []) {
      let largest = 0, where = '';
      for (const [sc, s] of Object.entries(C.data.raw.scenarios)) for (const id of b.units) {
        const u = s.units[id], v = u && u.active !== false ? (u.design?.['Total volume']?.[0] ?? 0) : 0;
        if (v > largest) { largest = v; where = id + ' in ' + sc; }
      }
      const ground = b.units.reduce((sum, id) => sum + L.units.get(id).w * L.units.get(id).d, 0);
      out.push({ largest, where, h: b.h, w: b.x1 - b.x0, d: b.z1 - b.z0, net: ((b.x1 - b.x0 - b.t) * (b.z1 - b.z0 - b.t) - ground) * b.h,
        silent: b.units.filter((id) => !S.drawingNotes(id).some((n) => /bund/i.test(n) && /110 %/.test(n))),
        global: S.globalDrawingNotes().some((n) => /bund/i.test(n) && /110 %/.test(n)) });
    }
    return out;`);
  check(`the tank bund holds at least 110 % of its largest tank of any scenario behind a wall of at most 1.8 m, and the drawing notes say so`
    + bunds.map((b) => ` (${b.w.toFixed(1)} m x ${b.d.toFixed(1)} m x ${b.h} m holds ${Math.round(b.net)} m3; largest tank ${b.where}: ${Math.round(b.largest)} m3)`).join(''),
    bunds.length > 0 && bunds.every((b) => b.largest > 0 && b.net >= 1.1 * b.largest && b.h <= 1.8 && !b.silent.length && b.global),
    bunds.map((b) => `needs ${Math.round(1.1 * b.largest)} m3, holds ${Math.round(b.net)} m3; tanks without the note: ${brief(b.silent)}; global note: ${b.global}`).join('; ') || 'no bund');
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
  // every unit: fly to it, then a real click where it shows
  const hidden = [];
  let centre = 0;
  for (const id of allUnits) {
    await inPage('C.setState({selection: null}); S.focus({type: "unit", id: arg}, {duration: 0}); S.renderOnce();', id);
    // how often the middle of the unit's outline is the unit itself (an open structure may show through there)
    centre += await inPage(`
      const u = S.listUnits().find((q) => q.id === arg), rig = S.debug.rig, rect = S.debug.renderer.domElement.getBoundingClientRect();
      const v = rig.controls.target.clone().set(u.cx, u.h / 2, u.cz).project(rig.camera);
      const hit = S.pick(rect.left + (v.x + 1) / 2 * rect.width, rect.top + (1 - v.y) / 2 * rect.height);
      return hit && hit.type === 'unit' && hit.id === arg ? 1 : 0;`, id);
    const p = await clickable('unit', id);
    if (!p) { hidden.push(id); continue; }
    await page.mouse.click(p.x, p.y);
    const sel = await selection();
    if (sel?.type === 'unit' && sel.id === id) clicked.unit.push(id); else wrong.push(`unit ${id} -> ${JSON.stringify(sel)}`);
  }
  const wrongOf = (kind) => wrong.filter((w) => w.startsWith(kind));
  check(`after focusing it, a click selects every unit (${clicked.unit.length} of ${allUnits.length})`, clicked.unit.length === allUnits.length,
    [hidden.length ? `no clickable point: ${brief(hidden)}` : '', wrongOf('unit').length ? `wrong selection: ${brief(wrongOf('unit'), 4)}` : ''].filter(Boolean).join('; '));
  check(`the middle of a focused unit picks that unit (${centre} of ${allUnits.length})`, centre >= 0.9 * allUnits.length);
  // every pipe: fly to it, a visible point of it picks it
  const unpickable = await inPage(`
    const out = [];
    for (const s of S.listStreams()) {
      S.focus({type: 'stream', id: s.id}, {duration: 0}); S.renderOnce();
      const p = S.streamScreenPosition(s.id);
      const hit = p && p.visible ? S.pick(p.x, p.y) : null;
      if (!hit || hit.type !== 'stream' || hit.id !== s.id) out.push(s.id);
    }
    return out;`);
  check(`after focusing it, every pipe has a visible point that picks it (${first.streams - unpickable.length} of ${first.streams})`, unpickable.length === 0, brief(unpickable));
  await inPage('C.setState({selection: null}); S.home({duration: 0}); S.renderOnce();');
  const twoEnded = await inPage('return S.listStreams().filter((s) => s.mode !== "terminal" && s.flowing).sort((a, b) => b.length - a.length).map((s) => s.id);');
  await clickTargets('stream', twoEnded, 6);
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

  // ---------------------------------------------------------- 7. keyboard
  await inPage('C.setState({selection: null}); S.home({duration: 0}); S.renderOnce();');
  const view = () => inPage('const rig = S.debug.rig; rig.update?.(1); const v = rig.view(); return {azimuth: v.azimuth, polar: v.polar, distance: rig.camera.position.distanceTo(rig.controls.target)};');
  const press = async (key) => { await page.keyboard.press(key); await page.waitForTimeout(450); await inPage('S.renderOnce();'); };
  const canvasInfo = await inPage('const c = S.debug.renderer.domElement; c.focus(); return {focused: document.activeElement === c, tabindex: c.getAttribute("tabindex"), label: c.getAttribute("aria-label") || c.parentElement.getAttribute("aria-label") || ""};');
  const k0 = await view();
  await press('ArrowLeft'); const k1 = await view();
  await press('ArrowUp'); const k2 = await view();
  await press('+'); const k3 = await view();
  await press('-'); await press('-'); const k4 = await view();
  await press('h'); await page.waitForTimeout(900); const k5 = await view();
  const someUnit = allUnits[0];
  await inPage('C.setState({selection: {type: "unit", id: arg}}); S.debug.renderer.domElement.focus();', someUnit);
  await press('Escape');
  const afterEsc = await selection();
  await inPage('S.debug.renderer.domElement.blur(); document.body.focus();');
  const k6 = await view();
  await press('ArrowLeft'); const k7 = await view();
  const keyProblems = [];
  if (!canvasInfo.focused || canvasInfo.tabindex === null) keyProblems.push('canvas cannot take the focus');
  if (!canvasInfo.label) keyProblems.push('canvas has no aria-label');
  if (!(Math.abs(k1.azimuth - k0.azimuth) > 0.01)) keyProblems.push('ArrowLeft does not orbit');
  if (!(Math.abs(k2.polar - k1.polar) > 0.005)) keyProblems.push('ArrowUp does not tilt');
  if (!(k3.distance < k2.distance * 0.98)) keyProblems.push('+ does not zoom in');
  if (!(k4.distance > k3.distance * 1.02)) keyProblems.push('- does not zoom out');
  if (!(Math.abs(k5.azimuth - k0.azimuth) < 0.02 && Math.abs(k5.distance - k0.distance) < 0.03 * k0.distance)) keyProblems.push(`H does not return home (${JSON.stringify(k5)} vs ${JSON.stringify(k0)})`);
  if (afterEsc !== null) keyProblems.push('Esc does not clear the selection');
  if (Math.abs(k7.azimuth - k6.azimuth) > 1e-6) keyProblems.push('arrow keys act although the canvas is not focused');
  check('keyboard: arrows orbit, + / - zoom, H home, Esc clears; only while the canvas has the focus', keyProblems.length === 0, keyProblems.join('; '));

  // ------------------------------------------------------- 8. home framing
  const framing = `
    S.home({duration: 0}); await new Promise((r) => setTimeout(r, 200)); S.renderOnce();
    const rig = S.debug.rig, cam = rig.camera, v = rig.controls.target.clone(), b = rig.homeBox;
    cam.updateMatrixWorld();
    const r = {x0: 1e9, x1: -1e9, y0: 1e9, y1: -1e9};
    for (let i = 0; i < 8; i++) { v.set(i & 1 ? b.max.x : b.min.x, i & 2 ? b.max.y : b.min.y, i & 4 ? b.max.z : b.min.z).project(cam); r.x0 = Math.min(r.x0, v.x); r.x1 = Math.max(r.x1, v.x); r.y0 = Math.min(r.y0, v.y); r.y1 = Math.max(r.y1, v.y); }
    // the free rectangle, or one of the rectangles beside an open legend
    let best = 0, inside = false;
    for (const f of rig.freeRects()) {
      const fits = r.x0 >= f.x0 - 0.01 && r.x1 <= f.x1 + 0.01 && r.y0 >= f.y0 - 0.01 && r.y1 <= f.y1 + 0.01;
      const cover = Math.max((r.x1 - r.x0) / (f.x1 - f.x0), (r.y1 - r.y0) / (f.y1 - f.y0));
      if (fits && cover > best) { best = cover; inside = true; }
    }
    const full = rig.freeRect(0);
    const within = r.x0 >= full.x0 - 0.01 && r.x1 <= full.x1 + 0.01 && r.y0 >= full.y0 - 0.01 && r.y1 <= full.y1 + 0.01;
    const coverFull = Math.max((r.x1 - r.x0) / (full.x1 - full.x0), (r.y1 - r.y0) / (full.y1 - full.y0));
    const canvas = S.debug.renderer.domElement.getBoundingClientRect();
    const hud = [...document.querySelectorAll('.tws-hud, .tws-hud *')].map((el) => el.getBoundingClientRect()).filter((q) => q.width > 0);
    const hudInside = hud.length > 0 && hud.every((q) => q.left >= canvas.left - 0.5 && q.right <= canvas.right + 0.5 && q.top >= canvas.top - 0.5 && q.bottom <= canvas.bottom + 0.5);
    return {within, cover: Math.max(inside ? best : 0, within ? coverFull : 0), hudInside, free: rig.freeSize()};`;
  const frameProblems = [];
  for (const [w, h] of [[1280, 720], [878, 818], [390, 800], [1920, 1080]]) {
    await page.setViewportSize({ width: w, height: h });
    await page.waitForTimeout(700);
    const f = await inPage(framing);
    if (!f.within) frameProblems.push(`${w}x${h}: the plant is not wholly inside the free viewport`);
    if (!(f.cover >= 0.7)) frameProblems.push(`${w}x${h}: the plant covers only ${(100 * f.cover).toFixed(0)} % of the limiting dimension of the free viewport (${Math.round(f.free.w)} x ${Math.round(f.free.h)})`);
    if (!f.hudInside) frameProblems.push(`${w}x${h}: compass or scale bar outside the canvas`);
    await shot(`home_${w}x${h}`);
  }
  await page.setViewportSize({ width: 1280, height: 800 });
  await page.waitForTimeout(500);
  check('the home view fills the free viewport at 1280x720, 878x818, 390x800 and 1920x1080; compass and scale bar inside the canvas', frameProblems.length === 0, frameProblems.join('; '));

  // ------------------------------------------------------------- 9. API
  const api = await inPage(`
    const out = [];
    const CUES = ['solid', 'dashed', 'dotted', 'double', 'thick', 'thin', 'banded', 'thin-dashed'];
    const legend = S.pipeLegend?.() ?? [];
    if (legend.length < 5) out.push('pipeLegend() is short');
    for (const e of legend) if (!e.key || !e.label || !/^#[0-9a-f]{6}$/i.test(e.color) || !CUES.includes(e.cue)) out.push('bad legend entry ' + JSON.stringify(e));
    if (new Set(legend.map((e) => e.cue + '|' + e.color)).size !== legend.length) out.push('two legend entries look the same');
    const ghost = S.listUnits().find((u) => u.ghost), running = S.listUnits().find((u) => !u.ghost);
    for (const u of [ghost, running]) {
      if (!u) continue;
      const notes = S.drawingNotes?.(u.id);
      if (!Array.isArray(notes) || notes.some((n) => typeof n !== 'string')) out.push('drawingNotes(' + u.id + ') is not a string[]');
      else if (u.ghost && !notes.some((n) => /ghost/i.test(n))) out.push('drawingNotes of the ghosted ' + u.id + ' does not say why it is ghosted');
    }
    const global = S.globalDrawingNotes?.();
    if (!Array.isArray(global) || !global.length || !global.some((n) => /pipe/i.test(n))) out.push('globalDrawingNotes() does not explain the pipe sizes');
    for (const name of ['setInsets', 'setKeepClear', 'closeUp', 'isolate', 'focus', 'home', 'pick']) if (typeof S[name] !== 'function') out.push('scene.' + name + ' is missing');
    // playback: the label of the frame shows in the scene, the cutaway opens for the run and closes after it
    const before = document.querySelectorAll('.tws-play').length;
    C.bus.emit('fermentor:frame', {t: 12, tau: 60, progress: 0.2, label: 'Lab run 12 h', volumeFraction: 0.5});
    S.renderOnce(); await new Promise((r) => setTimeout(r, 60)); S.renderOnce();
    const shown = [...document.querySelectorAll('.tws-play')].some((el) => /Lab run 12 h/.test(el.textContent));
    if (!shown) out.push('the label of a fermentor:frame is not shown in the scene');
    C.bus.emit('fermentor:frame', {t: 20});                    // optional fields missing: must not throw
    C.bus.emit('fermentor:frame', null);
    S.renderOnce(); await new Promise((r) => setTimeout(r, 60)); S.renderOnce();
    if ([...document.querySelectorAll('.tws-play')].some((el) => el.style.display !== 'none' && el.offsetParent !== null && /Lab run/.test(el.textContent))) out.push('the playback label stays after the run');
    return out;`);
  check('API of this round: pipe legend with cues, drawing notes, close-up / isolate, playback label', api.length === 0, api.join('; '));

  // ------------------------------------------- 10. what is seen is picked
  // The pixels that change when a unit gets selected are the pixels a user
  // reads as "that unit" (its lit body and its outline): they must pick it.
  await inPage('C.setState({scenario: C.data.defaultScenario ?? C.data.scenarioIds[0], overlay: "none", selection: null, hover: null}); await S.debug.whenIdle(); S.home({duration: 0}); S.renderOnce();');
  const seen = await inPage(`
    const gl = S.debug.renderer.domElement, rect = gl.getBoundingClientRect();
    const W = Math.round(rect.width), H = Math.round(rect.height);
    const cv = document.createElement('canvas'); cv.width = W; cv.height = H;
    const g = cv.getContext('2d', {willReadFrequently: true});
    const grab = () => { S.renderOnce(); g.drawImage(gl, 0, 0, W, H); return g.getImageData(0, 0, W, H).data; };
    const flow = C.state.flowAnimation, labels = C.state.labels;
    C.setState({flowAnimation: false, labels: false, selection: null});
    const base = grab().slice();
    const out = {units: 0, samples: 0, own: 0, poor: []};
    for (const u of S.listUnits().filter((u) => u.active)) {
      C.setState({selection: {type: 'unit', id: u.id}});
      const im = grab(), px = [];
      for (let i = 0; i < W * H; i++) { const k = 4 * i; if (Math.abs(im[k] - base[k]) + Math.abs(im[k + 1] - base[k + 1]) + Math.abs(im[k + 2] - base[k + 2]) > 24) px.push(i); }
      if (px.length < 12) continue;
      let n = 0, own = 0;
      for (let j = 0; j < px.length; j += Math.max(1, Math.floor(px.length / 60))) {
        const hit = S.pick(rect.left + (px[j] % W) + 0.5, rect.top + Math.floor(px[j] / W) + 0.5);
        n += 1; if (hit && hit.type === 'unit' && hit.id === u.id) own += 1;
      }
      out.units += 1; out.samples += n; out.own += own;
      if (own < 0.95 * n) out.poor.push(u.id + ' ' + own + '/' + n);
    }
    C.setState({selection: null, flowAnimation: flow, labels});
    S.renderOnce();
    return out;`);
  check(`home view: the pixels a selected unit shows pick that unit, at least 95 % for each of ${seen.units} units (${(100 * seen.own / Math.max(1, seen.samples)).toFixed(1)} % of ${seen.samples} samples)`,
    seen.units > 20 && seen.poor.length === 0, brief(seen.poor));

  // --------------------------------------------------------- 11. robustness
  const robust = await inPage(`
    const out = [];
    const wait = (ms) => new Promise((r) => setTimeout(r, ms));
    // (a) the frame loop sleeps while nothing moves. With the flow animation on, a renderer that is fast
    // enough draws it; a slow one shows arrowheads that stand still instead, says so, and draws nothing more.
    // Both are tried on any machine by telling the scene what a frame costs.
    const flow = C.state.flowAnimation;
    C.setState({flowAnimation: false, hover: null});
    S.home({duration: 0}); S.renderOnce();
    await wait(700);                                            // let the damping of the controls settle
    const raf = window.requestAnimationFrame;
    let calls = 0;
    window.requestAnimationFrame = (fn) => { calls += 1; return raf.call(window, fn); };
    await wait(1500);
    const idle = calls;
    if (idle > 4) out.push('the idle scene asked for ' + idle + ' animation frames in 1.5 s');
    const said = [];
    const offFlow = C.bus.on('scene:flow-status', (e) => said.push(e));
    const arrows = S.debug.pipes.arrows;
    if (!C.state.reducedMotion) {
      S.debug.forcePace(20);
      C.setState({flowAnimation: true});
      await wait(3000);
      const running = calls - idle, fast = S.flowStatus();
      if (running < 3) out.push('on a fast renderer the flow animation asked for only ' + running + ' frames in 3 s');
      if (!fast.on || !fast.animated || fast.reason || fast.message) out.push('on a fast renderer flowStatus() is ' + JSON.stringify(fast));
      if (arrows.visible || document.querySelector('.tws-note.tws-on')) out.push('on a fast renderer the still arrowheads or their note show');
      S.debug.forcePace(400);
      await wait(1500);
      const c0 = calls;
      await wait(3000);
      const slow = S.flowStatus(), note = document.querySelector('.tws-note.tws-on')?.textContent ?? '';
      const flowing = S.listStreams().filter((x) => x.flowing).length;
      if (calls - c0 > 0) out.push('with the animation paused for a slow renderer the scene asked for ' + (calls - c0) + ' frames in 3 s');
      if (!slow.on || slow.animated || slow.reason !== 'slow-renderer' || !/paused/i.test(slow.message) || !/slow/i.test(slow.message)) out.push('on a slow renderer flowStatus() is ' + JSON.stringify(slow));
      if (!arrows.visible || S.debug.pipes.arrowCount < flowing) out.push('on a slow renderer ' + S.debug.pipes.arrowCount + ' arrowheads for ' + flowing + ' flowing pipes, visible: ' + arrows.visible);
      // a ray through the flank of an arrowhead, outside its pipe, hits that pipe (or another pipe in front of it)
      {
        const P = S.debug.pipes, cam = S.debug.rig.camera.position, px = P.uniforms.uPx.value, shape = P.arrowShape;
        let tried = 0, own = 0, missed = 0;
        for (const [id, p, a, radius] of P.arrowList.filter((x, i) => i % 9 === 0)) {
          const v = [p[0] - cam.x, p[1] - cam.y, p[2] - cam.z], t0 = Math.hypot(...v);
          const n = [a[1] * v[2] - a[2] * v[1], a[2] * v[0] - a[0] * v[2], a[0] * v[1] - a[1] * v[0]], nl = Math.hypot(...n);
          if (nl < 0.3 * t0) continue;                         // seen end-on
          const rr = Math.max(radius, shape.minPx * px * t0), back = 0.25 * shape.length * rr, side = 0.6 * 0.75 * shape.base * rr;
          const q = [0, 1, 2].map((k) => p[k] - a[k] * back + (n[k] / nl) * side);
          const d = [q[0] - cam.x, q[1] - cam.y, q[2] - cam.z], dl = Math.hypot(...d);
          const hit = P.pick({origin: cam, direction: {x: d[0] / dl, y: d[1] / dl, z: d[2] / dl}}, 0).exact;
          tried += 1;
          // from the overview many arrowheads lie behind other pipes: a hit on another pipe counts as long as it is in front
          if (hit?.id === id) own += 1; else if (!hit || hit.distance > dl) missed += 1;
        }
        if (tried < 20 || missed > 0 || own < 0.4 * tried) out.push('arrowheads: ' + own + ' of ' + tried + ' picked their pipe through the flank, ' + missed + ' picked nothing or something behind');
      }
      if (!/paused/i.test(note) || !/slow/i.test(note)) out.push('on a slow renderer the view does not say that the animation is paused: "' + note + '"');
      if (!said.some((e) => e?.reason === 'slow-renderer' && e.animated === false)) out.push('no scene:flow-status event for the slow renderer');
      C.setState({flowAnimation: false});
      await wait(300);
      if (arrows.visible || S.flowStatus().on || document.querySelector('.tws-note.tws-on')) out.push('with the flow display off the arrowheads or their note stay');
      // back to what this machine really does: the display and the status agree, and a paused animation draws nothing
      S.debug.forcePace(null);
      C.setState({flowAnimation: true});
      await wait(4000);
      const c1 = calls;
      await wait(2000);
      const real = S.flowStatus(), pace = S.debug.pace();
      if (pace.paused !== (real.reason === 'slow-renderer') || arrows.visible !== !!real.reason) out.push('measured: pace ' + JSON.stringify(pace) + ' but flowStatus() ' + JSON.stringify(real) + ', arrowheads ' + arrows.visible);
      if (pace.paused && calls - c1 > 0) out.push('paused on this renderer, yet ' + (calls - c1) + ' frames asked for in 2 s');
      if (!pace.paused && calls - c1 < 2) out.push('not paused on this renderer, yet only ' + (calls - c1) + ' frames asked for in 2 s');
    }
    offFlow?.();
    window.requestAnimationFrame = raf;
    C.setState({flowAnimation: flow});
    // (b) a theme change is announced once the scene has taken the new colours
    const was = S.debug.theme(), other = was === 'dark' ? 'light' : 'dark', setting = C.state.theme;
    const before = JSON.stringify(S.pipeLegend().map((e) => e.color));
    let told = null;
    const off = C.bus.on('scene:theme-applied', (e) => { told = {theme: e?.theme, colors: JSON.stringify(S.pipeLegend().map((x) => x.color))}; });
    C.setState({theme: other});
    for (let i = 0; i < 40 && !told; i++) await wait(50);
    off?.();
    if (!told) out.push('no scene:theme-applied event after a theme change');
    else if (told.theme !== other || told.colors === before) out.push('scene:theme-applied came before the pipe colours changed');
    await S.debug.whenIdle();
    C.setState({theme: setting});
    await wait(100);
    await S.debug.whenIdle();
    if (S.debug.theme() !== was) out.push('the theme did not come back');
    S.renderOnce();
    return out;`);
  check('robustness: the frame loop sleeps when idle; the flow animation runs on a fast renderer and gives way to still arrowheads and a note on a slow one; scene:theme-applied follows a theme change', robust.length === 0, robust.join('; '));

  // ------------------------------------------------------- 12. performance
  // The page must stay usable where the renderer is slow (this check runs on
  // software WebGL): long tasks of the main thread are counted while the
  // scene does what a visitor makes it do.
  {
    await page.setViewportSize({ width: 1280, height: 720 });
    await inPage('C.setState({scenario: C.data.defaultScenario ?? C.data.scenarioIds[0], overlay: "none", selection: null, hover: null, flowAnimation: true}); await S.debug.whenIdle(); S.home({duration: 0}); S.renderOnce();');
    await page.waitForTimeout(3000);
    const perf = [];
    const tasksSince = (t0) => page.evaluate((t) => window.__longTasks.filter((e) => e[0] + e[1] > t).map((e) => [Math.round(e[0] - t), Math.round(e[1])]), t0);
    const now = () => page.evaluate(() => performance.now());
    const home = await inPage('const s = S.stats(); return {drawCalls: s.drawCalls, triangles: s.triangles, pace: S.debug.pace()};');
    console.log(`home view, nothing selected: ${home.drawCalls} draw calls, ${home.triangles} triangles a frame; a frame costs the page ${home.pace.cost} ms here, ${home.pace.paused ? 'so the flow animation is paused and arrowheads show the direction' : `the flow animation draws every ${home.pace.interval} ms`}`);

    // (a) three scenario switches, 10 s each
    const others = first.scenarios.filter((id) => id !== first.scenarios[0]).slice(0, 2).concat(first.scenarios[0]);
    for (const sc of others) {
      const t0 = await now();
      await inPage('C.setState({scenario: arg});', sc);
      await page.waitForTimeout(10000);
      const tasks = (await tasksSince(t0)).filter((e) => e[0] < 10000);
      const total = tasks.reduce((sum, e) => sum + e[1], 0);
      const late = Math.max(0, ...tasks.filter((e) => e[0] > 2000).map((e) => e[1]));
      console.log(`  scenario -> ${sc}: long tasks ${total} ms in 10 s, longest ${Math.max(0, ...tasks.map((e) => e[1]))} ms, longest after 2 s ${late} ms`);
      if (total >= 2500) perf.push(`${sc}: ${total} ms of long tasks in the 10 s after the switch`);
      if (late > 1000) perf.push(`${sc}: a long task of ${late} ms later than 2 s after the switch`);
    }

    // (b) five workspace tabs (the full app only)
    const tabs = await page.evaluate(() => [...document.querySelectorAll('[id^="tw-tab-"]')].filter((el) => el.offsetParent !== null).map((el) => el.id));
    if (tabs.length >= 2) {
      let worst = 0;
      for (let i = 0; i < 5; i++) {
        const t0 = await now();
        await page.evaluate((id) => document.getElementById(id).click(), tabs[(i + 1) % tabs.length]);
        await page.waitForTimeout(1500);
        worst = Math.max(worst, ...(await tasksSince(t0)).map((e) => e[1]));
      }
      console.log(`  five workspace tabs: longest long task ${worst} ms`);
      if (worst > 500) perf.push(`a workspace tab made a long task of ${worst} ms`);
      await page.evaluate((id) => document.getElementById(id).click(), tabs[0]);
      await page.waitForTimeout(800);
    } else console.log('  five workspace tabs: skipped, this build has no workspace tabs (scene harness)');

    // (c) a 300 px pan drag: the scene stops asking for frames
    await inPage('C.setState({flowAnimation: false, selection: null, hover: null}); await S.debug.whenIdle(); S.home({duration: 0}); S.renderOnce();');
    await page.waitForTimeout(1200);
    const spot = await inPage(`
      const r = S.debug.renderer.domElement.getBoundingClientRect();
      for (let gy = 0.3; gy < 0.9; gy += 0.1) for (let gx = 0.85; gx > 0.3; gx -= 0.05) {
        const x = Math.round(r.left + r.width * gx), y = Math.round(r.top + r.height * gy);
        const a = document.elementFromPoint(x, y), b = document.elementFromPoint(x - 300, y);
        if (a && a.tagName === 'CANVAS' && b && b.tagName === 'CANVAS') return {x, y};
      }
      return null;`);
    if (spot) {
      await page.evaluate(() => {
        const raf = window.requestAnimationFrame;
        window.__frames = { n: 0, last: 0, raf };
        window.requestAnimationFrame = (fn) => { window.__frames.n += 1; window.__frames.last = performance.now(); return raf.call(window, fn); };
      });
      await page.mouse.move(spot.x, spot.y);
      await page.mouse.down({ button: 'right' });
      await page.mouse.move(spot.x - 150, spot.y, { steps: 3 });
      await page.mouse.move(spot.x - 300, spot.y, { steps: 3 });
      await page.mouse.up({ button: 'right' });
      const up = await now();
      await page.waitForTimeout(4500);
      const pan = await page.evaluate((t) => { const f = window.__frames; window.requestAnimationFrame = f.raf; return { frames: f.n, settled: Math.round(f.last - t), quiet: Math.round(performance.now() - f.last) }; }, up);
      console.log(`  300 px pan: ${pan.frames} frames asked for, the last one ${Math.max(0, pan.settled)} ms after the button came up`);
      if (pan.settled > 3000 || pan.quiet < 1000) perf.push(`a pan still asked for frames ${pan.settled} ms after the drag`);
      if (pan.frames < 2) perf.push('the pan drag moved nothing');
    } else perf.push('no free 300 px of canvas for the pan drag');

    // (d) theme switch
    {
      const t0 = await now();
      const told = await inPage(`
        const was = S.debug.theme(), setting = C.state.theme, t0 = performance.now();
        let at = null;
        const off = C.bus.on('scene:theme-applied', () => { at ??= performance.now() - t0; });
        C.setState({theme: was === 'dark' ? 'light' : 'dark'});
        for (let i = 0; i < 100 && at === null; i++) await new Promise((r) => setTimeout(r, 50));
        off?.();
        await new Promise((r) => setTimeout(r, 5000));
        C.setState({theme: setting});
        await new Promise((r) => setTimeout(r, 3000));
        return at;`);
      const worst = Math.max(0, ...(await tasksSince(t0)).filter((e) => e[0] < 5000).map((e) => e[1]));
      console.log(`  theme switch: scene:theme-applied after ${told === null ? '-' : Math.round(told)} ms, longest long task ${worst} ms`);
      if (told === null || told > 2000) perf.push(`scene:theme-applied came after ${told} ms`);
      if (worst > 1500) perf.push(`the theme switch made a long task of ${worst} ms`);
    }

    // (e) hover: what the pick costs while the pointer moves, over 20 points (second pass: the trees exist)
    const hover = await inPage(`
      const r = S.debug.renderer.domElement.getBoundingClientRect();
      S.home({duration: 0}); S.renderOnce();
      const pts = [];
      for (let i = 0; i < 20; i++) pts.push([r.left + r.width * (0.4 + 0.5 * ((i * 37) % 20) / 20), r.top + r.height * (0.15 + 0.45 * ((i * 53) % 20) / 20)]);
      const pass = () => { const t = performance.now(); let hits = 0; for (const [x, y] of pts) if (S.debug.hoverPick(x, y)) hits += 1; return {mean: (performance.now() - t) / pts.length, hits}; };
      const firstPass = pass(), second = pass();
      const unit = S.listUnits().find((u) => u.active);
      C.setState({selection: {type: 'unit', id: unit.id}});
      const selected = pass();
      C.setState({selection: null});
      return {first: firstPass.mean, mean: second.mean, hits: second.hits, selected: selected.mean};`);
    console.log(`  hover pick over 20 points: ${hover.mean.toFixed(2)} ms mean (${hover.first.toFixed(2)} ms on the first pass, ${hover.selected.toFixed(2)} ms with a unit selected), ${hover.hits} of them on something`);
    if (hover.mean >= 5 || hover.first >= 5 || hover.selected >= 5) perf.push(`a hover pick costs ${Math.max(hover.mean, hover.first, hover.selected).toFixed(1)} ms`);

    // idle: no frames at all
    const idle = await inPage(`
      C.setState({flowAnimation: false, hover: null, selection: null}); S.renderOnce();
      await new Promise((r) => setTimeout(r, 1500));
      const raf = window.requestAnimationFrame; let n = 0;
      window.requestAnimationFrame = (fn) => { n += 1; return raf.call(window, fn); };
      await new Promise((r) => setTimeout(r, 5000));
      window.requestAnimationFrame = raf;
      C.setState({flowAnimation: true});
      return n;`);
    console.log(`  idle for 5 s (flow animation off): ${idle} frames asked for`);
    if (idle > 0) perf.push(`${idle} frames asked for while idle`);
    check('performance on a slow renderer: scenario switches, workspace tabs, pan, theme switch and hover keep the page responsive; idle draws nothing', perf.length === 0, perf.join('; '));
  }

  // (c) no WebGL: one clear error, nothing half-built in the viewport, the rest of the page lives
  {
    const ctx2 = await browser.newContext({ viewport: { width: 1000, height: 700 } });
    const p2 = await ctx2.newPage();
    const said = [];
    p2.on('console', (m) => said.push(m.text()));
    p2.on('pageerror', (e) => said.push(e.message));
    await p2.addInitScript(() => {
      try { localStorage.setItem('tw.welcome.dismissed', 'true'); } catch { /* no storage */ }
      const get = HTMLCanvasElement.prototype.getContext;
      HTMLCanvasElement.prototype.getContext = function getContext(type, ...rest) { return /webgl/i.test(type) ? null : get.call(this, type, ...rest); };
    });
    await p2.goto(`${pathToFileURL(path.resolve(htmlPath)).href}#bar=0`);
    await p2.waitForFunction(() => !document.getElementById('twin-boot') || document.querySelector('.tws-canvas'), null, { timeout: 60000 }).catch(() => {});
    await p2.waitForTimeout(1500);
    const left = await p2.evaluate(() => ({ canvas: document.querySelectorAll('canvas.tws-canvas').length, parts: document.querySelectorAll('.tws-msg, .tws-labels').length, scene: !!window.__twinScene }));
    const clear = said.filter((t) => /WebGL is not available/.test(t)).length;
    const noWebGL = [];
    if (!clear) noWebGL.push(`no "WebGL is not available" error (${brief(said, 2)})`);
    if (left.canvas || left.parts) noWebGL.push(`${left.canvas} canvas and ${left.parts} other scene elements left in the page`);
    if (left.scene) noWebGL.push('a scene object exists without WebGL');
    check('without WebGL the scene throws "WebGL is not available" and leaves nothing in the viewport', noWebGL.length === 0, noWebGL.join('; '));
    await ctx2.close();
  }

  check('no console or page errors during the whole run', errors.length === 0, brief(errors, 4));
} catch (err) {
  check('the check itself ran to the end', false, err.stack ?? String(err));
  if (errors.length) console.log(errors.slice(0, 6).join('\n'));
} finally {
  await browser.close();
}

console.log(`\n${results.length - failed} of ${results.length} checks passed`);
process.exit(failed ? 1 : 0);
