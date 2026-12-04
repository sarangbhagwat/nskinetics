// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Tests of the educational content (src/content). node --test, no dependencies.
//
// Static checks need no data. Checks that need data/plant_data.json (it is
// committed) FAIL when the file is absent or unreadable; they never skip.

import { test } from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

import {
  PLACEHOLDER_RE, extractPlaceholders, resolvePath, isKnownFilter, renderText, formatValue, spikeSummary,
} from '../src/content/placeholders.js';
import {
  COURSES, CONDITIONS, KIND_INFO, UNIT_INFO, getUnitInfo, unitNoteTexts, noteApplies,
} from '../src/content/units.js';
import { TOURS } from '../src/content/tours.js';
import { EXERCISES } from '../src/content/exercises.js';
import { GLOSSARY } from '../src/content/glossary.js';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const ROOT = path.resolve(HERE, '..');
const DATA_PATH = path.join(ROOT, 'data', 'plant_data.json');
const README = fs.readFileSync(path.join(ROOT, 'README.md'), 'utf8');

let DATA = null;
let DATA_ERROR = null;
if (fs.existsSync(DATA_PATH)) {
  try { DATA = JSON.parse(fs.readFileSync(DATA_PATH, 'utf8')); } catch (e) { DATA_ERROR = e; }
}
const NO_DATA = DATA ? false : `data/plant_data.json ${DATA_ERROR ? `unreadable (${DATA_ERROR.message})` : 'absent'}`;
const ran = new Set();
const needData = () => assert.ok(DATA, `${NO_DATA}: the data-dependent content checks need it`);

const TOUR_SCENARIOS = ['A', 'B', 'opt_PI_TRY_informed'];
const OVERLAYS = ['none', 'temperature', 'pressure', 'mass_flow', 'phase', 'ethanol', 'isobutanol',
  'water', 'glucose', 'installed_cost', 'heat_duty', 'power'];
const ROOTS = ['meta', 'scenario', 'feeding', 'kinetics', 'fermentation', 'tea', 'thermo', 'chem', 'area',
  'unit', 'stream'];

// ------------------------------------------------------------ helpers

function readmeKinds() {
  const m = /Kinds \(map from `unit\.kind`\):([\s\S]*?)\n\n/.exec(README);
  assert.ok(m, 'README kind list not found');
  return [...m[1].matchAll(/`([a-z_]+)`/g)].map((x) => x[1]);
}

/** Every string in a (nested) object, with a locator. */
function strings(obj, where, out = []) {
  if (typeof obj === 'string') out.push({ where, text: obj });
  else if (Array.isArray(obj)) obj.forEach((x, i) => strings(x, `${where}[${i}]`, out));
  else if (obj && typeof obj === 'object') for (const [k, v] of Object.entries(obj)) strings(v, `${where}.${k}`, out);
  return out;
}

function allContentStrings() {
  return [
    ...strings(KIND_INFO, 'KIND_INFO'),
    ...strings(UNIT_INFO, 'UNIT_INFO'),
    ...strings(TOURS, 'TOURS'),
    ...strings(EXERCISES, 'EXERCISES'),
    ...strings(GLOSSARY, 'GLOSSARY'),
  ];
}

function scenarioIds() { return DATA ? Object.keys(DATA.scenarios || {}) : []; }
function hasScenario(id) { return !!DATA?.scenarios?.[id]; }
const unitIds = () => new Set((DATA?.units || []).map((u) => u.id));
const streamIds = () => new Set((DATA?.streams || []).map((s) => s.id));
const areaIds = () => new Set((DATA?.areas || []).map((a) => a.id));

/** Render; return the list of problems (unresolved paths, NaN, filter errors). */
function problems(text, sc) {
  const r = renderText(text, DATA, sc);
  const out = r.missing.map((p) => `unresolved {{${p}}}`);
  if (/NaN|undefined|Infinity/.test(r.text)) out.push(`bad number in "${r.text}"`);
  return out;
}

function exerciseScenarios(ex) {
  if (ex.scenario) return [ex.scenario];
  if (ex.scenarios) return ex.scenarios;
  return scenarioIds();
}

// ------------------------------------------------------------ static checks

test('placeholder grammar: every placeholder parses, has a known root and known filters', () => {
  const bad = [];
  let n = 0;
  for (const { where, text } of allContentStrings()) {
    if (/\.tex$/.test(where)) continue; // LaTeX braces are not placeholders
    // unbalanced braces
    const open = (text.match(/\{\{/g) || []).length;
    const close = (text.match(/\}\}/g) || []).length;
    if (open !== close) bad.push(`${where}: unbalanced {{ }}`);
    for (const p of extractPlaceholders(text)) {
      n++;
      const bare = p.path.replace(/^@[^:]+:/, '');
      const root = bare.split('.')[0];
      if (!ROOTS.includes(root)) bad.push(`${where}: unknown root in {{${p.path}}}`);
      if (bare.split('.').length < 2) bad.push(`${where}: path too short {{${p.path}}}`);
      for (const f of p.filters) if (!isKnownFilter(f)) bad.push(`${where}: unknown filter "${f}" in {{${p.path}}}`);
      const scn = /^@([^:]+):/.exec(p.path);
      if (scn && !TOUR_SCENARIOS.includes(scn[1])) bad.push(`${where}: pinned scenario ${scn[1]} not in ${TOUR_SCENARIOS}`);
    }
  }
  assert.ok(n > 300, `expected many placeholders, found ${n}`);
  assert.deepEqual(bad, []);
});

test('formatValue: conversions and formats', () => {
  assert.equal(formatValue(373.15, ['C', '0f']), '100');
  assert.equal(formatValue(3.6e6, ['MW', '1f']), '1.0');
  assert.equal(formatValue(0.1234, ['%1']), '12.3%');
  assert.equal(formatValue(2500, ['t/h', '1f']), '2.5');
  assert.equal(formatValue(1, ['M$/y', '3f'], { meta: { operating_hours: 8000 } }), '0.008');
});

test('KIND_INFO covers every equipment kind of the README', () => {
  const kinds = readmeKinds();
  assert.ok(kinds.length >= 35, `parsed ${kinds.length} kinds`);
  const missing = kinds.filter((k) => !KIND_INFO[k]);
  assert.deepEqual(missing, [], 'kinds without KIND_INFO');
  for (const [k, info] of Object.entries(KIND_INFO)) {
    for (const f of ['title', 'what', 'how']) assert.ok(typeof info[f] === 'string' && info[f].length > 3, `${k}.${f}`);
    for (const f of ['principles', 'lookFor', 'courses', 'misconceptions']) assert.ok(Array.isArray(info[f]), `${k}.${f} is an array`);
    assert.ok(Array.isArray(info.equations), `${k}.equations`);
    for (const e of info.equations) {
      assert.ok(e.label && e.plain, `${k}: equation needs label and plain`);
    }
    for (const c of info.courses) assert.ok(c in COURSES, `${k}: unknown course ${c}`);
  }
});

test('UNIT_INFO entries have a role; notes are strings or {when, text} with a known condition', () => {
  for (const [id, info] of Object.entries(UNIT_INFO)) {
    assert.ok(typeof info.role === 'string' && info.role.length > 10, `${id}.role`);
    assert.ok(!PLACEHOLDER_RE.test(info.role), `${id}.role must not contain placeholders`);
    PLACEHOLDER_RE.lastIndex = 0;
    for (const n of unitNoteTexts(info)) {
      assert.ok(typeof n.text === 'string' && n.text.length > 0, `${id}: note text`);
      if (n.when) assert.ok(n.when in CONDITIONS, `${id}: unknown condition ${n.when}`);
    }
  }
  assert.ok(Object.keys(UNIT_INFO).length >= 118, 'one entry per unit');
});

test('glossary: 80+ terms, unique ids, cross-references resolve', () => {
  assert.ok(GLOSSARY.length >= 80, `${GLOSSARY.length} terms`);
  const ids = new Set();
  for (const g of GLOSSARY) {
    assert.ok(/^[a-z0-9-]+$/.test(g.id), `bad id ${g.id}`);
    assert.ok(!ids.has(g.id), `duplicate id ${g.id}`);
    ids.add(g.id);
    assert.ok(g.term && g.definition, `${g.id}: term and definition`);
  }
  const terms = new Set(GLOSSARY.map((g) => g.term.toLowerCase()));
  assert.equal(terms.size, GLOSSARY.length, 'duplicate terms');
  const broken = GLOSSARY.flatMap((g) => (g.see || []).filter((s) => !ids.has(s) || s === g.id).map((s) => `${g.id} -> ${s}`));
  assert.deepEqual(broken, []);
});

test('tours: structure, overlays, scenarios, focus ids known to UNIT_INFO', () => {
  assert.ok(TOURS.length >= 6 && TOURS.length <= 8, `${TOURS.length} tours`);
  const ids = new Set();
  for (const t of TOURS) {
    assert.ok(!ids.has(t.id), `duplicate tour ${t.id}`); ids.add(t.id);
    assert.ok(t.title && t.summary && [1, 2, 3].includes(t.level) && t.minutes > 0, `${t.id} header`);
    for (const c of t.courses || []) assert.ok(c in COURSES, `${t.id}: course ${c}`);
    assert.ok(TOUR_SCENARIOS.includes(t.scenario), `${t.id}: scenario ${t.scenario}`);
    assert.ok(t.stops.length >= 6 && t.stops.length <= 14, `${t.id}: ${t.stops.length} stops`);
    for (const [i, s] of t.stops.entries()) {
      const at = `${t.id}#${i}`;
      assert.ok(s.title && s.text, `${at}: title/text`);
      assert.ok(['unit', 'stream', 'area'].includes(s.focus?.type), `${at}: focus type`);
      if (s.focus.type === 'unit') assert.ok(s.focus.id in UNIT_INFO, `${at}: unknown unit ${s.focus.id}`);
      for (const u of s.highlight?.units || []) assert.ok(u in UNIT_INFO, `${at}: unknown highlight unit ${u}`);
      if (s.overlay) assert.ok(OVERLAYS.includes(s.overlay), `${at}: overlay ${s.overlay}`);
      if (s.scenario) assert.ok(TOUR_SCENARIOS.includes(s.scenario), `${at}: scenario ${s.scenario}`);
      if (s.question) assert.ok(s.question.prompt && s.question.answer, `${at}: question`);
      const sentences = s.text.replace(/\{\{[^}]*\}\}/g, 'X').split(/[.!?](?:\s|$)/).filter((x) => x.trim()).length;
      assert.ok(sentences >= 2 && sentences <= 6, `${at}: ${sentences} sentences`);
    }
  }
});

test('exercises: structure, courses, levels, choice answers', () => {
  assert.ok(EXERCISES.length >= 24, `${EXERCISES.length} exercises`);
  const ids = new Set();
  for (const ex of EXERCISES) {
    assert.ok(!ids.has(ex.id), `duplicate exercise ${ex.id}`); ids.add(ex.id);
    assert.ok(ex.title && ex.prompt, `${ex.id}: title/prompt`);
    assert.ok(ex.course in COURSES, `${ex.id}: course ${ex.course}`);
    assert.ok([1, 2, 3].includes(ex.level), `${ex.id}: level`);
    assert.ok(Array.isArray(ex.data), `${ex.id}: data`);
    for (const d of ex.data) {
      assert.ok(d.label && d.path, `${ex.id}: data item`);
      for (const f of (d.filters || '').split('|').map((x) => x.trim()).filter(Boolean)) {
        assert.ok(isKnownFilter(f), `${ex.id}: filter ${f}`);
      }
    }
    assert.ok(Array.isArray(ex.hints) && ex.hints.length >= 1 && ex.hints.length <= 3, `${ex.id}: 1-3 hints`);
    for (const s of exerciseScenarios(ex)) assert.ok(TOUR_SCENARIOS.includes(s), `${ex.id}: scenario ${s}`);
    if (ex.focus) assert.ok(ex.focus in UNIT_INFO, `${ex.id}: focus ${ex.focus}`);
    if (ex.type === 'choice') {
      assert.ok(Array.isArray(ex.choices) && ex.choices.length >= 2, `${ex.id}: choices`);
      assert.ok(ex.choices.some((c) => c.id === ex.answer?.choice), `${ex.id}: answer.choice`);
      assert.ok(typeof ex.solution === 'string', `${ex.id}: solution`);
    } else {
      assert.equal(ex.type, 'numeric', `${ex.id}: type`);
      assert.equal(typeof ex.answer?.compute, 'function', `${ex.id}: compute`);
      assert.equal(typeof ex.solve, 'function', `${ex.id}: solve`);
      assert.ok(ex.answer.units !== undefined && ex.answer.tolerance > 0 && ex.answer.tolerance < 0.2, `${ex.id}: units/tolerance`);
    }
  }
  const byCourse = {};
  for (const ex of EXERCISES) byCourse[ex.course] = (byCourse[ex.course] || 0) + 1;
  for (const c of Object.keys(COURSES)) assert.ok(byCourse[c] >= 2, `course ${c} has ${byCourse[c] || 0} exercises`);
  for (const l of [1, 2, 3]) assert.ok(EXERCISES.some((e) => e.level === l), `level ${l}`);
});

// ------------------------------------------------------------ data checks

test('data: tour and exercise scenarios exist', () => {
  needData();
  ran.add('scenarios');
  const missing = TOUR_SCENARIOS.filter((s) => !hasScenario(s));
  assert.deepEqual(missing, [], `scenarios missing from data (have ${scenarioIds().join(', ')})`);
});

test('data: every unit has UNIT_INFO and every UNIT_INFO key is a unit', () => {
  needData();
  ran.add('units');
  const ids = unitIds();
  const noInfo = [...ids].filter((id) => !getUnitInfo(DATA.units.find((u) => u.id === id)).info);
  assert.deepEqual(noInfo, [], 'units without UNIT_INFO');
  const orphan = Object.keys(UNIT_INFO).filter((id) => !ids.has(id));
  assert.deepEqual(orphan, [], 'UNIT_INFO keys that are not units in the data');
  const kinds = new Set(DATA.units.map((u) => u.kind));
  const noKind = [...kinds].filter((k) => !KIND_INFO[k]);
  assert.deepEqual(noKind, [], 'data kinds without KIND_INFO');
});

test('data: unit notes resolve wherever they can be shown', () => {
  needData();
  ran.add('notes');
  const bad = [];
  for (const unit of DATA.units) {
    const { info } = getUnitInfo(unit);
    for (const sc of scenarioIds()) {
      const active = DATA.scenarios[sc].units?.[unit.id]?.active;
      if (!active) continue;
      for (const n of unitNoteTexts(info)) {
        if (!noteApplies(n, DATA, sc)) continue;
        for (const p of problems(n.text, sc)) bad.push(`${unit.id} [${sc}]: ${p}`);
      }
    }
  }
  assert.deepEqual(bad, []);
});

test('data: tour targets exist and tour placeholders resolve', () => {
  needData();
  ran.add('tours');
  const U = unitIds(), S = streamIds(), A = areaIds();
  const bad = [];
  for (const t of TOURS) {
    let sc = t.scenario;
    for (const [i, s] of t.stops.entries()) {
      const at = `${t.id}#${i}`;
      if (s.scenario) sc = s.scenario;
      const set = { unit: U, stream: S, area: A }[s.focus.type];
      if (!set.has(s.focus.id)) bad.push(`${at}: focus ${s.focus.type} ${s.focus.id} not in data`);
      for (const u of s.highlight?.units || []) if (!U.has(u)) bad.push(`${at}: highlight unit ${u}`);
      for (const x of s.highlight?.streams || []) if (!S.has(x)) bad.push(`${at}: highlight stream ${x}`);
      if (!hasScenario(sc)) continue;
      for (const txt of [s.text, s.question?.prompt, s.question?.answer].filter(Boolean)) {
        for (const p of problems(txt, sc)) bad.push(`${at} [${sc}]: ${p}`);
      }
    }
  }
  assert.deepEqual(bad, []);
});

test('data: exercise answers are finite, solutions reproduce them, all texts resolve', () => {
  needData();
  ran.add('exercises');
  const bad = [];
  let checked = 0;
  for (const ex of EXERCISES) {
    for (const sc of exerciseScenarios(ex)) {
      if (!hasScenario(sc)) { bad.push(`${ex.id}: scenario ${sc} not in data`); continue; }
      for (const d of ex.data) {
        const v = resolvePath(DATA, sc, d.path);
        if (v === undefined) bad.push(`${ex.id} [${sc}]: data path ${d.path} unresolved`);
      }
      const texts = [ex.prompt, ...(ex.hints || []), ...(ex.choices || []).flatMap((c) => [c.text, c.feedback])];
      if (typeof ex.solution === 'string') texts.push(ex.solution);
      for (const txt of texts) for (const p of problems(txt, sc)) bad.push(`${ex.id} [${sc}]: ${p}`);
      if (ex.type === 'choice') { checked++; continue; }
      let a, s;
      try {
        a = ex.answer.compute(DATA, sc);
        s = ex.solve(DATA, sc);
      } catch (e) { bad.push(`${ex.id} [${sc}]: ${e.message}`); continue; }
      if (!Number.isFinite(a)) { bad.push(`${ex.id} [${sc}]: answer ${a}`); continue; }
      if (!(Math.abs(s.answer - a) <= 1e-9 * Math.max(1, Math.abs(a)))) bad.push(`${ex.id} [${sc}]: solve ${s.answer} != ${a}`);
      if (!Array.isArray(s.steps) || !s.steps.length) bad.push(`${ex.id} [${sc}]: no steps`);
      const joined = (s.steps || []).join(' ');
      if (/NaN|undefined|Infinity|—/.test(joined)) bad.push(`${ex.id} [${sc}]: bad number in steps: ${joined}`);
      checked++;
    }
  }
  assert.ok(checked >= 24, `checked ${checked}`);
  assert.deepEqual(bad, []);
});

test('review fixes: no "Idle:" prefixes, no "(s)" plurals, no osmotic story as the model\'s reason', () => {
  for (const [id, info] of Object.entries(UNIT_INFO)) {
    if (info.inactive) assert.ok(!/^Idle\b/.test(info.inactive), `${id}.inactive starts with Idle`);
  }
  for (const { where, text } of allContentStrings()) {
    assert.ok(!/\w\(s\)/.test(text), `${where}: "(s)" plural`);
  }
  const stories = allContentStrings().filter(({ text }) => /osmotic/i.test(text) && /spike|fed-batch|charge/i.test(text));
  for (const { where, text } of stories) assert.ok(/not model|leaves out|no substrate|does not capture/i.test(text), `${where}: osmotic stress must be flagged as not modelled`);
});

const REVIEWED = ['fresh-water-intensity', 'jet-cooker-steam', 'tray-efficiency', 'electricity-balance'];

test('data: corrected exercises agree with the model in A, B and opt_PI_TRY_informed', async () => {
  needData();
  ran.add('review');
  const { plantMetrics } = await import('../src/ui/metrics.js');
  const { effectiveEfficiency } = await import('../src/lab/dl_mt.js');
  const ex = Object.fromEntries(EXERCISES.map((e) => [e.id, e]));
  for (const id of REVIEWED) assert.deepEqual([...exerciseScenarios(ex[id])].sort(), [...TOUR_SCENARIOS].sort(), `${id} scenarios`);
  for (const sc of TOUR_SCENARIOS) {
    const S = DATA.scenarios[sc];
    // 1. water intensity = the inspector KPI
    const kpi = plantMetrics(DATA, sc).waterPerAlcohol;
    const w = ex['fresh-water-intensity'].answer.compute(DATA, sc);
    assert.ok(Math.abs(w / kpi - 1) < 1e-9, `${sc}: water ${w} vs KPI ${kpi}`);
    // 2. jet cooker closes on the simulated steam flow
    const steam = ex['jet-cooker-steam'].answer.compute(DATA, sc);
    const sim = S.streams.steam.F_mass / 1000;
    assert.ok(Math.abs(steam / sim - 1) < 0.01, `${sc}: jet-cooker steam ${steam} vs simulated ${sim}`);
    // 3. tray efficiency: ratio as asked, model E as the lab shows it
    const e = S.units.D201.extra;
    assert.ok(Math.abs(ex['tray-efficiency'].answer.compute(DATA, sc) - 100 * e.theoretical_stages / e.actual_stages) < 1e-9);
    const E = effectiveEfficiency(e.theoretical_stages, e.theoretical_feed_stage, e.actual_stages);
    const steps = ex['tray-efficiency'].solve(DATA, sc).steps.join(' ');
    assert.ok(steps.includes(`${Math.round(E * 100)}%`), `${sc}: tray steps should quote E = ${E}`);
    // 4. electricity rule: condenser duty and net zero
    const b = S.units.BT801.extra;
    const cond = b.electricity_produced * 3600 / b.turbogenerator_efficiency * (1 - b.turbogenerator_efficiency);
    assert.ok(Math.abs(cond / Math.abs(b.turbine_condenser_duty) - 1) < 0.005, `${sc}: condenser ${cond} vs ${b.turbine_condenser_duty}`);
    assert.ok(Math.abs(S.tea.electricity.net) < 1, `${sc}: net electricity ${S.tea.electricity.net}`);
    const gas = ex['electricity-balance'].answer.compute(DATA, sc);
    assert.ok(gas > 0 && gas * 1000 < b.natural_gas, `${sc}: gas for power ${gas} t/h`);
  }
});

test('data: every placeholder renders cleanly wherever its text can be shown', () => {
  needData();
  const ALL = scenarioIds();
  assert.equal(ALL.length, 10, `expected the ten committed scenarios, got ${ALL.length}`);
  // A rendered text must not carry a failed value. "—" is what renderText puts
  // for an unresolved path, so the rendered text may hold no more dashes than
  // the source text has outside its placeholders.
  const BAD = /NaN|undefined|Infinity|\bnull\b|\[object Object\]|\{\{|\}\}/;
  const dashes = (t) => (t.match(/—/g) || []).length;
  const bad = [];
  let rendered = 0;
  const check = (where, text, scs) => {
    if (typeof text !== 'string' || !text.includes('{{')) return;
    const src = dashes(text.replace(PLACEHOLDER_RE, ''));
    for (const sc of scs) {
      const r = renderText(text, DATA, sc);
      rendered++;
      if (r.missing.length) bad.push(`${where} [${sc}]: unresolved ${r.missing.join(', ')}`);
      else if (BAD.test(r.text)) bad.push(`${where} [${sc}]: "${r.text.match(BAD)[0]}" in: ${r.text}`);
      else if (dashes(r.text) > src) bad.push(`${where} [${sc}]: a value rendered as "—": ${r.text}`);
    }
  };
  // tours: in the scenario each stop describes (the player switches to it); unpinned stops in all ten
  for (const t of TOURS) {
    let pinned = t.scenario;
    t.stops.forEach((s, i) => {
      if (s.scenario) pinned = s.scenario;
      const scs = pinned ? [pinned] : ALL;
      for (const x of [s.title, s.text, s.question?.prompt, s.question?.answer]) check(`tour ${t.id}#${i}`, x, scs);
    });
  }
  // exercises: in every scenario the exercise may be opened in
  for (const ex of EXERCISES) {
    const scs = exerciseScenarios(ex);
    const texts = [ex.title, ex.prompt, ex.solution, ...(ex.hints || []), ...(ex.given || []),
      ...(ex.choices || []).flatMap((c) => [c.text, c.feedback])];
    for (const x of texts) check(`exercise ${ex.id}`, x, scs);
  }
  // unit notes and roles: in all ten scenarios, wherever the inspector shows them
  for (const unit of DATA.units) {
    const { info } = getUnitInfo(unit);
    if (!info) continue;
    for (const sc of ALL) {
      const active = DATA.scenarios[sc].units?.[unit.id]?.active;
      check(`unit ${unit.id} role`, info.role, [sc]);
      if (!active) { check(`unit ${unit.id} inactive`, info.inactive, [sc]); continue; }
      for (const n of unitNoteTexts(info)) if (noteApplies(n, DATA, sc)) check(`unit ${unit.id} note`, n.text, [sc]);
    }
  }
  // glossary and equipment kinds: scenario independent, checked in all ten
  for (const g of GLOSSARY) check(`glossary ${g.id}`, g.definition, ALL);
  for (const { where, text } of strings(KIND_INFO, 'KIND_INFO')) if (!/\.tex$/.test(where)) check(where, text, ALL);
  assert.ok(rendered > 500, `only ${rendered} renders`);
  assert.deepEqual(bad, []);
  // every data-dependent check above ran (none skipped)
  for (const k of ['scenarios', 'units', 'notes', 'tours', 'exercises', 'review']) assert.ok(ran.has(k), `data check "${k}" did not run`);
});

test('review round 1b: explicit overlays, PI/TRY expanded, consistent duty wording', () => {
  for (const t of TOURS) {
    t.stops.forEach((s, i) => {
      assert.ok('overlay' in s, `${t.id} stop ${i} (${s.title}) must set overlay explicitly`);
      assert.ok(OVERLAYS.includes(s.overlay), `${t.id} stop ${i}: unknown overlay ${s.overlay}`);
    });
  }
  // Acronyms PI and TRY: expanded in the same text where they first appear.
  const texts = [];
  for (const t of TOURS) for (const s of t.stops) texts.push([`${t.id}/${s.title}`, [s.title, s.text, s.question?.prompt, s.question?.answer].filter(Boolean).join(' ')]);
  for (const e of EXERCISES) texts.push([e.id, JSON.stringify(e, (k, v) => (typeof v === 'function' ? undefined : v))]);
  for (const g of GLOSSARY) texts.push([`glossary/${g.id}`, `${g.term} ${g.definition}`]);
  for (const [where, txt] of texts) {
    const plain = txt.replace(/opt_PI_[A-Za-z_]+/g, '');
    if (/\bPI\b/.test(plain)) assert.match(plain, /profitability index/i, `${where}: PI used without "profitability index"`);
    if (/\bTRY\b/.test(plain)) assert.match(plain, /titer, rate and yield/i, `${where}: TRY used without "titer, rate and yield"`);
  }
  const ids = new Set(GLOSSARY.map((g) => g.id));
  assert.ok(ids.has('pi') && ids.has('try'), 'glossary entries for PI and TRY');
  // Fermentor heat stop reconciles simulated duty, hand estimate and the double booking.
  const ferm = TOURS.find((t) => t.id === 'inside-the-fermentor').stops.find((s) => s.text.includes('Reactor duty'));
  assert.match(ferm.text, /Heat released by fermentation/);
  assert.match(ferm.text, /twice/);
  // Beer-column stop names the reboiler duty and gives the condenser duty.
  const beer = TOURS.find((t) => t.id === 'corn-to-ethanol').stops.find((s) => s.text.includes('D201.extra.reboiler_duty'));
  assert.match(beer.text, /reboiler duty/);
  assert.match(beer.text, /D201\.extra\.condenser_duty/);
  // Decanter stop highlights both U202 outlets.
  const dec = TOURS.find((t) => t.id === 'isobutanol-recovery').stops.find((s) => s.title === 'The decanter jumps the azeotrope');
  for (const id of ['S301_organic', 'S301_aqueous']) assert.ok(dec.highlight.streams.includes(id));
});

test('review round 1c: no US-unit literal contradicts what a placeholder or the inspector shows', () => {
  const US = '(?:ft²|ft\\^2|ft|lb|hp|gal|gpm|psi|BTU)';
  const CONVERTS = /\|\s*(?:m_from_ft|m2_from_ft2|kW_from_hp|m3h_from_gpm|bar_from_psi|MW|kW|t\/h|bar|C)\b/;
  const strings = [];
  const walk = (where, v) => {
    if (typeof v === 'string') strings.push([where, v]);
    else if (Array.isArray(v)) v.forEach((x, i) => walk(`${where}[${i}]`, x));
    else if (v && typeof v === 'object') for (const [k, x] of Object.entries(v)) walk(`${where}.${k}`, x);
  };
  walk('KIND_INFO', KIND_INFO); walk('UNIT_INFO', UNIT_INFO); walk('TOURS', TOURS); walk('EXERCISES', EXERCISES);
  const adj = new RegExp(`\\{\\{([^}]*)\\}\\}\\s*\\(?${US}\\b`, 'g');
  for (const [where, s] of strings) {
    for (const m of s.matchAll(adj)) {
      // A literal US unit right after a placeholder is allowed only if the placeholder does not convert units.
      assert.ok(!CONVERTS.test(m[1]), `${where}: "${m[0]}" labels a converted value with a US unit`);
    }
  }
  // Equipment descriptions that talk about US design units must say the inspector shows SI.
  const us = new RegExp(`\\b${US}(?![\\w/])`);
  const kindStrings = [];
  const walkK = (where, v) => {
    if (typeof v === 'string') kindStrings.push([where, v]);
    else if (Array.isArray(v)) v.forEach((x, i) => walkK(`${where}[${i}]`, x));
    else if (v && typeof v === 'object') for (const [k, x] of Object.entries(v)) if (k !== 'equations') walkK(`${where}.${k}`, x);
  };
  walkK('KIND_INFO', KIND_INFO);
  for (const [where, s] of kindStrings) {
    if (/\.lookFor\[/.test(where) && us.test(s)) {
      assert.match(s, /inspector/i, `${where}: mentions US design units without saying the inspector shows SI: ${s}`);
    }
  }
});

test('spike counts read naturally in all ten scenarios', () => {
  needData();
  const texts = [];
  for (const n of unitNoteTexts(UNIT_INFO.V406)) if (/spike_summary/.test(n.text)) texts.push(n);
  for (const t of TOURS) for (const s of t.stops) if (/spike_summary|n_spikes/.test(s.text)) texts.push({ text: s.text });
  assert.ok(texts.length >= 3, 'spike sentences found');
  for (const sc of scenarioIds()) {
    for (const n of texts) {
      const r = renderText(n.text, DATA, sc).text;
      assert.ok(!/\b(?:1|one) (?:\w+ ){0,3}spikes\b/.test(r), `[${sc}] singular count with plural noun: ${r}`);
      assert.ok(!/of the allowed 1\b|of the 1 allowed/.test(r), `[${sc}] "of the allowed 1": ${r}`);
      assert.ok(!/\b(?:0|zero) (?:\w+ ){0,3}spikes?\b/.test(r), `[${sc}] zero count written as a number: ${r}`);
    }
  }
  // every (fired, allowed) shape
  const S = (n, m) => spikeSummary({ fermentation: { results: { n_spikes: n } }, feeding: { max_n_spikes: m } });
  assert.equal(S(1, 1), 'fired its one allowed glucose spike');
  assert.equal(S(4, 7), 'fired four of the seven allowed glucose spikes');
  assert.equal(S(0, 7), 'fired no glucose spike (seven were allowed)');
  assert.equal(S(0, 0), 'was run with no glucose spikes allowed');
  assert.equal(S(8, 8), 'fired all eight allowed glucose spikes');
  assert.equal(S(7, 16), 'fired 7 of the 16 allowed glucose spikes');
});

test('tiny values use the shared scientific-notation helper', async () => {
  const { sci } = await import('../src/ui/format.js');
  assert.equal(formatValue(4.75e-5, ['sig3']), sci(4.75e-5, 3));
  assert.equal(formatValue(-1.2e-7, []), sci(-1.2e-7, 3));
  assert.equal(formatValue(0.0123, ['sig3']), '0.0123');
  // no hard-coded e-notation in any content text
  for (const { where, text } of allContentStrings()) assert.ok(!/\d(?:\.\d+)?e[-+]?\d/.test(text), `${where}: e-notation in text`);
});
