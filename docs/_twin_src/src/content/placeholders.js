// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Placeholder grammar of the educational content, and its reference resolver.
//
// Content text (units.js, tours.js, exercises.js) may contain placeholders
// `{{path}}` or `{{path | filter | filter ...}}`. The UI replaces each one with
// a number or string read from data/plant_data.json for the active scenario
// (or for a scenario named in the path). Use `renderText` below; it is pure
// (no DOM) and is the single implementation shared by the UI and the tests.
//
// ---------------------------------------------------------------- the path
//
//   [@<scenarioId>:]<root>.<segment>.<segment>...
//
// An optional `@<scenarioId>:` prefix pins the path to that scenario (for
// comparisons), e.g. `{{@A:tea.MPSP.ethanol | 0.3f}}`. Without it the path is
// read in the scenario the text is rendered for.
//
// Roots (S = the scenario record data.scenarios[id]):
//
//   meta.<key>...                  data.meta (e.g. meta.operating_hours, meta.cepci)
//   scenario.<key>                 S.id | S.label | S.description
//   feeding.<key>                  S.feeding (threshold_conc, target_conc, max_n_spikes, ...)
//   kinetics.<key>...              S.kinetics (kinetics.parameters.k_7, kinetics.aeration.<key>, ...)
//   fermentation.<key>...          S.fermentation (results.ethanol_titer, events.tau,
//                                  events.aeration_end, events.spikes.length, series.<name>.max, ...)
//   fermentation.spike_summary     derived string, a clause that follows "the batch":
//                                  "fired 4 of the 7 allowed glucose spikes", "fired its one
//                                  allowed glucose spike", "fired no glucose spike (7 were
//                                  allowed)", "was run with no glucose spikes allowed", ...
//   tea.<key>...                   S.tea (IRR, MPSP.ethanol, TCI, production.DDGS, prices.corn,
//                                  by_area.<areaId>.installed_cost, cost_breakdown.<item>.cost_per_year,
//                                  sensitivity.<parameter>.baseline, ...)
//   thermo.<key>...                data.thermo (scenario independent), e.g.
//                                  thermo.isobutanol_water.lle.x_organic
//   chem.<chemicalId>.<field>      data.chemicals record (MW, name, formula, group)
//   area.<areaId>.<field>          data.areas record (name, code, description)
//
//   unit.<unitId>.<field>          scenario state S.units[id]: installed_cost, purchase_cost,
//                                  utility_cost, power (kW, + consumed, - produced),
//                                  duty (net kJ/h), active (true/false)
//                                  or static topology data.units[id]: label, name, kind,
//                                  area, cls, line
//   unit.<unitId>.design.<key>     value of the [value, units] pair S.units[id].design[key]
//   unit.<unitId>.design_units.<key>   units string of the same pair
//   unit.<unitId>.purchase_costs.<item>
//   unit.<unitId>.extra.<key>...   S.units[id].extra (class-specific results)
//   unit.<unitId>.heating_duty     derived: sum of heat-utility duties > 0 (kJ/h, >= 0)
//   unit.<unitId>.cooling_duty     derived: sum of heat-utility duties < 0 (kJ/h, <= 0)
//   unit.<unitId>.hu.<agent>.<f>   derived: sum over heat utilities of that agent of
//                                  f = duty (kJ/h) | flow (kmol/h) | cost ($/h); 0 if none.
//                                  Agents: low_pressure_steam, medium_pressure_steam,
//                                  high_pressure_steam, cooling_water, chilled_water, ...
//
//   stream.<streamId>.<field>      S.streams[id]: F_mass (kg/h), F_mol (kmol/h), F_vol (m3/h),
//                                  T (K), P (Pa), H (kJ/h), price ($/kg), cost ($/h), phase
//   stream.<streamId>.comp.<chem>  kg/h of one chemical (0 when absent: the exporter omits
//                                  flows below 1e-6 kg/h)
//   stream.<streamId>.massfrac.<chem>  derived: comp/F_mass (0 when F_mass is 0)
//   stream.<streamId>.molfrac.<chem>   derived: (comp/MW)/F_mol (0 when F_mol is 0)
//   stream.<streamId>.conc.<chem>      derived: comp/F_vol in kg/m3 (= g/L)
//
// Keys after design., design_units., purchase_costs., comp., massfrac.,
// molfrac. and conc. are taken verbatim to the end of the path, so they may
// contain spaces and dots: `unit.V406.design.Reactor volume`.
//
// Inside any object, a segment that names an array element is matched against
// the element's `id`, `area`, `item`, `parameter`, `name` or `agent` field, or
// read as a 0-based index. On an array of numbers the segment may be a
// reducer: `max`, `min`, `first`, `last`, `length`, `sum`, `mean`; under
// fermentation.series also `tmax` (the time, from fermentation.t, at which the
// series peaks).
//
// A path resolves to a finite number, a non-empty string or a boolean;
// anything else (missing key, null, NaN) is "unresolved" and the UI must not
// show the sentence that contains it (see renderText().missing).
//
// ------------------------------------------------------------- the filters
//
// Filters run left to right after a `|`. Unit conversions first, then at most
// one number format. Units are never appended automatically: write them in the
// text ("{{stream.corn.F_mass | t/h | 0.1f}} t/h").
//
//   conversions            from -> to
//   C                      K -> deg C            (x - 273.15)
//   bar | kPa | atm        Pa -> bar | kPa | atm
//   MW | kW | GJ/h         kJ/h -> MW | kW | GJ/h
//   t/h                    kg/h -> t/h
//   kt/y                   kg/h -> kt/y          (x * meta.operating_hours / 1e6)
//   M$ | k$                $ -> million $ | thousand $
//   M$/y                   $/h -> million $/y    (x * meta.operating_hours / 1e6)
//   per_y                  per hour -> per year (x * meta.operating_hours)
//   m_from_ft | m2_from_ft2 | kW_from_hp | m3h_from_gpm | bar_from_psi
//                          the US-customary design results BioSTEAM reports
//   abs | neg              |x| | -x
//   x100                   x * 100 (no % sign; use `%` to get the sign)
//
//   number formats
//   Nf or .Nf              N decimals, thousands separated by commas (0f, 1f, 0.2f)
//   sigN                   N significant figures (sig2, sig3, ...), thousands commas
//                          (|x| < 1e-3: scientific notation, "4.75×10⁻⁵", via ui/format.js sci)
//   % or %N                x*100 with N decimals (default 1) followed by "%"
//   raw                    String(value), no formatting
//   (none)                 numbers: sig3; strings and booleans: as is
//
// Negative numbers are written with a true minus sign (U+2212).

import { sci } from '../ui/format.js';

const ARRAY_KEYS = ['id', 'area', 'item', 'parameter', 'name', 'agent'];
const VERBATIM_AFTER = new Set(['design', 'design_units', 'purchase_costs', 'comp',
  'massfrac', 'molfrac', 'conc']);
const REDUCERS = {
  max: (a) => Math.max(...a),
  min: (a) => Math.min(...a),
  first: (a) => a[0],
  last: (a) => a[a.length - 1],
  length: (a) => a.length,
  sum: (a) => a.reduce((s, x) => s + x, 0),
  mean: (a) => (a.length ? a.reduce((s, x) => s + x, 0) / a.length : null),
};

/** Regular expression matching one placeholder; group 1 = path, group 2 = filters. */
export const PLACEHOLDER_RE = /\{\{\s*([^}|]+?)\s*((?:\|[^}|]*)*)\}\}/g;

/** All placeholders of a text: [{raw, path, filters: [..]}]. */
export function extractPlaceholders(text) {
  if (typeof text !== 'string') return [];
  const out = [];
  for (const m of text.matchAll(PLACEHOLDER_RE)) {
    out.push({
      raw: m[0],
      path: m[1].trim(),
      filters: (m[2] || '').split('|').map((f) => f.trim()).filter(Boolean),
    });
  }
  return out;
}

function isNumArray(a) {
  return Array.isArray(a) && a.every((x) => typeof x === 'number');
}

function pickFromArray(arr, seg) {
  for (const el of arr) {
    if (el && typeof el === 'object') {
      for (const k of ARRAY_KEYS) if (el[k] === seg) return el;
    }
  }
  if (/^\d+$/.test(seg)) return arr[Number(seg)];
  return undefined;
}

// Walk an object along '.'-separated segments with array matching/reducers.
function walk(node, segs, ctx = {}) {
  for (let i = 0; i < segs.length; i++) {
    const seg = segs[i];
    if (node == null) return undefined;
    if (Array.isArray(node)) {
      if (isNumArray(node) && seg in REDUCERS) {
        if (!node.length) return undefined;
        node = REDUCERS[seg](node);
        continue;
      }
      if (isNumArray(node) && seg === 'tmax' && ctx.t) {
        if (!node.length) return undefined;
        let k = 0;
        for (let j = 1; j < node.length; j++) if (node[j] > node[k]) k = j;
        node = ctx.t[k];
        continue;
      }
      node = pickFromArray(node, seg);
      continue;
    }
    if (typeof node !== 'object') return undefined;
    if (seg in node) { node = node[seg]; continue; }
    // allow a key that itself contains dots: greedily join the remaining segments
    let found = false;
    for (let j = segs.length; j > i + 1; j--) {
      const key = segs.slice(i, j).join('.');
      if (key in node) { node = node[key]; i = j - 1; found = true; break; }
    }
    if (!found) return undefined;
  }
  return node;
}

function scenarioRecord(data, scenarioId) {
  return data?.scenarios?.[scenarioId];
}

function heatUtilities(state) {
  return Array.isArray(state?.heat_utilities) ? state.heat_utilities : [];
}

function chemMW(data, chem) {
  const c = (data.chemicals || []).find((x) => x.id === chem);
  return c ? c.MW : undefined;
}

function resolveUnit(data, S, rest) {
  const [id, field, ...more] = rest;
  if (!id || !field) return undefined;
  const st = S?.units?.[id];
  const topo = (data.units || []).find((u) => u.id === id);
  if (!topo && !st) return undefined;
  const key = more.join('.');
  switch (field) {
    case 'design': {
      const pair = st?.design?.[key];
      return Array.isArray(pair) ? pair[0] : pair;
    }
    case 'design_units': {
      const pair = st?.design?.[key];
      return Array.isArray(pair) ? pair[1] : undefined;
    }
    case 'purchase_costs':
      return st?.purchase_costs?.[key];
    case 'extra':
      return walk(st?.extra, more);
    case 'heating_duty':
      if (!st) return undefined;
      return heatUtilities(st).reduce((s, h) => s + (h.duty > 0 ? h.duty : 0), 0);
    case 'cooling_duty':
      if (!st) return undefined;
      return heatUtilities(st).reduce((s, h) => s + (h.duty < 0 ? h.duty : 0), 0);
    case 'hu': {
      if (!st) return undefined;
      const [agent, f] = more;
      if (!agent || !['duty', 'flow', 'cost'].includes(f)) return undefined;
      return heatUtilities(st).filter((h) => h.agent === agent)
        .reduce((s, h) => s + (Number.isFinite(h[f]) ? h[f] : 0), 0);
    }
    default:
      if (more.length) return undefined;
      if (st && field in st) return st[field];
      if (topo && field in topo) return topo[field];
      return undefined;
  }
}

function resolveStream(data, S, rest) {
  const [id, field, ...more] = rest;
  if (!id || !field) return undefined;
  const st = S?.streams?.[id];
  if (!st) return undefined;
  const chem = more.join('.');
  const comp = (c) => (st.comp && Number.isFinite(st.comp[c]) ? st.comp[c] : 0);
  const known = (c) => (data.chemicals || []).some((x) => x.id === c);
  switch (field) {
    case 'comp':
      return known(chem) ? comp(chem) : undefined;
    case 'massfrac':
      if (!known(chem)) return undefined;
      return st.F_mass ? comp(chem) / st.F_mass : 0;
    case 'molfrac': {
      const MW = chemMW(data, chem);
      if (!MW) return undefined;
      return st.F_mol ? comp(chem) / MW / st.F_mol : 0;
    }
    case 'conc':
      if (!known(chem)) return undefined;
      return st.F_vol ? comp(chem) / st.F_vol : 0;
    default:
      if (more.length) return undefined;
      return st[field];
  }
}

function splitPath(path) {
  let scenarioOverride = null;
  let p = path.trim();
  const m = /^@([^:]+):(.*)$/.exec(p);
  if (m) { scenarioOverride = m[1].trim(); p = m[2].trim(); }
  const segs = p.split('.').map((s) => s.trim());
  // re-join verbatim keys (design.<key with dots>, comp.<chem>, ...)
  for (let i = 0; i < segs.length - 1; i++) {
    if (VERBATIM_AFTER.has(segs[i]) && (segs[0] === 'unit' || segs[0] === 'stream') && i >= 2) {
      return { scenarioOverride, segs: [...segs.slice(0, i + 1), segs.slice(i + 1).join('.')] };
    }
  }
  return { scenarioOverride, segs };
}

const NUMBER_WORDS = ['no', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten'];
const countWord = (n) => (n >= 0 && n < NUMBER_WORDS.length ? NUMBER_WORDS[n] : String(n));

/**
 * A natural clause for "the batch ___": how many glucose spikes fired out of
 * how many the feeding policy allowed. Undefined when either count is missing.
 */
export function spikeSummary(S) {
  const n = S?.fermentation?.results?.n_spikes;
  const max = S?.feeding?.max_n_spikes;
  if (!Number.isFinite(n) || !Number.isFinite(max)) return undefined;
  const N = Math.round(n), M = Math.round(max);
  // Spell out counts only when every count in the clause is ten or less ("seven of the 16" reads badly).
  const w = (k) => (M <= 10 ? countWord(k) : String(k));
  if (M <= 0) return 'was run with no glucose spikes allowed';
  if (N <= 0) return `fired no glucose spike (${M === 1 ? 'one was' : `${w(M)} were`} allowed)`;
  if (N >= M) return M === 1 ? 'fired its one allowed glucose spike' : `fired all ${w(M)} allowed glucose spikes`;
  return `fired ${w(N)} of the ${w(M)} allowed glucose spikes`;
}

/**
 * Resolve a placeholder path (no filters) for one scenario.
 * Returns a finite number, a non-empty string or a boolean; `undefined` when
 * the path does not resolve.
 */
export function resolvePath(data, scenarioId, path) {
  if (!data) return undefined;
  const { scenarioOverride, segs } = splitPath(path);
  const sid = scenarioOverride || scenarioId;
  const S = scenarioRecord(data, sid);
  const [root, ...rest] = segs;
  let v;
  switch (root) {
    case 'meta': v = walk(data.meta, rest); break;
    case 'thermo': v = walk(data.thermo, rest); break;
    case 'scenario': v = S ? walk(S, rest) : undefined; break;
    case 'feeding': v = walk(S?.feeding, rest); break;
    case 'kinetics': v = walk(S?.kinetics, rest); break;
    case 'fermentation':
      v = rest.length === 1 && rest[0] === 'spike_summary' ? spikeSummary(S)
        : walk(S?.fermentation, rest, { t: S?.fermentation?.t });
      break;
    case 'tea': v = walk(S?.tea, rest); break;
    case 'chem': v = walk((data.chemicals || []).find((c) => c.id === rest[0]), rest.slice(1)); break;
    case 'area': v = walk((data.areas || []).find((a) => a.id === rest[0]), rest.slice(1)); break;
    case 'unit': v = resolveUnit(data, S, rest); break;
    case 'stream': v = resolveStream(data, S, rest); break;
    default: v = undefined;
  }
  if (typeof v === 'number') return Number.isFinite(v) ? v : undefined;
  if (typeof v === 'string') return v.length ? v : undefined;
  if (typeof v === 'boolean') return v;
  return undefined;
}

// ------------------------------------------------------------- formatting
const CONVERSIONS = {
  C: (x) => x - 273.15,
  bar: (x) => x / 1e5,
  kPa: (x) => x / 1e3,
  atm: (x) => x / 101325,
  MW: (x) => x / 3.6e6,
  kW: (x) => x / 3600,
  'GJ/h': (x) => x / 1e6,
  't/h': (x) => x / 1e3,
  'kt/y': (x, h) => (x * h) / 1e6,
  'M$': (x) => x / 1e6,
  'k$': (x) => x / 1e3,
  'M$/y': (x, h) => (x * h) / 1e6,
  per_y: (x, h) => x * h,
  m_from_ft: (x) => x * 0.3048,
  m2_from_ft2: (x) => x * 0.09290304,
  kW_from_hp: (x) => x * 0.745699872,
  m3h_from_gpm: (x) => x * 0.227124707,
  bar_from_psi: (x) => x * 0.0689475729,
  abs: (x) => Math.abs(x),
  neg: (x) => -x,
  x100: (x) => x * 100,
};
const NEEDS_HOURS = new Set(['kt/y', 'M$/y', 'per_y']);

function group(intStr) {
  return intStr.replace(/\B(?=(\d{3})+(?!\d))/g, ',');
}

function fixed(x, n) {
  const s = Math.abs(x).toFixed(n);
  const [i, d] = s.split('.');
  const body = d !== undefined ? `${group(i)}.${d}` : group(i);
  const isZero = Number(s) === 0;
  return (x < 0 && !isZero ? '−' : '') + body;
}

// Below this magnitude sigN switches to scientific notation, written by the
// codebase's one helper (src/ui/format.js sci: "4.75×10⁻⁵", true minus).
const SCI_BELOW = 1e-3;

function sig(x, n) {
  if (x === 0) return '0';
  if (Math.abs(x) < SCI_BELOW) return sci(x, n);
  const mag = Math.floor(Math.log10(Math.abs(x)));
  const decimals = Math.max(0, n - 1 - mag);
  const rounded = Number(x.toPrecision(n));
  return fixed(rounded, Math.min(decimals, 12));
}

/** Known filter names (for validation). */
export function isKnownFilter(f) {
  return f in CONVERSIONS || f === 'raw' || /^(\d*\.)?\d+f$/.test(f) || /^sig\d+$/.test(f)
    || /^%\d?$/.test(f);
}

/** Apply filters to a resolved value; returns a display string. */
export function formatValue(value, filters = [], data = null) {
  if (typeof value !== 'number') return String(value);
  let x = value;
  let out = null;
  const hours = data?.meta?.operating_hours;
  for (const f of filters) {
    if (f in CONVERSIONS) {
      if (NEEDS_HOURS.has(f) && !Number.isFinite(hours)) throw new Error('meta.operating_hours missing');
      x = CONVERSIONS[f](x, hours);
    } else if (f === 'raw') {
      out = String(x);
    } else if (/^(\d*\.)?\d+f$/.test(f)) {
      out = fixed(x, Number(f.replace(/^\d*\./, '').slice(0, -1)));
    } else if (/^sig\d+$/.test(f)) {
      out = sig(x, Number(f.slice(3)));
    } else if (/^%\d?$/.test(f)) {
      out = `${fixed(x * 100, f.length > 1 ? Number(f.slice(1)) : 1)}%`;
    } else {
      throw new Error(`unknown placeholder filter "${f}"`);
    }
  }
  return out ?? sig(x, 3);
}

/**
 * Replace every placeholder of `text` for `scenarioId`.
 * Returns {text, missing: [paths that did not resolve]}. An unresolved
 * placeholder is replaced by an em dash; the UI should hide a sentence or a
 * note with missing values rather than show a dash.
 */
export function renderText(text, data, scenarioId) {
  const missing = [];
  if (typeof text !== 'string') return { text: '', missing };
  const out = text.replace(PLACEHOLDER_RE, (_m, path, filt) => {
    const v = resolvePath(data, scenarioId, path.trim());
    if (v === undefined) { missing.push(path.trim()); return '—'; }
    const filters = (filt || '').split('|').map((f) => f.trim()).filter(Boolean);
    try {
      return formatValue(v, filters, data);
    } catch (err) {
      missing.push(path.trim());
      return '—';
    }
  });
  return { text: out, missing };
}

/**
 * A numeric getter for exercise `compute`/`solve` functions:
 * `const v = getter(data, scenario); v('stream.corn.F_mass')`.
 * Throws when the path does not resolve to a finite number.
 */
export function getter(data, scenarioId) {
  return (path) => {
    const x = resolvePath(data, scenarioId, path);
    if (typeof x !== 'number' || !Number.isFinite(x)) {
      throw new Error(`path "${path}" does not resolve to a number in scenario "${scenarioId}"`);
    }
    return x;
  };
}

/** Format a number for worked solutions (same rules as the `sigN` / `Nf` filters). */
export function fmt(x, spec = 'sig3') {
  return formatValue(x, [spec]);
}
