// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Number formatting, unit conversion and table export for the UI shell.
// Pure (no DOM): unit-tested in tests/ui.test.mjs.
//
// Every number the shell prints goes through `num` / `qty` / `fv`, which use
// the content resolver's formatter (src/content/placeholders.js formatValue:
// thousands commas, true minus sign, sigN / Nf / %N specs and the same
// conversion filters: C, bar, MW, t/h, kt/y, M$, M$/y, ...), so numbers in
// panels, tours and exercises look alike.
import { formatValue } from '../content/placeholders.js';

export const DASH = '—';
const NBSP = ' ';
const isNum = (x) => typeof x === 'number' && Number.isFinite(x);

/**
 * Format a number. `spec` is a placeholder number format ('sig3', '0f', '1f',
 * '%1', ...) or 'auto' (default): thousands with commas for |x| >= 10 000,
 * 3 significant figures down to 0.001, scientific below.
 * `filters` are conversion filters applied first (e.g. ['MW']).
 */
export function num(x, spec = 'auto', filters = [], hours) {
  if (!isNum(x)) return DASH;
  const data = hours ? { meta: { operating_hours: hours } } : null;
  let v = x;
  if (filters.length) {
    // convert through formatValue's filters by asking for a raw result
    v = Number(formatValue(x, [...filters, 'raw'], data));
  }
  const a = Math.abs(v);
  // >= 1,000: whole units, at least 4 and at most 6 significant figures (the
  // data carry 6): 1,883.73 -> "1,884", never "1,880"; 1,082,488 -> "1,082,490".
  if (a >= 1e3 && (spec === 'auto' || /^sig\d$/.test(spec))) return formatValue(a >= 1e6 ? Number(v.toPrecision(6)) : v, ['0f']);
  if (spec !== 'auto') return formatValue(v, [spec]);
  if (a === 0) return '0';
  if (Number.isInteger(v)) return formatValue(v, ['0f']);
  if (a >= 1e-3) return formatValue(v, ['sig3']);
  return sci(v, 2);
}

/** Convert a number with the placeholder conversion filters ('C', 'MW', 'M$/y', ...). */
export function conv(x, filters, hours) {
  if (!isNum(x)) return null;
  const data = hours ? { meta: { operating_hours: hours } } : null;
  return Number(formatValue(x, [...[].concat(filters), 'raw'], data));
}

/** Scientific notation with a true minus and a superscript-free "×10^": 1.2×10⁻⁵. */
export function sci(x, digits = 2) {
  if (!isNum(x)) return DASH;
  if (x === 0) return '0';
  const [m, e] = x.toExponential(digits - 1).split('e');
  const sup = { '-': '⁻', '+': '', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
  const exp = [...String(Number(e))].map((c) => sup[c] ?? c).join('');
  return `${m.replace('-', '−')}×10${exp}`;
}

/** Number plus units, joined by a no-break space ("12.3 MW"); DASH when missing. */
export function qty(x, units, spec = 'auto', filters = [], hours) {
  const s = num(x, spec, filters, hours);
  if (s === DASH) return DASH;
  return units ? `${s}${NBSP}${units}` : s;
}

/** Percent of a fraction (0.123 -> "12.3 %"). */
export function pct(frac, decimals = 1) {
  if (!isNum(frac)) return DASH;
  return `${formatValue(frac * 100, [`${decimals}f`])}${NBSP}%`;
}

/** Signed number for deltas: "+1.2", "−0.3", "0". */
export function signed(x, spec = 'auto') {
  if (!isNum(x)) return DASH;
  const s = num(x, spec);
  if (x > 0 && s !== '0' && !/^0(\.0+)?$/.test(s)) return `+${s}`;
  return s;
}

/**
 * Difference of a value against a reference: {abs, rel, sign, better}.
 * `better` is 'up' (higher is better), 'down' or null; the result's `tone`
 * is 'good' | 'bad' | 'neutral'.
 */
export function delta(value, reference, better = null) {
  if (!isNum(value) || !isNum(reference)) return null;
  const abs = value - reference;
  const rel = reference !== 0 ? abs / Math.abs(reference) : null;
  const tiny = Math.abs(abs) <= 1e-9 * Math.max(1, Math.abs(reference)) || (rel !== null && Math.abs(rel) < 5e-4);
  const sign = tiny ? 0 : Math.sign(abs);
  let tone = 'neutral';
  if (sign && better) tone = (better === 'up') === (sign > 0) ? 'good' : 'bad';
  return { abs, rel, sign, tone };
}

// ------------------------------------------------------------------ SI units
// BioSTEAM keeps US-customary units in `design`; the shell shows SI and keeps
// the original in a tooltip. Factors are exact definitions.
const SI = {
  ft: [0.3048, 'm'],
  in: [25.4, 'mm'],
  'ft^2': [0.09290304, 'm²'], ft2: [0.09290304, 'm²'],
  'ft^3': [0.028316846592, 'm³'], ft3: [0.028316846592, 'm³'],
  lb: [0.45359237, 'kg'],
  hp: [0.745699872, 'kW'],
  gpm: [0.227124707, 'm³/h'],
  gal: [0.003785411784, 'm³'],
  psi: [0.0689475729, 'bar'],
  'lb/hr': [0.45359237, 'kg/h'],
  'BTU/hr': [1.05505585262 / 3.6e6, 'MW'], // 1 BTU = 1.05505585262 kJ
  'kJ/hr': [1 / 3.6e6, 'MW'],
  'kg/hr': [1, 'kg/h'],
  'kmol/hr': [1, 'kmol/h'],
  'm3/hr': [1, 'm³/h'], 'm^3/hr': [1, 'm³/h'],
  'L/min': [0.06, 'm³/h'],
  hr: [1, 'h'],
  m3: [1, 'm³'], 'm^3': [1, 'm³'],
  m2: [1, 'm²'], 'm^2': [1, 'm²'],
  'kW/m^2/K': [1, 'kW/(m²·K)'],
};

/**
 * Convert a design value [value, units] to SI for display.
 * @returns {{value, units, converted: boolean, original: string}}
 */
export function toSI(value, units) {
  const u = (units ?? '').trim();
  const original = typeof value === 'number' ? `${num(value)}${u ? `${NBSP}${u}` : ''}` : String(value);
  if (typeof value !== 'number' || !(u in SI)) {
    const pretty = { Ratio: '', '': '' }[u] ?? u;
    return { value, units: pretty, converted: false, original };
  }
  const [f, to] = SI[u];
  return { value: value * f, units: to, converted: f !== 1, original };
}

/** Units BioSTEAM writes that toSI knows (for tests and docs). */
export const SI_UNITS = Object.keys(SI);

// ---------------------------------------------------------------- tables
/**
 * Rows to delimiter-separated text (RFC 4180 quoting).
 * columns: [{key, label, get?(row) -> value, csv?(row) -> string}]
 * Numbers are written in full precision (no thousands separators).
 */
export function toDelimited(rows, columns, sep = ',') {
  const cell = (v) => {
    if (v == null) return '';
    let s = typeof v === 'number' ? (Number.isFinite(v) ? String(v) : '') : String(v);
    if (s.includes(sep) || /["\r\n]/.test(s) || (sep === ',' && s.includes(';'))) s = `"${s.replace(/"/g, '""')}"`;
    return s;
  };
  const head = columns.map((c) => cell(c.label ?? c.key)).join(sep);
  const body = rows.map((r) => columns.map((c) => {
    const v = c.csv ? c.csv(r) : c.get ? c.get(r) : r[c.key];
    return cell(v);
  }).join(sep));
  return [head, ...body].join('\r\n');
}

/** Stable comparator for table sorting: numbers numerically, nulls last, strings naturally. */
export function compareValues(a, b, dir = 1) {
  const na = a == null || (typeof a === 'number' && !Number.isFinite(a));
  const nb = b == null || (typeof b === 'number' && !Number.isFinite(b));
  if (na && nb) return 0;
  if (na) return 1;
  if (nb) return -1;
  if (typeof a === 'number' && typeof b === 'number') return (a - b) * dir;
  return String(a).localeCompare(String(b), 'en', { numeric: true, sensitivity: 'base' }) * dir;
}

/** Stream display name: "name (label)" or the id. */
export function streamName(stream) {
  if (!stream) return '';
  return stream.name || stream.label || stream.id;
}

/** Utility agent id to words: "low_pressure_steam" -> "Low-pressure steam". */
export function agentName(id) {
  const map = {
    low_pressure_steam: 'Low-pressure steam', medium_pressure_steam: 'Medium-pressure steam',
    high_pressure_steam: 'High-pressure steam', natural_gas: 'Natural gas (fired heat)',
    cooling_water: 'Cooling water', chilled_water: 'Chilled water', chilled_brine: 'Chilled brine',
  };
  return map[id] ?? humanize(id);
}

/** snake_case / camel key to a sentence-case label. */
export function humanize(key) {
  const s = String(key).replace(/_/g, ' ').replace(/([a-z])([A-Z])/g, '$1 $2').trim();
  return s.charAt(0).toUpperCase() + s.slice(1);
}

export const PHASE_LABEL = { l: 'Liquid', g: 'Vapor', s: 'Solid', mixed: 'Mixed' };
export const ROLE_LABEL = { feed: 'Feed', product: 'Product', waste: 'Waste', internal: 'Internal', utility: 'Utility' };

/** Money in $: "1.50 M$" from 1e6 up, else "31.7 k$" (or "$" below 1000). */
export function money(x, perYear = false) {
  if (!isNum(x)) return DASH;
  const sfx = perYear ? '/y' : '';
  const a = Math.abs(x);
  if (a >= 1e6) return `${formatValue(x / 1e6, ['sig3'])}${NBSP}M$${sfx}`;
  if (a >= 1e3) return `${formatValue(x / 1e3, ['sig3'])}${NBSP}k$${sfx}`;
  return `${formatValue(x, ['sig3'])}${NBSP}$${sfx}`;
}

/** Abbreviations used in scenario names, expanded for students. */
export const JARGON = [
  ['PI', 'profitability index (the campaign that optimised the plant for profit)'],
  ['TRY', 'titer, rate and yield'],
];
/** Expansions of the abbreviations found in a text: [[abbr, meaning]]. */
export function jargonIn(text) {
  const t = String(text ?? '');
  return JARGON.filter(([a]) => new RegExp(`(^|[^A-Za-z])${a}([^A-Za-z]|$)`).test(t));
}
/** "PI = profitability index …; TRY = titer, rate and yield", or ''. */
export function jargonLine(text) {
  return jargonIn(text).map(([a, m]) => `${a} = ${m}`).join('; ');
}

/**
 * Float noise to zero: x when |x| >= rel * scale, else 0 (scale: the size of
 * the quantities x was computed from, e.g. consumed and produced electricity).
 */
export function cleanZero(x, scale, rel = 1e-9) {
  if (typeof x !== 'number' || !Number.isFinite(x)) return x;
  return Math.abs(x) < rel * Math.max(Math.abs(scale ?? 0), 1) ? 0 : x;
}

/** Lower-case a name for use inside a sentence, keeping acronyms: "DDGS", "Corn oil" -> "DDGS", "corn oil". */
export function lowerName(name) {
  return String(name ?? '').split(/(\s+)/).map((w) => (/^[A-Z0-9]{2,}[a-z]?$/.test(w.replace(/[^A-Za-z0-9]/g, '')) ? w : w.toLowerCase())).join('');
}
