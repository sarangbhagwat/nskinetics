// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Parsing and checking of numeric exercise answers. Pure: no DOM.
//
//   parseAnswer('1,2×10^3 kg/h')  -> {ok: true, values: [1200], text: '1,2×10^3'}
//   checkAnswer(values, expected, tolerance, {units, hours})
//                                 -> {verdict, value, message, factor?}
//
// Verdicts: 'correct' | 'close' | 'sign' | 'units' | 'offset' | 'high' | 'low'.
import { sci } from '../format.js';

const SUPERSCRIPT = { '⁰': '0', '¹': '1', '²': '2', '³': '3', '⁴': '4', '⁵': '5', '⁶': '6', '⁷': '7', '⁸': '8', '⁹': '9', '⁻': '-', '⁺': '+' };

/**
 * Read a number the way a student types it: decimal point or comma, thousands
 * separators (space, thin space, apostrophe, or the "other" of , and .),
 * scientific notation (1.2e3, 1.2E3, 1.2×10^3, 1.2x10^3, 1.2*10^3, 1.2·10³),
 * a typographic minus, a leading "≈" or "=", a trailing unit or "%".
 *
 * Returns {ok, values, text, error?}. `values` has two entries when the input
 * is ambiguous between a decimal comma and a thousands comma ("1,234"):
 * the caller keeps the reading closest to the expected answer.
 */
export function parseAnswer(input) {
  let s = String(input ?? '').trim();
  if (!s) return { ok: false, values: [], text: '', error: 'empty' };
  s = s.replace(/[⁰¹²³⁴-⁹⁻⁺]+/g, (m) => `^${[...m].map((c) => SUPERSCRIPT[c]).join('')}`);
  s = s.replace(/[−‒–—]/g, '-').replace(/^[≈~=\s]+/, '');
  // scientific notation with an explicit power of ten
  s = s.replace(/\s*(?:[×x*·⋅]|×)\s*10\s*(?:\^|\*\*)?\s*\(?\s*([-+]?\d+)\s*\)?/i, 'e$1');
  s = s.replace(/^10\s*(?:\^|\*\*)\s*\(?\s*([-+]?\d+)\s*\)?/, '1e$1');
  // the number is the leading run of sign, digits, separators and exponent
  const m = /^([-+]?)\s*((?:\d[\d\s   '’.,]*\d|\d)?(?:[.,]\d+)?)(e[-+]?\d+)?/i.exec(s);
  if (!m || !m[2]) return { ok: false, values: [], text: s, error: 'not-a-number' };
  const rest = s.slice(m[0].length).trim();
  // what follows must look like a unit, not like more arithmetic
  if (/^[\d(=+*^]|^[-/]\s*\d/.test(rest)) return { ok: false, values: [], text: s, error: 'expression' };
  const sign = m[1] === '-' ? -1 : 1;
  const exp = m[3] ? Number(m[3].slice(1)) : 0;
  const body = m[2].replace(/[\s   '’]/g, '');
  const readings = readDecimal(body);
  if (!readings.length) return { ok: false, values: [], text: s, error: 'not-a-number' };
  const values = readings.map((x) => sign * x * 10 ** exp).filter(Number.isFinite);
  if (!values.length) return { ok: false, values: [], text: s, error: 'not-a-number' };
  return { ok: true, values, text: m[0].trim(), unitText: rest };
}

// Digits with '.' and ',' only -> possible numeric readings.
function readDecimal(body) {
  const dots = (body.match(/\./g) || []).length;
  const commas = (body.match(/,/g) || []).length;
  const num = (t) => (/^\d*\.?\d+$|^\d+\.$/.test(t) ? [Number(t)] : []);
  if (!dots && !commas) return num(body);
  if (dots && commas) {
    // the last separator is the decimal one
    const dec = body.lastIndexOf('.') > body.lastIndexOf(',') ? '.' : ',';
    const tho = dec === '.' ? ',' : '.';
    return num(body.split(tho).join('').replace(dec, '.'));
  }
  const sep = dots ? '.' : ',';
  const count = dots || commas;
  const groups = body.split(sep);
  const grouped = groups.length > 1 && groups[0].length >= 1 && groups[0].length <= 3
    && groups.slice(1).every((g) => g.length === 3);
  if (count > 1) return grouped ? num(groups.join('')) : [];
  if (sep === '.') return num(body);
  // one comma: a decimal comma, or (when exactly three digits follow) possibly thousands
  const decimal = num(body.replace(',', '.'));
  return grouped && groups[0] !== '0' ? [...decimal, ...num(groups.join(''))] : decimal;
}

/** Unit slips worth naming: factor = typed value / expected value. */
const FACTORS = [
  { f: 1e3, hint: 'kg vs t, kW vs MW, kJ vs MJ, $ vs k$' },
  { f: 1e6, hint: 'kJ vs GJ, $ vs M$, g vs t' },
  { f: 1e9, hint: 'three steps of 1000' },
  { f: 100, hint: 'a fraction vs a percentage' },
  { f: 3600, hint: 'kJ/h vs kW (1 kW = 3600 kJ/h), per hour vs per second' },
  { f: 3.6e6, hint: `kJ/h vs MW (1 MW = ${sci(3.6e6, 2)} kJ/h)` },
  { f: 3.6, hint: 'MJ/h vs kW, m/s vs km/h' },
  { f: 60, hint: 'minutes vs hours' },
  { f: 24, hint: 'per hour vs per day' },
  { f: 1e5, hint: 'Pa vs bar' },
  { f: 101325, hint: 'Pa vs atm' },
];

const withinRel = (x, target, tol) => target !== 0 && Math.abs(x / target - 1) <= tol;

/** Significant-figure text of a ratio, for messages ("1000", "3600", "3.6×10⁶", "1/1000"). */
function factorText(f) {
  if (f >= 1) return f >= 1e5 ? sci(f, 2) : String(Math.round(f * 100) / 100);
  return `1/${factorText(1 / f)}`;
}

/**
 * Check a typed value against the expected answer.
 * @param {number|number[]} typed   one value, or the candidate readings of parseAnswer
 * @param {number} expected
 * @param {number} tolerance        relative: |x/expected − 1| ≤ tolerance. When the
 *                                  expected answer is 0 the tolerance is absolute,
 *                                  in the answer's units: |x| ≤ tolerance.
 * @param {object} [opt]            {units: answer units, hours: operating hours per year}
 * @returns {{verdict, value, message, factor?}}
 */
export function checkAnswer(typed, expected, tolerance, opt = {}) {
  const candidates = (Array.isArray(typed) ? typed : [typed]).filter(Number.isFinite);
  if (!candidates.length || !Number.isFinite(expected)) {
    return { verdict: 'invalid', value: NaN, message: 'Type a number.' };
  }
  const results = candidates.map((x) => checkOne(x, expected, tolerance, opt));
  const rank = ['correct', 'close', 'sign', 'units', 'offset', 'high', 'low'];
  results.sort((a, b) => rank.indexOf(a.verdict) - rank.indexOf(b.verdict));
  return results[0];
}

function checkOne(x, expected, tol, opt) {
  const units = opt.units && opt.units !== '-' ? ` ${opt.units}` : '';
  const near = 3 * tol;
  if (expected === 0) {
    if (Math.abs(x) <= tol) return { verdict: 'correct', value: x, message: 'Correct.' };
    if (Math.abs(x) <= near) return { verdict: 'close', value: x, message: 'Close. Check your rounding.' };
    return { verdict: x > 0 ? 'high' : 'low', value: x, message: `Not yet: your answer is too ${x > 0 ? 'high' : 'low'}.` };
  }
  if (withinRel(x, expected, tol)) return { verdict: 'correct', value: x, message: 'Correct.' };
  if (withinRel(x, expected, near)) {
    return {
      verdict: 'close', value: x,
      message: 'Close, but outside the tolerance. Check your rounding (keep four significant figures in the intermediate steps) or a small unit slip.',
    };
  }
  if (withinRel(-x, expected, near)) {
    return {
      verdict: 'sign', value: x,
      message: `Right size, wrong sign. Check which direction counts as positive${units ? ` for an answer in${units}` : ''}.`,
    };
  }
  const table = [...FACTORS];
  if (Number.isFinite(opt.hours) && opt.hours > 0) table.push({ f: opt.hours, hint: `per hour vs per year (${opt.hours} operating hours)` });
  const ratioTol = Math.max(near, 0.02);
  for (const sgn of [1, -1]) {
    for (const { f, hint } of table) {
      for (const [factor, big] of [[f, true], [1 / f, false]]) {
        if (!withinRel(sgn * x, expected * factor, ratioTol)) continue;
        const pct = f === 100 && opt.units === '%';
        const how = big ? `about ${factorText(f)} times too large` : `about ${factorText(f)} times too small`;
        const where = pct ? 'The answer is asked in %, not as a fraction' : `Check your units (${hint})`;
        const asked = pct ? '' : ` The answer is asked in${units || ' the units shown'}.`;
        return {
          verdict: 'units', value: x, factor,
          message: `Your number is ${how}. ${where}${sgn < 0 ? ', and the sign' : ''}.${asked}`,
        };
      }
    }
  }
  if (/°C|^K$/.test(opt.units || '') && Math.abs(Math.abs(x - expected) - 273.15) <= Math.max(0.5, Math.abs(expected) * near)) {
    return { verdict: 'offset', value: x, message: 'Off by 273.15: check kelvin vs degrees Celsius.' };
  }
  const high = Math.abs(x) > Math.abs(expected);
  const ratio = Math.abs(x / expected);
  const far = ratio > 2 || ratio < 0.5;
  return {
    verdict: high ? 'high' : 'low', value: x,
    message: `Not yet: your answer is ${far ? 'far ' : ''}too ${high ? 'high' : 'low'}. ${far
      ? 'Check which quantities you combined, and their units.'
      : 'Check each step with the data shown.'}`,
  };
}

/**
 * The tolerance as the student reads it. It is relative to the expected
 * answer: 0.01 -> "±1 %", 0.005 -> "±0.5 %". A percentage of 0 means nothing,
 * so when the expected answer is 0 the tolerance is the absolute band that
 * `checkAnswer` uses, in the answer's units: (0.01, 0, 'kg/h') -> "±0.01 kg/h".
 */
export function toleranceText(tol, expected = null, units = '') {
  if (expected === 0) {
    const a = Math.abs(tol);
    const n = a !== 0 && (a < 1e-3 || a >= 1e6) ? sci(a, 2) : String(Number(a.toPrecision(2)));
    return `±${n}${units && units !== '-' ? ` ${units}` : ''}`;
  }
  const p = tol * 100;
  return `±${Number(p.toPrecision(2))} %`;
}
