// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Number formatting of the fermentation lab. Pure (no DOM).
//
// Every number the lab prints goes through `fix` (fixed decimals: for values
// that change while a slider is dragged, so their width does not jump) or
// `sig` (significant figures: for values spanning decades), and carries its
// unit through `qty`. A true minus sign and a narrow no-break space before the
// unit are used throughout. Scientific notation, where a value needs it, is
// the application's one style ("1.0×10⁻⁴": `sci` of src/ui/format.js); files
// the lab exports keep the plain "1e-4" of `plain`.
import { sci } from '../ui/format.js';

export const DASH = '—';
const MINUS = '−';
const NNBSP = ' ';
const isNum = (x) => typeof x === 'number' && Number.isFinite(x);

const group = (s) => {
  const [int, frac] = s.split('.');
  const g = int.length > 4 ? int.replace(/\B(?=(\d{3})+(?!\d))/g, ',') : int;
  return frac === undefined ? g : `${g}.${frac}`;
};
const sign = (s) => (s.startsWith('-') ? MINUS + s.slice(1) : s);

/** Fixed number of decimals: fix(114.543, 1) -> "114.5". */
export function fix(x, decimals = 1) {
  if (!isNum(x)) return DASH;
  let s = x.toFixed(decimals);
  if (Number(s) === 0) s = (0).toFixed(decimals);     // no "-0.0"
  return sign(group(s));
}

/**
 * Significant figures without exponent where reasonable: sig(0.004753, 3) -> "0.00475";
 * beyond 1e6 or below 1e-4 the shared scientific notation: sig(0.0000408635, 3) -> "4.09×10⁻⁵".
 */
export function sig(x, digits = 3) {
  if (!isNum(x)) return DASH;
  if (x === 0) return '0';
  const a = Math.abs(x);
  if (a >= 1e6 || a < 1e-4) return sci(x, Math.max(1, digits));
  const decimals = Math.max(0, digits - 1 - Math.floor(Math.log10(a)));
  return sign(group(Number(x.toPrecision(digits)).toFixed(Math.min(decimals, 12))));
}

/** A signed difference: delta(1.23, 1) -> "+1.2", delta(-0.04, 2) -> "−0.04", delta(0, 1) -> "±0.0". */
export function delta(x, decimals = 1) {
  if (!isNum(x)) return DASH;
  const s = fix(x, decimals);
  if (Number(x.toFixed(decimals)) === 0) return `±${s}`;
  return x > 0 ? `+${s}` : s;
}

/** Percentage of a fraction: pct(0.4602, 1) -> "46.0 %". */
export function pct(x, decimals = 0) {
  if (!isNum(x)) return DASH;
  return `${fix(100 * x, decimals)}${NNBSP}%`;
}

/** Value with its unit ("-" and "" mean dimensionless). */
export function qty(text, units) {
  if (text === DASH || !units || units === '-') return text;
  return `${text}${NNBSP}${units}`;
}

/** Money in millions or billions of dollars: money(139087000) -> "$139.1 M". */
export function money(x, decimals = 1) {
  if (!isNum(x)) return DASH;
  const a = Math.abs(x);
  if (a >= 1e9) return `${x < 0 ? MINUS : ''}$${fix(a / 1e9, 2)}${NNBSP}B`;
  if (a >= 1e6) return `${x < 0 ? MINUS : ''}$${fix(a / 1e6, decimals)}${NNBSP}M`;
  if (a >= 1e3) return `${x < 0 ? MINUS : ''}$${fix(a / 1e3, decimals)}${NNBSP}k`;
  return `${x < 0 ? MINUS : ''}$${fix(a, 2)}`;
}

/** Decimals that make a step of this size visible: decimalsFor(0.05) -> 2. */
export function decimalsFor(step) {
  if (!isNum(step) || step <= 0) return 2;
  return Math.max(0, Math.min(8, Math.ceil(-Math.log10(step) - 1e-9)));
}

/** Plain machine-readable number for CSV/JSON (6 significant digits, no grouping). */
export function plain(x, digits = 6) {
  if (!isNum(x)) return '';
  if (x === 0) return '0';
  return String(Number(x.toPrecision(digits)));
}

const UNSUPER = { '⁻': '-', '⁺': '+', '⁰': '0', '¹': '1', '²': '2', '³': '3', '⁴': '4', '⁵': '5', '⁶': '6', '⁷': '7', '⁸': '8', '⁹': '9' };

/**
 * The number a person typed into a field, or null when the text is not one.
 * A decimal comma is a decimal point ("0,5" = 0.5; these fields have no
 * thousands separators), a typographic minus is a minus, and both spellings
 * of scientific notation are read ("1e-4", "1.0×10⁻⁴"). Empty text, "abc",
 * "1,2,3" and "1.2.3" are not numbers.
 */
export function parseNumber(text) {
  let t = String(text ?? '').trim().replace(/[−–]/g, '-').replace(/\s+/g, '');
  if (!t) return null;
  t = t.replace(/[×xX*]10\^?([⁻⁺]?[⁰¹²³⁴⁵⁶⁷⁸⁹]+|[-+]?\d+)$/, (_, e) => `e${[...e].map((ch) => UNSUPER[ch] ?? ch).join('')}`);
  if ((t.match(/,/g) ?? []).length > 1 || (t.includes(',') && t.includes('.'))) return null;
  t = t.replace(',', '.');
  if (!/^[-+]?(\d+\.?\d*|\.\d+)(e[-+]?\d+)?$/i.test(t)) return null;
  const v = Number(t);
  return Number.isFinite(v) ? v : null;
}
