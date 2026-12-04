// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab: the one place where numbers become text in scientific
// notation, and where typed text becomes a number. Pure, no DOM.
//
//   sci(v, digits)      "1.0×10⁻⁴": "×10", superscript exponent, true minus sign
//   parseNum(text)      accepts "0.5", "0,5", "1e-4", "1.0×10⁻⁴", "−2"; null if not a number
//
// The twin's shared formatter (src/ui/format.js) uses the same style; to use
// it instead, replace the sci function below with
//   export { sci } from '../ui/format.js';
// (tests/dl.test.mjs checks that both give the same text).

export const DASH = '—';
const SUP = { '-': '⁻', '+': '', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
const UNSUP = Object.fromEntries(Object.entries(SUP).filter(([k]) => k !== '+').map(([k, v]) => [v, k]));

/** Scientific notation, `digits` significant figures: 1.0×10⁻⁴. */
export function sci(v, digits = 2) {
  if (typeof v !== 'number' || !Number.isFinite(v)) return DASH;
  if (v === 0) return '0';
  const [m, e] = v.toExponential(Math.max(0, digits - 1)).split('e');
  const exp = [...String(Number(e))].map((c) => SUP[c] ?? c).join('');
  return `${m.replace('-', '−')}×10${exp}`;
}

/** A power of ten for log-axis ticks: 1, 0.1, 10, else 10⁻⁴. */
export function pow10(e) {
  if (e === 0) return '1';
  if (e === -1) return '0.1';
  if (e === 1) return '10';
  return `10${[...String(e)].map((c) => SUP[c] ?? c).join('')}`;
}

/**
 * Parse what a person typed. A decimal comma counts as a decimal point
 * ("0,5" = 0.5); there are no thousands separators in these boxes. Returns
 * null for anything that is not a finite number (empty, "abc", "1,2,3").
 */
export function parseNum(s) {
  let t = String(s ?? '').trim().replace(/[−–]/g, '-').replace(/\s+/g, '');
  if (!t) return null;
  // 1.0×10⁻⁴, 1.0x10^-4, 1.0*10^-4 -> 1.0e-4
  t = t.replace(/[×xX*]10\^?([⁻⁺]?[⁰¹²³⁴⁵⁶⁷⁸⁹]+|[-+]?\d+)$/, (_, ex) => `e${[...ex].map((c) => UNSUP[c] ?? (c === '⁺' ? '+' : c)).join('')}`);
  if (/^10\^?([⁻⁺]?[⁰¹²³⁴⁵⁶⁷⁸⁹]+|[-+]?\d+)$/.test(t)) t = t.replace(/^10\^?/, '1e').replace(/[⁻⁰¹²³⁴⁵⁶⁷⁸⁹]/g, (c) => UNSUP[c]);
  if ((t.match(/,/g) ?? []).length > 1 || (t.includes(',') && t.includes('.'))) return null;
  t = t.replace(',', '.');
  if (!/^[-+]?(\d+\.?\d*|\.\d+)(e[-+]?\d+)?$/i.test(t)) return null;
  const v = Number(t);
  return Number.isFinite(v) ? v : null;
}
