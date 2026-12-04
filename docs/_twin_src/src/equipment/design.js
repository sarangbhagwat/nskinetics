// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Reading BioSTEAM design results (`unitState.design`, `[value, units]`
// pairs) in the SI-based units the geometry is drawn in. Every reader takes a
// fallback, because a unit that is inactive in a scenario has no design
// results and must still be drawn at a sensible size.

// Conversion factors to the library's working units:
// length m, area m2, volume m3, power kW, mass flow kg/h, volume flow m3/h.
const FACTORS = {
  length: { m: 1, ft: 0.3048, in: 0.0254, mm: 0.001, cm: 0.01 },
  area: { 'm2': 1, 'm^2': 1, 'ft2': 0.09290304, 'ft^2': 0.09290304 },
  volume: { 'm3': 1, 'm^3': 1, 'ft3': 0.028316847, 'ft^3': 0.028316847, gal: 0.003785412, l: 0.001 },
  power: { kw: 1, hp: 0.745699872, w: 0.001, mw: 1000, 'kj/hr': 1 / 3600, 'kj/h': 1 / 3600 },
  massflow: { 'kg/hr': 1, 'kg/h': 1, 'lb/hr': 0.45359237, 'kg/s': 3600 },
  volflow: { 'm3/hr': 1, 'm^3/hr': 1, 'm3/h': 1, gpm: 0.227124707, 'l/min': 0.06, 'l/hr': 0.001, 'ft3/hr': 0.028316847, cfm: 1.699010796 },
};

function norm(s) {
  return String(s ?? '').trim().toLowerCase().replace(/\s+/g, ' ');
}

export class Design {
  /** @param {object | undefined} unitState a record of data.unitState(...) */
  constructor(unitState) {
    this.state = unitState ?? {};
    // a unit BioSTEAM bypasses (extra.bypassed) has no design results either
    this.bypassed = unitState?.extra?.bypassed === true;
    this.active = unitState ? unitState.active !== false && !this.bypassed : false;
    // design results present? (mixers, splitters and valves never have any, running or not)
    this.hasDesign = !!unitState?.design && Object.keys(unitState.design).length > 0;
    this.map = new Map();
    const design = this.state.design;
    if (design && typeof design === 'object') {
      for (const [k, v] of Object.entries(design)) {
        const value = Array.isArray(v) ? v[0] : v;
        let units = Array.isArray(v) ? v[1] : '';
        let key = norm(k);
        // "Total volume [ft3]" style keys carry their units in the name.
        const m = key.match(/^(.*?)\s*\[(.+)\]$/);
        if (m) { key = m[1]; if (!units) units = m[2]; }
        this.map.set(key, [value, norm(units)]);
      }
    }
    this.extra = (this.state.extra && typeof this.state.extra === 'object') ? this.state.extra : {};
  }

  /** Raw [value, units] of the first key found, or null. */
  raw(keys) {
    for (const k of Array.isArray(keys) ? keys : [keys]) {
      const hit = this.map.get(norm(k));
      if (hit) return hit;
    }
    return null;
  }

  /**
   * Positive, finite design value converted to the working unit of
   * `quantity` (length | area | volume | power | massflow | volflow), or the
   * fallback. `assume` names the unit to assume when the result has none.
   */
  num(keys, quantity, fallback, assume) {
    const hit = this.raw(keys);
    if (!hit) return fallback;
    let [value, units] = hit;
    if (typeof value !== 'number' || !Number.isFinite(value) || value <= 0) return fallback;
    if (quantity) {
      const table = FACTORS[quantity];
      const f = table[units] ?? (units === '' && assume ? table[norm(assume)] : undefined);
      if (f === undefined) return units === '' ? value : fallback;
      value *= f;
    }
    return value;
  }

  /** Dimensionless count (number of reactors, stages, ...), at least `min`. */
  count(keys, fallback, min = 1, max = Infinity) {
    const hit = this.raw(keys);
    let v = hit && typeof hit[0] === 'number' && Number.isFinite(hit[0]) ? Math.round(hit[0]) : null;
    if (v == null) {
      for (const k of Array.isArray(keys) ? keys : [keys]) {
        const e = this.extra[k];
        if (typeof e === 'number' && Number.isFinite(e)) { v = Math.round(e); break; }
        if (Array.isArray(e)) { v = e.length; break; }
      }
    }
    if (v == null || v < min) v = fallback;
    return Math.max(min, Math.min(max, v));
  }

  /** A number from `extra` (class-specific results), or the fallback. */
  extraNum(keys, fallback) {
    for (const k of Array.isArray(keys) ? keys : [keys]) {
      const e = this.extra[k];
      if (typeof e === 'number' && Number.isFinite(e)) return e;
    }
    return fallback;
  }

  /** Power draw of the unit in kW (design result or the unit's `power`). */
  powerKW(keys, fallback) {
    const v = this.num(keys, 'power', null);
    if (v != null) return v;
    const p = this.state.power;
    return typeof p === 'number' && Number.isFinite(p) && p > 0 ? p : fallback;
  }
}

/** A volume in plain words, for drawing notes. */
export function fmtVolume(v) {
  if (v < 0.95) return `${Math.max(1, Math.round(v * 1000))} litres`;
  return v < 100 ? `${v.toFixed(1)} m³` : `${Math.round(v)} m³`;
}

/** A length in plain words, for drawing notes. */
export function fmtLength(v) {
  return `${v < 10 ? v.toFixed(2) : v.toFixed(1)} m`;
}

/** Clamp helper used all over the sizing rules. */
export const clamp = (v, lo, hi) => Math.max(lo, Math.min(hi, v));

/**
 * Diameter and straight height of a vertical cylinder of volume V (m3) with
 * aspect ratio H/D = ratio.
 */
export function cylinderFromVolume(V, ratio) {
  const D = Math.cbrt((4 * V) / (Math.PI * ratio));
  return { D, H: D * ratio };
}

/**
 * Six-tenths style scaling of a reference size: size ~ ref * (x / x0)^n.
 * Used where BioSTEAM costs a unit by capacity without sizing it.
 */
export function scaled(ref, x, x0, n = 1 / 3, lo = 0, hi = Infinity) {
  if (!(x > 0) || !(x0 > 0)) return clamp(ref, lo, hi);
  return clamp(ref * Math.pow(x / x0, n), lo, hi);
}

/**
 * The scenario state to size a unit from: the preferred scenario if the unit
 * is active there, otherwise the first scenario where it is (so equipment
 * that is bypassed in the default scenario is still drawn at its real size).
 * @param {object} raw  plant_data.json
 */
export function bestUnitState(raw, unitId, preferred) {
  const scenarios = raw?.scenarios ?? {};
  const first = scenarios[preferred ?? raw?.defaultScenario]?.units?.[unitId];
  const usable = (s) => s && s.active !== false && s.design && Object.keys(s.design).length > 0;
  if (usable(first)) return first;
  for (const sc of Object.values(scenarios)) {
    const s = sc?.units?.[unitId];
    if (usable(s)) return s;
  }
  return first;
}
