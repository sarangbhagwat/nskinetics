// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Overlay definitions shared by the scene (colours equipment and pipes) and
// the UI (legend, inspector). Pure: no DOM, no three.js. Colours are hex
// strings. An overlay maps a simulated quantity of the active scenario onto
// units and/or streams.
import { data, state } from './app.js';

const ramp = (stops) => (u) => {
  const x = Math.min(1, Math.max(0, u)) * (stops.length - 1);
  const i = Math.min(stops.length - 2, Math.floor(x));
  const f = x - i;
  const a = stops[i], b = stops[i + 1];
  const mix = (k) => Math.round(a[k] + (b[k] - a[k]) * f);
  return `#${[0, 1, 2].map((k) => mix(k).toString(16).padStart(2, '0')).join('')}`;
};
const hex = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16));
const R = (...hs) => ramp(hs.map(hex));
// Perceptually ordered, colour-blind-safe ramps.
const VIRIDIS = R('#440154', '#3b528b', '#21918c', '#5ec962', '#fde725');
const PLASMA = R('#0d0887', '#7e03a8', '#cc4778', '#f89540', '#f0f921');
const CIVIDIS = R('#00224e', '#434e6c', '#7c7b78', '#bcae6b', '#fee838');
const DIVERGING = R('#2166ac', '#67a9cf', '#b8bfc4', '#ef8a62', '#b2182b'); // cooling … heating
// Composition ramps start at a pale neutral that is clearly lighter than the
// scene's mid-grey for "no value", so "flows but has none of it" and "no flow"
// are told apart.
const tint = (h) => R('#e3e8eb', h);

export const PHASES = [
  { key: 'l', label: 'Liquid', color: '#2f8fc4' },
  { key: 'g', label: 'Vapor / gas', color: '#e0a13a' },
  { key: 's', label: 'Solid', color: '#7d6238' },
  { key: 'mixed', label: 'Mixed phases', color: '#9a6fc0' },
];

const frac = (chem) => (s) => (s && s.F_mass > 0 ? (s.comp?.[chem] ?? 0) / s.F_mass : null);
const fmt = (digits, suffix = '') => (v) => (v == null ? '—'
  : `${Math.abs(v) >= 1000 ? Math.round(v).toLocaleString('en-US') : Number(v.toPrecision(digits))}${suffix}`);
const pct = (v) => (v == null ? '—' : `${(v * 100).toFixed(v < 0.1 ? 1 : 0)} %`);

// target: which objects carry a value directly. For stream overlays a unit
// takes the flow-weighted mean of its outlet streams.
export const OVERLAYS = [
  { id: 'none', label: 'None', target: 'none', description: 'Equipment in its own colours.' },
  { id: 'temperature', label: 'Temperature', units: '°C', target: 'streams', type: 'sequential', ramp: PLASMA,
    stream: (s) => (s && s.F_mass > 0 ? s.T - 273.15 : null), format: fmt(3, ' °C'),
    description: 'Stream temperature. Follow heat being added and recovered.' },
  { id: 'pressure', label: 'Pressure', units: 'bar', target: 'streams', type: 'sequential', log: true, ramp: VIRIDIS,
    stream: (s) => (s && s.F_mass > 0 ? s.P / 1e5 : null), format: fmt(3, ' bar'),
    description: 'Stream pressure (log scale). Find the vacuum and the compressed services.' },
  { id: 'mass_flow', label: 'Mass flow', units: 't/h', target: 'streams', type: 'sequential', log: true, ramp: CIVIDIS,
    stream: (s) => (s && s.F_mass > 0 ? s.F_mass / 1000 : null), format: fmt(3, ' t/h'),
    description: 'Total mass flow (log scale). Where does the mass go?' },
  { id: 'phase', label: 'Phase', target: 'streams', type: 'categorical', categories: PHASES,
    stream: (s) => (s && s.F_mass > 0 ? s.phase : null), format: (v) => PHASES.find((p) => p.key === v)?.label ?? '—',
    description: 'Phase of each stream.' },
  { id: 'ethanol', label: 'Ethanol fraction', units: 'wt %', target: 'streams', type: 'sequential', ramp: tint('#0067a8'),
    stream: frac('Ethanol'), fixed: [0, 1], sqrt: true, format: pct,
    description: 'Ethanol mass fraction (square-root scale, so a few percent in the beer is visible): watch it climb through the columns.' },
  { id: 'isobutanol', label: 'Isobutanol fraction', units: 'wt %', target: 'streams', type: 'sequential', ramp: tint('#c2410c'),
    stream: frac('Isobutanol'), fixed: [0, 1], sqrt: true, format: pct,
    description: 'Isobutanol mass fraction (square-root scale; zero unless the strain makes it).' },
  { id: 'water', label: 'Water fraction', units: 'wt %', target: 'streams', type: 'sequential', ramp: tint('#2f8fc4'),
    stream: frac('Water'), fixed: [0, 1], format: pct, description: 'Water mass fraction: most of the plant moves water.' },
  { id: 'glucose', label: 'Glucose fraction', units: 'wt %', target: 'streams', type: 'sequential', ramp: tint('#b97700'),
    stream: frac('Glucose'), sqrt: true, format: pct, description: 'Glucose mass fraction (square-root scale), from saccharification to the fermentor.' },
  { id: 'installed_cost', label: 'Installed cost', units: 'M$', target: 'units', type: 'sequential', log: true, ramp: VIRIDIS,
    unit: (u) => (u && u.installed_cost > 0 ? u.installed_cost / 1e6 : null), format: fmt(3, ' M$'),
    description: 'Installed equipment cost (log scale). Where is the capital?' },
  { id: 'heat_duty', label: 'Heat duty', units: 'MW', target: 'units', type: 'diverging', ramp: DIVERGING,
    // Process units only. The utility facilities (boiler, cooling tower,
    // chilled water, heat-exchanger network) supply or reject the heat the
    // process units ask for: colouring them by their own ledger would paint the
    // cooling tower as the most "heated" unit and set the range. A duty that
    // BioSTEAM books twice is counted once.
    unit: (u, topo) => (!u || !u.duty || topo?.facility ? null
      : (u.extra?.heat_utilities_counted_twice ? 0.5 : 1) * u.duty / 3.6e6), format: fmt(3, ' MW'),
    description: 'Net heat duty of each process unit: red is heated, blue is cooled. The utility facilities that supply or reject this heat (boiler, cooling tower, chilled water, heat-exchanger network) are left uncoloured.' },
  { id: 'power', label: 'Electric power', units: 'kW', target: 'units', type: 'sequential', log: true, ramp: PLASMA,
    unit: (u) => (u && u.power > 0 ? u.power : null), format: fmt(3, ' kW'),
    description: 'Electricity consumed (log scale).' },
];
const byId = new Map(OVERLAYS.map((o) => [o.id, o]));

const cache = new Map();
/**
 * Scale of one overlay in one scenario.
 * @returns {{id, label, units, type, target, description, min, max, log,
 *   categories, unitValue(id), streamValue(id), colorOf(value), format(value),
 *   ticks: Array<{value, label, color}>}} or null for 'none'.
 */
export function overlayScale(mode = state.overlay, scenarioId = state.scenario) {
  const def = byId.get(mode);
  if (!def || def.target === 'none') return null;
  const key = `${mode}|${scenarioId}`;
  if (cache.has(key)) return cache.get(key);
  const sc = data.scenario(scenarioId);

  const streamValue = (id) => (def.stream ? def.stream(sc.streams[id]) : null);
  const unitValue = (id) => {
    if (def.unit) return def.unit(sc.units[id], data.unit(id));
    const unit = data.unit(id);
    if (!unit || sc.units[id]?.active === false) return null;
    const outs = unit.outs.filter(Boolean).map((sid) => sc.streams[sid]).filter((s) => s && s.F_mass > 0);
    if (!outs.length) return null;
    if (def.type === 'categorical') {
      const phases = new Set(outs.map((s) => s.phase));
      return phases.size === 1 ? [...phases][0] : 'mixed';
    }
    if (def.id === 'mass_flow') return outs.reduce((a, s) => a + s.F_mass, 0) / 1000;
    let num = 0, den = 0;
    for (const s of outs) { const v = def.stream(s); if (v != null) { num += v * s.F_mass; den += s.F_mass; } }
    return den > 0 ? num / den : null;
  };

  let scale;
  if (def.type === 'categorical') {
    const colors = new Map(def.categories.map((c) => [c.key, c.color]));
    scale = { min: null, max: null, log: false, colorOf: (v) => colors.get(v) ?? null,
      ticks: def.categories.map((c) => ({ value: c.key, label: c.label, color: c.color })) };
  } else {
    const values = [];
    if (def.stream) for (const id of Object.keys(sc.streams)) { const v = streamValue(id); if (v != null) values.push(v); }
    if (def.unit) for (const id of Object.keys(sc.units)) { const v = unitValue(id); if (v != null) values.push(v); }
    let min = values.length ? Math.min(...values) : 0;
    let max = values.length ? Math.max(...values) : 1;
    if (def.fixed) [min, max] = def.fixed;
    if (def.type === 'diverging') { const m = Math.max(Math.abs(min), Math.abs(max)) || 1; min = -m; max = m; }
    // A log scale spans at most four decades; smaller values take the colour
    // of the minimum and the legend marks its first tick with "≤".
    const dataMin = min;
    if (def.log) min = Math.max(min, max / 1e4);
    const clippedBelow = def.log && dataMin < min ? values.filter((v) => v < min).length : 0;
    if (!(max > min)) max = min + 1;
    // Diverging scales use a signed square root so small duties stay visible
    // next to the boiler; log scales are for quantities spanning decades.
    const pos = (v) => (def.type === 'diverging' ? 0.5 + 0.5 * Math.sign(v) * Math.sqrt(Math.min(1, Math.abs(v) / max))
      : def.log ? Math.log(Math.max(v, min) / min) / Math.log(max / min)
        : def.sqrt ? Math.sqrt(Math.min(1, Math.max(0, (v - min) / (max - min)))) : (v - min) / (max - min));
    const inv = (u) => (def.type === 'diverging' ? Math.sign(u - 0.5) * max * (2 * Math.abs(u - 0.5)) ** 2
      : def.log ? min * (max / min) ** u : def.sqrt ? min + (max - min) * u * u : min + (max - min) * u);
    const colorOf = (v) => (v == null || Number.isNaN(v) ? null : def.ramp(pos(v)));
    scale = { min, max, log: !!def.log, transform: def.type === 'diverging' ? 'signed-sqrt' : def.log ? 'log' : def.sqrt ? 'sqrt' : 'linear', colorOf,
      clippedBelow,
      ticks: [0, 0.25, 0.5, 0.75, 1].map((u) => ({ value: inv(u), label: `${u === 0 && clippedBelow ? '≤ ' : ''}${def.format(inv(u))}`, color: def.ramp(u) })) };
  }
  const out = { id: def.id, label: def.label, units: def.units ?? '', type: def.type, target: def.target,
    description: def.description, categories: def.categories ?? null, format: def.format,
    unitValue, streamValue, ...scale };
  cache.set(key, out);
  return out;
}
