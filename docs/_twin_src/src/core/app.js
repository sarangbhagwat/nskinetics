// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Shared application context: event bus, observable state and data access.
// Every module (scene, UI, labs) talks to the others ONLY through this file's
// exports and the APIs documented in docs/_twin_src/README.md.
import plantData from '../../data/plant_data.json' with { type: 'json' };

// ---------------------------------------------------------------- event bus
const listeners = new Map();
export const bus = {
  on(type, fn) {
    if (!listeners.has(type)) listeners.set(type, new Set());
    listeners.get(type).add(fn);
    return () => bus.off(type, fn);
  },
  off(type, fn) { listeners.get(type)?.delete(fn); },
  emit(type, payload) {
    for (const fn of [...(listeners.get(type) ?? [])]) {
      try { fn(payload); } catch (err) { console.error(`[bus] handler for "${type}" failed`, err); }
    }
  },
};

// -------------------------------------------------------------------- state
// One flat, serializable object. Change it only through setState(); every
// changed key emits `state:<key>` with {value, previous}, then one `state`.
export const state = {
  scenario: plantData.defaultScenario ?? Object.keys(plantData.scenarios)[0],
  compareScenario: null,      // second scenario id for A/B comparisons, or null
  selection: null,            // {type: 'unit' | 'stream' | 'area', id} or null
  hover: null,                // same shape as selection, or null
  overlay: 'none',            // see OVERLAYS in README
  flowAnimation: true,
  labels: true,
  theme: 'auto',              // 'auto' | 'light' | 'dark'
  workspace: 'explore',       // id of the active workspace tab
  cutaway: false,             // cutaway (x-ray) rendering of the selected unit
  reducedMotion: typeof matchMedia === 'function'
    && matchMedia('(prefers-reduced-motion: reduce)').matches,
};

export function setState(patch) {
  const changed = [];
  for (const [key, value] of Object.entries(patch)) {
    if (!(key in state)) throw new Error(`unknown state key "${key}"`);
    const previous = state[key];
    if (Object.is(previous, value)) continue;
    if (value && previous && typeof value === 'object'
        && JSON.stringify(value) === JSON.stringify(previous)) continue;
    state[key] = value;
    changed.push([key, value, previous]);
  }
  for (const [key, value, previous] of changed) bus.emit(`state:${key}`, { value, previous });
  if (changed.length) bus.emit('state', { changed: changed.map((c) => c[0]) });
}

export function resolvedTheme() {
  if (state.theme !== 'auto') return state.theme;
  const forced = document.documentElement.getAttribute('data-theme');
  if (forced === 'dark' || forced === 'light') return forced;
  return typeof matchMedia === 'function'
    && matchMedia('(prefers-color-scheme: dark)').matches ? 'dark' : 'light';
}

// --------------------------------------------------------------------- data
const unitById = new Map(plantData.units.map((u) => [u.id, u]));
const streamById = new Map(plantData.streams.map((s) => [s.id, s]));
const areaById = new Map(plantData.areas.map((a) => [a.id, a]));

export const data = {
  raw: plantData,
  meta: plantData.meta,
  units: plantData.units,
  streams: plantData.streams,
  areas: plantData.areas,
  chemicals: plantData.chemicals,
  scenarioIds: Object.keys(plantData.scenarios),
  unit: (id) => unitById.get(id),
  stream: (id) => streamById.get(id),
  area: (id) => areaById.get(id),
  /** Scenario record; defaults to the active scenario. */
  scenario: (id = state.scenario) => plantData.scenarios[id],
  /** Simulated state of one unit in a scenario (design, costs, utilities). */
  unitState: (unitId, scenarioId = state.scenario) =>
    plantData.scenarios[scenarioId]?.units[unitId],
  /** Simulated state of one stream in a scenario (flows, T, P, composition). */
  streamState: (streamId, scenarioId = state.scenario) =>
    plantData.scenarios[scenarioId]?.streams[streamId],
};

export const ctx = { bus, state, setState, data, resolvedTheme };
export default ctx;
