// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// DEV ONLY. A SYNTHETIC `feeding_surface` in the shape export_plant_data.py
// documents (run_surface_worker), to exercise the lab's plant-response
// feature while the real surface is not in data/plant_data.json. The numbers
// are smooth invented functions, NOT flowsheet results; `notes` says so and
// the harness labels the page. Used by src/dev/lab_dev.js and tests/lab.test.mjs.

import { baselineInputs } from '../lab/inputs.js';

/**
 * @param {object} plantData   plant_data.json
 * @param {string[]} [scenarios]
 * @returns {object} a value for plantData.feeding_surface
 */
export function syntheticFeedingSurface(plantData, scenarios = ['A', 'opt_PI_TRY_informed']) {
  const out = {};
  for (const id of scenarios) {
    const sc = plantData.scenarios?.[id];
    if (!sc) continue;
    const feeding = baselineInputs(sc).feeding;
    const baseT = feeding.target_conc, baseC = feeding.max_n_spikes;
    const offset = baseT - (feeding.threshold_conc ?? baseT - 5);
    const T = [...new Set([40, 70, 100, 150, 200, 250, 300, baseT])].sort((a, b) => a - b);
    const C = [...new Set([0, 1, 2, 4, 7, 10, 15, baseC])].sort((a, b) => a - b);
    const tea = sc.tea ?? {};
    const mpsp0 = typeof tea.MPSP === 'number' ? tea.MPSP : 0.9;
    const f = (i, j) => {
      const u = (T[i] - baseT) / 150, v = (C[j] - baseC) / 8;
      return 1 + 0.08 * u * u + 0.05 * v * v - 0.02 * u * v;
    };
    const grid = (g) => T.map((_, i) => C.map((__, j) => g(i, j)));
    const status = grid((i, j) => (i === T.length - 1 && j === C.length - 1 ? 'failed' : i === 0 && j === C.length - 1 ? 'not_run' : 'ok'));
    const metric = (g) => grid((i, j) => (status[i][j] === 'ok' ? g(i, j) : null));
    const metrics = {
      tau: metric((i, j) => 40 * f(i, j)),
      n_spikes: metric((i, j) => Math.min(C[j], 7)),
      ethanol_titer: metric((i, j) => 100 / f(i, j)),
      isobutanol_titer: metric(() => 0),
      MPSP_ethanol: metric((i, j) => mpsp0 * f(i, j)),
      MPSP_isobutanol: metric((i, j) => 1.6 * f(i, j)),
      IRR: metric((i, j) => 0.12 / f(i, j)),
      NPV: metric((i, j) => 1e7 * (2 - f(i, j))),
      TCI: metric((i, j) => 2.4e8 * f(i, j)),
      installed_equipment_cost: metric((i, j) => 1.3e8 * f(i, j)),
      AOC: metric((i, j) => 1.5e8 * f(i, j)),
      ethanol_production: metric((i, j) => 17000 / f(i, j)),
      isobutanol_production: metric(() => 0),
      DDGS_production: metric(() => 14000),
      // discrete outcomes besides the spikes: the fermentor count steps with the target
      number_of_reactors: metric((i) => (T[i] < 150 ? 4 : T[i] < 300 ? 5 : 6)),
      reactor_volume: metric((i, j) => 3000 * f(i, j)),
    };
    const bi = T.indexOf(baseT), bj = C.indexOf(baseC);
    out[id] = {
      scenario: id,
      axes: { target_conc: T, max_n_spikes: C },
      axis_units: { target_conc: 'g/L', max_n_spikes: '' },
      threshold_offset: offset,
      threshold_conc: T.map((t) => t - offset),
      spike_conc: feeding.spike_conc ?? 600,
      tau_max: feeding.tau_max ?? 120,
      indexing: 'metrics[name][i][j] and status[i][j] are at target_conc[i], max_n_spikes[j]',
      status,
      messages: { [`${T.length - 1},${C.length - 1}`]: 'synthetic failure', [`0,${C.length - 1}`]: 'not run (synthetic)' },
      metrics,
      // units whose active/bypassed state differs from the baseline (an array-valued node field)
      changed_units: grid((i, j) => (status[i][j] === 'ok' ? (T[i] >= 300 ? ['F302'] : []) : null)),
      units: { tau: 'h', n_spikes: '-', ethanol_titer: 'g/L', isobutanol_titer: 'g/L', MPSP_ethanol: '$/kg', MPSP_isobutanol: '$/kg',
        IRR: '-', NPV: '$', TCI: '$', installed_equipment_cost: '$', AOC: '$/y', ethanol_production: 'kg/h',
        isobutanol_production: 'kg/h', DDGS_production: 'kg/h', number_of_reactors: 'reactors', reactor_volume: 'm3' },
      definitions: {},
      baseline_point: { target_conc: baseT, max_n_spikes: baseC, threshold_conc: baseT - offset, index: [bi, bj],
        metrics: Object.fromEntries(Object.entries(metrics).map(([k, g]) => [k, g[bi][bj]])) },
      counts: { ok: T.length * C.length - 2, failed: 1, not_run: 1 },
      // the noise of repeated simulations of one strategy, as the real surfaces state it: the
      // panel gives no better/worse verdict for a difference from the plant below it
      repeatability: { n_groups: 1, n_simulations: 2, relative_spread: { MPSP_ethanol: 1e-3, MPSP_isobutanol: 4e-4, IRR: 1e-3, TCI: 3e-5, AOC: 1e-5, ethanol_production: 2e-5, isobutanol_production: 4e-4 } },
      simulation_seconds: 0,
      notes: ['SYNTHETIC surface for UI development: invented smooth functions, not flowsheet results.'],
      synthetic: true,
    };
  }
  return out;
}
