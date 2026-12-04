// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Reads the RoadRunner reference files of the kinetics tests:
//
//   data/kinetics_reference.json     the reference cases, written out in full
//   data/kinetics_range_audit.json   the range audit, in a compact form (229 cases)
//
// and returns both in ONE in-memory schema, the one tests/make_kinetics_reference.py documents:
// case.columns is {name: values at case.rows}, case.expected.at_tau and .column_range are keyed
// by name, case.inputs is complete (the audit stores each case as its differences from the own
// batch of its scenario, meta.scenarios), and case.t and expected.spike_times are there (the
// audit stores rows; a row's time is row * tau_max / (n_points - 1)).
import fs from 'node:fs';
import path from 'node:path';
import { pathToFileURL } from 'node:url';

/** A case of the compact audit file in the schema of the reference file. */
export function expandCase(c, meta) {
  if (!Array.isArray(c.values)) return c;
  const base = meta.scenarios[c.scenario];
  const block = (name) => ({ ...base[name], ...c.inputs?.[name] });
  const options = meta.shared.options;
  const feeding = { ...block('feeding'), ...meta.shared.feeding };
  const dt = feeding.tau_max / (options.n_points - 1);
  const named = (names, values) => Object.fromEntries(names.map((name, i) => [name, values[i]]));
  const e = c.expected;
  return {
    ...c,
    inputs: { parameters: block('parameters'), initial: block('initial'), feeding, aeration: block('aeration'), options },
    t: c.rows.map((row) => row * dt),
    columns: named(meta.columns, c.values),
    expected: {
      ...e,
      at_tau: named(meta.at_tau, e.at_tau),
      column_range: named(meta.columns, e.column_range),
      spike_times: e.spike_rows.map((row) => row * dt),
    },
  };
}

/** {meta, cases, ...} of a reference file in data/, or null when the file is absent. */
export function loadReference(name) {
  // NSK_REFERENCE_DIR: check freshly generated files before they replace the stored ones
  const dir = process.env.NSK_REFERENCE_DIR;
  const url = dir ? pathToFileURL(path.join(path.resolve(dir), name)) : new URL(`../data/${name}`, import.meta.url);
  if (!fs.existsSync(url)) return null;
  const doc = JSON.parse(fs.readFileSync(url, 'utf8'));
  return { ...doc, cases: doc.cases.map((c) => expandCase(c, doc.meta)) };
}

/** TEMPORARY (while the compact audit is being regenerated): the first audit format stored
 *  column_range as [min, max]. */
export function legacyRanges(doc) {
  if (!doc || doc.defaults || doc.meta.format === 2) return doc;
  for (const c of doc.cases) {
    for (const [k, r] of Object.entries(c.expected.column_range ?? {})) if (r && r[0] !== null) c.expected.column_range[k] = [r[0], r[1] - r[0]];
  }
  return doc;
}
