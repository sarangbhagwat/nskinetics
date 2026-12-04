// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Topology and layout of the lab's flux map (pure data; drawn by pathway.js).
//
// The network, the names and the arrangement follow the repository's own
// figure of the model
//   nskinetics/models/s_cerevisiae_ferm_fb_inhib_mod_ibo/flux_map_spec.py
//   nskinetics/models/s_cerevisiae_ferm_fb_inhib_mod_ibo/conceptual_diagram.py
// (glucose -> pyruvate -> acetaldehyde -> ethanol down the middle; biomass,
// the TCA cycle and acetate on the left; the engineered isobutanol branch
// r13..r17 down the right), re-spaced for a 336 px wide panel with all text
// at 12 px or more there (the drawing is 348 units wide; lab.css sets the
// text sizes in the same units). Regulation
// markers are the ones of that figure: product inhibition on r1, r4, r6, r7
// and r17; glucose repression of r2, r5 and r8; oxygen needed by r2, r5, r8
// and, in part, by growth r7.
import { REACTIONS, SPECIES } from '../kinetics/index.js';

const SPEC = Object.fromEntries(SPECIES.map((sp) => [sp.id, sp]));
const RX = Object.fromEntries(REACTIONS.map((r) => [r.id, r]));

const W = 348, H = 458, NODE_H = 38;

// [id, label, x, y, width, kind, species id (for concentrations) or null]
const NODES = [
  ['glu', 'Glucose', 172, 30, 66, 'substrate', 's_glu'],
  ['pyr', 'Pyruvate', 172, 160, 66, 'intermediate', 's_pyr'],
  ['ald', 'Acetaldehyde', 172, 290, 90, 'intermediate', 's_acetald'],
  ['eth', 'Ethanol', 172, 430, 70, 'product', 's_EtOH'],
  ['bm', 'Cells', 36, 30, 60, 'biomass', 'x'],
  ['tca', 'CO₂ (TCA)', 52, 160, 72, 'sink', null],
  ['ace', 'Acetate', 36, 290, 60, 'byproduct', 's_acetate'],
  ['al', 'Acetolactate', 278, 30, 92, 'intermediate', 's_AL'],
  ['dhi', 'DHIV', 278, 130, 56, 'intermediate', 's_DHI'],
  ['kiv', 'KIV', 278, 230, 56, 'intermediate', 's_KIV'],
  ['iald', 'Isobutyraldehyde', 278, 330, 116, 'intermediate', 's_isobutald'],
  ['ibo', 'Isobutanol', 278, 430, 84, 'product', 's_IBO'],
];

// [reaction, from, to, start offset from the `from` centre, end offset from the `to` centre,
//  label position [x, y, anchor] of the first of up to three text lines
//  (name, value, markers; pathway.js sets them 15.5 units apart), short enzyme name, markers]
// markers: inhibition (product inhibition term in the rate law), repression
// (glucose repression), oxygen: 'full' | 'partial'.
const EDGES = [
  ['r1', 'glu', 'pyr', [0, 19], [0, -19], [162, 100, 'end'], 'glycolysis', { inhibition: true }],
  ['r3', 'pyr', 'ald', [0, 19], [0, -19], [184, 218, 'start'], 'Pdc', {}],
  ['r6', 'ald', 'eth', [0, 19], [0, -19], [184, 350, 'start'], 'Adh1', { inhibition: true }],
  ['r7', 'glu', 'bm', [-33, 0], [30, 0], [102, 48, 'middle'], 'growth', { inhibition: true, oxygen: 'partial' }],
  ['r2', 'pyr', 'tca', [-33, 0], [36, 0], [114, 180, 'middle'], 'TCA', { repression: true, oxygen: 'full' }],
  ['r4', 'ald', 'ace', [-45, 0], [30, 0], [96, 321, 'middle'], 'AcDH', { inhibition: true }],
  ['r5', 'ace', 'tca', [10, -19], [0, 19], [56, 232, 'start'], 'Acs', { repression: true, oxygen: 'full' }],
  ['r8', 'ace', 'bm', [-22, -19], [-22, 19], [19, 100, 'start'], 'growth', { repression: true, oxygen: 'full' }],
  ['r13', 'pyr', 'al', [33, -8], [-26, 19], [182, 68, 'start'], 'ALS', {}],
  ['r14', 'al', 'dhi', [0, 19], [0, -19], [288, 72, 'start'], 'KARI', {}],
  ['r15', 'dhi', 'kiv', [0, 19], [0, -19], [288, 172, 'start'], 'DHAD', {}],
  ['r16', 'kiv', 'iald', [0, 19], [0, -19], [288, 272, 'start'], 'KDC', {}],
  ['r17', 'iald', 'ibo', [0, 19], [0, -19], [288, 372, 'start'], 'Adh6', { inhibition: true }],
];

const substrateOf = (rid) => Object.keys(RX[rid]?.reactants ?? {}).find((id) => SPEC[id]) ?? null;

export const PATHWAY = Object.freeze({
  width: W, height: H,
  nodes: NODES.map(([id, label, x, y, w, kind, species]) => ({
    id, label, x, y, w, h: NODE_H, kind, species,
    key: species ? SPEC[species]?.key ?? null : null,
    name: species ? SPEC[species]?.label ?? label : label,
    description: species ? SPEC[species]?.description ?? '' : 'Carbon dioxide from the oxidation of pyruvate and acetate in the TCA cycle (needs oxygen).',
  })),
  edges: EDGES.map(([id, from, to, a, b, label, short, markers]) => {
    const sub = substrateOf(id);
    return {
      id, from, to, a, b, label: { x: label[0], y: label[1], anchor: label[2] }, short, markers,
      name: RX[id]?.name ?? id, enzyme: RX[id]?.enzyme ?? '', module: RX[id]?.module ?? null,
      equation: RX[id]?.equation ?? '', description: RX[id]?.description ?? '',
      substrate: sub, substrateLabel: sub ? SPEC[sub].label.toLowerCase() : 'substrate',
      // g carbon per g of the substrate the rate is written in (arrow width basis)
      carbon: sub ? SPEC[sub].carbon_fraction ?? 0.4 : 0.4,
    };
  }),
});

/** Pixel geometry of the map: nodes as boxes, edges as straight segments. */
export function pathwayGeometry() {
  const node = Object.fromEntries(PATHWAY.nodes.map((n) => [n.id, n]));
  return {
    width: W, height: H,
    nodes: PATHWAY.nodes,
    edges: PATHWAY.edges.map((e) => {
      const x1 = node[e.from].x + e.a[0], y1 = node[e.from].y + e.a[1];
      const x2 = node[e.to].x + e.b[0], y2 = node[e.to].y + e.b[1];
      return { ...e, x1, y1, x2, y2, len: Math.hypot(x2 - x1, y2 - y1) };
    }),
  };
}

/**
 * Carbon carried by every arrow: g of carbon per litre (per hour), from
 * rates written in g of substrate. `reference` is the carbon of the glucose
 * taken up (glycolysis plus growth), the 100 % of the map.
 */
export function carbonFluxes(fluxes) {
  const out = {};
  for (const e of PATHWAY.edges) out[e.id] = Math.max(0, fluxes[e.id] ?? 0) * e.carbon;
  return { carbon: out, reference: (out.r1 ?? 0) + (out.r7 ?? 0) };
}
