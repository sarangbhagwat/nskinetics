// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab, T-x-y tab: the two binary phase diagrams of the
// flowsheet's property package at 1 atm, with the McCabe-Thiele stages of a
// column placed on them (liquid on the bubble curve, vapour on the dew curve,
// joined at the stage temperature from the reboiler to the top).

import { txyChart, legendList } from './dl_svg.js';
import { h, segmented, note, comp, degC, term } from './dl_ui.js';
import { plantColumn, listColumns } from './dl_plant.js';
import { makeBinodal } from './dl_eq.js';

export function createPhaseView(host, lab) {
  const { ctx, S } = lab;
  const bus = ctx.bus;
  const ewSel = h('div');
  const ewHost = h('div', { class: 'dl-chartbox' });
  const ewNote = h('p', { class: 'dl-small' });
  const ibSel = h('div');
  const ibHost = h('div', { class: 'dl-chartbox' });
  const ibNote = h('div', { class: 'dl-small' });
  const legend = legendList([
    { label: 'bubble curve (saturated liquid)', cls: 'dl-lg-bubble' },
    { label: 'dew curve (saturated vapour)', cls: 'dl-lg-dew' },
    { label: 'stage: liquid ● and vapour ◆ at the stage temperature', cls: 'dl-lg-stage', marker: 'circle', markerCls: 'dl-txy__sx' },
  ]);
  const legend2 = legendList([
    { label: 'bubble and dew curves', cls: 'dl-lg-bubble' },
    { label: 'single-liquid bubble curve (what BioSTEAM steps on)', cls: 'dl-lg-homog' },
    { label: 'two liquids (binodal)', cls: 'dl-txy__lle-sw', swatch: 'band' },
    { label: 'three-phase line at the heteroazeotrope', cls: 'dl-lg-flat' },
  ]);
  host.append(
    h('section', { class: 'dl-card', 'aria-labelledby': 'dl-ph1' }, h('h3', { id: 'dl-ph1', class: 'dl-h3', text: 'Ethanol–water at 1 atm' }), ewSel, ewHost, legend, ewNote),
    h('section', { class: 'dl-card', 'aria-labelledby': 'dl-ph2' }, h('h3', { id: 'dl-ph2', class: 'dl-h3', text: 'Isobutanol–water at 1 atm' }), ibSel, ibHost, legend2, ibNote));
  const ew = txyChart(ewHost);
  const ib = txyChart(ibHost);
  let ewCol = null, ibCol = null;

  function columnsOn(system) {
    return listColumns(lab.raw, S.sid).filter((c) => c.designed && lab.raw.scenarios[S.sid].units[c.id].extra.mccabe_thiele.equilibrium.system === system).map((c) => c.id);
  }
  function stagesOf(pc) {
    // first species basis of the thermo system
    const st = pc.exported.stages, first = pc.eq.lightIsFirst;
    const conv = (v) => (first ? v : 1 - v);
    const out = [];
    for (let i = 0; i < st.T.length; i++) out.push({ x: conv(st.x[i]), y: conv(st.y[i + 1]), T: st.T[i] });
    return out;
  }

  function render() {
    const raw = lab.raw, t = raw.thermo;
    if (!t) { host.replaceChildren(note('info', 'The data carry no phase-equilibrium curves.')); return; }
    // ---- ethanol-water
    const ewCols = columnsOn('ethanol_water');
    if (!ewCols.includes(ewCol)) ewCol = ewCols.includes(S.colId) ? S.colId : ewCols[ewCols.length - 1] ?? null;
    ewSel.replaceChildren(ewCols.length ? h('div', { class: 'dl-inline' }, h('span', { class: 'dl-small', text: 'Stages of ' }),
      segmented('Column whose stages are shown', [...ewCols.map((id) => [id, id]), ['', 'none']], ewCol ?? '', (v) => { ewCol = v || null; drawEW(); }, { small: true })) : '');
    const drawEW = () => {
      const e = t.ethanol_water;
      const pc = ewCol ? plantColumn(raw, S.sid, ewCol) : null;
      ew.update({
        species: ['ethanol', 'water'], P: e.P,
        bubble: e.x.map((x, i) => [x, e.T[i]]), dew: e.y.map((y, i) => [y, e.T[i]]),
        azeotrope: { x: e.azeotrope.x, T: e.azeotrope.T, label: `azeotrope ${comp(e.azeotrope.x)}, ${degC(e.azeotrope.T, 1)}` },
        stages: pc ? stagesOf(pc) : null, stageLabels: pc ? [`reboiler ${degC(pc.exported.stages.T[0])}`, `top ${degC(pc.exported.stages.T[pc.exported.stages.T.length - 1])}`] : null,
        title: `T-x-y diagram of ethanol and water at 1 atm${pc ? ` with the ${pc.exported.stages.T.length} stage temperatures of ${pc.unit.label}` : ''}`,
      });
      if (pc) {
        const st = pc.exported.stages;
        ewNote.replaceChildren(`Each horizontal segment is one stage of ${pc.unit.label}: the liquid on the bubble curve and the vapour leaving it on the dew curve, at the stage temperature. From the reboiler (${degC(st.T[0])}, nearly pure water) to the top (${degC(st.T[st.T.length - 1])}) the temperature falls as ethanol accumulates; the condenser runs at ${degC(pc.extra.T_distillate)}. Note how flat the curves are near the `, term(bus, 'azeotrope', 'azeotrope'), `: the last ${Math.min(10, st.T.length)} stages span only ${(st.T[Math.max(0, st.T.length - 10)] - st.T[st.T.length - 1]).toFixed(2)} K.`);
      } else ewNote.textContent = 'No ethanol–water column is designed in this scenario.';
    };
    drawEW();

    // ---- isobutanol-water
    const ibw = t.isobutanol_water;
    const ibCols = columnsOn('isobutanol_water');
    if (!ibCols.includes(ibCol)) ibCol = ibCols.includes(S.colId) ? S.colId : ibCols[0] ?? null;
    ibSel.replaceChildren(ibCols.length ? h('div', { class: 'dl-inline' }, h('span', { class: 'dl-small', text: 'Stages of ' }),
      segmented('Column whose stages are shown', [...ibCols.map((id) => [id, id]), ['', 'none']], ibCol ?? '', (v) => { ibCol = v || null; drawIB(); }, { small: true })) : '');
    const bin = makeBinodal(t);
    const drawIB = () => {
      const lle = ibw.lle;
      const pc = ibCol ? plantColumn(raw, S.sid, ibCol) : null;
      // physical diagram: bubble curve flat across the gap, dew curve
      const bubble = ibw.x.map((x, i) => [x, ibw.T[i]]);
      const dewPts = ibw.y.map((y, i) => [y, ibw.T[i]]);
      // order the dew curve by y, splitting at the heteroazeotrope
      const dewL = dewPts.filter((p, i) => ibw.x[i] <= lle.x_aqueous).sort((a, b) => a[0] - b[0]);
      const dewR = dewPts.filter((p, i) => ibw.x[i] >= lle.x_organic).sort((a, b) => a[0] - b[0]);
      // drop the binodal's LLE-solver outliers (57.5 and 85.0 °C in the exported data, see makeBinodal
      // in dl_eq.js); the data file is untouched, the points are only drawn as hollow rings
      const keep = bin ? bin.T.map((T, i) => i).filter((i) => !bin.outliers.some((o) => o.index === i)) : [];
      ib.update({
        species: ['isobutanol', 'water'], P: ibw.P,
        bubble, dew: [...dewL, [lle.y_azeotrope, lle.T], ...dewR],
        curves: [{ pts: ibw.homogeneous.x.map((x, i) => [x, ibw.homogeneous.T[i]]), cls: 'dl-txy__homog' }],
        flat: { xa: lle.x_aqueous, xo: lle.x_organic, T: lle.T, y: lle.y_azeotrope },
        binodal: bin ? { aq: keep.map((i) => [bin.x_aqueous[i], bin.T[i]]), org: keep.map((i) => [bin.x_organic[i], bin.T[i]]), outliers: bin.outliers.flatMap((o) => [[o.x_aqueous, o.T], [o.x_organic, o.T]]) } : null,
        tie: ibw.decanter ? { T: ibw.decanter.T, xa: ibw.decanter.x_aqueous, xo: ibw.decanter.x_organic, label: `decanter ${degC(ibw.decanter.T, 0)}` } : null,
        stages: pc ? stagesOf(pc) : null, stageLabels: pc ? ['reboiler', 'top'] : null,
        Trange: [Math.min(...ibw.binodal.T), Math.max(...ibw.T)],
        title: 'T-x-y diagram of isobutanol and water at 1 atm with the two-liquid region and the heteroazeotrope',
      });
      const T = degC(lle.T, 2);
      // the two-liquid range depends on temperature: give it at the heteroazeotrope and at the
      // decanter, from the same binodal the decanter view interpolates (so the numbers match the plot)
      const dT = ibw.decanter?.T;
      const cold = dT != null ? (bin?.at(dT) ?? ibw.decanter) : null;
      const parts = [h('p', {}, 'Isobutanol and water are only partly miscible: below ', T, ' a liquid inside the shaded region (bounded by the binodal) splits into a water-rich and an isobutanol-rich layer. The range depends on temperature: at ', T, ' the two layers are ', comp(lle.x_aqueous), ' and ', comp(lle.x_organic),
        ' (mole fraction isobutanol)', cold ? `; at lower temperature the gap widens (${comp(cold.x_aqueous)}–${comp(cold.x_organic)} at ${degC(dT, 0)}, the decanter temperature)` : '', '. At ', T, ' both layers boil together with one vapour, y = ', comp(lle.y_azeotrope),
        ': the ', term(bus, 'heteroazeotrope', 'heteroazeotrope'), ' (three phases, so at fixed pressure the temperature is fixed: the flat line). Condensing that vapour and cooling it to the decanter (',
        degC(ibw.decanter.T, 0), ') lands inside the two-liquid region: the ', term(bus, 'decanter', 'decanter'), ' separates what distillation cannot.')];
      if (pc) {
        const st = stagesOf(pc);
        const inGap = st.filter((p) => p.x > lle.x_aqueous && p.x < lle.x_organic).length;
        parts.push(h('p', {}, `The stages of ${pc.unit.label} (light key ${pc.LHK[0]}) run on the single-liquid curve (thin dashed), as BioSTEAM steps them${inGap ? `; ${inGap} of them lie inside the two-liquid region, where a real liquid would split` : ''}. ${pc.eq.lightIsFirst ? 'They stay on the water-rich side.' : 'They stay on the isobutanol-rich side: water is the light key there, and the bottoms is nearly pure isobutanol.'}`));
      }
      if (bin?.outliers?.length) parts.push(h('p', { class: 'dl-muted' }, `Hollow rings: ${bin.outliers.length} binodal point${bin.outliers.length > 1 ? 's' : ''} (${bin.outliers.map((o) => degC(o.T, 1)).join(', ')}) off the smooth curve of their neighbours, likely liquid–liquid solver outliers; the lab skips them when it interpolates.`));
      ibNote.replaceChildren(...parts);
    };
    drawIB();
  }
  return { render };
}
