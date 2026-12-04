// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab, Questions tab: predict-then-check prompts tied to the
// lab's tools. Every number in a prompt or an answer is computed when it is
// shown, from the active scenario (never hard-coded). `buildQuestions` is
// DOM-free so that tests can evaluate every answer in every scenario.

import { listColumns, plantColumn, ethanolRectifier, decanterAnalysis, sieveAnalysis, isobutanolScenarios, estimatePerformance } from './dl_plant.js';
import { designColumn, totalReflux, sig as g } from './dl_mt.js';
import { massFrac } from './dl_eq.js';
import { sci, DASH } from './dl_fmt.js';

const pct = (v) => `${Math.round(v * 100)} %`;
const C = (K) => `${(K - 273.15).toFixed(1)} °C`;
const c3 = (v) => (v == null || !Number.isFinite(v) ? DASH : Math.abs(v) < 1e-3 && v !== 0 ? sci(v, 2) : Number(v.toPrecision(3)).toString());
const wtp = (w) => `${(w * 100).toFixed(w > 0.995 ? 2 : 1)} wt %`;
const MWs = (kJh) => `${Number((kJh / 3.6e6).toPrecision(3))} MW`;

function redesign(pc, ch) {
  const spec = { ...pc.spec, ...ch };
  if (ch.k != null && ch.R == null) spec.R = undefined;
  const d = designColumn(pc.eq, spec);
  return { d, est: estimatePerformance(pc, d) };
}

/**
 * Questions for scenario sid: [{id, title, prompt, answer, tryIt?: {tab, column, edits?, scenario?}, note?}]
 * Text only (strings); null entries are dropped when a question has no data.
 */
export function buildQuestions(raw, sid) {
  const out = [];
  const designed = listColumns(raw, sid).filter((c) => c.designed).map((c) => plantColumn(raw, sid, c.id));
  const rect = ethanolRectifier(raw, sid);
  // 1. reflux margin on the rectifier
  if (rect) {
    const k = rect.mt.k, k2 = 1.05;
    const { d, est } = redesign(rect, { k: k2 });
    const base = rect.design;
    out.push({
      id: 'reflux-margin', title: 'Less reflux, more trays',
      prompt: `${rect.unit.label} runs at R/Rmin = ${g(k)} (R = ${g(rect.mt.R)}) with N = ${base.N} theoretical stages (BioSTEAM’s count, equilibrium steps + 1, used for every N in these questions). Lower R/Rmin to ${k2}. How many more theoretical stages will it need, and what happens to the reboiler duty?`,
      answer: d.N != null
        ? `${d.N} stages instead of ${base.N} (+${d.N - base.N}), while the reboiler duty falls from ${MWs(rect.extra.reboiler_duty)} to about ${MWs(est.Qr)} (${pct((est.Qr - rect.extra.reboiler_duty) / rect.extra.reboiler_duty)}, estimate). Near minimum reflux the operating line hugs the equilibrium curve, so each stage gains little: the stage count rises steeply while the energy saving is only (R2 + 1)/(R1 + 1) = ${c3((d.R + 1) / (rect.mt.R + 1))} of the vapour flow. Designers settle at 1.1 to 1.5 × Rmin.`
        : `At R/Rmin = ${k2} the column cannot be stepped: ${d.messages.join(' ')}`,
      tryIt: { tab: 'mt', column: rect.id, edits: { k: k2 } },
    });
  }
  // 2. the beer column: few stages for a dilute feed
  const beer = designed.length ? designed.reduce((a, b) => (b.mt.zf < a.mt.zf ? b : a)) : null;
  if (beer) {
    const st = beer.design.stages;
    const aBot = beer.eq.alpha(beer.mt.x_bot);
    const nStrip = beer.design.feed?.index ?? st.x.length;
    const ratio = st.x.length > 3 ? (st.x[Math.min(3, nStrip - 1)] / st.x[0]) ** (1 / Math.min(3, nStrip - 1)) : null;
    const tr = totalReflux(beer.eq, beer.spec);
    out.push({
      id: 'beer-few-stages', title: 'A dilute feed, yet few stages',
      prompt: `${beer.unit.label} receives a feed with only z_F = ${c3(beer.mt.zf)} ${beer.LHK[0].toLowerCase()} (mole fraction, keys basis) and must leave x_B = ${c3(beer.mt.x_bot)} in the bottoms. Why does it need only ${beer.design.N} theoretical stages?`,
      answer: `Because dilute ${beer.LHK[0].toLowerCase()} is very volatile in water: at the bottom α = ${c3(aBot)}, so the vapour over the bottoms liquid is ${c3(aBot)} times richer. With the stripping line’s slope L′/V′ = ${c3(beer.mt.stripping_line?.slope ?? beer.design.lines.stripping.slope)}, each stripping stage multiplies x by about ${ratio ? c3(ratio) : '—'}, so ${nStrip - 1} stages lift x from ${c3(beer.mt.x_bot)} to the feed region. Even at total reflux it needs ${tr.N} (stepped; Fenske ${c3(tr.fenske.Nmin)}). The price is energy, not stages: the reboiler boils ${MWs(beer.extra.reboiler_duty)} because the whole, mostly-water feed must be heated and stripped.`,
      tryIt: { tab: 'mt', column: beer.id, view: 'log' },
    });
  }
  // 3. Fenske vs stepping
  if (rect) {
    const tr = totalReflux(rect.eq, rect.spec);
    out.push({
      id: 'fenske', title: 'Fenske or the staircase?',
      prompt: `At total reflux the operating lines coincide with y = x. Predict the minimum number of stages for ${rect.unit.label} (x_B = ${c3(rect.mt.x_bot)}, x_D = ${c3(rect.mt.y_top)}) with the Fenske equation and a geometric-mean α. Will stepping off on the real curve agree?`,
      answer: `Fenske: α_top = ${c3(tr.fenske.alphaTop)}, α_bottom = ${c3(tr.fenske.alphaBottom)}, mean ${c3(tr.fenske.alphaMean)} → Nmin = ${c3(tr.fenske.Nmin)} equilibrium steps. Stepping between the curve and y = x gives ${tr.steps} steps (${c3(tr.Nfrac)} with a fractional last step); BioSTEAM’s count adds one, N = ${tr.N}, so compare Fenske with N − 1 (or Fenske + 1 = ${c3(tr.fenske.Nmin + 1)} with N). Fenske assumes a constant α; here α falls ${c3(tr.fenske.alphaBottom / tr.fenske.alphaTop)}-fold from the bottom to the top, so the mean misrepresents both ends. For non-ideal pairs such as ethanol–water, step it off.`,
      tryIt: { tab: 'mt', column: rect.id, edits: { k: 3.9 } },
    });
  }
  // 4. past the azeotrope
  if (rect && rect.eq.crossing) {
    const az = rect.eq.crossing;
    const near = totalReflux(rect.eq, { x_bot: rect.mt.x_bot, y_top: az - 1e-3 }, { maxSteps: 2000 });
    const nearer = totalReflux(rect.eq, { x_bot: rect.mt.x_bot, y_top: az - 1e-5 }, { maxSteps: 4000 });
    const sv = sieveAnalysis(raw, sid);
    out.push({
      id: 'azeotrope', title: 'More trays, more ethanol?',
      prompt: `${rect.unit.label} delivers ${wtp(massFrac(rect.mt.y_top, rect.MW[0], rect.MW[1]))} ethanol. Fuel ethanol needs above 99 wt %. Could a taller rectifier get there?`,
      answer: `No. The model’s azeotrope is at x = ${c3(az)} (${wtp(massFrac(az, rect.MW[0], rect.MW[1]))}), where α = 1. Even at total reflux, x_D = ${c3(az - 1e-3)} needs N = ${near.N} and x_D = ${c3(az - 1e-5)} needs ${nearer.N === Infinity ? 'more than 4000' : nearer.N}; the azeotrope itself is never reached. ${sv ? `The plant stops at ${c3(rect.mt.y_top)} and lets ${sv.unit.label} adsorb the rest of the water: its product is ${wtp(sv.product.bin.w)}.` : ''}`,
      tryIt: { tab: 'azeo' },
    });
  }
  // 5. colder feed
  if (beer) {
    const dq = 0.1;
    const { est } = redesign(beer, { q: beer.mt.q + dq });
    out.push({
      id: 'cold-feed', title: 'A colder feed',
      prompt: `The feed of ${beer.unit.label} enters at q = ${c3(beer.mt.q)}. If it came ${dq} colder in q (more subcooled), would the reboiler duty change, and by roughly how much?`,
      answer: `Up, to about ${MWs(est.Qr)} (+${MWs(est.Qr - beer.extra.reboiler_duty)}, estimate): each kmol of feed now needs Δq × λ more heat to reach its bubble point inside the column, ΔQ ≈ Δq F λ = ${dq} × ${c3(beer.feed.F_mol)} kmol/h × ${c3(beer.calibration.lambda / 1000)} MJ/kmol. That is why beer columns are fed through a feed–bottoms exchanger.`,
      tryIt: { tab: 'mt', column: beer.id, edits: { q: beer.mt.q + dq } },
    });
  }
  // 6. decanter loop
  const iboSid = isobutanolScenarios(raw).includes(sid) ? sid : null;
  const dec = iboSid ? decanterAnalysis(raw, iboSid) : null;
  const lle = raw.thermo?.isobutanol_water?.lle;
  const stripper = dec ? dec.sources.find((x) => x.unit.id !== dec.organic.dest?.id) : null;
  const stripTop = stripper ? raw.scenarios[sid].units[stripper.unit.id]?.extra?.mccabe_thiele?.y_top ?? null : null;
  if (lle) {
    out.push({
      id: 'decanter-vapour', title: 'What sets the overhead of the isobutanol loop?',
      prompt: 'The stripper and the drying column both send their overhead to one decanter. What composition can their vapours not cross, and what decides how the condensate splits?',
      answer: `The heteroazeotrope: at ${C(lle.T)} the vapour y = ${c3(lle.y_azeotrope)} isobutanol is in equilibrium with BOTH liquids (${c3(lle.x_aqueous)} and ${c3(lle.x_organic)}), so neither column can carry its overhead past it from its side${stripTop != null ? ` (the stripper's distillate spec is x_D = ${c3(stripTop)}, kept below it)` : ''}. The condensate split is set by liquid–liquid equilibrium at the decanter temperature, not by vapour–liquid equilibrium${dec ? `: at ${C(dec.T)} the tie line runs from ${c3(dec.tie.x_aqueous)} to ${c3(dec.tie.x_organic)}, and the lever rule sends ${pct(dec.lever.fracOrgLever)} of the moles to the organic layer (simulated ${pct(dec.lever.fracOrgSim)})` : ''}. Decanting jumps across the azeotrope that distillation alone could not cross.`,
      tryIt: { tab: 'decanter' },
      note: dec ? null : 'This scenario makes no isobutanol; the Decanter tab offers a switch to one that does.',
    });
  }
  // 7. why the bottoms of the drying column
  const dryer = designed.find((p) => p.mt.equilibrium.system === 'isobutanol_water' && !p.eq.lightIsFirst);
  if (dryer) {
    const aW = dryer.eq.alpha(dryer.mt.x_bot);
    const prod = dec?.product;
    out.push({
      id: 'dryer-bottoms', title: 'Why is dry isobutanol a bottoms product?',
      prompt: `Isobutanol boils at ${C(raw.thermo.isobutanol_water.Tb.Isobutanol)}, above water (${C(raw.thermo.isobutanol_water.Tb.Water)}). Should ${dryer.unit.label}, fed with the organic layer, deliver isobutanol at the top or the bottom?`,
      answer: `At the bottom. The organic layer (x_IBO = ${c3(1 - dryer.mt.zf)}) lies on the isobutanol-rich side of the heteroazeotrope, where water is the light key: as water vanishes its relative volatility to isobutanol reaches α = ${c3(aW)}. ${dryer.unit.label} strips the water overhead as a near-azeotropic vapour (returned to the decanter) and leaves x_B = ${c3(dryer.mt.x_bot)} water in the bottoms${prod ? `: the product is ${wtp(prod.purity_w)} isobutanol` : ''}.`,
      tryIt: { tab: 'mt', column: dryer.id, view: 'log' },
    });
  }
  return out;
}

import { h, button, note } from './dl_ui.js';

export function createQuestionsView(host, lab) {
  const { S } = lab;
  const list = h('ol', { class: 'dl-qs' });
  host.append(h('p', { class: 'dl-lede', text: 'Write down a prediction first, then check it. Every number is computed now from the active scenario; "Try it" sets up the lab so you can see the answer.' }), list);
  function render() {
    const qs = buildQuestions(lab.raw, S.sid);
    list.replaceChildren(...qs.map((q) => {
      const ans = h('div', { class: 'dl-q__answer', hidden: true }, h('p', { text: q.answer }));
      const pred = h('textarea', { class: 'dl-q__pred', rows: 2, 'aria-label': `Your prediction: ${q.title}`, placeholder: 'Your prediction (not stored)' });
      const check = button('Check', { cls: 'dl-btn--small', onclick: () => { ans.hidden = !ans.hidden; check.querySelector('span').textContent = ans.hidden ? 'Check' : 'Hide'; } });
      const tryBtn = q.tryIt ? button('Try it', { cls: 'dl-btn--small', onclick: () => tryIt(q.tryIt) }) : null;
      return h('li', { class: 'dl-q' }, h('h4', { class: 'dl-q__title', text: q.title }), h('p', { text: q.prompt }), q.note ? note('info', q.note) : null, pred,
        h('div', { class: 'dl-actions' }, check, tryBtn), ans);
    }));
  }
  function tryIt(t) {
    if (t.column && t.column !== S.colId) lab.setColumn(t.column);
    if (t.edits) S.edits = { ...t.edits };
    if (t.view) S.view = t.view;
    S.stepLimit = null;
    lab.setTab(t.tab);
    lab.refreshAll();
  }
  return { render };
}
