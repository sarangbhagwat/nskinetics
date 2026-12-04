// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Distillation lab, Decanter tab: the heteroazeotropic two-column scheme of
// the isobutanol train. The stripper's overhead condenses, is cooled and
// splits in the decanter along a tie line of the binodal; the lever rule,
// computed from the real stream compositions, is checked against the
// simulated layer flows; a temperature slider moves along the exported
// binodal. A schematic of the loop carries live stream numbers and selects
// units and streams in 3D.

import { txyChart, legendList, s as svgEl } from './dl_svg.js';
import { h, button, note, comp, wt, sig, degC, kgh, kmolh, sliderRow, term } from './dl_ui.js';
import { decanterAnalysis, isobutanolScenarios } from './dl_plant.js';

export function createDecanterView(host, lab) {
  const { ctx, S } = lab;
  const bus = ctx.bus;
  const top = h('div');
  const schemHost = h('div', { class: 'dl-schem' });
  const schemNote = h('p', { class: 'dl-small' });
  const txyHost = h('div', { class: 'dl-chartbox' });
  const tSlider = h('div');
  const leverHost = h('div');
  const whatIfHost = h('div', { 'aria-live': 'polite' });
  const body = h('div', { class: 'dl-decgrid' },
    h('section', { class: 'dl-card', 'aria-labelledby': 'dl-dc1' }, h('h3', { id: 'dl-dc1', class: 'dl-h3', text: 'The decanter loop' }), schemHost, schemNote),
    h('section', { class: 'dl-card', 'aria-labelledby': 'dl-dc2' }, h('h3', { id: 'dl-dc2', class: 'dl-h3', text: 'Tie line and lever rule' }), txyHost,
      legendList([{ label: 'binodal: the two liquid layers', cls: 'dl-lg-binodal' }, { label: 'tie line at the decanter temperature', cls: 'dl-lg-tie', marker: 'circle', markerCls: 'dl-txy__pt' },
        { label: 'decanter feed z', cls: 'dl-lg-none', marker: 'square', markerCls: 'dl-mt__spec' }, { label: 'bubble and dew curves', cls: 'dl-lg-bubble' }]),
      leverHost),
    h('section', { class: 'dl-card', 'aria-labelledby': 'dl-dc3' }, h('h3', { id: 'dl-dc3', class: 'dl-h3', text: 'What if the decanter ran warmer or colder?' }), tSlider, whatIfHost));
  host.append(top, body);
  const txy = txyChart(txyHost);
  let lastSid = null;

  function render() {
    const raw = lab.raw, sid = S.sid;
    const dec = decanterAnalysis(raw, sid);
    top.replaceChildren();
    if (!dec) {
      body.hidden = true;
      const ibo = isobutanolScenarios(raw);
      const pick = ibo.find((x) => /flagship/i.test(raw.scenarios[x]?.label ?? '')) ?? ibo[0];
      top.appendChild(note('info', h('p', {}, h('strong', { text: `Scenario “${raw.scenarios[sid]?.label ?? sid}” makes no isobutanol, ` }),
        'so the decanter loop (stripper, decanter, drying column) carries no flow and has no design here.'),
      pick ? h('p', {}, `${ibo.length} scenario${ibo.length > 1 ? 's' : ''} of the data make isobutanol: ${ibo.map((x) => raw.scenarios[x]?.label ?? x).join('; ')}. `,
        button(`Switch the plant to “${raw.scenarios[pick]?.label ?? pick}”`, { cls: 'dl-btn--primary dl-btn--small', onclick: () => lab.switchScenario(pick, 'to show the isobutanol decanter loop') }),
        h('span', { class: 'dl-small dl-muted', text: ' This changes the scenario of the whole twin; the lab tells you and offers the way back.' })) : null));
      return;
    }
    body.hidden = false;
    if (lastSid !== sid) { S.decT = null; lastSid = sid; }
    drawSchematic(dec);
    drawTxy(dec);
    drawLever(dec);
    buildSlider(dec);
    drawWhatIf();
  }

  // --------------------------------------------------------------- schematic
  function drawSchematic(dec) {
    const raw = lab.raw, sc = raw.scenarios[S.sid];
    const dryer = dec.organic.dest;
    const strippers = dec.sources.filter((s) => s.unit.id !== dryer?.id);
    const stripper = strippers[0] ?? null;
    const dryerBack = dec.sources.find((s) => s.unit.id === dryer?.id) ?? null;
    const mixer = dec.feedPath.find((u) => u.kind === 'mixer') ?? null;
    const cooler = dec.feedPath.find((u) => u.kind === 'heat_exchanger') ?? null;
    const W = 380, H = 300;
    const svg = svgEl('svg', { class: 'dl-svg dl-schem__svg', viewBox: `0 0 ${W} ${H}`, role: 'group', 'aria-label': 'Schematic of the decanter loop; units and streams are buttons that select them in 3D' });
    svg.appendChild(svgEl('defs', {}, svgEl('marker', { id: 'dl-arrow', viewBox: '0 0 10 10', refX: 9, refY: 5, markerWidth: 7, markerHeight: 7, orient: 'auto-start-reverse' }, svgEl('path', { d: 'M0,0L10,5L0,10Z', class: 'dl-schem__head' }))));
    const unitBox = (u, x, y, w, hgt, sub, shape = 'rect') => {
      if (!u) return;
      const g = svgEl('g', { class: 'dl-schem__unit', tabindex: '0', role: 'button', 'aria-label': `${u.label} ${u.name}: select in 3D` });
      if (shape === 'column') g.appendChild(svgEl('rect', { x, y, width: w, height: hgt, rx: w / 2 }));
      else g.appendChild(svgEl('rect', { x, y, width: w, height: hgt, rx: 4 }));
      g.appendChild(svgEl('text', { x: x + w / 2, y: y + hgt / 2 - (sub ? 2 : -4), 'text-anchor': 'middle', class: 'dl-schem__label', text: u.label }));
      if (sub) g.appendChild(svgEl('text', { x: x + w / 2, y: y + hgt / 2 + 11, 'text-anchor': 'middle', class: 'dl-schem__sub', text: sub }));
      const act = () => { lab.select3D(u.id, { cutaway: u.kind === 'distillation_column' }); };
      g.addEventListener('click', act);
      g.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); act(); } });
      svg.appendChild(g);
    };
    const stream = (id, d, lx, ly, anchor = 'start', lines = null) => {
      if (!id) return;
      const st = sc.streams[id];
      const g = svgEl('g', { class: 'dl-schem__stream', tabindex: '0', role: 'button', 'aria-label': `stream ${id}: select in 3D` });
      g.appendChild(svgEl('path', { d, class: 'dl-schem__pipe', 'marker-end': 'url(#dl-arrow)' }));
      g.appendChild(svgEl('path', { d, class: 'dl-schem__hit' }));
      const txt = lines ?? [`${sig((st?.F_mass ?? 0) / 1000, 3)} t/h`, `${wt(st && st.F_mass ? (st.comp?.Isobutanol ?? 0) / st.F_mass : null)} IBO`];
      txt.forEach((t, i) => g.appendChild(svgEl('text', { x: lx, y: ly + i * 11, 'text-anchor': anchor, class: 'dl-schem__num', text: t })));
      const act = () => lab.select3D(id, { type: 'stream' });
      g.addEventListener('click', act);
      g.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); act(); } });
      svg.appendChild(g);
    };
    // geometry
    const colW = 34, colH = 92;
    const sx = 20, sy = 96;                         // stripper
    const mx = 120, my = 30;                        // mixer + cooler
    const dx = 236, dy = 120;                       // decanter
    const ryx = 318, ryy = 30;                      // dryer
    // feed to stripper
    stream(stripper?.unit?.ins?.[0], `M${sx + colW / 2},${sy + colH + 34}L${sx + colW / 2},${sy + colH + 2}`, sx + colW / 2 + 6, sy + colH + 24, 'start',
      [`feed ${sig((sc.streams[stripper?.unit?.ins?.[0]]?.F_mass ?? 0) / 1000, 3)} t/h`]);
    unitBox(stripper?.unit, sx, sy, colW, colH, null, 'column');
    // stripper overhead to mixer
    stream(stripper?.stream, `M${sx + colW / 2},${sy - 2}L${sx + colW / 2},${my + 14}L${mx - 2},${my + 14}`, sx + 2, my - 4, 'start', null);
    unitBox(mixer ? mixer : cooler, mx, my, 52, 28, mixer && cooler ? `+ ${cooler.label}` : null);
    // mixer/cooler to decanter
    stream(dec.feed.id, `M${mx + 26},${my + 30}L${mx + 26},${dy + 16}L${dx - 2},${dy + 16}`, mx + 30, dy - 8, 'start', null);
    unitBox(dec.unit, dx, dy, 60, 34, degC(dec.T, 0));
    // organic to dryer
    stream(dec.organic.id, `M${dx + 50},${dy - 2}L${dx + 50},${ryy + colH / 2}L${ryx - 2},${ryy + colH / 2}`, dx + 46, dy - 36, 'end',
      ['organic', `${sig(dec.organic.st.F_mass / 1000, 3)} t/h`, `${wt(dec.organic.bin.w)}`]);
    unitBox(dryer, ryx, ryy, colW, colH, null, 'column');
    // dryer overhead back to the mixer
    if (dryerBack) stream(dryerBack.stream, `M${ryx + colW / 2},${ryy - 2}L${ryx + colW / 2},${14}L${mx + 26},${14}L${mx + 26},${my - 2}`, (ryx + mx) / 2 + 20, 7, 'middle',
      [`overhead ${sig((sc.streams[dryerBack.stream]?.F_mass ?? 0) / 1000, 3)} t/h, ${wt((sc.streams[dryerBack.stream]?.comp?.Isobutanol ?? 0) / (sc.streams[dryerBack.stream]?.F_mass || 1))}`]);
    // product
    if (dec.product) stream(dec.product.id, `M${ryx + colW / 2},${ryy + colH + 2}L${ryx + colW / 2},${ryy + colH + 60}`, ryx + colW / 2 - 4, ryy + colH + 74, 'end',
      ['product', `${sig(dec.product.st.F_mass / 1000, 3)} t/h`, `${wt(dec.product.purity_w)}`]);
    // aqueous to recycle
    stream(dec.aqueous.id, `M${dx + 10},${dy + 36}L${dx + 10},${H - 30}L${sx + colW + 60},${H - 30}`, dx + 4, H - 48, 'end',
      [`aqueous → ${dec.aqueous.dest?.label ?? 'recycle'}`, `${sig(dec.aqueous.st.F_mass / 1000, 3)} t/h, ${wt(dec.aqueous.bin.w)}`]);
    // stripper bottoms
    const sb = stripper?.unit?.outs?.find((o) => o && o !== stripper.stream);
    if (sb) stream(sb, `M${sx + colW},${sy + colH - 8}L${sx + colW + 40},${sy + colH - 8}`, sx + colW + 4, sy + colH + 4, 'start', [`bottoms ${wt((sc.streams[sb]?.comp?.Isobutanol ?? 0) / (sc.streams[sb]?.F_mass || 1))}`]);
    schemHost.replaceChildren(svg);
    const highlight = () => bus.emit('scene:highlight', { units: [stripper?.unit?.id, mixer?.id, cooler?.id, dec.unit.id, dryer?.id].filter(Boolean), streams: [stripper?.stream, dec.feed.id, dec.organic.id, dec.aqueous.id, dryerBack?.stream, dec.product?.id].filter(Boolean) });
    schemNote.replaceChildren(
      `${stripper?.unit?.label ?? 'The stripper'} boils the isobutanol out of the rectifier bottoms; its overhead (held below the heteroazeotrope) and the overhead of ${dryer?.label ?? 'the drying column'} are mixed, cooled${cooler ? ` in ${cooler.label}` : ''} to ${degC(dec.T, 0)} and split in ${dec.unit.label}. The organic layer goes to ${dryer?.label ?? 'the drying column'}, where water is the light key: dry isobutanol leaves as its bottoms and the near-azeotropic overhead returns to the decanter. The aqueous layer, saturated with isobutanol, returns to ${dec.aqueous.dest ? `${dec.aqueous.dest.label} (${dec.aqueous.dest.name})` : 'the process'} so its isobutanol is not lost. Click a unit or stream to find it in 3D. `,
      button('Highlight the loop in 3D', { cls: 'dl-btn--link', onclick: highlight }));
  }

  // --------------------------------------------------------------- T-x-y with the tie line
  function drawTxy(dec) {
    const t = lab.raw.thermo.isobutanol_water, lle = t.lle, bin = dec.binodal;
    const T = S.decT ?? dec.T;
    const tie = bin.at(T);
    // drop the binodal's LLE-solver outliers (57.5 and 85.0 °C in the exported data, see makeBinodal
    // in dl_eq.js); the data file is untouched, the points are only drawn as hollow rings
    const keep = bin.T.map((_, i) => i).filter((i) => !bin.outliers.some((o) => o.index === i));
    const dewL = t.y.map((y, i) => [y, t.T[i]]).filter((p, i) => t.x[i] <= lle.x_aqueous);
    const dewR = t.y.map((y, i) => [y, t.T[i]]).filter((p, i) => t.x[i] >= lle.x_organic);
    txy.update({
      species: ['isobutanol', 'water'], P: t.P,
      bubble: t.x.map((x, i) => [x, t.T[i]]), dew: [...dewL, [lle.y_azeotrope, lle.T], ...dewR].sort((a, b) => a[0] - b[0]),
      flat: { xa: lle.x_aqueous, xo: lle.x_organic, T: lle.T, y: lle.y_azeotrope },
      binodal: { aq: keep.map((i) => [bin.x_aqueous[i], bin.T[i]]), org: keep.map((i) => [bin.x_organic[i], bin.T[i]]), outliers: bin.outliers.flatMap((o) => [[o.x_aqueous, o.T], [o.x_organic, o.T]]) },
      tie: { T, xa: tie.x_aqueous, xo: tie.x_organic, z: dec.feed.bin.x, label: `${S.decT != null ? 'what-if' : dec.unit.label} ${degC(T, 1)}` },
      Trange: [Math.min(...bin.T), Math.max(...t.T)],
      title: `Isobutanol-water T-x-y with the binodal and the tie line of ${dec.unit.label} at ${degC(T, 1)}`,
    });
  }

  function drawLever(dec) {
    const z = dec.feed.bin.x, xa = dec.tie.x_aqueous, xo = dec.tie.x_organic;
    const f = dec.lever.fracOrgLever;
    const Lsim = dec.lever;
    leverHost.replaceChildren(
      h('p', { class: 'dl-small' }, 'The ', term(bus, 'lever-rule', 'lever rule'), ` splits the decanter feed (z = ${comp(z)} mole fraction isobutanol, isobutanol + water basis) between the two ends of the tie line at ${degC(dec.T, 0)}:`),
      h('p', { class: 'dl-eqn' }, `organic share = (z − x_aq) / (x_org − x_aq) = (${comp(z)} − ${comp(xa)}) / (${comp(xo)} − ${comp(xa)}) = ${comp(f)}`),
      h('table', { class: 'dl-table' },
        h('thead', {}, h('tr', {}, ...['', 'Lever rule', 'Simulated (BioSTEAM LLE)'].map((x) => h('th', { scope: 'col', text: x })))),
        h('tbody', {},
          trow('Organic layer x', comp(xo), comp(dec.organic.bin.x)),
          trow('Aqueous layer x', comp(xa), comp(dec.aqueous.bin.x)),
          trow('Organic share of moles', comp(f), comp(Lsim.fracOrgSim)),
          trow('Organic layer', kmolh(Lsim.orgFlowLever), kmolh(Lsim.orgFlowSim)),
          trow('Aqueous layer', kmolh(Lsim.aqFlowLever), kmolh(Lsim.aqFlowSim)),
          trow('Organic layer, mass', '', `${kgh(dec.organic.st.F_mass)} · ${wt(dec.organic.bin.w)}`),
          trow('Aqueous layer, mass', '', `${kgh(dec.aqueous.st.F_mass)} · ${wt(dec.aqueous.bin.w)}`))),
      h('p', { class: 'dl-small dl-muted', text: `The lever rule with the exported binodal at ${degC(dec.T, 1)} reproduces the simulated split to ${sig(Math.abs(f - Lsim.fracOrgSim) / Lsim.fracOrgSim * 100, 1)} %. Ethanol (${sig(dec.feed.st.comp?.Ethanol ?? 0, 2)} kg/h in the feed) is a trace; the binary split is the split.` }));
  }
  function trow(a, b, c) { return h('tr', {}, h('th', { scope: 'row', text: a }), h('td', { text: b }), h('td', { text: c })); }

  function buildSlider(dec) {
    const bin = dec.binodal;
    const row = sliderRow({ label: 'Decanter temperature', unit: '°C', min: bin.Tmin - 273.15, max: bin.Tmax - 273.15 - 0.05, step: 0.1, value: (S.decT ?? dec.T) - 273.15, plant: dec.T - 273.15,
      fmt: (v) => v.toFixed(1), help: `along the exported binodal, ${degC(bin.Tmin, 0)} to the heteroazeotrope ${degC(bin.Tmax, 1)}`,
      onInput: (v) => { S.decT = v + 273.15; drawTxy(decanterAnalysis(lab.raw, S.sid)); drawWhatIf(); } });
    tSlider.replaceChildren(row, button('Back to the plant’s temperature', { cls: 'dl-btn--small', onclick: () => { S.decT = null; render(); } }));
  }

  function drawWhatIf() {
    const base = decanterAnalysis(lab.raw, S.sid);
    const T = S.decT ?? base.T;
    const w = decanterAnalysis(lab.raw, S.sid, { T }).whatIf;
    const b = base.whatIf;
    if (w.singlePhase || w.organic == null) { whatIfHost.replaceChildren(note('warn', `At ${degC(T, 1)} the feed (z = ${comp(base.feed.bin.x)}) lies outside the two-liquid region: no split.`)); return; }
    const kgIBO = (L) => L.nA * base.MW.Isobutanol;
    whatIfHost.replaceChildren(
      h('table', { class: 'dl-table' },
        h('thead', {}, h('tr', {}, ...['Same feed', `Plant ${degC(base.T, 0)}`, `At ${degC(T, 1)}`].map((x) => h('th', { scope: 'col', text: x })))),
        h('tbody', {},
          trow('Isobutanol in the aqueous layer', `${comp(b.x_aqueous)} (${wt(b.aqueous.w)})`, `${comp(w.x_aqueous)} (${wt(w.aqueous.w)})`),
          trow('Isobutanol in the organic layer', `${comp(b.x_organic)} (${wt(b.organic.w)})`, `${comp(w.x_organic)} (${wt(w.organic.w)})`),
          trow('Organic layer', kgh(b.organic.kg), kgh(w.organic.kg)),
          trow('Isobutanol recycled with the aqueous layer', kgh(kgIBO(b.aqueous)), kgh(kgIBO(w.aqueous))),
          trow('Water sent to the drying column', kgh(b.organic.nW * base.MW.Water), kgh(w.organic.nW * base.MW.Water)))),
      h('p', { class: 'dl-small' }, `Mutual solubility changes with temperature: in this model the organic layer holds less isobutanol as it warms (${comp(base.binodal.at(base.binodal.Tmin).x_organic)} at ${degC(base.binodal.Tmin, 0)}, ${comp(base.binodal.at(base.binodal.Tmax).x_organic)} at the heteroazeotrope), while the aqueous layer stays near ${comp(base.tie.x_aqueous)}. A wetter organic layer means more water for the drying column to boil overhead and recycle. The flows here re-split the same feed; the recycle would shift in a re-simulation.`));
  }

  return { render };
}
