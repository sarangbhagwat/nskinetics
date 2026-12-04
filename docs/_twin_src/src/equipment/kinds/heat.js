// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Heat transfer equipment: heat_exchanger, evaporator, jet_cooker,
// heat_exchanger_network, chiller, cooling_tower.
import * as THREE from 'three';
import * as F from '../fittings.js';
import * as G from '../primitives.js';
import { clamp, scaled } from '../design.js';

const TAU = Math.PI * 2;

/** Matrices of n tubes on a triangular pitch inside a bundle of radius R, axis +Y, length L. */
function tubeField(R, n, L, y0 = 0) {
  // triangular pitch: n ~ 0.907 (R / p)^2 * ... solved for the pitch p
  const p = R * Math.sqrt(Math.PI / (0.866 * Math.max(1, n)));
  const mats = [];
  const m = new THREE.Matrix4();
  const rows = Math.ceil(R / (p * 0.866));
  for (let j = -rows; j <= rows; j++) {
    const z = j * p * 0.866;
    const off = (j & 1) ? p / 2 : 0;
    for (let i = -rows - 1; i <= rows + 1; i++) {
      const x = i * p + off;
      if (x * x + z * z > (R - p * 0.4) ** 2) continue;
      mats.push(m.clone().makeScale(1, L, 1).setPosition(x, y0, z));
    }
  }
  return { mats, pitch: p };
}

/** Plate-and-frame exchanger standing on y0: plate pack between two frame plates, tie bars, four ports. */
function plateExchanger(b, x, y0, z, w, h, len, key = 'svcWater') {
  b.box(x - len / 2, y0, z, 0.08, h, w, key);
  b.box(x + len / 2, y0, z, 0.08, h, w, key);
  b.box(x, y0 + h * 0.1, z, len - 0.1, h * 0.8, w * 0.84, 'stainless', { shade: 0.9 });
  if (b.hi) {
    const n = Math.min(14, Math.round(len / 0.09));
    for (let k = 1; k < n; k++) b.box(x - len / 2 + (k / n) * len, y0 + h * 0.09, z, 0.015, h * 0.82, w * 0.86, 'steelDark');
  }
  for (const zz of [-w * 0.42, w * 0.42]) {
    b.rod([x - len / 2 - 0.05, y0 + h * 0.97, z + zz], [x + len / 2 + 0.05, y0 + h * 0.97, z + zz], 0.025, 'flange', { seg: 6 });
    b.rod([x - len / 2 - 0.05, y0 + h * 0.03, z + zz], [x + len / 2 + 0.05, y0 + h * 0.03, z + zz], 0.025, 'flange', { seg: 6 });
  }
  const rn = clamp(w * 0.12, 0.05, 0.14);
  const sites = [];
  for (const [yy, zz] of [[0.84, -0.24], [0.84, 0.24], [0.16, -0.24], [0.16, 0.24]]) {
    sites.push(b.nozzle([x - len / 2 - 0.04, y0 + h * yy, z + w * zz], [-1, 0, 0], rn, 0.18));
  }
  return { sites, rn };
}

// ----------------------------------------------------------- heat_exchanger
/**
 * Process heat exchanger, drawn as the type BioSTEAM selects (`extra.type`):
 *
 *  - "Floating head" (and any other shell-and-tube type): a TEMA AES unit on
 *    saddles. Front channel with a flat bolted channel cover and two radial
 *    nozzles (two tube passes), shell, and a larger shell cover at the rear
 *    that encloses the floating head. Sized from the design "Area" and
 *    "Total tube length": the number of 3/4 in tubes that give the area and
 *    the bundle diameter of that count on a 1.25 d triangular pitch,
 *    D_b = d (N / 0.249)^(1 / 2.207) (two passes; Coulson & Richardson
 *    vol. 6).
 *  - "Double pipe" (small areas): a bank of jacketed pipe sections in series.
 *
 * Ports: the process stream is on the tube side. Shell-and-tube: in 0 and
 * out 0 are the two channel nozzles (north and south side of the front
 * channel). Double pipe: in 0 at the west end of the bottom section, out 0
 * at the east end of the top one. The utility connects to the shell /
 * jacket nozzles (top and bottom).
 */
export function heat_exchanger(b, d) {
  const A = d.num('Area', 'area', 40);
  const duty = b.env.state?.duty ?? 0;
  const utilKey = duty > 0 ? 'svcSteam' : 'svcWater';
  const shellKey = duty > 0 ? 'insulation' : 'steel';
  const service = duty > 0 ? 'heating' : duty < 0 ? 'cooling' : 'none';
  if (/double/i.test(String(d.extra.type ?? ''))) return doublePipe(b, A, utilKey, shellKey, service);

  const Lt = b.fit(d.num('Total tube length', 'length', 6.096), 2.5, 9, 'The tube length');
  const dTube = 0.01905;
  const nTubes = Math.max(4, Math.round(A / (Math.PI * dTube * Lt)));
  const Db = dTube * Math.pow(nTubes / 0.249, 1 / 2.207);
  const D = b.fit(Db * 1.1 + 0.05, 0.32, 4.0, 'The shell diameter');
  const r = D / 2;
  const L = Lt;
  const ch = clamp(r * 1.5, 0.35, 0.9);                     // channel length
  const cl = clamp(r * 0.6, 0.2, 0.5);                      // straight part of the shell cover
  const R2 = r * 1.14, hd = R2 * 0.5;                       // shell cover radius and head depth
  const yc = r + clamp(r * 1.1, 0.55, 1.1);
  const x0 = -L / 2;

  // channel, shell and shell cover are one sectionable envelope
  const sh = b.shell(x0, yc, 0, { axis: 'x', gap: 2.3 });
  const prof = [[r * 0.98, -ch], [r * 0.98, 0], [r, 0], [r, L], [R2, L], [R2, L + cl]];
  const na = b.hi ? 6 : 3;
  for (let k = 1; k <= na; k++) {
    const t = (k / na) * Math.PI / 2;
    prof.push([R2 * Math.cos(t), L + cl + hd * Math.sin(t)]);
  }
  prof[prof.length - 1][0] = 0;
  sh.lathe(prof, shellKey, { rim: true });
  // flat bolted channel cover, tubesheet flange, shell-cover flange
  b.rod([x0 - ch - 0.07, yc, 0], [x0 - ch + 0.02, yc, 0], r * 1.2, 'flange');
  b.rod([x0 - ch + 0.02, yc, 0], [x0 - ch + 0.07, yc, 0], r * 1.12, 'flange', { shade: 0.9 });
  b.flange([x0, yc, 0], [1, 0, 0], r * 0.72);
  b.flange([x0 + L, yc, 0], [1, 0, 0], R2 * 0.68);
  if (b.hi) {
    // cover bolting
    const nbolt = 12;
    for (let k = 0; k < nbolt; k++) {
      const a = (k / nbolt) * TAU;
      b.rod([x0 - ch - 0.1, yc + r * 1.1 * Math.cos(a), r * 1.1 * Math.sin(a)], [x0 - ch - 0.07, yc + r * 1.1 * Math.cos(a), r * 1.1 * Math.sin(a)], Math.max(0.012, r * 0.045), 'steelDark', { seg: 6 });
    }
  }
  F.saddles(b, [x0 + L * 0.2, x0 + L * 0.8], yc, 0, r);
  // tube side = process: two passes, both nozzles radial on the front channel
  const rn = clamp(r * 0.4, 0.07, 0.3);
  const xn = x0 - ch / 2;
  const ln = Math.max(0.22, rn * 1.6);
  b.port('in', [xn, yc, -r * 0.97], [0, 0, -1], { r: rn, len: ln });
  b.port('out', [xn, yc, r * 0.97], [0, 0, 1], { r: rn, len: ln });
  // shell side: in at the rear top, out at the front bottom
  const rs = clamp(r * 0.35, 0.06, 0.28);
  const shellIn = { pos: [x0 + L * 0.88, yc + r - 0.01, 0], dir: [0, 1, 0], r: rs, len: Math.max(0.22, rs * 1.6), key: utilKey };
  const shellOut = { pos: [x0 + L * 0.12, yc - r + 0.01, 0], dir: [0, -1, 0], r: rs, len: Math.min(Math.max(0.2, rs * 1.6), yc - r - 0.12), key: utilKey };
  if (!b.port('in', shellIn.pos, shellIn.dir, shellIn)) b.nozzle(shellIn.pos, shellIn.dir, rs, shellIn.len, utilKey);
  if (!b.port('out', shellOut.pos, shellOut.dir, shellOut)) b.nozzle(shellOut.pos, shellOut.dir, rs, shellOut.len, utilKey);
  b.restPorts('in', (k) => ({ pos: [x0 + L * (0.6 - 0.15 * k), yc + r - 0.01, 0], dir: [0, 1, 0], r: rs * 0.7 }));
  b.restPorts('out', (k) => ({ pos: [x0 + L * (0.4 + 0.15 * k), yc, r - 0.01], dir: [0, 0, 1], r: rs * 0.7 }));

  const drawnTubes = Math.min(nTubes, b.hi ? 160 : 60);
  b.info = { type: 'floating head (shell and tube)', area: A, tubeLength: Lt, tubes: nTubes, drawnTubes, shellDiameter: D, tubePasses: 2, service };
  if (drawnTubes < nTubes) b.note(`${drawnTubes} of ${nTubes} tubes drawn in the cutaway.`);
  b.note(`The simulation gives the heat-transfer area (${A < 10 ? A.toFixed(1) : Math.round(A)} m²). The number of tubes, their length and the shell diameter are worked out from it with standard tube sizes.`);
  b.note('Floating-head exchanger: the tube bundle is fixed at the channel end and free to expand at the other end, inside the larger shell cover.');
  b.labelAnchor = G.V(0, yc + r + 1.0, 0);

  b.internals((c) => {
    const Rb = r * 0.86;
    const { mats, pitch } = tubeField(Rb, drawnTubes, L, 0);
    const tube = G.cylinder(1, 1, 1, c.hi ? 8 : 6, true).scale(pitch * 0.36, 1, pitch * 0.36);
    // the field is built along +Y: lay it along +X from the front tubesheet
    const lay = new THREE.Matrix4().makeRotationZ(-Math.PI / 2).setPosition(x0, yc, 0);
    c.instanced(tube, 'copper', mats.map((m) => m.clone().premultiply(lay)));
    // fixed tubesheet, pass partition in the channel
    c.rod([x0 - 0.02, yc, 0], [x0 + 0.04, yc, 0], r * 0.975, 'steelDark');
    c.box(x0 - ch / 2, yc - r * 0.96, 0, ch - 0.04, r * 1.92, 0.025, 'steelDark');
    // floating tubesheet and floating-head cover with its backing ring
    c.rod([x0 + L - 0.02, yc, 0], [x0 + L + 0.04, yc, 0], r * 0.93, 'steelDark');
    const cap = [[r * 0.93, 0.04]];
    for (let k = 1; k <= 5; k++) { const t = (k / 5) * Math.PI / 2; cap.push([r * 0.9 * Math.cos(t), 0.06 + Math.min(cl + hd * 0.5, r * 0.5) * Math.sin(t)]); }
    cap[cap.length - 1][0] = 0;
    c.lathe(x0 + L, yc, 0, cap, 'accent', { axis: 'x' });
    c.torus(x0 + L + 0.05, yc, 0, r * 0.95, Math.max(0.02, r * 0.05), 'flange', { axis: 'x', seg: c.seg(r) });
    // segmental baffles (25 % cut, alternating) that force the shell fluid across the tubes
    const nb = clamp(Math.round(L / (D * 1.2)), 3, 9);
    for (let k = 1; k <= nb; k++) {
      const g = G.plate(G.chordDisc(r * 0.97, r * 0.5), 0.02);
      g.rotateZ(k % 2 ? Math.PI / 2 : -Math.PI / 2).translate(x0 + (k / (nb + 1)) * L, yc, 0);
      c.add(g, 'steelDark');
    }
  });
}

/** Double-pipe exchanger: jacketed pipe sections stacked on a frame and connected in series. */
function doublePipe(b, A, utilKey, shellKey, service) {
  const di = 0.0889, ri = di / 2, ro = 0.085;               // 3 in inner pipe in a 6 in jacket
  const Lmax = 5.0, Lmin = 2.5;
  const need = A / (Math.PI * di);                          // total length of inner pipe for the area
  let n = Math.max(1, Math.ceil(need / Lmax));
  if (n % 2 === 0) n += 1;                                  // odd: the process stream leaves at the far end
  const nReal = n;
  n = Math.min(n, 15);
  const L = n === 1 ? clamp(need, Lmin, Lmax) : clamp(need / n, Lmin, Lmax);
  const pv = 0.42, y0 = 0.75;
  const yOf = (k) => y0 + k * pv;
  const xa = -L / 2, xb = L / 2;
  F.pad(b, L + 1.4, 1.3, 0.12);
  for (let k = 0; k < n; k++) {
    const y = yOf(k);
    // jacket (ghosted in the cutaway), end closures, inner pipe stubs
    b.rod([xa, y, 0], [xb, y, 0], ro, shellKey, { layer: 'shell', ghost: 0.22 });
    for (const x of [xa, xb]) b.flange([x, y, 0], [1, 0, 0], ro * 0.78);
    b.rod([xa - 0.28, y, 0], [xa, y, 0], ri, 'pipe');
    b.rod([xb, y, 0], [xb + 0.28, y, 0], ri, 'pipe');
    if (k < n - 1) {
      // return bend of the inner pipe, jumper of the jacket at the other end
      const xe = k % 2 === 0 ? xb + 0.28 : xa - 0.28, sx = k % 2 === 0 ? 1 : -1;
      b.pipe([[xe, y, 0], [xe + sx * 0.24, y, 0], [xe + sx * 0.24, y + pv, 0], [xe, y + pv, 0]], ri, 'pipe', { bend: pv * 0.5 });
      const xj = k % 2 === 0 ? xa + 0.3 : xb - 0.3;
      b.rod([xj, y + ro - 0.01, 0], [xj, y + pv - ro + 0.01, 0], 0.04, utilKey);
    }
  }
  // support frame: two posts behind the sections with a clip under each
  const yTop = yOf(n - 1);
  for (const x of [-L * 0.3, L * 0.3]) {
    b.box(x, 0.12, -ro - 0.1, 0.1, yTop + ro + 0.1, 0.1, 'steelDark');
    b.box(x, 0.12, -ro - 0.1, 0.3, 0.03, 0.3, 'steelDark');
    for (let k = 0; k < n; k++) b.box(x, yOf(k) - ro - 0.03, -0.04, 0.08, 0.03, ro * 2 + 0.12, 'steelDark');
  }
  // process stream through the inner pipe: in at the bottom west end, out at the top east end
  b.port('in', [xa - 0.28, y0, 0], [-1, 0, 0], { r: ri, len: 0.2 });
  b.port('out', [xb + 0.28, yTop, 0], [1, 0, 0], { r: ri, len: 0.2 });
  // utility through the jackets, counter-current: in at the top, out at the bottom
  const rs = 0.04;
  const jIn = { pos: [xb - 0.6, yTop + ro - 0.01, 0], dir: [0, 1, 0], r: rs, len: 0.22, key: utilKey };
  const jOut = { pos: [xa + 0.6, y0 - ro + 0.01, 0], dir: [0, -1, 0], r: rs, len: 0.22, key: utilKey };
  if (!b.port('in', jIn.pos, jIn.dir, jIn)) b.nozzle(jIn.pos, jIn.dir, rs, jIn.len, utilKey);
  if (!b.port('out', jOut.pos, jOut.dir, jOut)) b.nozzle(jOut.pos, jOut.dir, rs, jOut.len, utilKey);
  b.restPorts('in', (k) => ({ pos: [xb - 1.2 - 0.3 * k, yTop + ro - 0.01, 0], dir: [0, 1, 0], r: rs }));
  b.restPorts('out', (k) => ({ pos: [xa + 1.2 + 0.3 * k, y0, ro - 0.01], dir: [0, 0, 1], r: rs }));

  const drawnArea = Math.PI * di * L * n;
  b.info = { type: 'double pipe', area: A, sections: n, sectionLength: L, drawnArea, service };
  if (nReal > n) b.note(`${n} of ${nReal} pipe sections drawn.`);
  if (drawnArea > A * 1.25) {
    b.note(`This exchanger needs only ${A < 0.1 ? A.toFixed(3) : A.toFixed(2)} m² of heat-transfer area in this scenario, which is ${need < 1 ? `${Math.max(1, Math.round(need * 1000))} mm` : `${need.toFixed(1)} m`} of pipe. It is drawn as one ${L.toFixed(1)} m section so that it can be seen.`);
  } else {
    b.note(n > 1
      ? `Double-pipe exchanger: ${n} jacketed pipe sections of ${L.toFixed(1)} m in series give the simulated area of ${A.toFixed(1)} m².`
      : `Double-pipe exchanger: one jacketed pipe section of ${L.toFixed(1)} m gives the simulated area of ${A.toFixed(1)} m².`);
  }
  b.labelAnchor = G.V(0, yTop + ro + 1.0, 0);

  b.internals((c) => {
    for (let k = 0; k < n; k++) {
      const y = yOf(k);
      c.rod([xa, y, 0], [xb, y, 0], ri, 'copper');
      c.rod([xa + 0.02, y, 0], [xb - 0.02, y, 0], ro * 0.93, utilKey === 'svcSteam' ? 'vapor' : 'water', { layer: 'glass', alpha: 0.28 });
    }
  });
}

// --------------------------------------------------------------- evaporator
/**
 * Multi-effect evaporator train: one long-tube vertical body per effect
 * (calandria below, vapour head above), vapour of effect i heating effect
 * i + 1, a surface condenser on the last effect.
 *
 * Sized from the design: number of effects (extra.number_of_effects or the
 * pressure list) and, PER EFFECT, its own heat-transfer area
 * (extra.effect_areas, else Area / N): the tube count and calandria
 * diameter follow from the area, and the vapour head takes the same share
 * of the design "Volume" (H = 2.2 D). The tube length is common to the
 * train.
 * Ports: in 0 feed (first effect); out 0 concentrate (last effect),
 * out 1 condensate.
 */
export function evaporator(b, d) {
  const ex = d.extra;
  const Ndata = Math.round(ex.number_of_effects ?? (Array.isArray(ex.P_effects) ? ex.P_effects.length : 0)) || d.count(['Number of effects'], 3);
  const N = clamp(Ndata, 1, 12);
  const A = d.num('Area', 'area', 300);
  const V = d.num('Volume', 'volume', 60);
  const known = Array.isArray(ex.effect_areas) && ex.effect_areas.length === Ndata && ex.effect_areas.every((a) => a > 0);
  const areas = known ? ex.effect_areas.slice(0, N) : Array.from({ length: N }, () => A / N);
  const aSum = areas.reduce((p, q) => p + q, 0);
  const dTube = 0.038;
  // vapour heads: each effect's share of the design volume, H = 2.2 D
  const rvOf = (a) => Math.cbrt((V * a / aSum) / (4.4 * Math.PI));
  const rvMaxReal = Math.max(...areas.map(rvOf));
  const Lt = clamp(3 + rvMaxReal * 1.6, 4, 8);              // tube length, common to the train
  let resized = false;
  const effects = areas.map((a) => {
    const n = Math.max(6, Math.round(a / (Math.PI * dTube * Lt)));
    const Db = dTube * 1.25 * Math.sqrt(n / 0.78);
    const rvReal = rvOf(a);
    const rv = clamp(rvReal, 0.45, 4.0);
    if (rv !== rvReal) resized = true;
    const rc = clamp(Db * 0.56, 0.2, rv * 0.94);
    return { n, rc, rv, hv: rv * 2.2, area: a };
  });
  const rvMax = Math.max(...effects.map((e) => e.rv));
  let xAcc = 0;
  effects.forEach((e, i) => { if (i > 0) xAcc += effects[i - 1].rv + e.rv + 1.6; e.x = xAcc; });
  const xMid = xAcc / 2;
  for (const e of effects) e.x -= xMid;
  const yBase = clamp(rvMax * 0.9, 1.2, 2.0);               // bottom of the calandria (room for the liquor pump)
  const yTs = yBase + Lt;                                   // top tubesheet
  const topOf = (e) => yTs + e.rv * 0.5 + e.hv + e.rv * 0.5;
  const yVap = Math.max(...effects.map(topOf)) + 0.9;       // overhead vapour lines
  const rVap = clamp(rvMax * 0.2, 0.15, 0.5);
  const rl = clamp(rvMax * 0.08, 0.06, 0.15);
  const first = effects[0], last = effects[N - 1];

  F.pad(b, (last.x + last.rv) - (first.x - first.rv) + 5.0, rvMax * 2 + 3.2, 0.2, (first.x - first.rv + last.x + last.rv) / 2 + 0.9, 0);
  effects.forEach((e, i) => {
    const x = e.x, rv = e.rv, hv = e.hv;
    const sh = b.shell(x, yBase, 0, { gap: 2.1 });
    // cone bottom, calandria, flare to the vapour head, dished top
    sh.lathe([[0, -e.rc * 0.9], [rl * 1.5, -e.rc * 0.9], [e.rc, 0], [e.rc, Lt], [rv, Lt + rv * 0.5], [rv, Lt + rv * 0.5 + hv],
      [rv * 0.92, Lt + rv * 0.5 + hv + rv * 0.2], [rv * 0.6, Lt + rv * 0.5 + hv + rv * 0.42], [0, Lt + rv * 0.5 + hv + rv * 0.5]], 'insulation');
    sh.lathe([[e.rc, Lt - 0.12], [e.rc + 0.1, Lt - 0.12], [e.rc + 0.1, Lt - 0.02], [e.rc, Lt - 0.02]], 'flange', { rim: false });
    sh.lathe([[e.rc, 0.02], [e.rc + 0.1, 0.02], [e.rc + 0.1, 0.12], [e.rc, 0.12]], 'flange', { rim: false });
    F.legs(b, x, 0, e.rc + 0.08, 4, 0.2, yBase + 0.1, clamp(e.rc * 0.1, 0.06, 0.14));
    // heating medium into the steam chest: boiler steam on effect 1, vapour of the previous effect otherwise
    if (i === 0) {
      b.nozzle([x - e.rc, yBase + Lt * 0.8, 0], [-1, 0, 0], rVap * 0.7, 0.5, 'svcSteam');
    } else {
      const p = effects[i - 1];
      const xr = x - Math.max(e.rc + 0.9, rv + rVap + 0.25);          // riser clear of this effect's vapour head
      b.pipe([[p.x, topOf(p) - 0.05, 0], [p.x, yVap, 0], [xr, yVap, 0], [xr, yBase + Lt * 0.8, 0], [x - e.rc + 0.02, yBase + Lt * 0.8, 0]],
        rVap, 'insulation', { bend: rVap * 2.5 });
    }
    b.nozzle([x, yBase + Lt * 0.12, e.rc], [0, 0, 1], rl, 0.3, 'svcSteam');            // condensate drain of the chest
    // liquor: bottom outlet -> transfer line -> next effect (forward feed)
    const yl = 0.55;
    if (i < N - 1) {
      const en = effects[i + 1];
      b.pipe([[x, yBase - e.rc * 0.9 + 0.02, 0], [x, yl, 0], [en.x - en.rc - 0.55, yl, 0], [en.x - en.rc - 0.55, yBase + 0.4, 0], [en.x - en.rc + 0.02, yBase + 0.4, 0]],
        rl, 'pipe', { bend: rl * 3 });
    }
    F.manway(b, [x, yTs + rv * 0.5 + hv * 0.5, rv - 0.02], [0, 0, 1], clamp(rv * 0.25, 0.15, 0.3));
  });
  // feed to the first effect
  b.port('in', [first.x - first.rc, yBase + 0.4, 0], [-1, 0, 0], { r: rl * 1.2, len: 0.5 });
  // surface condenser and condensate pot after the last effect
  const xl = last.x;
  const xc = xl + last.rv + 1.6;
  const rc2 = clamp(rvMax * 0.4, 0.35, 0.9), Lc = clamp(rvMax * 3, 3, 7);
  const ycd = yBase + Lt * 0.75;
  b.pipe([[xl, topOf(last) - 0.05, 0], [xl, yVap, 0], [xc, yVap, 0], [xc, ycd + rc2 * 0.9, 0]], rVap, 'insulation', { bend: rVap * 2.5 });
  // condenser axis runs along Z here: draw it in a rotated frame
  b.at({ x: xc, y: 0, z: 0, ry: Math.PI / 2 }, () => {
    F.exchangerBody(b, -Lc / 2, ycd, 0, rc2, Lc, { key: 'steel' });
    b.nozzle([-Lc * 0.42, ycd, rc2 * 0.4], [0, 0, 1], rc2 * 0.25, 0.4, 'svcWater');
    b.nozzle([-Lc * 0.42, ycd, -rc2 * 0.4], [0, 0, -1], rc2 * 0.25, 0.4, 'svcWater');
    for (const xx of [-Lc * 0.28, Lc * 0.28]) {
      b.box(xx, 0.2, 0, 0.25, ycd - rc2 * 0.8 - 0.2, rc2 * 1.5, 'steelDark');
    }
  });
  // condensate pot under the condenser, condensate outlet
  b.cyl(xc, 0.2, 0, 0.45, 1.0, 'steel');
  b.pipe([[xc, ycd - rc2 + 0.02, 0], [xc, 1.2, 0]], rl * 1.2, 'pipe');
  // concentrate leaves under the last effect, turned to the south
  b.pipe([[xl, yBase - last.rc * 0.9 + 0.02, 0], [xl, 0.55, 0], [xl, 0.55, rvMax + 0.9]], rl * 1.2, 'pipe', { bend: rl * 3 });
  b.port('out', [xl, 0.55, rvMax + 0.9], [0, 0, 1], { r: rl * 1.2, index: 0 });
  b.port('out', [xc + 0.45, 0.6, 0], [1, 0, 0], { r: rl * 1.2, index: 1 });
  b.restPorts('in', (k) => ({ pos: [first.x, yBase + Lt * 0.5 + k * 0.4, -first.rc], dir: [0, 0, -1], r: rl }));
  b.restPorts('out', (k) => ({ pos: [xc, 0.6 + k * 0.3, -0.45], dir: [0, 0, -1], r: rl }));
  // operating platform along the vapour heads
  const yp = yTs - 0.2;
  const zp = -(rvMax + 0.15);
  const xp0 = first.x - Math.max(first.rv, 0.8), xp1 = xl + Math.max(last.rv, 0.8);
  F.platformRect(b, xp0, zp - 1.1, xp1, zp, yp, { rails: 'nwe' });
  const nPost = Math.max(2, Math.round((xp1 - xp0) / 5) + 1);
  for (let i = 0; i < nPost; i++) b.box(xp0 + 0.15 + (i / (nPost - 1)) * (xp1 - xp0 - 0.3), 0.2, zp - 0.95, 0.15, yp - 0.26, 0.15, 'steelDark');
  F.stairs(b, [xp0 - yp * 1.25, 0.2, zp - 0.55], [xp0, yp, zp - 0.55], 0.9);

  b.info = { effects: N, area: A, effectAreas: areas, volume: V, tubeLength: Lt, vapourHeadDiameters: effects.map((e) => e.rv * 2), calandriaDiameters: effects.map((e) => e.rc * 2) };
  if (N < Ndata) b.note(`${N} of ${Ndata} effects drawn.`);
  b.note(known
    ? 'Each effect is sized from its own heat-transfer area in the simulation: a larger area means more tubes and a larger vapour head.'
    : 'The simulation gives no area per effect here, so the effects are drawn equal.');
  b.note('The tube length and the shape of the vapour heads are typical proportions; the simulation reports only areas and a total volume.');
  if (resized) b.note('Some vapour heads are drawn slightly larger or smaller than their share of the simulated volume, to stay drawable.');
  b.labelAnchor = G.V(0, yVap + 1.4, 0);

  b.internals((c) => {
    let fewer = false;
    effects.forEach((e, i) => {
      const x = e.x;
      const drawn = Math.min(e.n, c.hi ? 90 : 36);
      if (drawn < e.n) fewer = true;
      const { mats, pitch: p } = tubeField(e.rc * 0.9, drawn, Lt, 0);
      const tube = G.cylinder(1, 1, 1, c.hi ? 8 : 6, true).scale(p * 0.34, 1, p * 0.34);
      const place = new THREE.Matrix4().makeTranslation(x, yBase, 0);
      c.instanced(tube, 'copper', mats.map((m) => m.clone().premultiply(place)));
      c.cyl(x, yBase, 0, e.rc * 0.985, 0.04, 'steelDark');
      c.cyl(x, yTs - 0.04, 0, e.rc * 0.985, 0.04, 'steelDark');
      // boiling liquor disengaging in the vapour head; thicker (darker) from effect to effect
      c.cyl(x, yTs, 0, e.rc * 0.97, e.rv * 0.5 + e.hv * 0.12, i < N / 2 ? 'broth' : 'slurry', { layer: 'glass', alpha: 0.5 + 0.3 * (i / Math.max(1, N - 1)), rTop: e.rv * 0.97 });
      // entrainment separator (demister) below the vapour outlet
      c.cyl(x, yTs + e.rv * 0.5 + e.hv * 0.86, 0, e.rv * 0.96, 0.12, 'galvanized');
    });
    if (fewer) b.note('Only some of the tubes of each effect are drawn in the cutaway.');
  });
}

// --------------------------------------------------------------- jet_cooker
/**
 * Jet cooker (hydroheater): steam is injected into the mash through a
 * venturi, and a serpentine hold tube keeps the slurry at cook temperature
 * for a few minutes before a back-pressure valve.
 *
 * BioSTEAM costs it from the flow rate; the hold tube here gives ~5 min at
 * that flow (v ~ 0.3 m/s in the tube).
 * Ports: in 0 slurry, in 1 steam; out 0 cooked mash.
 */
export function jet_cooker(b, d) {
  const flow = d.num('Flow rate', 'massflow', 150000);
  const rh = scaled(0.3, flow, 175000, 0.4, 0.15, 0.45);     // hold tube radius
  const passes = 6, Lp = clamp(7 * Math.sqrt(flow / 175000), 4, 9);
  const dz = rh * 3.4;
  const y0 = rh + 0.9;
  const xa = -Lp / 2, xb = Lp / 2;
  F.pad(b, Lp + 4.6, 2.4, 0.2, -0.9, 0);
  // serpentine hold tube in a vertical plane
  const pts = [];
  for (let k = 0; k < passes; k++) {
    const y = y0 + k * dz;
    if (k % 2 === 0) pts.push([xa, y, 0], [xb, y, 0]); else pts.push([xb, y, 0], [xa, y, 0]);
  }
  const yTop = y0 + (passes - 1) * dz;
  // the first pass is a sectionable shell so the cutaway can show the mash inside
  const run = b.shell(xa - 0.02, y0, 0, { axis: 'x', gap: 2.2 });
  run.lathe([[0, 0], [rh, 0], [rh, Lp * 0.86], [0, Lp * 0.86]], 'insulation');
  b.pipe([[xa + Lp * 0.84, y0, 0], ...pts.slice(1)], rh, 'insulation', { bend: dz / 2, steps: b.hi ? 8 : 4 });
  // support rack
  for (const x of [xa + 0.6, 0, xb - 0.6]) {
    for (const z of [-rh - 0.15, rh + 0.15]) b.box(x, 0.2, z, 0.12, yTop + rh + 0.2, 0.12, 'steelDark');
    for (let k = 0; k < passes; k++) b.box(x, y0 + k * dz - rh - 0.07, 0, 0.12, 0.07, rh * 2 + 0.42, 'steelDark');
  }
  // hydroheater: venturi body with the steam inlet on top
  const xj = xa - 1.6;
  const hh = b.shell(xj - 0.9, y0, 0, { axis: 'x', gap: 2.2 });
  hh.lathe([[0, 0], [rh * 0.7, 0], [rh * 0.7, 0.3], [rh * 1.5, 0.5], [rh * 1.5, 1.1], [rh * 0.8, 1.6], [rh, 2.0], [rh, 2.5], [0, 2.5]], 'stainless');
  b.box(xj - 0.1, 0.2, 0, 0.5, y0 - rh * 1.5 - 0.2, rh * 2, 'steelDark');
  b.port('in', [xj - 0.9, y0, 0], [-1, 0, 0], { r: rh * 0.7, len: 0.35, index: 0 });
  b.rod([xj - 0.1, y0, 0], [xj - 0.1, y0 + rh * 1.5 + 0.5, 0], rh * 0.6, 'insulation');
  F.valve(b, [xj - 0.1, y0 + rh * 1.5 + 0.9, 0], [0, 1, 0], rh * 0.6, { actuator: true, actuatorKey: 'red' });
  b.rod([xj - 0.1, y0 + rh * 1.5 + 0.5, 0], [xj - 0.1, y0 + rh * 1.5 + 1.9, 0], rh * 0.6, 'insulation');
  b.port('in', [xj - 0.1, y0 + rh * 1.5 + 1.9, 0], [0, 1, 0], { r: rh * 0.6, len: 0.3, index: 1, key: 'svcSteam' });
  // outlet at the top of the coil with the back-pressure valve
  const xo = (passes % 2 === 0) ? xa : xb;
  const s = xo < 0 ? -1 : 1;
  b.rod([xo, yTop, 0], [xo + s * 1.5, yTop, 0], rh * 0.8, 'insulation');
  F.valve(b, [xo + s * 0.8, yTop, 0], [s, 0, 0], rh * 0.8, { actuator: true });
  // route the outlet to the east side
  if (s < 0) {
    b.pipe([[xo - 1.5, yTop, 0], [xo - 1.5, yTop + dz * 0.8, 0], [xb + 1.0, yTop + dz * 0.8, 0]], rh * 0.8, 'insulation', { bend: rh * 2 });
    b.port('out', [xb + 1.0, yTop + dz * 0.8, 0], [1, 0, 0], { r: rh * 0.8, index: 0 });
  } else {
    b.port('out', [xo + 1.5, yTop, 0], [1, 0, 0], { r: rh * 0.8, index: 0 });
  }
  b.restPorts('in', (k) => ({ pos: [xj - 0.5, y0, rh * 1.5 + k * 0.01], dir: [0, 0, 1], r: 0.08 }));
  b.restPorts('out', (k) => ({ pos: [xb, y0 + k * dz, rh], dir: [0, 0, 1], r: 0.08 }));
  b.info = { flow, holdTubeDiameter: rh * 2, holdTubeLength: passes * Lp };
  b.note('The simulation gives only the flow through the jet cooker. The hold tube is sized here to keep the mash hot for about 5 minutes at that flow.');
  // cutaway: the venturi and steam nozzle inside the hydroheater
  b.internals((c) => {
    c.lathe(xj - 0.9, y0, 0, [[rh * 0.65, 0.3], [rh * 0.25, 1.1], [rh * 0.25, 1.4], [rh * 0.9, 2.3]], 'accent', { axis: 'x' });
    // steam jet meeting the slurry in the combining tube, cooked mash filling the hold tube
    c.lathe(xj - 0.9, y0, 0, [[0, 0.75], [rh * 0.2, 0.8], [rh * 0.22, 1.5], [0, 2.2]], 'svcSteam', { axis: 'x', layer: 'glass', alpha: 0.7 });
    c.rod([xa, y0, 0], [xa + Lp * 0.84, y0, 0], rh * 0.93, 'slurry', { layer: 'glass', alpha: 0.75 });
  });
}

// --------------------------------------------------- heat_exchanger_network
/**
 * Heat exchanger network (pinch-designed process-to-process recovery),
 * drawn as a bank of plate-and-frame exchangers on a common skid with
 * supply/return manifolds: one frame per new process exchanger
 * (extra.new_process_exchangers).
 */
export function heat_exchanger_network(b, d) {
  const nData = Math.round(d.extra.new_process_exchangers ?? 0);
  const n = clamp(nData || 4, 1, 40);
  const colsN = Math.min(n, n > 20 ? 8 : 5), rowsN = Math.ceil(n / colsN);
  const px = 2.3, pz = 4.4, len = 1.6;
  const W = colsN * px + 1.2, Dp = rowsN * pz + 0.4;
  F.pad(b, W, Dp, 0.2);
  const ym = 3.0;                                           // manifold level
  let k = 0;
  for (let j = 0; j < rowsN; j++) {
    const z = (j - (rowsN - 1) / 2) * pz - 0.9;
    for (let i = 0; i < colsN && k < n; i++, k++) {
      const x = (i - (colsN - 1) / 2) * px;
      const h = 1.6 + ((k * 7) % 5) * 0.16;
      // frames face south (+Z): hot side ports on top, cold side ports below
      b.at({ x, z, ry: Math.PI / 2 }, () => {
        const pe = plateExchanger(b, 0, 0.2, 0, 0.85, h, len, k % 2 ? 'svcSolvent' : 'svcWater');
        pe.sites.forEach((s, q) => {
          const out = q < 2 ? 0.35 : 0.75;                  // top ports rise to the first manifold, bottom ports to the second
          b.pipe([[s.x, s.y, s.z], [s.x - out, s.y, s.z], [s.x - out, ym, s.z]], pe.rn, q < 2 ? 'insulation' : 'pipe', { bend: 0.15 });
        });
      });
    }
    // hot (insulated) and cold manifolds collecting the risers of the row
    const z1 = z + len / 2 + 0.22 + 0.35, z2 = z + len / 2 + 0.22 + 0.75;
    for (const [zz, key] of [[z1, 'insulation'], [z2, 'pipe']]) {
      b.rod([-W / 2 + 0.25, ym, zz], [W / 2 - 0.25, ym, zz], 0.14, key);
      for (const xx of [-W / 2 + 0.5, W / 2 - 0.5]) b.box(xx, 0.2, zz, 0.12, ym - 0.2 - 0.14, 0.12, 'steelDark');
    }
  }
  const zf = -((rowsN - 1) / 2) * pz - 0.9 + len / 2 + 0.57;
  b.restPorts('in', (q) => ({ pos: [-W / 2 + 0.25, ym, zf + (q % 2) * 0.4], dir: [-1, 0, 0], r: 0.14 }));
  b.restPorts('out', (q) => ({ pos: [W / 2 - 0.25, ym, zf + (q % 2) * 0.4], dir: [1, 0, 0], r: 0.14 }));
  b.info = { exchangersDrawn: n, processExchangers: d.extra.new_process_exchangers ?? null, utilityExchangers: d.extra.new_utility_exchangers ?? null };
  b.note(nData > 0
    ? `One plate exchanger is drawn for each of the ${nData} process-to-process exchangers that heat integration adds${n < nData ? ` (${n} of ${nData} drawn)` : ''}.`
    : 'The simulation reports no heat-integration exchangers here; a default bank of 4 is drawn.');
  b.note('In a real plant these exchangers sit between the units they connect. They are gathered in one place here, and their sizes are illustrative.');
}

// ------------------------------------------------------------------ chiller
/**
 * Chilled water package: water-cooled centrifugal chillers (evaporator and
 * condenser shells, compressor and motor on top) with a chilled-water pump.
 * One chiller per ~10 MW of refrigeration duty (design "Duty"), which is
 * about the largest single centrifugal machine.
 */
export function chiller(b, d) {
  const dutyKW = Math.abs(d.raw('Duty')?.[0] ?? 0) / 3600 || Math.abs(b.env.state?.duty ?? 0) / 3600 || 5000;
  const nNeed = Math.max(1, Math.ceil(dutyKW / 10000));
  const n = Math.min(nNeed, 12);
  const each = dutyKW / n;
  const L = clamp(3.2 + Math.sqrt(each / 1000) * 1.1, 3.5, 7.5);
  const r = clamp(L * 0.11, 0.4, 0.85);
  const pz = r * 4 + 2.2;
  F.pad(b, L + 4.5, n * pz + 0.6, 0.25, 0.9, 0);
  for (let i = 0; i < n; i++) {
    const z = (i - (n - 1) / 2) * pz;
    const ye = 0.25 + 0.35 + r;
    // evaporator (insulated, cold) and condenser shells side by side
    F.exchangerBody(b, -L / 2, ye, z - r * 1.15, r, L, { key: 'insulation', headKey: 'svcWater' });
    F.exchangerBody(b, -L / 2, ye, z + r * 1.15, r * 0.9, L, { key: 'steel', headKey: 'steel' });
    for (const x of [-L * 0.3, L * 0.3]) b.box(x, 0.25, z, 0.3, 0.35 + r * 0.35, r * 4.3, 'steelDark');
    // centrifugal compressor with its motor on top, suction elbow from the evaporator, discharge to the condenser
    const yc = ye + r + 0.75;
    b.box(0, ye + r * 0.8, z, L * 0.5, 0.2, r * 2.2, 'steelDark');
    b.lathe(-L * 0.18, yc, z, [[0, 0], [r * 0.5, 0], [r * 1.0, 0.15], [r * 1.0, 0.6], [r * 0.6, 0.75], [0, 0.75]], 'gear', { axis: 'x' });
    b.along([-L * 0.18 + 0.75, yc, z], [1, 0, 0], () => F.motor(b, r * 0.62, L * 0.3, { feet: false }));
    b.box(-L * 0.18 + 0.75 + L * 0.15, ye + r * 0.8 + 0.2, z, L * 0.2, yc - r * 0.6 - (ye + r * 0.8 + 0.2), r * 0.9, 'motor', { shade: 0.8 });
    b.pipe([[-L * 0.3, ye + r * 0.9, z - r * 1.15], [-L * 0.3, yc, z - r * 1.15], [-L * 0.18, yc, z - r * 0.2]], r * 0.42, 'insulation', { bend: r * 0.6 });
    b.pipe([[-L * 0.18 + 0.4, yc + r * 0.9, z], [-L * 0.18 + 0.4, yc + r * 1.5, z], [-L * 0.18 + 0.4, yc + r * 1.5, z + r * 1.15], [-L * 0.18 + 0.4, ye + r * 0.8, z + r * 1.15]], r * 0.3, 'steel', { bend: r * 0.5 });
    b.box(L * 0.42, 0.25, z + r * 2.4, 0.7, 1.7, 0.4, 'galvanized');                    // control panel
    // chilled water supply/return on the evaporator head
    b.nozzle([-L / 2 + 0.25, ye + r * 0.3, z - r * 1.15 - r * 0.9], [0, 0, -1], r * 0.3, 0.3, 'svcWater');
    b.nozzle([-L / 2 + 0.25, ye - r * 0.3, z - r * 1.15 - r * 0.9], [0, 0, -1], r * 0.3, 0.3, 'svcWater');
  }
  // chilled-water circulation pump
  b.at({ x: L / 2 + 2.0, z: 0, ry: Math.PI / 2 }, () => F.pumpSet(b, 2.0, { plinth: 0.35 }));
  b.restPorts('in', (k) => ({ pos: [-L / 2 - 0.6, 0.9 + k * 0.4, 0], dir: [-1, 0, 0], r: 0.12 }));
  b.restPorts('out', (k) => ({ pos: [L / 2 + 3.0, 0.9 + k * 0.4, 0], dir: [1, 0, 0], r: 0.12 }));
  b.info = { dutyKW, chillers: n };
  b.note(`The simulation gives only the cooling duty (${(dutyKW / 1000).toFixed(1)} MW). It is drawn as ${n} chiller${n > 1 ? 's' : ''} of up to 10 MW each, a typical machine size${n < nNeed ? ` (${n} of ${nNeed} drawn)` : ''}.`);
}

// ------------------------------------------------------------ cooling_tower
/**
 * Induced-draft counterflow cooling tower: one cell per ~1300 m3/h of
 * circulating water (design "Flow rate" in kmol/h), each with a concrete
 * basin, louvred air inlets, fill, drift eliminators and a fan in a
 * velocity-recovery stack.
 * Ports: in 0 make-up water, in 1 treatment chemicals; out 0 blowdown,
 * out 1 evaporation (top of the first fan stack).
 */
export function cooling_tower(b, d) {
  const kmol = d.raw('Flow rate')?.[0];
  const Q = (typeof kmol === 'number' && kmol > 0 ? kmol : 180000) * 18.015 / 1000;        // m3/h of water
  const nNeed = Math.max(1, Math.ceil(Q / 1300));
  const n = Math.min(nNeed, 24);
  const cw = 11, cd = 11;                                   // cell plan size
  const hb = 1.0, hl = 3.0, hc = 6.0;                       // basin, louvre zone, casing above
  const W = n * cw;
  const yDeck = hb + hl + hc;
  const rf = 3.6, hs = 3.0;                                 // fan radius, stack height
  // basin
  b.box(0, 0, 0, W + 1.2, hb, cd + 1.2, 'concrete');
  b.box(0, hb - 0.25, 0, W + 0.6, 0.3, cd + 0.6, 'water', { surf: [0.15, 0] });
  // corner and cell columns through the louvre zone
  for (let i = 0; i <= n; i++) {
    const x = -W / 2 + i * cw;
    for (const z of [-cd / 2, cd / 2]) b.box(x, hb, z, 0.35, hl, 0.35, 'concrete');
  }
  // louvres: slanted blades along both long faces (air inlets)
  const nl = b.hi ? 7 : 3;
  for (const s of [-1, 1]) {
    for (let k = 0; k < nl; k++) {
      const y = hb + 0.15 + (k / nl) * (hl - 0.1);
      b.at({ y, z: s * (cd / 2 + 0.1), rx: s * 0.6 }, () => b.box(0, 0, 0, W - 0.3, 0.04, hl / nl * 1.3, 'galvanized', { shade: 0.9 }));
    }
    b.box(0, hb, s * (cd / 2 - 0.5), W - 0.4, hl, 0.05, 'dark', { layer: 'shell', ghost: 0.12 });
  }
  for (const s of [-1, 1]) b.box(s * (W / 2), hb, 0, 0.2, hl, cd, 'wall', { layer: 'shell', ghost: 0.18 });
  // casing and fan deck
  b.box(0, hb + hl, 0, W, hc, cd, 'wall', { layer: 'shell', ghost: 0.16 });
  if (b.hi) {
    for (let i = 0; i <= n; i++) b.box(-W / 2 + i * cw, hb + hl, 0, 0.12, hc, cd + 0.06, 'galvanized', { layer: 'shell', ghost: 0.2 });
  }
  b.box(0, yDeck, 0, W + 0.5, 0.2, cd + 0.5, 'galvanized');
  const yd = yDeck + 0.2;
  F.handrail(b, [[-W / 2 - 0.2, -cd / 2 - 0.2], [W / 2 + 0.2, -cd / 2 - 0.2], [W / 2 + 0.2, cd / 2 + 0.2], [-W / 2 - 0.2, cd / 2 + 0.2], [-W / 2 - 0.2, -cd / 2 - 0.2]], yd);
  // per cell: fan stack, fan, gearbox and motor, hot-water riser
  for (let i = 0; i < n; i++) {
    const x = -W / 2 + (i + 0.5) * cw;
    // velocity-recovery stack: a flared cylinder
    b.lathe(x, yd, 0, [[rf + 0.6, 0], [rf + 0.2, hs * 0.3], [rf + 0.33, hs], [rf + 0.25, hs], [rf + 0.12, hs * 0.3], [rf + 0.5, 0]], 'wall', { layer: 'shell', ghost: 0.22 });
    b.cyl(x, yd, 0, 0.5, hs * 0.3, 'gear', { seg: 10 });                                       // gear reducer under the hub
    b.rod([x, yd + hs * 0.2, 0], [x, yd + hs * 0.2, rf + 1.4], 0.09, 'steelDark');             // drive shaft
    b.along([x, yd + hs * 0.2, rf + 2.6], [0, 0, -1], () => F.motor(b, 0.38, 1.2, {}));
    b.box(x, yd, rf + 2.0, 0.9, hs * 0.2 - 0.4, 1.3, 'steelDark');
    b.rotor([x, yd + hs * 0.36, 0], { axis: 'y', speed: 2.4 }, (rb) => {
      rb.cyl(0, -0.15, 0, 0.55, 0.3, 'steelDark', { seg: 12 });
      const blades = 6;
      for (let k = 0; k < blades; k++) {
        rb.at({ ry: (k / blades) * TAU }, () => rb.at({ z: rf * 0.55, rz: 0.35 }, () => rb.box(0, -0.03, 0, 0.75, 0.06, rf * 0.86, 'galvanized')));
      }
    });
    // hot water riser and distribution header entering the casing
    b.pipe([[x - cw * 0.3, 0.4, -cd / 2 - 0.9], [x - cw * 0.3, hb + hl + hc * 0.55, -cd / 2 - 0.9], [x - cw * 0.3, hb + hl + hc * 0.55, -cd / 2 + 0.1]], 0.3, 'svcWater', { bend: 0.6 });
  }
  b.rod([-W / 2 - 0.5, 0.4, -cd / 2 - 0.9], [W / 2 - cw * 0.8 + 0.01, 0.4, -cd / 2 - 0.9], 0.34, 'svcWater');
  // stair at the west end
  F.stairs(b, [-W / 2 - 1.2, 0, cd / 2 - 0.5 - yd * 1.2], [-W / 2 - 1.2, yd, cd / 2 - 0.5], 0.9);
  b.box(-W / 2 - 0.75, yd - 0.08, cd / 2 - 0.2, 1.4, 0.08, 1.4, 'galvanized');
  // ports
  b.port('in', [-W / 2 - 0.6, hb * 0.6, cd * 0.15], [-1, 0, 0], { r: 0.15, index: 0 });
  b.port('in', [-W / 2 - 0.6, hb * 0.6, -cd * 0.05], [-1, 0, 0], { r: 0.06, index: 1 });
  b.port('out', [W / 2 + 0.6, hb * 0.45, cd * 0.15], [1, 0, 0], { r: 0.12, index: 0 });
  b.port('out', [-W / 2 + 0.5 * cw, yd + hs, 0], [0, 1, 0], { r: rf, index: 1, stub: false, medium: 'gas' });
  b.restPorts('in', (k) => ({ pos: [-W / 2 - 0.6, hb * 0.6, -cd * 0.2 - k * 0.5], dir: [-1, 0, 0], r: 0.1 }));
  b.restPorts('out', (k) => ({ pos: [W / 2 + 0.6, hb * 0.45, -cd * 0.1 - k * 0.5], dir: [1, 0, 0], r: 0.1 }));
  b.info = { circulation_m3h: Q, cells: n };
  b.note(`The simulation gives only the cooling-water flow (${Math.round(Q)} m³/h). It is drawn as ${n} tower cell${n > 1 ? 's' : ''} of about 1300 m³/h each, a typical cell size${n < nNeed ? ` (${n} of ${nNeed} drawn)` : ''}.`);
  b.labelAnchor = G.V(0, yd + hs + 1.5, 0);

  b.internals((c) => {
    for (let i = 0; i < n; i++) {
      const x = -W / 2 + (i + 0.5) * cw;
      // film fill: corrugated blocks where water and air exchange heat
      const y0 = hb + hl + 0.3;
      c.box(x, y0, 0, cw - 0.8, 1.8, cd - 0.8, 'membrane', { shade: 0.9 });
      const ns = c.hi ? 16 : 6;
      for (let k = 1; k < ns; k++) c.box(x - (cw - 0.8) / 2 + (k / ns) * (cw - 0.8), y0, 0, 0.04, 1.84, cd - 0.76, 'packing', { shade: 0.75 });
      // spray header with nozzles above the fill
      const ys = y0 + 2.7;
      c.rod([x - cw * 0.3, ys, -cd / 2 + 0.1], [x - cw * 0.3, ys, cd / 2 - 0.6], 0.2, 'svcWater');
      for (let k = 0; k < 4; k++) {
        const z = -cd / 2 + 1.5 + k * (cd - 3) / 3;
        c.rod([x - cw / 2 + 0.6, ys, z], [x + cw / 2 - 0.6, ys, z], 0.08, 'svcWater');
        for (let q = 0; q < 5; q++) {
          const xx = x - cw / 2 + 1.2 + q * (cw - 2.4) / 4;
          c.cyl(xx, ys - 0.75, z, 0.55, 0.65, 'water', { layer: 'glass', alpha: 0.28, rTop: 0.06, seg: 8, open: true });
        }
      }
      // drift eliminators
      c.box(x, ys + 0.8, 0, cw - 0.8, 0.35, cd - 0.8, 'galvanized', { shade: 0.85 });
    }
  });
}
