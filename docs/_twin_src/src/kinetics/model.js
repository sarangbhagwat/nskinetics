// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// The ODE system of the shipped S. cerevisiae ethanol/isobutanol model, ported
// line by line from the Antimony source
//   nskinetics/models/s_cerevisiae_ferm_fb_inhib_mod_ibo/
//       s_cerevisiae_ferm_fb_inhib_mod_ibo_antimony.txt   (model bhagwat2026)
// as RoadRunner evaluates it.
//
// How the Antimony maps onto this file
// ------------------------------------
// * Species live in the compartment `env` (the working volume, relative to the
//   initial charge: env = 1 at t = 0). RoadRunner integrates their AMOUNTS and
//   every rate law carries a factor `env` (g/h); a species id inside a rate
//   law is its CONCENTRATION (amount/env, g per litre of water). Because `env`
//   only changes at events (it has no rate rule), amount' = rate is identical
//   to concentration' = rate/env between events, and rate/env no longer
//   contains `env` at all. This file therefore integrates concentrations and
//   evaluates VOLUMETRIC rates (g/L/h): RoadRunner's `r1` is `R[R_ID.r1]*env`.
//   The events (glucose spikes, which change `env`) are handled in batch.js.
// * `$a`, `$AcDH` are boundary species fixed by assignment rules
//   (a := x*X_a, AcDH := x*X_AcDH); `$CO2`, `$Red` are boundary species with
//   no rule, so reactions do not change them (they stay 0). Reactions r9, r10
//   and r11 have only boundary species as reactants/products: they change no
//   species, their rates enter the rate rules of X_a and X_AcDH only.
// * `X_a` and `X_AcDH` are parameters with rate rules (intensive fractions):
//   they are states here, and a spike does not dilute them.
// * `2.71828^(z)` is kept as written (NOT Math.exp(z)): the base is the
//   6-digit literal, so the power is exp(z*ln(2.71828)). Products of such
//   powers are evaluated as one power of the summed exponent, which is the
//   same number to rounding.
// * The dilution reactions (s_glu_in, *_out) are ported too; D = 0 in the
//   fed-batch use, so they vanish. As in the Antimony, there is no outflow
//   reaction for the Ehrlich species, and `a_out`/`AcDH_out` act on boundary
//   species, i.e. do nothing.
// * Assignment rules that are only outputs (qO2, qCO2, yields, ...) are
//   evaluated by `rates()` / in batch.js, not integrated.
//
// Two extra states are integrated for teaching diagnostics; they do not feed
// back into the model: the cumulative CO2 evolved (g) and O2 taken up (mmol),
// both per litre of INITIAL charge (extensive, i.e. volumetric rate x env).

/** Floating species, in RoadRunner's order (`r.getFloatingSpeciesIds()`). */
export const SPECIES_IDS = Object.freeze([
  's_glu', 's_pyr', 's_acetate', 's_acetald', 's_EtOH', 'x',
  's_AL', 's_DHI', 's_KIV', 's_isobutald', 's_IBO',
]);

/** State vector layout. The first N_DYN states are the model; the rest are quadratures. */
export const STATE_IDS = Object.freeze([...SPECIES_IDS, 'X_a', 'X_AcDH', 'cum_CO2', 'cum_O2']);
export const N_SPECIES = 11;
export const N_DYN = 13;
export const N_STATE = 15;
export const S = Object.freeze({
  GLU: 0, PYR: 1, ACE: 2, ALD: 3, ETOH: 4, X: 5, AL: 6, DHI: 7, KIV: 8, IBA: 9, IBO: 10,
  XA: 11, XACDH: 12, CO2: 13, O2: 14,
});

/** Layout of the algebraic output vector filled by `model.rates(y)`. */
export const RATE_IDS = Object.freeze([
  'r1', 'r2', 'r3', 'r4', 'r5', 'r6', 'r7', 'r8', 'r9', 'r10', 'r11',
  'r13', 'r14', 'r15', 'r16', 'r17',
  'f_O2', 'v2_0', 'v5_0', 'v7_0', 'v8_0',
  'OUR_gated', 'OUR_committed', 'OUR_demand', 'OTR_max',
  'qO2', 'qCO2', 'qO2_TCA_growth_only', 'mu', 'a', 'AcDH', 'CO2_rate', 'O2_rate',
]);
export const R_ID = Object.freeze(Object.fromEntries(RATE_IDS.map((id, i) => [id, i])));
export const N_RATES = RATE_IDS.length;

/**
 * Every constant of the Antimony model with its shipped value (the
 * "Variable initializations" block), plus the boundary species S_f.
 * State (X_a, X_AcDH) and event bookkeeping are not constants; see batch.js.
 */
export const DEFAULT_PARAMETERS = Object.freeze({
  // glycolysis r1
  k_1h: 0.584, K_1h: 0.0116, k_1l: 1.43, K_1l: 0.94, k_1e: 47.1, K_1e: 0.12, K_1i: 14.2,
  k_1ie: 0.02, k_1ia: 0.06, k_1ii: 0.075,
  // pyruvate -> TCA r2
  k_2: 0.501, K_2: 2e-05, K_2i: 0.101,
  // pyruvate decarboxylase r3
  k_3: 5.81, K_3: 5e-07,
  // acetaldehyde -> acetate r4
  k_4: 4.8, K_4: 0.000264, k_4ie: 0.04, k_4ia: 0.12, k_4ii: 0.15,
  // acetate -> TCA r5 (K_5e, K_5i shared with r8)
  k_5: 0.0104, K_5: 0.0102, k_5e: 0.775, K_5e: 0.1, K_5i: 440,
  // alcohol dehydrogenase r6
  k_6: 2.82, K_6: 0.034, k_6r: 0.0125, K_6e: 0.057, k_6ia: 0.06, k_6ii: 0.075,
  // growth on glucose r7, on acetate r8
  k_7: 1.203, K_7: 0.0101, k_7ie: 0.04, k_7ia: 0.12, k_7ii: 0.15,
  k_8: 0.589,
  // AcDH synthesis r9, active-biomass decay r10, AcDH degradation r11
  k_9: 0.008, K_9: 1e-06, k_9e: 0.0751, K_9e: 13, K_9i: 25, k_9c: 0.00399,
  k_10: 0.06, k_10ie: 0.04, k_10ia: 0.12, k_10ii: 0.15, P_10e: 100, P_10a: 5, P_10i: 25,
  k_11: 0.02,
  // Ehrlich branch r13-r17
  k_13: 0.0, K_13: 0.1, k_14: 0.0, K_14: 0.017, k_15: 0.0, K_15: 0.08,
  k_16: 0.02115, K_16: 0.27, k_17: 0.1077, K_17: 0.0086, k_17r: 0.00025, K_17e: 0.02,
  k_17ia: 0.06, k_17ie: 0.02,
  // declared but inert since the r16/r17 split (kept so that parameter sets carrying them resolve)
  k_16r: 0.0, K_16i: 0.0, k_16ia: 0.0, k_16ie: 0.0,
  // operation: oxygen transfer, anaerobic growth share, dilution (continuous mode)
  kLa: 200, C_O2_sat: 0.2, anaerobic_growth_mult: 0.75,
  D: 0, S_f: 15,
});

/** Shipped initial values of the rate-rule variables (the reset state of a V406 run). */
/**
 * Saturation constants that sit alone in a denominator. With K = 0 the term
 * becomes zero-order (it keeps consuming a pool that has run out) and is 0/0
 * on an empty pool, so RoadRunner fails on such a model; `simulateBatch`
 * refuses it with a message instead.
 */
export const SATURATION_CONSTANTS = Object.freeze([
  'K_1h', 'K_1l', 'K_1e', 'K_2', 'K_3', 'K_4', 'K_5', 'K_5e', 'K_6', 'K_7', 'K_9', 'K_9e',
  'K_13', 'K_14', 'K_15', 'K_16', 'K_17',
]);

export const DEFAULT_INITIAL_FRACTIONS = Object.freeze({ X_a: 0.1, X_AcDH: 0.0075 });

/**
 * Carbon mass fractions (g C / g) used by the carbon-balance diagnostic. The
 * model's stoichiometry is written in grams and conserves carbon to about
 * 0.1 % per reaction with these values; biomass has no formula in the model,
 * 0.50 is the value its growth stoichiometry implies (r7: 0.499, r8: 0.503).
 */
export const CARBON_FRACTION = Object.freeze({
  s_glu: 72.066 / 180.156, s_pyr: 36.033 / 88.062, s_acetate: 24.022 / 60.052,
  s_acetald: 24.022 / 44.053, s_EtOH: 24.022 / 46.069, x: 0.50,
  s_AL: 60.055 / 132.115, s_DHI: 60.055 / 134.131, s_KIV: 60.055 / 116.116,
  s_isobutald: 48.044 / 72.107, s_IBO: 48.044 / 74.123, CO2: 12.011 / 44.009,
});

const LN_BASE = Math.log(2.71828);   // the Antimony writes 2.71828^(...)

/**
 * Complete parameter object: shipped defaults overridden by the finite
 * numbers of `overrides` whose key is a model constant. Other keys are
 * returned in `ignored` (assignment-rule outputs, bookkeeping, typos).
 */
export function resolveParameters(overrides = {}) {
  const p = { ...DEFAULT_PARAMETERS };
  const ignored = [];
  for (const key of Object.keys(overrides ?? {})) {
    const v = overrides[key];
    if (Object.prototype.hasOwnProperty.call(DEFAULT_PARAMETERS, key)) {
      if (typeof v === 'number' && Number.isFinite(v)) p[key] = v;
      else if (v !== null && v !== undefined) ignored.push(key);
    } else ignored.push(key);
  }
  return { p, ignored };
}

/**
 * Build the model for one parameter set.
 *
 * @param {object} parameters complete parameter object (see resolveParameters)
 * @returns {{
 *   p: object,
 *   R: Float64Array,                       // last output of rates(), layout R_ID
 *   rates: (y: Float64Array) => Float64Array,
 *   rhs: (y: Float64Array, dydt: Float64Array) => void,
 *   setAerobic: (v: number) => void,
 *   setVolume: (env: number, env0?: number) => void,   // env0: volume at t = 0
 * }}
 */
export function createModel(parameters) {
  const p = parameters;
  const {
    k_1h, K_1h, k_1l, K_1l, k_1e, K_1e, K_1i, k_1ie, k_1ia, k_1ii,
    k_2, K_2, K_2i, k_3, K_3, k_4, K_4, k_4ie, k_4ia, k_4ii,
    k_5, K_5, k_5e, K_5e, K_5i, k_6, K_6, k_6r, K_6e, k_6ia, k_6ii,
    k_7, K_7, k_7ie, k_7ia, k_7ii, k_8,
    k_9, K_9, k_9e, K_9e, K_9i, k_9c,
    k_10, k_10ie, k_10ia, k_10ii, P_10e, P_10a, P_10i, k_11,
    k_13, K_13, k_14, K_14, k_15, K_15, k_16, K_16, k_17, K_17, k_17r, K_17e,
    k_17ia, k_17ie,
    kLa, C_O2_sat, anaerobic_growth_mult, D, S_f,
  } = p;
  const agm = anaerobic_growth_mult;
  const OTR_max = kLa * C_O2_sat;                       // OTR_max := kLa*C_O2_sat
  const R = new Float64Array(N_RATES);
  let isAerobic = 1;   // model variable `is_aerobic` (set to 0 by the stage-1 events)
  let env = 1;         // compartment `env` (used by the two quadratures and by S_f)
  // $S_f is a boundary SPECIES of env: RoadRunner keeps its amount when an
  // event changes env, so its concentration falls as the volume grows
  // (verified on the `continuous_dilution` reference case).
  let sf = S_f;

  /**
   * Reaction rates and assignment rules at state `y`. Volumetric: g/L/h
   * (RoadRunner's extensive value divided by env).
   */
  function rates(y) {
    const g = y[0], pyr = y[1], ac = y[2], ald = y[3], e = y[4], x = y[5];
    const AL = y[6], DHI = y[7], KIV = y[8], iba = y[9], ibo = y[10];
    const Xa = y[11], Xd = y[12];
    const a = x * Xa;          // a := x*X_a
    const AcDH = x * Xd;       // AcDH := x*X_AcDH

    // r1: s_glu => 0.978 s_pyr + 0.178 $Red
    const r1 = (k_1l * g / (g + K_1l) + k_1h * g / (g + K_1h)
                + k_1e * ald * g / (g * (K_1i * ald + 1) + K_1e))
      * Math.exp(-LN_BASE * (k_1ie * e + k_1ia * ac + k_1ii * ibo)) * a;

    // Unscaled O2-dependent rate laws v2_0, v5_0, v7_0, v8_0
    const v2_0 = (k_2 * pyr / ((pyr + K_2) * (K_2i * g + 1))) * a;
    const acInh = (ac + K_5e) * (1 + K_5i * g);
    const v5_0 = (k_5 * ac / (ac + K_5) + k_5e * ac / acInh) * a;
    const v7_0 = (k_7 * g * Math.exp(-LN_BASE * (k_7ie * e + k_7ia * ac + k_7ii * ibo)) / (g + K_7)) * a;
    const v8_0 = (k_8 * ac / acInh) * a;

    // Oxygen-transfer bound (mmol O2/L/h); `/env` of the Antimony cancels here.
    const OUR_gated = (1000 / 32) * (0.908 * v2_0 + 1.066 * v5_0 + 0.214 * v8_0
                                     + (1.0 - agm) * 0.063 * v7_0);
    const OUR_committed = (1000 / 32) * agm * 0.063 * v7_0;
    const OUR_demand = OUR_gated + OUR_committed;
    // f_O2 := is_aerobic*piecewise(1, OUR_demand <= OTR_max, 0, OUR_committed >= OTR_max,
    //                              (OTR_max - OUR_committed)/OUR_gated)
    let f_O2;
    if (OUR_demand <= OTR_max) f_O2 = 1;
    else if (OUR_committed >= OTR_max) f_O2 = 0;
    else f_O2 = (OTR_max - OUR_committed) / OUR_gated;
    f_O2 *= isAerobic;

    const r2 = f_O2 * v2_0;                                   // s_pyr => 1.499 $CO2 + 0.908 $Red
    const pyr2 = pyr * pyr, pyr4 = pyr2 * pyr2;
    const r3 = (k_3 * pyr4 / (pyr4 + K_3)) * a;               // s_pyr => 0.5 s_acetald + 0.33 $CO2
    const r4 = (k_4 * ald * Math.exp(-LN_BASE * (k_4ie * e + k_4ia * ac + k_4ii * ibo))
                / (ald + K_4)) * a * Xd;                      // s_acetald => 1.363 s_acetate + 0.363 $Red
    const r5 = f_O2 * v5_0;                                   // s_acetate => 1.446 $CO2 + 1.066 $Red
    const r6 = (k_6 * (ald - k_6r * e) / (ald + K_6 + K_6e * e))
      * Math.exp(-LN_BASE * (k_6ia * ac + k_6ii * ibo)) * a;  // s_acetald + 0.363 $Red -> 1.045 s_EtOH
    const r7 = (agm + (1.0 - agm) * f_O2) * v7_0;             // s_glu => 0.732 x + 0.127 $CO2 + 0.063 $Red
    const r8 = f_O2 * v8_0;                                   // s_acetate => 0.619 x + 0.325 $CO2 + 0.214 $Red
    const gK9 = g / (g + K_9);
    const r9 = ((k_9 * gK9 + k_9e * e / (e + K_9e)) / (K_9i * g + 1) + k_9c * gK9) * a;   // $a => $AcDH
    // r10: $a => ; threshold-gated product enhancement of active-biomass decay
    let lethal = 0;
    if (e > P_10e) lethal += k_10ie * (e - P_10e);
    if (ac > P_10a) lethal += k_10ia * (ac - P_10a);
    if (ibo > P_10i) lethal += k_10ii * (ibo - P_10i);
    const r10 = k_10 * (lethal === 0 ? 1 : Math.exp(LN_BASE * lethal)) * a;
    const r11 = k_11 * AcDH;                                  // $AcDH => ;
    const r13 = (k_13 * pyr / (K_13 + pyr)) * a;              // s_pyr => 0.750 s_AL + 0.250 $CO2
    const r14 = (k_14 * AL / (K_14 + AL)) * a;                // s_AL + 0.121 $Red => 1.015 s_DHI
    const r15 = (k_15 * DHI / (K_15 + DHI)) * a;              // s_DHI => 0.866 s_KIV
    const r16 = (k_16 * KIV / (KIV + K_16)) * a;              // s_KIV => 0.621 s_isobutald + 0.379 $CO2
    const r17 = (k_17 * (iba - k_17r * ibo) / (iba + K_17 + K_17e * ibo))
      * Math.exp(-LN_BASE * (k_17ia * ac + k_17ie * e)) * a;  // s_isobutald + 0.222 $Red -> 1.028 s_IBO

    const growth = 0.732 * r7 + 0.619 * r8;                   // g cells/L/h
    // qO2, qCO2, qO2_TCA_growth_only (mmol/g cells/h): `(...)/(x*env)` with extensive rates
    const qO2 = isAerobic * (1000 / 32) * ((0.178 * r1 + 0.908 * r2 + 0.363 * r4 + 1.066 * r5
                                            - 0.363 * r6 - 0.222 * r17 - 0.121 * r14)
                                           + 0.063 * r7 + 0.214 * r8) / x;
    const co2 = 1.499 * r2 + 0.5 * r3 + 1.466 * r5 + 0.127 * r7 + 0.325 * r8
      + 0.250 * r13 + 0.379 * r16;                            // g CO2/L/h, coefficients of qCO2
    const qCO2 = (1000 / 44.01) * co2 / x;
    const qO2_TCA = (1000 / 32) * ((0.908 * r2 + 1.066 * r5) + 0.063 * r7 + 0.214 * r8) / x;

    R[0] = r1; R[1] = r2; R[2] = r3; R[3] = r4; R[4] = r5; R[5] = r6; R[6] = r7; R[7] = r8;
    R[8] = r9; R[9] = r10; R[10] = r11; R[11] = r13; R[12] = r14; R[13] = r15; R[14] = r16;
    R[15] = r17;
    R[16] = f_O2; R[17] = v2_0; R[18] = v5_0; R[19] = v7_0; R[20] = v8_0;
    R[21] = OUR_gated; R[22] = OUR_committed; R[23] = OUR_demand; R[24] = OTR_max;
    R[25] = qO2; R[26] = qCO2; R[27] = qO2_TCA; R[28] = growth / x; R[29] = a; R[30] = AcDH;
    R[31] = co2; R[32] = qO2 * x;
    return R;
  }

  /** dy/dt for the state layout STATE_IDS. */
  function rhs(y, d) {
    rates(y);
    const r1 = R[0], r2 = R[1], r3 = R[2], r4 = R[3], r5 = R[4], r6 = R[5], r7 = R[6], r8 = R[7];
    const r9 = R[8], r10 = R[9], r11 = R[10], r13 = R[11], r14 = R[12], r15 = R[13];
    const r16 = R[14], r17 = R[15];
    const x = y[5];
    const growth = 0.732 * r7 + 0.619 * r8;
    d[0] = -r1 - r7 + (sf - y[0]) * D;                  // s_glu  (+ s_glu_in - s_glu_out)
    d[1] = 0.978 * r1 - r2 - r3 - r13 - y[1] * D;       // s_pyr
    d[2] = 1.363 * r4 - r5 - r8 - y[2] * D;             // s_acetate
    d[3] = 0.5 * r3 - r4 - r6 - y[3] * D;               // s_acetald
    d[4] = 1.045 * r6 - y[4] * D;                       // s_EtOH
    d[5] = growth - x * D;                              // x
    d[6] = 0.750 * r13 - r14;                           // s_AL
    d[7] = 1.015 * r14 - r15;                           // s_DHI
    d[8] = 0.866 * r15 - r16;                           // s_KIV
    d[9] = 0.621 * r16 - r17;                           // s_isobutald
    d[10] = 1.028 * r17;                                // s_IBO
    // X_a' = ((0.732*r7 + 0.619*r8)*(1 - X_a) - r9 - r10)/(x*env)
    d[11] = (growth * (1 - y[11]) - r9 - r10) / x;
    // X_AcDH' = (r9 - r11 - (0.732*r7 + 0.619*r8)*X_AcDH)/(x*env)
    d[12] = (r9 - r11 - growth * y[12]) / x;
    d[13] = R[31] * env;                                // cumulative CO2, g per L initial charge
    d[14] = R[32] * env;                                // cumulative O2, mmol per L initial charge
  }

  return {
    p, R, rates, rhs,
    setAerobic(v) { isAerobic = v; },
    setVolume(v, v0 = 1) { env = v; sf = S_f * v0 / v; },
    get isAerobic() { return isAerobic; },
    get env() { return env; },
  };
}
