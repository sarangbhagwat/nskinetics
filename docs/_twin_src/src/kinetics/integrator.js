// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Adaptive stiff ODE stepper for the digital twin's kinetics port.
//
// Why a stiff solver (measured on the 20 reference cases, see the "stiffness"
// test of tests/kinetics.test.mjs): the intermediate pools (pyruvate,
// acetaldehyde, the Ehrlich intermediates) relax in about 2 s while the batch
// takes 60-120 h. The fastest Jacobian eigenvalue is -1e3 to -2.4e3 1/h in
// ordinary runs and about -1e5 1/h while oxygen transfer limits respiration;
// the ratio to the slowest decaying mode is 1e7-1e11. A step of an explicit
// Runge-Kutta pair is bounded by about 3/|lambda|, i.e. 3e3-1.2e4 steps per
// batch in ordinary runs and 2e5-3e5 under oxygen limitation, whatever the
// accuracy asked for; the package integrates the model with CVODE's BDF.
// This stepper needs 300-700 steps per batch at its default tolerance
// (rtol 1e-6, atol 1e-10), is then within 0.003 % of each series' range of
// CVODE at rtol 1e-9, and a 1000-point, 120 h batch takes 4-6 ms in node.
//
// Method: RODAS4, the L-stable, stiffly accurate 6-stage Rosenbrock method of
// order 4 with an embedded order-3 solution and a 3rd-order continuous
// extension (E. Hairer and G. Wanner, Solving Ordinary Differential Equations
// II, 2nd ed., Springer 1996, section IV.7; coefficients and the stage
// recursion below follow their RODAS code for autonomous problems). One LU
// factorisation of (I/(h*gamma) - J) and six back-substitutions per step; the
// Jacobian is taken by forward differences. Step-size control is the standard
// one of that code, including Gustafsson's predictive controller.
//
// The stepper is generic: it knows nothing about the model. It works entirely
// in typed arrays that are allocated once per `createRodas4` call, so the
// inner loop allocates nothing.

const GAMMA = 0.25;
const A21 = 1.544, A31 = 0.9466785280815826, A32 = 0.2557011698983284;
const A41 = 3.314825187068521, A42 = 2.896124015972201, A43 = 0.9986419139977817;
const A51 = 1.221224509226641, A52 = 6.019134481288629, A53 = 12.53708332932087;
const A54 = -0.6878860361058950;
const C21 = -5.6688, C31 = -2.430093356833875, C32 = -0.2063599157091915;
const C41 = -0.1073529058151375, C42 = -9.594562251023355, C43 = -20.47028614809616;
const C51 = 7.496443313967647, C52 = -10.24680431464352, C53 = -33.99990352819905;
const C54 = 11.70890893206160;
const C61 = 8.083246795921522, C62 = -7.981132988064893, C63 = -31.52159432874371;
const C64 = 16.31930543123136, C65 = -6.058818238834054;
// continuous extension
const D21 = 10.12623508344586, D22 = -7.487995877610167, D23 = -34.80091861555747;
const D24 = -7.992771707568823, D25 = 1.025137723295662;
const D31 = -0.6762803392801253, D32 = 6.087714651680015, D33 = 16.43084320892478;
const D34 = 24.76722511418386, D35 = -6.594389125716872;

const SAFE = 0.9, FAC_MAX_SHRINK = 5.0, FAC_MAX_GROW = 1 / 6;
const UROUND = 2.220446049250313e-16;

/**
 * Create a RODAS4 stepper for a system of `n` ODEs y' = f(y).
 *
 * @param {number} n        number of states
 * @param {(y: Float64Array, dydt: Float64Array) => void} rhs
 *        right-hand side; must not allocate and must not keep `y`
 * @param {object} [opts]
 * @param {number} [opts.nJac=n] only the first `nJac` states feed back into
 *        the right-hand side (the remaining ones are pure quadratures whose
 *        Jacobian columns are zero, so they are not perturbed).
 * @returns stepper object, see the methods below.
 */
export function createRodas4(n, rhs, opts = {}) {
  const nJac = opts.nJac ?? n;
  const y = new Float64Array(n);       // state at the start of the current step
  const yNew = new Float64Array(n);    // state at the end of the last attempted step
  const f0 = new Float64Array(n);      // f(y)
  const fS = new Float64Array(n);      // stage right-hand side
  const yS = new Float64Array(n);      // stage state
  const k1 = new Float64Array(n), k2 = new Float64Array(n), k3 = new Float64Array(n);
  const k4 = new Float64Array(n), k5 = new Float64Array(n), k6 = new Float64Array(n);
  const cont3 = new Float64Array(n), cont4 = new Float64Array(n);
  const yOld = new Float64Array(n);    // dense output: left end of the last accepted step
  const yEnd = new Float64Array(n);    // dense output: right end of the last accepted step
  const jac = new Float64Array(n * n); // df/dy, row-major
  const lu = new Float64Array(n * n);
  const piv = new Int32Array(n);
  const rtolV = new Float64Array(n), atolV = new Float64Array(n);

  const st = {
    t: 0,            // time at the start of the current step (= end of the last accepted one)
    h: 0,            // step size proposed for the next step
    tOld: 0, hOld: 0, // last accepted step [tOld, tOld + hOld] (dense output range)
    nSteps: 0, nAccepted: 0, nRejected: 0, nRhs: 0, nJacEvals: 0, nLU: 0,
    y, yNew, yOld, yEnd,
    f0,
    hAcc: 0, errAcc: 1e-2, haveAcc: false,
    lastRejected: false,
    f0Valid: false,   // f0 holds f(st.y)
    jacValid: false,  // jac holds df/dy at st.y
    hTried: 0,
  };

  function evalRhs(yy, out) { rhs(yy, out); st.nRhs++; }

  // Forward-difference Jacobian, perturbation as in RODAS.
  function jacobian() {
    for (let j = 0; j < nJac; j++) {
      const ysafe = y[j];
      const delt = Math.sqrt(UROUND * Math.max(1e-5, Math.abs(ysafe)));
      y[j] = ysafe + delt;
      rhs(y, fS);
      y[j] = ysafe;
      const inv = 1 / delt;
      for (let i = 0; i < n; i++) jac[i * n + j] = (fS[i] - f0[i]) * inv;
    }
    for (let j = nJac; j < n; j++) for (let i = 0; i < n; i++) jac[i * n + j] = 0;
    st.nRhs += nJac; st.nJacEvals++;
  }

  // LU factorisation with partial pivoting of E = I*fac - J. Returns false if singular.
  function factor(fac) {
    for (let i = 0; i < n * n; i++) lu[i] = -jac[i];
    for (let i = 0; i < n; i++) lu[i * n + i] += fac;
    for (let k = 0; k < n; k++) {
      let p = k, big = Math.abs(lu[k * n + k]);
      for (let i = k + 1; i < n; i++) {
        const v = Math.abs(lu[i * n + k]);
        if (v > big) { big = v; p = i; }
      }
      if (!(big > 0) || !Number.isFinite(big)) return false;
      piv[k] = p;
      if (p !== k) {
        for (let j = 0; j < n; j++) {
          const tmp = lu[k * n + j]; lu[k * n + j] = lu[p * n + j]; lu[p * n + j] = tmp;
        }
      }
      const pivInv = 1 / lu[k * n + k];
      for (let i = k + 1; i < n; i++) {
        const m = lu[i * n + k] * pivInv;
        if (m !== 0) {
          lu[i * n + k] = m;
          for (let j = k + 1; j < n; j++) lu[i * n + j] -= m * lu[k * n + j];
        } else lu[i * n + k] = 0;
      }
    }
    st.nLU++;
    return true;
  }

  // Solve E x = b in place. `factor` swaps whole rows (multipliers included,
  // the LAPACK convention P*E = L*U), so all row interchanges are applied to
  // b before the forward substitution.
  function solve(b) {
    for (let k = 0; k < n; k++) {
      const p = piv[k];
      if (p !== k) { const tmp = b[k]; b[k] = b[p]; b[p] = tmp; }
    }
    for (let k = 0; k < n; k++) {
      const bk = b[k];
      if (bk !== 0) for (let i = k + 1; i < n; i++) b[i] -= lu[i * n + k] * bk;
    }
    for (let k = n - 1; k >= 0; k--) {
      let s = b[k];
      for (let j = k + 1; j < n; j++) s -= lu[k * n + j] * b[j];
      b[k] = s / lu[k * n + k];
    }
  }

  /** Set tolerances (scalars or per-state arrays). */
  st.setTolerances = (rtol, atol) => {
    for (let i = 0; i < n; i++) {
      rtolV[i] = typeof rtol === 'number' ? rtol : rtol[i];
      atolV[i] = typeof atol === 'number' ? atol : atol[i];
    }
  };

  /** (Re)start at time t0 from state y0 (copied). Also call after any discontinuity. */
  st.reset = (t0, y0, h0) => {
    y.set(y0);
    st.t = t0; st.tOld = t0; st.hOld = 0;
    yOld.set(y0); yEnd.set(y0); cont3.fill(0); cont4.fill(0);
    st.haveAcc = false; st.lastRejected = false; st.f0Valid = false; st.jacValid = false;
    st.h = h0 ?? 0;
  };

  /** Tell the stepper that `st.y` was modified in place (state discontinuity). */
  st.stateChanged = () => {
    st.f0Valid = false; st.jacValid = false; st.haveAcc = false;
    yEnd.set(y); yOld.set(y); st.hOld = 0; st.tOld = st.t;
  };

  /** A conservative first step from the scaled size of f (Hairer's hinit, first guess). */
  st.initialStep = (hMax) => {
    if (!st.f0Valid) { evalRhs(y, f0); st.f0Valid = true; st.jacValid = false; }
    let d0 = 0, d1 = 0;
    for (let i = 0; i < n; i++) {
      const sk = atolV[i] + rtolV[i] * Math.abs(y[i]);
      d0 += (y[i] / sk) * (y[i] / sk);
      d1 += (f0[i] / sk) * (f0[i] / sk);
    }
    d0 = Math.sqrt(d0 / n); d1 = Math.sqrt(d1 / n);
    let h = (d0 < 1e-5 || d1 < 1e-5 || !Number.isFinite(d1)) ? 1e-6 : 0.01 * d0 / d1;
    if (!(h > 0) || !Number.isFinite(h)) h = 1e-6;
    return Math.min(h, hMax);
  };

  /**
   * Attempt one step of size `h` from (st.t, st.y).
   * Returns the scaled error norm (accept when <= 1); NaN/Infinity when the
   * step produced non-finite numbers or a singular matrix. The candidate end
   * state is left in st.yNew; nothing is committed until `accept()`.
   */
  st.attempt = (h) => {
    st.nSteps++;
    if (!st.f0Valid) { evalRhs(y, f0); st.f0Valid = true; st.jacValid = false; }
    if (!st.jacValid) { jacobian(); st.jacValid = true; }
    if (!factor(1 / (h * GAMMA))) return NaN;
    const hi = 1 / h;
    let i;
    // stage 1
    for (i = 0; i < n; i++) k1[i] = f0[i];
    solve(k1);
    // stage 2
    for (i = 0; i < n; i++) yS[i] = y[i] + A21 * k1[i];
    evalRhs(yS, fS);
    const c21 = C21 * hi;
    for (i = 0; i < n; i++) k2[i] = fS[i] + c21 * k1[i];
    solve(k2);
    // stage 3
    for (i = 0; i < n; i++) yS[i] = y[i] + A31 * k1[i] + A32 * k2[i];
    evalRhs(yS, fS);
    const c31 = C31 * hi, c32 = C32 * hi;
    for (i = 0; i < n; i++) k3[i] = fS[i] + c31 * k1[i] + c32 * k2[i];
    solve(k3);
    // stage 4
    for (i = 0; i < n; i++) yS[i] = y[i] + A41 * k1[i] + A42 * k2[i] + A43 * k3[i];
    evalRhs(yS, fS);
    const c41 = C41 * hi, c42 = C42 * hi, c43 = C43 * hi;
    for (i = 0; i < n; i++) k4[i] = fS[i] + c41 * k1[i] + c42 * k2[i] + c43 * k3[i];
    solve(k4);
    // stage 5
    for (i = 0; i < n; i++) yS[i] = y[i] + A51 * k1[i] + A52 * k2[i] + A53 * k3[i] + A54 * k4[i];
    evalRhs(yS, fS);
    const c51 = C51 * hi, c52 = C52 * hi, c53 = C53 * hi, c54 = C54 * hi;
    for (i = 0; i < n; i++) k5[i] = fS[i] + c51 * k1[i] + c52 * k2[i] + c53 * k3[i] + c54 * k4[i];
    solve(k5);
    // embedded solution, stage 6
    for (i = 0; i < n; i++) yS[i] += k5[i];
    evalRhs(yS, fS);
    const c61 = C61 * hi, c62 = C62 * hi, c63 = C63 * hi, c64 = C64 * hi, c65 = C65 * hi;
    for (i = 0; i < n; i++) k6[i] = fS[i] + c61 * k1[i] + c62 * k2[i] + c63 * k3[i] + c64 * k4[i] + c65 * k5[i];
    solve(k6);
    // new solution and error estimate
    let err = 0;
    for (i = 0; i < n; i++) {
      const yn = yS[i] + k6[i];
      yNew[i] = yn;
      const sk = atolV[i] + rtolV[i] * Math.max(Math.abs(y[i]), Math.abs(yn));
      const e = k6[i] / sk;
      err += e * e;
    }
    err = Math.sqrt(err / n);
    st.hTried = h;
    return err;
  };

  /** Step-size factor h_new/h suggested by an error norm of the last attempt. */
  st.factorFor = (err) => {
    if (!Number.isFinite(err)) return 0.1;
    return 1 / Math.max(FAC_MAX_GROW, Math.min(FAC_MAX_SHRINK, Math.pow(err, 0.25) / SAFE));
  };

  /**
   * Commit the last attempted step (st.hTried) with error norm `err`; sets
   * st.h to the next proposed step size. After this, `dense()` interpolates
   * over the committed step.
   */
  st.accept = (err) => {
    const h = st.hTried;
    let fac = Math.max(FAC_MAX_GROW, Math.min(FAC_MAX_SHRINK, Math.pow(err, 0.25) / SAFE));
    if (st.haveAcc) {
      // Gustafsson's predictive controller
      let facgus = (st.hAcc / h) * Math.pow(err * err / st.errAcc, 0.25) / SAFE;
      facgus = Math.max(FAC_MAX_GROW, Math.min(FAC_MAX_SHRINK, facgus));
      fac = Math.max(fac, facgus);
    }
    st.hAcc = h; st.errAcc = Math.max(1e-2, err); st.haveAcc = true;
    let hNew = h / fac;
    if (st.lastRejected) hNew = Math.min(hNew, h);
    st.lastRejected = false;
    for (let i = 0; i < n; i++) {
      yOld[i] = y[i];
      cont3[i] = D21 * k1[i] + D22 * k2[i] + D23 * k3[i] + D24 * k4[i] + D25 * k5[i];
      cont4[i] = D31 * k1[i] + D32 * k2[i] + D33 * k3[i] + D34 * k4[i] + D35 * k5[i];
      y[i] = yNew[i];
      yEnd[i] = yNew[i];
    }
    st.tOld = st.t; st.hOld = h;
    st.t += h;
    st.h = hNew;
    st.f0Valid = false; st.jacValid = false;
    st.nAccepted++;
  };

  /** Note a rejected attempt (affects the next accepted step's growth). */
  st.reject = () => { st.lastRejected = true; st.nRejected++; };

  /** Continuous extension over the last accepted step: state at tOld + theta*hOld. */
  st.dense = (theta, out) => {
    const s1 = 1 - theta;
    for (let i = 0; i < n; i++) {
      out[i] = yOld[i] * s1 + theta * (yEnd[i] + s1 * (cont3[i] + theta * cont4[i]));
    }
  };

  /** One component of the continuous extension (for root finding). */
  st.denseAt = (theta, i) => {
    const s1 = 1 - theta;
    return yOld[i] * s1 + theta * (yEnd[i] + s1 * (cont3[i] + theta * cont4[i]));
  };

  /**
   * Continuous extension of the last *attempted* (not yet committed) step,
   * one component. Used to locate an event inside a step before deciding
   * where the step should really end.
   */
  st.denseTrialAt = (theta, i) => {
    const s1 = 1 - theta;
    const c3 = D21 * k1[i] + D22 * k2[i] + D23 * k3[i] + D24 * k4[i] + D25 * k5[i];
    const c4 = D31 * k1[i] + D32 * k2[i] + D33 * k3[i] + D34 * k4[i] + D35 * k5[i];
    return y[i] * s1 + theta * (yNew[i] + s1 * (c3 + theta * c4));
  };

  st.setTolerances(1e-6, 1e-9);
  return st;
}
