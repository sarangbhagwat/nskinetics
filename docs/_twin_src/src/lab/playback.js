// NSKinetics: simulation of Non-Steady state enzyme Kinetics and inhibitory phenomena
// Copyright (C) 2025-, Sarang S. Bhagwat <sarangbhagwat.developer@gmail.com>
//
// This module is under the MIT open-source license. See
// https://github.com/sarangbhagwat/nskinetics/blob/main/LICENSE
// for license details.
//
// Reading a batch at a moment in time. Pure (no DOM); tested in tests/lab.test.mjs.
//
//   sampleAt(run, t)          every series interpolated at time t
//   frameAt(run, t, opts)     the `fermentor:frame` payload of README section 2
//   frames(run, n)            n frames from 0 to tau (tests, previews)
//   createClock(...)          batch time as a function of wall-clock time

const isNum = (x) => typeof x === 'number' && Number.isFinite(x);
const clamp = (v, lo, hi) => Math.min(hi, Math.max(lo, v));

/** Index i with t[i] <= time < t[i+1] (clamped to the grid) and the fraction in between. */
export function locate(t, time) {
  const n = t.length;
  if (n === 0) return { i: -1, f: 0 };
  if (!(time > t[0])) return { i: 0, f: 0 };
  if (time >= t[n - 1]) return { i: n - 1, f: 0 };
  // the kinetics grid is uniform: guess, then correct
  let i = Math.floor((time - t[0]) / (t[n - 1] - t[0]) * (n - 1));
  i = clamp(i, 0, n - 2);
  while (i > 0 && t[i] > time) i -= 1;
  while (i < n - 2 && t[i + 1] <= time) i += 1;
  return { i, f: (time - t[i]) / (t[i + 1] - t[i]) };
}

// Counters and switches hold their value between grid rows.
const STEP_SERIES = new Set(['aerobic', 'n_spikes']);

/** Value of one series at a time (linear between rows; counters and switches step). */
export function valueAt(run, key, time) {
  const y = run?.series?.[key];
  if (!y || !run.t.length) return null;
  const { i, f } = locate(run.t, time);
  if (i < 0) return null;
  const a = y[i];
  if (f === 0 || STEP_SERIES.has(key) || i + 1 >= y.length) return isNum(a) ? a : null;
  const b = y[i + 1];
  if (!isNum(a) || !isNum(b)) return isNum(a) ? a : null;
  return a + f * (b - a);
}

/** Every series of a run at a time: {t, <key>: value, ...}. */
export function sampleAt(run, time) {
  const out = { t: time };
  for (const key of Object.keys(run?.series ?? {})) out[key] = valueAt(run, key, time);
  return out;
}

/** Harvest time of a run, or its last time when no harvest was found. */
export function harvestTime(run) {
  if (isNum(run?.events?.tau)) return run.events.tau;
  return run?.t?.length ? run.t[run.t.length - 1] : 0;
}

// Largest value of the main pools up to harvest, per run (the frames of one
// batch are read 60 times a second).
const MAXIMA = new WeakMap();
const FRAME_POOLS = ['glucose', 'ethanol', 'isobutanol', 'cells'];
function batchMaxima(run) {
  let mx = MAXIMA.get(run);
  if (mx) return mx;
  const { i } = locate(run.t, harvestTime(run));
  const n = Math.min(run.t.length - 1, i + 1);
  mx = {};
  for (const key of FRAME_POOLS) {
    const y = run.series?.[key];
    let hi = 0;
    if (y) for (let k = 0; k <= n; k += 1) if (isNum(y[k]) && y[k] > hi) hi = y[k];
    mx[key] = hi;
  }
  MAXIMA.set(run, mx);
  return mx;
}
const gPerL = (v) => (v >= 9.95 ? v.toFixed(0) : v.toFixed(1));

/**
 * Payload of the `fermentor:frame` bus event at batch time `time`.
 *
 * @param {object} run                  a result of simulateBatch (or an exported trajectory)
 * @param {number} time                 h, clamped to [0, tau]
 * @param {object} [o]
 * @param {number} [o.spikeWindow]      h; `spike` is true while a spike fired within this window before `time`
 *                                      (default: two rows of the output grid)
 * @returns {{t, tau, volumeFraction, glucose, ethanol, isobutanol, cells, aerated, spike,
 *            progress, glucoseFraction, ethanolFraction, isobutanolFraction, cellsFraction, label}|null}
 *   `volumeFraction` = working volume now / working volume at harvest.
 *   Added for a stronger picture in the 3D view (all optional for a consumer):
 *   `progress` = t / tau; `<pool>Fraction` = the pool now / its largest value
 *   in this batch up to harvest (0 when the batch never has any), all in [0, 1];
 *   `label` = a one-line readout, e.g. "t 21.8 h · glucose 42 g/L · ethanol 96 g/L"
 *   (isobutanol is added for a batch that makes it).
 */
export function frameAt(run, time, { spikeWindow } = {}) {
  if (!run?.t?.length || !run.series?.glucose) return null;
  const tau = harvestTime(run);
  const t = clamp(isNum(time) ? time : 0, 0, tau);
  const v = (key, fallback = 0) => valueAt(run, key, t) ?? fallback;
  const vEnd = valueAt(run, 'volume', tau) ?? 1;
  const dt = run.t.length > 1 ? run.t[1] - run.t[0] : 0;
  const window = isNum(spikeWindow) ? spikeWindow : 2 * dt;
  const times = run.events?.spike_times?.length ? run.events.spike_times : run.events?.spikes ?? [];
  const spike = times.some((s) => t >= s && t - s <= window);
  const aerobic = valueAt(run, 'aerobic', t);
  const glucose = Math.max(0, v('glucose')), ethanol = Math.max(0, v('ethanol'));
  const isobutanol = Math.max(0, v('isobutanol')), cells = Math.max(0, v('cells'));
  const mx = batchMaxima(run);
  const part = (value, key) => (mx[key] > 1e-9 ? clamp(value / mx[key], 0, 1) : 0);
  return {
    t, tau,
    volumeFraction: vEnd > 0 ? clamp(v('volume', 1) / vEnd, 0, 1) : 1,
    glucose, ethanol, isobutanol, cells,
    aerated: aerobic === null
      ? (isNum(run.events?.aeration_end) ? t < run.events.aeration_end : false)
      : aerobic > 0.5,
    spike,
    progress: tau > 0 ? clamp(t / tau, 0, 1) : 1,
    glucoseFraction: part(glucose, 'glucose'), ethanolFraction: part(ethanol, 'ethanol'),
    isobutanolFraction: part(isobutanol, 'isobutanol'), cellsFraction: part(cells, 'cells'),
    label: `t ${t.toFixed(1)} h · glucose ${gPerL(glucose)} g/L · ethanol ${gPerL(ethanol)} g/L${mx.isobutanol > 0.05 ? ` · isobutanol ${gPerL(isobutanol)} g/L` : ''}`,
  };
}

/** `n` frames evenly spaced from 0 to tau. */
export function frames(run, n = 120, opts) {
  const tau = harvestTime(run);
  const out = [];
  for (let k = 0; k < n; k += 1) {
    const f = frameAt(run, n > 1 ? tau * k / (n - 1) : tau, opts);
    if (f) out.push(f);
  }
  return out;
}

/**
 * Playback clock: batch time from wall-clock time.
 *
 * @param {object} o
 * @param {number} o.duration   batch hours to play (tau)
 * @param {number} [o.seconds]  wall-clock seconds the whole batch takes at speed 1
 * @returns {{t, playing, speed, play(now), pause(now), seek(t), setSpeed(s, now), setDuration(d), tick(now) -> t, atEnd}}
 */
export function createClock({ duration, seconds = 24 } = {}) {
  let dur = Math.max(0, duration || 0);
  let t = dur;
  let playing = false, speed = 1, last = 0;
  const rate = () => (dur / seconds) * speed;   // batch hours per wall second
  return {
    get t() { return t; },
    get playing() { return playing; },
    get speed() { return speed; },
    get duration() { return dur; },
    get atEnd() { return t >= dur; },
    /** Batch hours that pass per wall-clock second at the current speed. */
    get rate() { return rate(); },
    play(now) { if (t >= dur) t = 0; playing = true; last = now; },
    pause() { playing = false; },
    seek(time) { t = clamp(time, 0, dur); },
    setSpeed(s, now) { speed = s; last = now ?? last; },
    setDuration(d) { const atEnd = t >= dur; dur = Math.max(0, d || 0); t = atEnd && !playing ? dur : clamp(t, 0, dur); },
    tick(now) {
      if (!playing) return t;
      const dtWall = Math.min(0.25, Math.max(0, (now - last) / 1000));   // a hidden tab must not jump
      last = now;
      t += dtWall * rate();
      if (t >= dur) { t = dur; playing = false; }
      return t;
    },
  };
}
