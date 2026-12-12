// Browser/Node port of pssdsim/mechanisms.py, cohorts.py and interventions.py.
// tests/test_web_model.py checks it against the Python reference.
(function (root, factory) {
  if (typeof module === "object" && module.exports) module.exports = factory();
  else root.PSSDModel = factory();
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";
  const HEALTHY = [1, 1, 1, 1, 0, 0, 0, 0];
  const HILL_N = 2.5, HILL_N_RDEF = 2.2;
  const STUCK_HEALTH = 0.70, FOLLOW_UP = 180;
  const TREAT_DAYS = 120, TREAT_FOLLOW = 90, INTENSITY = 0.8, TAPER = 14;
  const RECOVERED = 0.85, RESPONSE_GAIN = 0.15;

  function hill(x, k, n) {
    if (x <= 0) return 0;
    const xn = Math.pow(x, n);
    return xn / (Math.pow(k, n) + xn);
  }
  const clamp = (v) => (v < 0 ? 0 : v > 1 ? 1 : v);

  function health(y) {
    const f = 0.25 * y[0] + 0.25 * y[1] + 0.30 * y[2] + 0.20 * y[3];
    const b = 0.30 * y[4] + 0.25 * y[5] + 0.25 * y[6] + 0.20 * y[7];
    return clamp(0.60 * f + 0.40 * (1 - b));
  }

  // constants: plain object name -> value (defaults times multipliers)
  function makeModel(defaults, mult) {
    const c = {};
    for (const k in defaults) c[k] = defaults[k] * (mult && mult[k] != null ? mult[k] : 1);
    return c;
  }

  // exposure: {start, end, dose, push:[N,P,R,V,I,H,C,wH,wC,wI]}
  function drugFactors(t, ex) {
    if (!ex || t < ex.start) return [0, 0];
    if (t <= ex.end) return [ex.dose, 0];
    const d = t - ex.end;
    if (d > 60) return [0, 0];
    return [0, ex.dose * (d / 5) * Math.exp(1 - d / 5)];
  }

  // p: [gain, srd5a, neuropathy, reward, vascular, gut, htr2c, stickiness]
  function deriv(t, y0, p, ex, iv, m) {
    const N = clamp(y0[0]), P = clamp(y0[1]), R = clamp(y0[2]), V = clamp(y0[3]);
    const I = clamp(y0[4]), H = clamp(y0[5]), C = clamp(y0[6]), E = clamp(y0[7]);
    const g = p[0];
    let dN_ = 0, dP_ = 0, dR_ = 0, dV_ = 0, dI_ = 0, dH_ = 0, dC_ = 0;
    if (ex) {
      const f = drugFactors(t, ex), on = f[0], wd = f[1], s = m.drug_scale, q = ex.push;
      dN_ = s * on * q[0]; dP_ = s * on * q[1]; dR_ = s * on * q[2]; dV_ = s * on * q[3];
      dI_ = s * (on * q[4] + wd * q[9]);
      dH_ = s * (on * q[5] + wd * q[7]);
      dC_ = s * (on * q[6] + wd * q[8]);
    }
    const d = iv ? iv(t, [N, P, R, V, I, H, C, E]) : null;
    const bN = d ? d[0] : 0, bP = d ? d[1] : 0, bR = d ? d[2] : 0, bV = d ? d[3] : 0;
    const sI = d ? d[4] : 0, sH = d ? d[5] : 0, sC = d ? d[6] : 0, rE = d ? d[7] : 0;

    const hI = hill(I, m.K_I, HILL_N), hH = hill(H, m.K_H, HILL_N), hC = hill(C, m.K_C, HILL_N);
    const hE = hill(E, m.K_E, HILL_N), hNd = hill(1 - N, m.K_Ndef, HILL_N);
    const hRd = hill(1 - R, m.K_Rdef, HILL_N_RDEF);

    const dN = (m.k_rec_N + bN) * (1 - N) - (dN_ + g * p[1] * (m.N_I * hI + m.N_E * hE + m.N_H * hH)) * N;
    const dP = (m.k_rec_P * (0.5 + 0.5 * N) + bP) * (1 - P)
      - (dP_ + g * p[2] * (m.P_I * hI + m.P_N * hNd + m.P_E * hE)) * P;
    const dR = (m.k_rec_R + bR) * (1 - R) - (dR_ + g * p[3] * (m.R_C * hC + m.R_I * hI + m.R_E * hE)) * R;
    const dV = (m.k_rec_V + bV) * (1 - V)
      - (dV_ + g * p[4] * (m.V_H * hH + m.V_R * hRd + m.V_I * hI + m.V_E * hE)) * V;
    const dI = (dI_ + g * p[5] * (m.I_I * hI * (0.35 + 0.65 * hNd) + m.I_N * hNd + m.I_H * hH + m.I_E * hE)) * (1 - I)
      - (m.k_clear_I * (0.55 + 0.45 * N) + sI) * I;
    const dH = (dH_ + g * (m.H_C * hC + m.H_N * hNd + m.H_I * hI + m.H_E * hE)) * (1 - H)
      - (m.k_clear_H * (0.55 + 0.45 * N) + sH) * H;
    const dC = (dC_ + g * p[6] * (m.C_C * hC * (0.4 + 0.6 * hE) + m.C_E * hE + m.C_H * hH + m.C_R * hRd)) * (1 - C)
      - (m.k_clear_C + sC) * C;
    const load = 0.34 * hI + 0.28 * hC + 0.24 * hNd + 0.14 * hH;
    const st = p[7];
    const dE = g * st * (m.E_load + m.E_self * hE) * load * (1 - E)
      - (m.k_clear_E / (st > 0.5 ? st : 0.5) + rE) * E;
    return [dN, dP, dR, dV, dI, dH, dC, dE];
  }

  function step(t, y, dt, p, ex, iv, m) {
    const k1 = deriv(t, y, p, ex, iv, m);
    const a = new Array(8), b = new Array(8), c = new Array(8), out = new Array(8);
    for (let i = 0; i < 8; i++) a[i] = y[i] + 0.5 * dt * k1[i];
    const k2 = deriv(t + 0.5 * dt, a, p, ex, iv, m);
    for (let i = 0; i < 8; i++) b[i] = y[i] + 0.5 * dt * k2[i];
    const k3 = deriv(t + 0.5 * dt, b, p, ex, iv, m);
    for (let i = 0; i < 8; i++) c[i] = y[i] + dt * k3[i];
    const k4 = deriv(t + dt, c, p, ex, iv, m);
    for (let i = 0; i < 8; i++) out[i] = clamp(y[i] + (dt / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
    return out;
  }

  // Returns {final, track:[[t, y]...]} ; track only if record is true.
  function simulate(p, ex, iv, y0, tEnd, dt, m, record, t0) {
    let y = y0.slice();
    const start = t0 || 0;
    const n = Math.max(1, Math.round((tEnd - start) / dt));
    const track = record ? [[start, y]] : null;
    for (let s = 0; s < n; s++) {
      y = step(start + s * dt, y, dt, p, ex, iv, m);
      if (record) track.push([start + (s + 1) * dt, y]);
    }
    return { final: y, track: track };
  }

  function makeExposure(engagement, pushTerms, m, end, dose, start) {
    const order = ["suppress_N", "stress_P", "suppress_R", "stress_V", "induce_I", "induce_H", "induce_C",
      "withdrawal_H_spike", "withdrawal_C_spike", "withdrawal_I_spike"];
    const push = order.map((f) => pushTerms[f].reduce((acc, term) => acc + m[term[0]] * engagement[term[1]], 0));
    return { start: start || 0, end: end, dose: dose == null ? 1 : dose, push: push };
  }

  function outcomeHealth(p, ex, m) {
    return health(simulate(p, ex, null, HEALTHY, ex.end + FOLLOW_UP, 2, m, false).final);
  }

  const GAIN_LO = 0.2, GAIN_HI = 4.0;
  function tippingGain(ex, vuln, m, iterations) {
    const person = (g) => [g].concat(vuln);
    if (outcomeHealth(person(GAIN_HI), ex, m) >= STUCK_HEALTH) return Infinity;
    let lo = GAIN_LO, hi = GAIN_HI;
    for (let i = 0; i < (iterations || 9); i++) {
      const mid = Math.sqrt(lo * hi);
      if (outcomeHealth(person(mid), ex, m) < STUCK_HEALTH) hi = mid; else lo = mid;
    }
    return hi;
  }

  function erfc(x) {
    const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
    const r = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 +
      t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 +
      t * (-0.82215223 + t * 0.17087277)))))))));
    return x >= 0 ? r : 2 - r;
  }
  function tail(gain, pop) {
    if (!isFinite(gain)) return 0;
    const z = (Math.log(gain) - Math.log(pop.gain_median)) / pop.gain_sigma;
    return 0.5 * erfc(z / Math.SQRT2);
  }
  function gainAtPercentile(pct, pop) {
    // inverse normal CDF (Acklam), pct in (0, 100)
    const p = pct / 100;
    const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.3577518672690, -30.66479806614716, 2.506628277459239];
    const b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
    const c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
    const d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
    let q, r, z;
    if (p < 0.02425) { q = Math.sqrt(-2 * Math.log(p)); z = (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1); }
    else if (p > 1 - 0.02425) { q = Math.sqrt(-2 * Math.log(1 - p)); z = -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1); }
    else { q = p - 0.5; r = q * q; z = (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1); }
    return pop.gain_median * Math.exp(pop.gain_sigma * z);
  }

  function populationRisk(ex, people, m, pop) {
    let s = 0;
    for (const v of people) s += tail(tippingGain(ex, v, m), pop);
    return s / people.length;
  }

  // steps: [[effect(8), start, end]...]; effect already scaled by the model's iv_ constant
  function driveFn(steps) {
    return function (t, y) {
      const out = [0, 0, 0, 0, 0, 0, 0, 0];
      for (const s of steps) {
        const eff = s[0], start = s[1], end = s[2];
        if (t < start || t > end) continue;
        let level = INTENSITY;
        if (t > end - TAPER) level *= (end - t) / TAPER;
        for (let i = 0; i < 7; i++) out[i] += level * eff[i];
        if (eff[7]) {
          let gate = 1.15 - 0.55 * (y[4] + y[5] + y[6]) / 3;
          gate = gate < 0.25 ? 0.25 : gate > 1 ? 1 : gate;
          out[7] += level * eff[7] * gate;
        }
      }
      return out;
    };
  }

  // targets: [{id, effect}] chosen; stagger: optional {id: startDay}
  function treatSteps(targets, m, stagger) {
    return targets.map((t) => [t.effect.map((e) => e * m["iv_" + t.id]), stagger ? stagger[t.id] || 0 : 0, TREAT_DAYS]);
  }

  function treat(p, stuck, targets, m, stagger, record) {
    const h0 = health(stuck);
    const iv = targets.length ? driveFn(treatSteps(targets, m, stagger)) : null;
    const a = simulate(p, null, iv, stuck, TREAT_DAYS, 2, m, record);
    const b = simulate(p, null, iv, a.final, TREAT_DAYS + TREAT_FOLLOW, 2, m, record, TREAT_DAYS);
    const hOn = health(a.final), hEnd = health(b.final);
    const outcome = hEnd >= RECOVERED ? "lasting" : hOn >= h0 + RESPONSE_GAIN ? "relapsed" : "none";
    return { start: h0, on: hOn, after: hEnd, outcome: outcome,
      track: record ? a.track.concat(b.track.slice(1)) : null };
  }

  return { HEALTHY, STUCK_HEALTH, FOLLOW_UP, TREAT_DAYS, TREAT_FOLLOW, RECOVERED, health, makeModel, deriv, step,
    simulate, makeExposure, outcomeHealth, tippingGain, tail, gainAtPercentile, populationRisk, driveFn,
    treatSteps, treat, drugFactors };
});
