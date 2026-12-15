/* model.js -- the paper's core-temperature model, ported from 01_python (biophys.py, biophys_jos3.py,
   cc65 integrate_indoor, cc95 simulate/masks, cc84 breakeven). Runs in the browser and in Node (test.js).
   Paper defaults are in CCP.DEFAULTS; with them the outputs match cc95 and cc84. */
(function (root) {
  "use strict";
  const STEP = 5, SPD = 12;
  const TC0 = 36.9, RT = [22, 26, 31, 36, 41], MEADE = [0.19, 0.65, 0.91];
  const RR = [0, MEADE[0], MEADE[1], MEADE[2], MEADE[2] + (MEADE[2] - MEADE[1])];
  const WALK = [0.428, 0.0176, 0.0144];           // field set, additive mode

  const DEFAULTS = {
    plan: "single", start: 13, dwell: 2, speed: 0.75, sun: 1.0, centerT: 23,
    tauHome: 24, gSol: 8.0, gInt: 1.5,
    level: 1.0, walkMult: 1.0, tau: 75, tauWalk: 30, thr: 37.5
  };

  function interp(x, xs, ys) {
    if (x <= xs[0]) return ys[0];
    const n = xs.length;
    if (x >= xs[n - 1]) return ys[n - 1];
    let i = 1; while (x > xs[i]) i++;
    const t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
    return ys[i - 1] + t * (ys[i] - ys[i - 1]);
  }
  const rest = (T, p) => TC0 + p.level * interp(T, RT, RR);
  const dwalk = (Ta, Tmrt, p) => p.walkMult * (WALK[0] + WALK[1] * (Ta - 33) + WALK[2] * (Tmrt - Ta));

  function unpack(D) {
    const R = D.routes.n, H = 168, NH = D.homes.nh, NHo = D.homes.n;
    const f = a => Float64Array.from(a, v => v / 100);
    const m = {
      R, H, NH, NHo, ta: f(D.routes.ta10), dm: f(D.routes.dm10), tah: f(D.routes.tah10), tmh: f(D.routes.tmh10),
      fout: f(D.homes.fout10), pop: Float64Array.from(D.routes.pop), net_m: Float64Array.from(D.routes.net_m),
      dest: Int32Array.from(D.routes.dest), home: Int32Array.from(D.routes.home), nta: D.routes.nta,
      dow0: D.meta.dow0, centres: D.centres
    };
    // open[centre][dow] = Uint8Array(288) on the 5-min grid (grid >= open && grid < close)
    m.open = D.centres.map(c => c.hours.map(oc => {
      const a = new Uint8Array(24 * SPD);
      if (oc) for (let k = 0; k < a.length; k++) { const g = k * STEP / 60; a[k] = g >= oc[0] && g < oc[1] ? 1 : 0; }
      return a;
    }));
    return m;
  }

  // indoor air of each home origin, last 168 h (cc65 integrate_indoor)
  function indoor(m, p) {
    const out = new Float64Array(m.NHo * m.H), off = m.NH - m.H;
    const gain = new Float64Array(24);
    for (let h = 0; h < 24; h++) gain[h] = p.gInt + p.gSol * Math.max(0, Math.sin(Math.PI * (h - 6) / 12)) * (h >= 6 && h <= 18 ? 1 : 0);
    for (let i = 0; i < m.NHo; i++) {
      const fo = i * m.NH; let x = m.fout[fo] + 1.5;
      for (let k = 1; k < m.NH; k++) {
        x = x + (1 / p.tauHome) * (m.fout[fo + k] + gain[k % 24] - x);
        if (k >= off) out[i * m.H + (k - off)] = x;
      }
    }
    return out;
  }

  // per-route walk / dwell windows (cc95 masks): list of [a, b, c, e] step indices
  function visits(m, p, r) {
    const n = m.H * SPD, wmin = m.net_m[r] / p.speed / 60, w = Math.max(1, Math.round(wmin / STEP));
    const out = [];
    for (let d = 0; d < m.H / 24; d++) {
      const lo = d * 24 * SPD, hi = (d + 1) * 24 * SPD, op = m.open[m.dest[r]][m.dow0[d]];
      let b, c;
      if (p.plan === "allday") {
        let f = -1, l = -1;
        for (let k = 0; k < op.length; k++) if (op[k]) { if (f < 0) f = k; l = k; }
        if (f < 0) continue;
        b = lo + f; c = lo + l + 1;
      } else {
        b = lo + Math.trunc(p.start * SPD) + w; c = b + Math.trunc(p.dwell * 60 / STEP);
        if (c > hi) continue;
        let ok = true; for (let k = b; k < c; k++) if (!op[k - lo]) { ok = false; break; }
        if (!ok) continue;
      }
      const a = b - w, e = c + w;
      if (a < 0 || e > n) continue;
      out.push([a, b, c, e]);
    }
    return out;
  }

  // hourly equilibria of route r (home, walk) -- shared by the stay and go runs
  function equilibria(m, p, tin, r) {
    const hi = m.home[r] * m.H, ro = r * m.H, eH = new Float64Array(m.H), eW = new Float64Array(m.H);
    for (let h = 0; h < m.H; h++) {
      eH[h] = rest(tin[hi + h], p);
      const ta = m.ta[ro + h]; eW[h] = rest(ta, p) + dwalk(ta, ta + p.sun * m.dm[ro + h], p);
    }
    return [eH, eW];
  }
  // cumulative strain (degC min) of route r over the week; vis = visits() or [] for staying home
  function simulate(m, p, tin, r, vis, trace, eqs) {
    const n = m.H * SPD, [eH, eW] = eqs || equilibria(m, p, tin, r);
    let tc = eH[0], s = 0, vi = 0;
    const eqC = rest(p.centerT, p), kr = STEP / p.tau, kw = STEP / p.tauWalk, thr = p.thr;
    for (let k = 0; k < n; k++) {
      const h = (k / SPD) | 0;
      while (vi < vis.length && k >= vis[vi][3]) vi++;
      if (vi < vis.length && k >= vis[vi][0]) {
        const v = vis[vi];
        if (k >= v[1] && k < v[2]) tc += kr * (eqC - tc); else tc += kw * (eW[h] - tc);
      } else tc += kr * (eH[h] - tc);
      if (tc > thr) s += (tc - thr) * STEP;
      if (trace) trace.push(tc);
    }
    return s;
  }

  // as simulate(), but the strain of each day goes into out[d] (Float64Array of m.H / 24)
  function simulateDays(m, p, tin, r, vis, eqs, out) {
    const n = m.H * SPD, [eH, eW] = eqs || equilibria(m, p, tin, r);
    let tc = eH[0], vi = 0;
    const eqC = rest(p.centerT, p), kr = STEP / p.tau, kw = STEP / p.tauWalk, thr = p.thr;
    out.fill(0);
    for (let k = 0; k < n; k++) {
      const h = (k / SPD) | 0;
      while (vi < vis.length && k >= vis[vi][3]) vi++;
      if (vi < vis.length && k >= vis[vi][0]) {
        const v = vis[vi];
        if (k >= v[1] && k < v[2]) tc += kr * (eqC - tc); else tc += kw * (eW[h] - tc);
      } else tc += kr * (eH[h] - tc);
      if (tc > thr) out[(h / 24) | 0] += (tc - thr) * STEP;
    }
    return out;
  }

  // break-even home temperature (cc84 / biophys_jos3.breakeven), one route, one day index, departure d0
  function netB(T, ta, tm, wSteps, dwSteps, p) {
    const nW = 72, tc0 = rest(T, p);
    let tc = tc0, stay = 0, go = 0;
    for (let k = 0; k < nW; k++) stay += Math.max(0, tc - p.thr) * STEP;   // home equilibrium is constant
    const eqW = rest(ta, p) + dwalk(ta, tm, p), eqC = rest(p.centerT, p), eqH = tc0;
    tc = tc0;
    for (let k = 0; k < nW; k++) {
      let eq, t = p.tau;
      if (k < wSteps || (k >= wSteps + dwSteps && k < 2 * wSteps + dwSteps)) { eq = eqW; t = p.tauWalk; }
      else if (k < wSteps + dwSteps) eq = eqC;
      else eq = eqH;
      tc += STEP / t * (eq - tc); go += Math.max(0, tc - p.thr) * STEP;
    }
    return stay - go;
  }
  // first grid index 0..n with pred true; bisection assumes the net benefit rises with home temperature
  function firstPositive(pred, n, linear) {
    if (linear) { for (let i = 0; i <= n; i++) if (pred(i)) return i; return -1; }
    if (!pred(n)) return -1;
    let lo = -1, hi = n;
    while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (pred(mid)) hi = mid; else lo = mid; }
    return hi;
  }
  function tstarRoute(m, p, r, d0, days, linear) {
    const wmin = m.net_m[r] / p.speed / 60, w5 = Math.max(5, Math.round(wmin / 5) * 5);
    const ws = Math.round(w5 / STEP), dw = Math.trunc(p.dwell * 60 / STEP);
    const hA = Math.round(d0) - 7, hB = Math.min(Math.round(d0) + 2, 19) - 7;
    let sum = 0, cnt = 0;
    for (const d of days) {
      const ia = (r * 7 + d) * 13 + hA, ib = (r * 7 + d) * 13 + hB;
      const ta = (m.tah[ia] + m.tah[ib]) / 2, tmr = (m.tmh[ia] + m.tmh[ib]) / 2;
      const tm = ta + p.sun * (tmr - ta);
      const i = firstPositive(i => netB(24 + 0.25 * i, ta, tm, ws, dw, p) > 0, 64, linear);
      if (i >= 0) { sum += 24 + 0.25 * i; cnt++; }
    }
    return cnt ? sum / cnt : NaN;
  }

  function median(a) {
    const b = a.filter(x => !isNaN(x)).sort((x, y) => x - y);
    if (!b.length) return NaN;
    const h = b.length / 2; return b.length % 2 ? b[(h) | 0] : (b[h - 1] + b[h]) / 2;
  }
  function wquant(x, w, q) {
    const o = Array.from(x.keys()).sort((i, j) => x[i] - x[j]);
    let tot = 0; for (const i of o) tot += w[i];
    let c = 0; const cs = [], xs = [];
    for (const i of o) { c += w[i]; cs.push(c / tot); xs.push(x[i]); }
    return interp(q, cs, xs);
  }

  // full run: per-route and per-NTA results
  function run(m, p, opts) {
    opts = opts || {};
    const tin = indoor(m, p), R = m.R;
    const stay = new Float64Array(R), go = new Float64Array(R), rem = new Float64Array(R), nvis = new Int32Array(R);
    for (let r = 0; r < R; r++) {
      const eqs = equilibria(m, p, tin, r);
      stay[r] = simulate(m, p, tin, r, [], null, eqs);
      const v = visits(m, p, r); nvis[r] = v.length;
      go[r] = simulate(m, p, tin, r, v, null, eqs);
      rem[r] = 100 * (stay[r] - go[r]) / Math.max(stay[r], 1e-9);
    }
    let sw = 0, ss = 0, sg = 0, harm = 0;
    for (let r = 0; r < R; r++) { sw += m.pop[r]; ss += m.pop[r] * stay[r]; sg += m.pop[r] * (stay[r] - go[r]); if (rem[r] < 0) harm += m.pop[r]; }
    const res = { tin, stay, go, rem, nvis, citywide: 100 * sg / ss, harmed: 100 * harm / sw,
                  homeStrain: ss / sw, median: wquant(rem, m.pop, 0.5) };
    if (opts.tstar !== false) {
      const ts = new Float64Array(R), days = opts.days || [1, 2, 3];
      for (let r = 0; r < R; r++) ts[r] = tstarRoute(m, p, r, opts.d0 != null ? opts.d0 : p.start, days, opts.linear);
      res.tstar = ts;
    }
    // per NTA
    const by = {};
    for (let r = 0; r < R; r++) (by[m.nta[r]] = by[m.nta[r]] || []).push(r);
    res.nta = {};
    for (const k in by) {
      const rs = by[k]; let w = 0, s1 = 0, s2 = 0, wm = 0, hm = 0;
      for (const r of rs) {
        w += m.pop[r]; s1 += m.pop[r] * stay[r]; s2 += m.pop[r] * (stay[r] - go[r]);
        wm += m.pop[r] * m.net_m[r] / p.speed / 60; if (rem[r] < 0) hm += m.pop[r];
      }
      res.nta[k] = { routes: rs, pop: w, share: s1 > 0 ? 100 * s2 / s1 : NaN, stay: w ? s1 / w : NaN,
                     walk: w ? wm / w : NaN, harmed: w ? 100 * hm / w : NaN,
                     tstar: res.tstar ? median(rs.map(r => res.tstar[r])) : NaN };
    }
    return res;
  }

  root.CCP = { DEFAULTS, STEP, SPD, unpack, indoor, visits, simulate, simulateDays, equilibria, tstarRoute, run, rest, dwalk, median, wquant };
})(typeof window !== "undefined" ? window : globalThis);
