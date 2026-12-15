/* weather.js -- builds the model inputs (CCP.* in model.js) from hourly weather.
   Weather: Open-Meteo (temperature_2m, relative_humidity_2m, shortwave_radiation), a 3 x 3 grid over NYC.
   Route Tmrt: cc82 standing-person model with route-mean SVF and the route's sunlit fraction from its
   building horizon (cc121/cc122), 10-min sun steps, surface heat storage as cc84. Runs in Node too. */
(function (root) {
  "use strict";
  const LATS = [40.56, 40.70, 40.84], LONS = [-74.14, -73.96, -73.80];
  const PTS = []; for (const la of LATS) for (const lo of LONS) PTS.push([la, lo]);
  const CITY = [40.70, -73.94];
  const VARS = "temperature_2m,relative_humidity_2m,shortwave_radiation";
  const SIG = 5.67e-8, A_K = 0.70, E_P = 0.97, E_G = 0.95, E_W = 0.90, ALB_G = 0.15, ALB_W = 0.20;
  const D2R = Math.PI / 180;

  // ---------- weather download ----------
  // Open-Meteo applies one UTC offset to a whole local-time series (no DST switch), so the series is
  // fetched in UTC and moved to New York local time here. Radiation is the mean of the preceding hour,
  // so local hour [h, h+1) takes the value stamped at its end.
  const addDays = (ds, n) => new Date(Date.parse(ds + "T12:00:00Z") + n * 864e5).toISOString().slice(0, 10);
  const nyFmt = typeof Intl !== "undefined" ? new Intl.DateTimeFormat("en-US", { timeZone: "America/New_York", hourCycle: "h23",
    year: "numeric", month: "2-digit", day: "2-digit", hour: "2-digit", minute: "2-digit" }) : null;
  function nyOffsetMs(ms) {                         // local - UTC, in ms (e.g. -4 h in summer)
    const p = {}; for (const x of nyFmt.formatToParts(new Date(ms))) p[x.type] = x.value;
    return Date.UTC(+p.year, +p.month - 1, +p.day, +p.hour, +p.minute) - Math.floor(ms / 6e4) * 6e4;
  }
  const nyToday = () => new Date(Date.now() + nyOffsetMs(Date.now())).toISOString().slice(0, 10);
  function url(mode, first, last) {
    const q = `latitude=${PTS.map(p => p[0]).join(",")}&longitude=${PTS.map(p => p[1]).join(",")}&hourly=${VARS}&timezone=GMT`;
    const host = mode.kind === "live" ? "https://api.open-meteo.com/v1/forecast" : "https://archive-api.open-meteo.com/v1/archive";
    return `${host}?${q}&start_date=${addDays(first, -1)}&end_date=${addDays(last, 1)}`;
  }
  /* Returns hourly weather on New York local hours for local days first..last, where first = start - spin. */
  async function fetchWeather(mode, spin) {
    const start = mode.kind === "live" ? nyToday() : mode.start, end = mode.kind === "live" ? addDays(start, mode.ahead) : mode.end;
    const first = addDays(start, -spin), r = await fetch(url(mode, first, end));
    if (!r.ok) throw new Error(`Open-Meteo ${r.status}`);
    const j = await r.json(), a = Array.isArray(j) ? j : [j], ut = a[0].hourly.time, t0 = Date.parse(ut[0] + ":00Z");
    const nDays = Math.round((Date.parse(end) - Date.parse(first)) / 864e5) + 1, n = nDays * 24;
    const out = { time: [], utcMs: [], ta: a.map(() => []), rh: a.map(() => []), g: a.map(() => []) };
    for (let d = 0; d < nDays; d++) {
      const ds = addDays(first, d);
      for (let h = 0; h < 24; h++) {
        const loc = Date.parse(`${ds}T${String(h).padStart(2, "0")}:00:00Z`);          // local clock read as UTC
        const utc = loc - nyOffsetMs(loc - nyOffsetMs(loc)), j0 = Math.round((utc - t0) / 36e5);
        out.time.push(`${ds}T${String(h).padStart(2, "0")}:00`); out.utcMs.push(utc);
        a.forEach((x, p) => {
          const v = (arr, k) => { const y = arr[Math.max(0, Math.min(arr.length - 1, k))]; return y == null ? NaN : y; };
          out.ta[p].push(v(x.hourly.temperature_2m, j0)); out.rh[p].push(v(x.hourly.relative_humidity_2m, j0));
          out.g[p].push(v(x.hourly.shortwave_radiation, j0 + 1));
        });
      }
    }
    if (out.time.length !== n) throw new Error("weather series length");
    return out;
  }

  // ---------- sun position (NOAA, as cc80.solar_position) ----------
  function sunPos(ms, lat, lon) {
    const jd = ms / 864e5 + 2440587.5, jc = (jd - 2451545) / 36525;
    const gml = ((280.46646 + jc * (36000.76983 + jc * 0.0003032)) % 360 + 360) % 360;
    const gma = 357.52911 + jc * (35999.05029 - 0.0001537 * jc), ecc = 0.016708634 - jc * (0.000042037 + 0.0000001267 * jc);
    const ma = gma * D2R;
    const ceq = Math.sin(ma) * (1.914602 - jc * (0.004817 + 0.000014 * jc)) + Math.sin(2 * ma) * (0.019993 - 0.000101 * jc) + Math.sin(3 * ma) * 0.000289;
    const omega = 125.04 - 1934.136 * jc, appLong = gml + ceq - 0.00569 - 0.00478 * Math.sin(omega * D2R);
    const meanObl = 23 + (26 + (21.448 - jc * (46.815 + jc * (0.00059 - jc * 0.001813))) / 60) / 60, obl = meanObl + 0.00256 * Math.cos(omega * D2R);
    const decl = Math.asin(Math.sin(obl * D2R) * Math.sin(appLong * D2R));
    const y = Math.tan(obl * D2R / 2) ** 2, l0 = gml * D2R;
    const eot = 4 / D2R * (y * Math.sin(2 * l0) - 2 * ecc * Math.sin(ma) + 4 * ecc * y * Math.sin(ma) * Math.cos(2 * l0) - 0.5 * y * y * Math.sin(4 * l0) - 1.25 * ecc * ecc * Math.sin(2 * ma));
    const d = new Date(ms), minutes = d.getUTCHours() * 60 + d.getUTCMinutes() + d.getUTCSeconds() / 60;
    const tst = ((minutes + eot + 4 * lon) % 1440 + 1440) % 1440, ha = tst / 4 < 0 ? tst / 4 + 180 : tst / 4 - 180;
    const la = lat * D2R, cz = Math.max(-1, Math.min(1, Math.sin(la) * Math.sin(decl) + Math.cos(la) * Math.cos(decl) * Math.cos(ha * D2R)));
    const zen = Math.acos(cz) / D2R; let el = 90 - zen;
    const te = Math.tan(Math.max(-0.575, Math.min(89.9, el)) * D2R);
    const refr = el > 85 ? 0 : el > 5 ? 58.1 / te - 0.07 / te ** 3 + 0.000086 / te ** 5 : el > -0.575 ? 1735 + el * (-518.2 + el * (103.4 + el * (-12.79 + el * 0.711))) : -20.772 / te;
    el += refr / 3600;
    const azr = Math.acos(Math.max(-1, Math.min(1, (Math.sin(la) * cz - Math.sin(decl)) / (Math.cos(la) * Math.sin(zen * D2R) + 1e-12)))) / D2R;
    const az = ha > 0 ? (azr + 180) % 360 : (540 - azr) % 360;
    return [az, el];
  }

  // ---------- cc82 Tmrt ----------
  function erbs(g, el, doy) {
    const sinh = Math.sin(Math.max(0, Math.min(90, el)) * D2R), i0 = 1367 * (1 + 0.033 * Math.cos(2 * Math.PI * doy / 365));
    const kt = Math.max(0, Math.min(1, sinh > 0.02 ? g / (i0 * Math.max(sinh, 0.02)) : 0));
    const kd = kt <= 0.22 ? 1 - 0.09 * kt : kt <= 0.80 ? 0.9511 - 0.1604 * kt + 4.388 * kt ** 2 - 16.638 * kt ** 3 + 12.336 * kt ** 4 : 0.165;
    const d = sinh > 0.02 ? kd * g : g, ib = sinh > 0.05 ? (g - d) / Math.max(sinh, 0.05) : 0;
    return [d, Math.max(0, Math.min(1100, ib))];
  }
  // NWS heat index (Rothfusz regression with the Steadman form below 80 F), in F
  function heatIndexF(tc, rh) {
    const T = tc * 9 / 5 + 32, s = 0.5 * (T + 61 + (T - 68) * 1.2 + rh * 0.094);
    if ((s + T) / 2 < 80) return s;
    let hi = -42.379 + 2.04901523 * T + 10.14333127 * rh - 0.22475541 * T * rh - 6.83783e-3 * T * T - 5.481717e-2 * rh * rh
      + 1.22874e-3 * T * T * rh + 8.5282e-4 * T * rh * rh - 1.99e-6 * T * T * rh * rh;
    if (rh < 13 && T >= 80 && T <= 112) hi -= ((13 - rh) / 4) * Math.sqrt((17 - Math.abs(T - 95)) / 17);
    else if (rh > 85 && T >= 80 && T <= 87) hi += ((rh - 85) / 10) * ((87 - T) / 5);
    return hi;
  }
  const lSky = (ta, rh) => { const e = rh / 100 * 6.112 * Math.exp(17.67 * ta / (ta + 243.5)), tk = ta + 273.15; return 1.24 * (e / tk) ** (1 / 7) * SIG * tk ** 4; };
  function mrt(ta, rh, g, el, s, svf, d, ib, kgrS, gS, cg, cw) {
    const elc = Math.max(0, Math.min(90, el));
    const kGr = d * svf + s * ib * Math.sin(elc * D2R), kUp = d * svf + (1 - svf) * ALB_W * 0.5 * g, kDn = ALB_G * kGr;
    const tg = ta + cg * kgrS / 1000 + 273.15, tw = ta + cw * gS / 1000 + 273.15;
    const ls = lSky(ta, rh), lw = E_W * SIG * tw ** 4, lUp = svf * ls + (1 - svf) * lw, lDn = E_G * SIG * tg ** 4;
    const fp = el > 0 ? 0.308 * Math.cos(elc * (1 - elc * elc / 48402) * D2R) : 0;
    const bh = Math.acos(Math.sqrt(Math.max(0, Math.min(1, svf)))), psi = (Math.PI / 2 - bh - Math.sin(bh) * Math.cos(bh)) / Math.PI;
    const kSide = d * psi + (0.5 - psi) * ALB_W * 0.5 * g + 0.5 * kDn, lSide = psi * ls + (0.5 - psi) * lw + 0.5 * lDn;
    const sStr = A_K * (0.06 * kUp + 0.06 * kDn + 0.88 * kSide) + E_P * (0.06 * lUp + 0.06 * lDn + 0.88 * lSide) + A_K * fp * ib * s;
    return (sStr / (E_P * SIG)) ** 0.25 - 273.15;
  }

  // sunlit fraction of route r for sun (az, el) from its horizon quantiles (cc122)
  function sunlit(S, r, az, el) {
    if (el <= 0) return 0;
    const K = S.meta.K, NA = 360 / S.meta.az_step, i = az / S.meta.az_step, i0 = Math.floor(i) % NA, i1 = (i0 + 1) % NA, w = i - Math.floor(i);
    const base = r * NA * K, q = S.hz;
    let prevX = 0, prevY = 0;
    for (let k = 0; k <= K; k++) {
      const x = k < K ? (q[base + i0 * K + k] * (1 - w) + q[base + i1 * K + k] * w) / 2 : 90, y = k < K ? (k + 0.5) / K : 1;
      if (x >= el) return x > prevX ? prevY + (y - prevY) * (el - prevX) / (x - prevX) : prevY;
      prevX = x; prevY = y;
    }
    return 1;
  }

  const nearest = (lat, lon) => { let b = 0, bd = 1e9; PTS.forEach((p, i) => { const d = (p[0] - lat) ** 2 + ((p[1] - lon) * 0.76) ** 2; if (d < bd) { bd = d; b = i; } }); return b; };
  function prepStatic(S) {
    if (S.hz) return S;
    const bin = typeof atob === "function" ? atob(S.routes.horizon) : Buffer.from(S.routes.horizon, "base64").toString("binary");
    S.hz = Uint8Array.from(bin, c => c.charCodeAt(0));
    S.rPt = S.routes.mlat.map((la, i) => nearest(la, S.routes.mlon[i]));
    S.hPt = S.homes.lat.map((la, i) => nearest(la, S.homes.lon[i]));
    return S;
  }

  /* Build the model object for display days [first, first + nDays) of the weather series, with `spin`
     days of indoor spin-up before them. Hours are local; series start at local midnight. */
  function build(S, wx, spin, nDays) {
    prepStatic(S);
    const R = S.routes.n, NHo = S.homes.n, H = nDays * 24, NH = (spin + nDays) * 24, off0 = wx.time.length - NH;
    if (off0 < 0) throw new Error("weather series too short");
    const m = {
      R, H, NH, NHo, ta: new Float64Array(R * H), dm: new Float64Array(R * H), fout: new Float64Array(NHo * NH),
      pop: Float64Array.from(S.routes.pop), net_m: Float64Array.from(S.routes.net_m), dest: Int32Array.from(S.routes.dest),
      home: Int32Array.from(S.routes.home), nta: S.routes.nta, centres: S.centres, days: [], dow0: [], tmax: [], gmax: []
    };
    const STEP = 5, SPD = 12;
    m.open = S.centres.map(c => c.hours.map(oc => { const a = new Uint8Array(24 * SPD); if (oc) for (let k = 0; k < a.length; k++) { const g = k * STEP / 60; a[k] = g >= oc[0] && g < oc[1] ? 1 : 0; } return a; }));
    const at = (v, p, i) => { const x = wx[v][p][Math.max(0, Math.min(wx.time.length - 1, i))]; return x == null ? NaN : x; };
    for (let i = 0; i < NHo; i++) for (let k = 0; k < NH; k++) m.fout[i * NH + k] = at("ta", S.hPt[i], off0 + k);
    const d0 = off0 + spin * 24;
    // daily maximum heat index (median over the grid points) for every day incl. spin-up, then NYC's
    // activation criterion: >= 95 F on two consecutive days, or >= 100 F
    const hiDay = [];
    for (let d = -spin; d <= nDays; d++) {
      const per = PTS.map((_, p) => { let mx = -99; for (let h = 0; h < 24; h++) { const i = d0 + d * 24 + h; if (i >= 0 && i < wx.time.length) mx = Math.max(mx, heatIndexF(at("ta", p, i), at("rh", p, i))); } return mx; }).sort((a, b) => a - b);
      hiDay.push(per[(per.length - 1) >> 1]);
    }
    m.hiMax = []; m.act = [];
    for (let d = 0; d < nDays; d++) {
      const v = hiDay[d + spin], pv = hiDay[d + spin - 1], nx = hiDay[d + spin + 1];
      m.hiMax.push(v); m.act.push(v >= 100 || (v >= 95 && (pv >= 95 || nx >= 95)));
    }
    for (let d = 0; d < nDays; d++) {
      const t = wx.time[d0 + d * 24]; m.days.push(t.slice(0, 10));
      const dt = new Date(t.slice(0, 10) + "T12:00:00Z"); m.dow0.push((dt.getUTCDay() + 6) % 7);
      let tx = -99; for (let h = 0; h < 24; h++) for (let p = 0; p < PTS.length; p++) tx = Math.max(tx, at("ta", p, d0 + d * 24 + h));
      m.tmax.push(tx);
    }
    // route Ta, and Tmrt - Ta averaged over six 10-min sun steps per hour; storage carried from the spin-up start
    const cg = S.meta.c_g, cw = S.meta.c_w, ag = 1 - Math.exp(-(10 / 60) / S.meta.tau_g), aw = 1 - Math.exp(-(10 / 60) / S.meta.tau_w);
    const ke = new Float64Array(R), ge = new Float64Array(R), acc = new Float64Array(R);
    const svf = S.routes.svf;
    for (let k = 0; k < NH; k++) {
      const i = off0 + k, t = wx.time[i], ms0 = wx.utcMs[i];                                      // local hour start, UTC ms
      const doy = Math.floor((Date.parse(t.slice(0, 10) + "T00:00:00Z") - Date.parse(t.slice(0, 4) + "-01-01T00:00:00Z")) / 864e5) + 1;
      acc.fill(0);
      for (let s = 0; s < 6; s++) {
        const [az, el] = sunPos(ms0 + (5 + 10 * s) * 6e4, CITY[0], CITY[1]);
        for (let r = 0; r < R; r++) {
          const p = S.rPt[r], g = Math.max(0, at("g", p, i)) * (el > 0 ? 1 : 0);     // mean over this local hour (see fetchWeather)
          const ta = at("ta", p, i), rh = at("rh", p, i), sv = svf[r];
          if (sv < 0) continue;
          const [dif, ib] = erbs(g, el, doy), lit = sunlit(S, r, az, el);
          const kgr = dif * sv + lit * ib * Math.sin(Math.max(0, el) * D2R);
          ke[r] += ag * (kgr - ke[r]); ge[r] += aw * (g - ge[r]);
          if (k >= spin * 24) acc[r] += mrt(ta, rh, g, el, lit, sv, dif, ib, ke[r], ge[r], cg, cw);
        }
      }
      if (k < spin * 24) continue;
      const h = k - spin * 24;
      for (let r = 0; r < R; r++) {
        const ta = at("ta", S.rPt[r], i); m.ta[r * H + h] = ta;
        m.dm[r * H + h] = svf[r] < 0 ? 0 : Math.max(0, acc[r] / 6 - ta);
      }
    }
    return m;
  }

  root.CCPW = { PTS, nyToday, nyOffsetMs, fetchWeather, build, sunPos, erbs, mrt, sunlit, prepStatic, heatIndexF };
})(typeof window !== "undefined" ? window : globalThis);
