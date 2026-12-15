/* test_live.js -- check of the live pipeline (weather.js + model.js) against the paper's inputs.
   Fetches Open-Meteo ERA5 for 20-21 July 2022 and compares route Ta and Tmrt - Ta with the paper's
   Mesonet-forced values (data/ccp_webmap_data.js, local only), and the forecast for this week.
   Run: node test_live.js */
globalThis.window = globalThis;
require("./data/ccp_live_static.js"); require("./model.js"); require("./weather.js");
const S = CCP_STATIC, C = CCP, W = CCPW;
const fs = require("fs");

(async () => {
  W.prepStatic(S);
  const days = ["2022-07-20", "2022-07-21"], SPIN = 5;
  let t0 = Date.now();
  const wx = await W.fetchWeather({ kind: "hist", start: days[0], end: days[1] }, SPIN);
  console.log("local 13:00 on " + days[0] + " = " + new Date(wx.utcMs[(SPIN) * 24 + 13]).toISOString());
  console.log(`ERA5 fetch ${Date.now() - t0} ms, ${wx.time.length} h from ${wx.time[0]}`);
  t0 = Date.now();
  const M = W.build(S, wx, SPIN, 2);
  console.log(`build ${Date.now() - t0} ms; days ${M.days}, heat index max ${M.hiMax.map(Math.round)} F, activation ${M.act}`);

  if (fs.existsSync("./data/ccp_webmap_data.js")) {          // paper inputs (Mesonet field), local only
    require("./data/ccp_webmap_data.js");
    const D = CCP_DATA, P0 = C.unpack(D), di = D.meta.days.indexOf(days[0]);
    for (const h of [10, 13, 16]) {
      let bt = 0, bm = 0, am = 0, n = 0;
      for (let d = 0; d < 2; d++) for (let r = 0; r < M.R; r++) {
        const a = M.ta[r * M.H + d * 24 + h], b = P0.ta[r * P0.H + (di + d) * 24 + h];
        const am_ = M.dm[r * M.H + d * 24 + h], bm_ = P0.dm[r * P0.H + (di + d) * 24 + h];
        bt += a - b; bm += am_ - bm_; am += bm_; n++;
      }
      console.log(`  ${h}:00  Ta bias ${(bt / n).toFixed(2)} K;  Tmrt-Ta bias ${(bm / n).toFixed(2)} K (paper mean ${(am / n).toFixed(1)} K)`);
    }
  }
  // day results as the page computes them
  const P = Object.assign({}, C.DEFAULTS), tin = C.indoor(M, P), nd = 2, tmp = new Float64Array(nd);
  t0 = Date.now();
  let ss = [0, 0], sg = [0, 0];
  for (let r = 0; r < M.R; r++) {
    const e = C.equilibria(M, P, tin, r);
    C.simulateDays(M, P, tin, r, [], e, tmp); const st = Array.from(tmp);
    for (let h = 7; h <= 17; h++) { const q = Object.assign({}, P, { start: h }); C.simulateDays(M, q, tin, r, C.visits(M, q, r), e, tmp); }
    const q = Object.assign({}, P, { start: 13 }); C.simulateDays(M, q, tin, r, C.visits(M, q, r), e, tmp);
    for (let d = 0; d < nd; d++) { ss[d] += M.pop[r] * st[d]; sg[d] += M.pop[r] * (st[d] - tmp[d]); }
  }
  console.log(`12 departures x ${M.R} routes x 2 days: ${Date.now() - t0} ms; citywide change at 13:00, 2 h: ${ss.map((s, d) => (100 * sg[d] / s).toFixed(1) + "%").join(", ")}`);

  const wf = await W.fetchWeather({ kind: "live", ahead: 7 }, SPIN), Mf = W.build(S, wf, SPIN, 8);
  console.log(`forecast: ${Mf.days[0]}..${Mf.days[7]}; high ${Mf.tmax.map(x => Math.round(x * 9 / 5 + 32))} F; activation ${Mf.act.filter(Boolean).length} days`);
})().catch(e => { console.error(e); process.exit(1); });
