"""cc122_webmap_live_data.py -- static inputs for the live cooling-center map (webmap/index.html), which
pulls hourly weather (air temperature, humidity, global radiation) from Open-Meteo in the browser.

Contains no weather data, so nothing here derives from NYS Mesonet:
  - per route: NTA, population weight, network distance, destination center, home index, origin and
    midpoint (WGS84), route-mean SVF, and the building horizon of its points as quantiles per
    5-degree azimuth (from cc121), so the browser gets the route's sunlit fraction for any sun position;
  - per home origin (cc04): NTA and location;
  - per center: weekday opening hours (Cool Options) and location;
  - NTA polygons (WGS84, simplified); the cc82 Tmrt parameters;
  - past heat waves on which cooling centers would open: days meeting NYC's activation criterion
    (daily maximum >= 95 F on two consecutive days, or >= 100 F; cc89) in the DOHMH daily series.
Check: route sunlit fraction from the quantiles vs the exact cc94 shade on the 22 July 2022 sun path.
Writes webmap/data/ccp_live_static.js.
Run: C:/Python312/python.exe cc122_webmap_live_data.py   (after cc121)"""
import io, json, base64, contextlib
import numpy as np, pandas as pd, geopandas as gpd
from config import RAW, PROC, ROOT
import cc80_svf_shadow as sv

OUT = ROOT / "webmap" / "data"
K, AZ_STEP = 12, 5.0


def centres_hours():
    """Same order and parsing as cc95.site_hours / cc120."""
    d = json.load(open(RAW / "nyc_cool_options_all.geojson", encoding="utf-8"))
    f = [x for x in d["features"] if x["properties"].get("Space_type") in ("Cooling Center", "Other Indoor Cool Option")]
    cc = pd.read_csv(RAW / "cooling_centers_indoor.csv")
    wk = ["mon", "tue", "wed", "thu", "fri", "sat", "sun"]

    def to_h(s):
        try:
            t = pd.to_datetime(s); return t.hour + t.minute / 60
        except Exception:
            return None
    out = []
    for i, x in enumerate(f):
        p = x["properties"]; h = []
        for dd in wk:
            o, c = to_h(p.get(f"cc_{dd}_open1")), to_h(p.get(f"cc_{dd}_close1"))
            h.append([o, c] if o is not None and c is not None else None)
        out.append(dict(lat=round(float(cc.lat[i]), 5), lon=round(float(cc.lon[i]), 5),
                        name=str(p.get("Facility_name") or ""), addr=str(p.get("Address") or ""), hours=h))
    return out


def heat_events():
    import glob
    h = pd.concat([pd.read_csv(f) for f in glob.glob(str(RAW / "edheat*.csv"))]).drop_duplicates("END_DATE")
    h["date"] = pd.to_datetime(h.END_DATE).dt.date
    s = h.set_index("date").MAX_DAILY_TEMP.sort_index(); dates = list(s.index); ev = []
    for i, dd in enumerate(dates):
        v = s[dd]; prev = s[dates[i - 1]] if i else 0; nxt = s[dates[i + 1]] if i + 1 < len(dates) else 0
        if v >= 100 or (v >= 95 and (prev >= 95 or nxt >= 95)):
            if ev and (pd.Timestamp(dd) - pd.Timestamp(ev[-1]["days"][-1])).days == 1: ev[-1]["days"].append(str(dd)); ev[-1]["hi"].append(int(v))
            else: ev.append(dict(days=[str(dd)], hi=[int(v)]))
    return ev[::-1]                                   # newest first


def nta_features():
    from cc83_route_geometry import NTA_SHP
    nta = gpd.read_file(NTA_SHP).to_crs(2263)
    nta["geometry"] = nta.geometry.simplify(60)
    nta = nta.to_crs(4326)
    feats = []
    for r in nta.itertuples():
        g = json.loads(gpd.GeoSeries([r.geometry]).to_json())["features"][0]["geometry"]
        def rnd(c):
            return [rnd(x) for x in c] if isinstance(c[0], list) else [round(c[0], 5), round(c[1], 5)]
        g["coordinates"] = rnd(g["coordinates"])
        feats.append(dict(type="Feature", geometry=g,
                          properties=dict(nta=r.nta2020, name=getattr(r, "ntaname", ""), boro=getattr(r, "boroname", ""))))
    return feats


def main():
    with contextlib.redirect_stdout(io.StringIO()):
        from cc04_citywide import load_origins
        org_n = load_origins().reset_index(drop=True)
    from cc09_coverage_gap import G_INT, G_SOL
    org = pd.read_csv(PROC / "route_origins_net.csv")
    pts = pd.read_csv(PROC / "route_points_net.csv")
    hz = np.load(PROC / "route_horizon_net.npz")
    beta = hz["beta_halfdeg"].astype(np.float32) / 2.0                 # degrees, points x 180 (2-degree rays)
    assert (hz["route"] == pts.route.to_numpy()).all()
    R = len(org); ridx = pts.route.to_numpy(); npts = np.bincount(ridx, minlength=R)
    svf = np.where(npts > 0, np.bincount(ridx, pts.svf.to_numpy(), minlength=R) / np.maximum(npts, 1), -1.0)

    # horizon at 5-degree azimuths (linear on the circle, as cc80 beta_at), then K quantiles per route
    az2 = np.r_[hz["az"], 360.0]; b2 = np.c_[beta, beta[:, :1]]
    azq = np.arange(0, 360, AZ_STEP)
    j = np.searchsorted(az2, azq, side="right") - 1; t = (azq - az2[j]) / (az2[j + 1] - az2[j])
    bq = b2[:, j] * (1 - t) + b2[:, j + 1] * t                       # points x 72
    probs = (np.arange(K) + 0.5) / K
    q = np.zeros((R, len(azq), K), np.uint8)
    order = np.argsort(ridx, kind="stable"); starts = np.r_[0, np.cumsum(npts)]
    for r in range(R):
        if npts[r] == 0: continue
        sel = order[starts[r]:starts[r + 1]]
        q[r] = np.clip(np.round(np.quantile(bq[sel], probs, axis=0).T * 2), 0, 180).astype(np.uint8)

    # check: sunlit fraction from the quantiles vs the exact shade on the 2022 sun path
    z = np.load(PROC / "route_shade_net.npz", allow_pickle=True)
    exact = np.stack([np.bincount(ridx, (~z["shade"][:, k]).astype(float), minlength=R) / np.maximum(npts, 1)
                      for k in range(len(z["sun_el"]))], 1)
    def frac(r, az, el):
        if el <= 0: return 0.0
        i = az / AZ_STEP; i0 = int(np.floor(i)) % len(azq); i1 = (i0 + 1) % len(azq); w = i - np.floor(i)
        qq = (q[r, i0] * (1 - w) + q[r, i1] * w) / 2.0                    # degrees, ascending
        return float(np.interp(el, np.r_[0, qq, 90], np.r_[0, probs, 1])) if True else 0
    ok = npts > 0; err = []
    for k, (a, e) in enumerate(zip(z["sun_az"], z["sun_el"])):
        if e < 5: continue
        approx = np.array([frac(r, a, e) for r in np.where(ok)[0]])
        err.append(approx - exact[ok, k])
    err = np.concatenate(err)
    print(f"route sunlit fraction, quantiles vs exact (sun > 5 deg): bias {err.mean():+.3f}, MAE {np.abs(err).mean():.3f}")

    par = pd.read_csv(PROC / "mrt_params.csv", index_col=0).iloc[:, 0]
    to4326 = lambda x, y: gpd.GeoSeries(gpd.points_from_xy(x, y), crs=sv.CRS_M).to_crs(4326)
    o = to4326(org.x, org.y); m = to4326((org.x + org.dx) / 2, (org.y + org.dy) / 2)
    nidx = pd.Series(range(len(org_n)), index=org_n.nta2020)
    rnd = lambda a, k=5: np.round(np.asarray(a, float), k).tolist()
    data = dict(
        meta=dict(G_INT=G_INT, G_SOL=G_SOL, c_g=float(par["c_g"]), c_w=float(par["c_w"]),
                  tau_g=float(par["tau_g"]), tau_w=float(par["tau_w"]), K=K, az_step=AZ_STEP,
                  note="No weather data inside; the browser fetches it from Open-Meteo."),
        routes=dict(n=R, nta=org.nta.tolist(), pop=rnd(org.pop_w, 2), net_m=rnd(org.net_m, 1),
                    dest=org.dest.astype(int).tolist(), home=nidx.reindex(org.nta).fillna(0).astype(int).tolist(),
                    lat=rnd(o.y), lon=rnd(o.x), mlat=rnd(m.y), mlon=rnd(m.x), svf=rnd(svf, 3),
                    horizon=base64.b64encode(q.tobytes()).decode()),
        homes=dict(n=len(org_n), nta=org_n.nta2020.tolist(), lat=rnd(org_n["lat"]), lon=rnd(org_n["lon"])),
        centres=centres_hours(), nta=dict(type="FeatureCollection", features=nta_features()), events=heat_events())
    js = "window.CCP_STATIC = " + json.dumps(data, separators=(",", ":")) + ";\n"
    (OUT / "ccp_live_static.js").write_text(js, encoding="utf-8")
    print(f"routes {R} ({(npts == 0).sum()} without points), homes {len(org_n)}, centres {len(data['centres'])}; "
          f"{len(js)/1e6:.1f} MB -> {OUT / 'ccp_live_static.js'}")


if __name__ == "__main__":
    main()
