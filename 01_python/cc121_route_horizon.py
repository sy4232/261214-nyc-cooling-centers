"""cc121_route_horizon.py -- building horizon profile at every street-network route point, kept so the
web map can compute building shade for any sun position (any date), not only the 22 July 2022 sun path.

Same geometry as cc94 / cc83: cc80 Horizon, 2-degree rays to 250 m, from the cc94 route points.
Checks: SVF equals route_points_net.csv and shade on the 2022 sun path equals route_shade_net.npz.
Output: data/processed/route_horizon_net.npz  (beta: points x 180 azimuths, uint8 in 0.5-degree units)
Run: C:/Python312/python.exe cc121_route_horizon.py   (~40 min)"""
import time
import numpy as np, pandas as pd
import cc80_svf_shadow as sv
from config import PROC


def main():
    t0 = time.time()
    pts = pd.read_csv(PROC / "route_points_net.csv")
    z = np.load(PROC / "route_shade_net.npz", allow_pickle=True)
    H = sv.Horizon(sv.load_buildings(), step_deg=2.0)
    print(f"points {len(pts)}; buildings loaded ({time.time()-t0:.0f} s)", flush=True)
    beta = np.zeros((len(pts), len(H.az)), np.float32)
    for i, (x, y) in enumerate(zip(pts.x.to_numpy(), pts.y.to_numpy())):
        beta[i] = H.profile(x, y)
        if i % 2000 == 0:
            print(f"  {i}/{len(pts)}  {time.time()-t0:.0f} s", flush=True)
    svf = np.array([H.svf(b) for b in beta])
    print("max |SVF - route_points_net|:", float(np.abs(svf - pts.svf.to_numpy()).max()))
    sh = np.array([H.shaded(b, z["sun_az"], z["sun_el"]) for b in beta])
    print("shade agreement with route_shade_net.npz: %.4f%%" % (100 * (sh == z["shade"]).mean()))
    q = np.clip(np.round(np.degrees(beta) * 2), 0, 180).astype(np.uint8)
    np.savez_compressed(PROC / "route_horizon_net.npz", beta_halfdeg=q, az=H.az, route=pts.route.to_numpy())
    print(f"saved route_horizon_net.npz ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
