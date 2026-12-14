"""
01_layered_firn.py
==================
A 10-day melt pulse (20 mm/day of meltwater, then 10 days without melt) percolates through 3 m of temperate
firn (0 °C, no refreezing), in three columns:
  A. homogeneous firn: 450 kg/m3, grains 1 mm
  B. capillary barrier: fine firn (450 kg/m3, 0.4 mm) down to 1.2 m over coarse firn (450 kg/m3, 2 mm)
  C. ice layer: homogeneous firn with a 10 cm ice layer at 1.2 m (Ks = 1e-8 m/s, about 1 mm/day)
Each column is run with the Richards equation and with a gravity-only scheme that neglects capillarity, as
intermediate-complexity firn models do. Checks: steady infiltration against K(theta) = q, water balance, grid.

Output: results/01_layered_firn.json and .npz, figures/01_layered_firn.png
"""
import json
import time
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from firn import Column, gravity_only, layer, richards

ROOT = Path(__file__).resolve().parent
DZ = 0.01
MELT = 20e-3 / 86400          # m/s
T_MELT, T_END = 10 * 86400, 20 * 86400
FIRN = layer(450, 1e-3)
COLUMNS = {
    "A. Homogeneous firn": [(3.0, FIRN)],
    "B. Fine over coarse firn": [(1.2, layer(450, 0.4e-3)), (1.8, layer(450, 2e-3))],
    "C. Ice layer at 1.2 m": [(1.2, FIRN), (0.1, dict(FIRN, ks=1e-8, theta_s=0.9 * (1 - 870 / 917))), (1.7, FIRN)],
}


def melt(t):
    return MELT if t <= T_MELT else 0.0


def metrics(col, r):
    th = r["theta"]
    t = r["t"] / 86400
    above = col.z < 1.2
    stored_above = (th[:, above] - th[0, above]).sum(axis=1) * DZ * 1e3        # mm
    arr = np.flatnonzero(r["q_bot"] > 0.5 * MELT)
    return dict(arrival_day=float(t[arr[0]]) if arr.size else None,
                stored_above_1p2m_at_day10_mm=float(np.interp(10, t, stored_above)),
                outflow_mm=float(r["cum_out"] * 1e3), inflow_mm=float(r["cum_in"] * 1e3),
                balance_error_mm=float(r["balance_error"] * 1e3), peak_theta=float(th.max()))


def main():
    res, store = {"checks": {}}, {}
    # check: steady infiltration, deep water content where K(theta) = melt rate
    col = Column([(3.0, FIRN)], DZ)
    r = richards(col, lambda t: MELT, 10 * 86400)
    se = brentq(lambda s: col.k_se(np.array([s]), slice(0, 1))[0] - MELT, 1e-12, 1)
    exact = col.theta_r[0] + (col.theta_s[0] - col.theta_r[0]) * se
    res["checks"]["steady theta at 1.5 m (Richards, exact)"] = [float(r["theta"][-1][150]), float(exact)]
    for name, layers in COLUMNS.items():
        col = Column(layers, DZ)
        for model, fn in (("richards", richards), ("gravity", lambda c, m, t: gravity_only(c, m, t, q_ref=MELT))):
            t0 = time.time()
            r = fn(col, melt, T_END)
            m = metrics(col, r)
            res[f"{name} | {model}"] = m
            store[f"{name}|{model}|t"] = r["t"]
            store[f"{name}|{model}|theta"] = r["theta"]
            store[f"{name}|{model}|q"] = r["q_bot"]
            print(f"{name:26s} {model:8s} arrival {m['arrival_day']} d, stored above 1.2 m at day 10 "
                  f"{m['stored_above_1p2m_at_day10_mm']:.1f} mm, out {m['outflow_mm']:.1f} of {m['inflow_mm']:.0f} mm, "
                  f"peak theta {m['peak_theta']:.3f}, balance {m['balance_error_mm']:.1e} mm ({time.time() - t0:.0f} s)")
    # grid check on the capillary barrier
    col2 = Column(COLUMNS["B. Fine over coarse firn"], DZ / 2)
    DZb = DZ
    r2 = richards(col2, melt, T_END)
    arr = np.flatnonzero(r2["q_bot"] > 0.5 * MELT)
    res["checks"]["capillary barrier arrival day, dz = 0.5 cm"] = float(r2["t"][arr[0]] / 86400) if arr.size else None
    (ROOT / "results").mkdir(exist_ok=True)
    json.dump(res, open(ROOT / "results" / "01_layered_firn.json", "w"), indent=1)
    np.savez_compressed(ROOT / "results" / "01_layered_firn.npz", **store)
    print(json.dumps(res["checks"], indent=1))


if __name__ == "__main__":
    main()
