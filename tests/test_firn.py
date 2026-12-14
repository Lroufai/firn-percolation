"""Fast checks of firn.py: hydraulic parameters, steady infiltration and water balance."""
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from firn import Column, gravity_only, layer, richards  # noqa: E402

Q = 20e-3 / 86400  # 20 mm/day


def test_layer_parameters():
    p = layer(450, 1e-3)
    assert abs(p["alpha"] - 12.7) < 0.1          # 1/m, Yamaguchi et al. (2012)
    assert abs(p["n"] - 8.58) < 0.02
    assert abs(p["theta_s"] - 0.9 * (1 - 450 / 917)) < 1e-12
    assert abs(p["ks"] * 86400 - 1022) < 5       # m/day, Calonne et al. (2012) with r = d/2


def exact_theta(col):
    se = brentq(lambda s: col.k_se(np.array([s]), slice(0, 1))[0] - Q, 1e-12, 1)
    return col.theta_r[0] + (col.theta_s[0] - col.theta_r[0]) * se


def test_steady_infiltration_gravity_only():
    col = Column([(1.0, layer(450, 1e-3))], 0.01)
    r = gravity_only(col, lambda t: Q, 3 * 86400, q_ref=Q)
    assert abs(r["theta"][-1][50] - exact_theta(col)) < 1e-6
    assert abs(r["balance_error"]) < 1e-9


def test_richards_water_balance_and_steady_state():
    col = Column([(1.0, layer(450, 1e-3))], 0.02)
    r = richards(col, lambda t: Q, 3 * 86400)
    assert abs(r["balance_error"]) < 1e-4 * r["cum_in"]
    assert abs(r["theta"][-1][25] - exact_theta(col)) < 2e-4


def test_capillary_barrier_holds_water():
    col = Column([(0.4, layer(450, 0.4e-3)), (0.4, layer(450, 2e-3))], 0.02)
    melt = lambda t: Q
    rr = richards(col, melt, 2 * 86400)
    rg = gravity_only(col, melt, 2 * 86400, q_ref=Q)
    above = col.z < 0.4
    stored = lambda r: (r["theta"][-1, above] - r["theta"][0, above]).sum() * 0.02
    assert stored(rr) > 1.5 * stored(rg)
