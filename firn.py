"""
firn.py
=======
Meltwater percolation in layered firn at 0 °C: the Richards equation (capillarity and gravity) against a gravity-only
percolation scheme (capillarity neglected), with hydraulic properties from published snow parameterisations.

Hydraulic properties of a firn layer from its density rho (kg/m3) and grain diameter d (m):
  - water retention, van Genuchten with Yamaguchi et al. (2012), Annals of Glaciology 53(61), eqs. 6 and 7:
        alpha = 4.4e6 (rho/d)^-0.98   (1/m),   n = 1 + 2.7e-3 (rho/d)^0.61,   theta_r = 0.02,
        theta_s = 0.9 x porosity (saturated water content set 10 % below porosity, as in that study)
  - intrinsic permeability, Calonne et al. (2012), The Cryosphere 6, 939-951:
        k = 3.0 r_es^2 exp(-0.0130 rho)   (m2), with the equivalent sphere radius r_es taken as d / 2
  - hydraulic conductivity Ks = k rho_w g / mu, water at 0 °C (mu = 1.792e-3 Pa s)
  - unsaturated conductivity, Mualem (1976) with tortuosity 0.5
An ice layer is given a fixed, very low conductivity (the parameterisations above are fitted to snow up to
about 550 to 630 kg/m3 and do not hold for ice).

Pressure head h in m, depth z positive downward, flux q positive downward (m/s), time in s.
"""
import numpy as np
from scipy.linalg import solve_banded

RHO_ICE, RHO_W, G, MU0 = 917.0, 1000.0, 9.81, 1.792e-3


def layer(rho, d, ks=None):
    """Hydraulic parameters of a firn layer."""
    x = rho / d
    alpha = 4.4e6 * x ** -0.98
    n = 1 + 2.7e-3 * x ** 0.61
    phi = 1 - rho / RHO_ICE
    k_int = 3.0 * (d / 2) ** 2 * np.exp(-0.0130 * rho)
    return dict(rho=rho, d=d, alpha=alpha, n=n, theta_r=0.02, theta_s=0.9 * phi,
                ks=k_int * RHO_W * G / MU0 if ks is None else ks)


class Column:
    """Cells of thickness dz; parameter arrays per cell."""

    def __init__(self, layers, dz):
        self.dz = dz
        keys = ("alpha", "n", "theta_r", "theta_s", "ks")
        p = {k: np.concatenate([np.full(int(round(th / dz)), L[k]) for th, L in layers]) for k in keys}
        self.__dict__.update(p)
        self.m = 1 - 1 / self.n
        self.N = len(self.ks)
        self.z = (np.arange(self.N) + 0.5) * dz

    def se(self, h):
        s = np.ones_like(h)
        u = h < 0
        s[u] = (1 + (self.alpha[u] * -h[u]) ** self.n[u]) ** -self.m[u]
        return s

    def theta(self, h):
        return self.theta_r + (self.theta_s - self.theta_r) * self.se(h)

    def cap(self, h):
        c = np.full_like(h, 1e-6)                         # small specific storage when saturated
        u = h < 0
        a, n, m = self.alpha[u], self.n[u], self.m[u]
        x = (a * -h[u]) ** n
        c[u] = (self.theta_s[u] - self.theta_r[u]) * a * n * m * (a * -h[u]) ** (n - 1) * (1 + x) ** (-m - 1) + 1e-6
        return c

    def k_se(self, se, idx=slice(None)):
        m = self.m[idx]
        se = np.clip(se, 0, 1)
        return self.ks[idx] * se ** 0.5 * (1 - (1 - se ** (1 / m)) ** m) ** 2

    def k(self, h):
        return self.k_se(self.se(h))

    def se_theta(self, th):
        return np.clip((th - self.theta_r) / (self.theta_s - self.theta_r), 0, 1)


def richards(col, melt, t_end, h0=-1.0, dt_max=600.0, tol=1e-4):
    """Mixed-form Richards equation, modified Picard (Celia et al., 1990), finite volumes.
    melt(t): surface flux (m/s, downward); free drainage at the bottom. Returns times, theta(z, t) snapshots,
    cumulative inflow and outflow, and the water balance error."""
    N, dz = col.N, col.dz
    h = np.full(N, h0)
    t, dt = 0.0, 1.0
    out_t, out_th, out_q = [0.0], [col.theta(h)], [0.0]
    w0 = col.theta(h).sum() * dz
    cum_in = cum_out = 0.0
    while t < t_end - 1e-9:
        dt = min(dt, t_end - t)
        q_top = melt(t + dt)
        th_old = col.theta(h)
        hm = h.copy()
        ok = False
        for it in range(40):
            Km = col.k(hm)
            Ki = 0.5 * (Km[1:] + Km[:-1])
            C = col.cap(hm)
            diag = C / dt
            rhs = C * hm / dt - (col.theta(hm) - th_old) / dt
            g = Ki / dz ** 2
            diag[:-1] += g
            diag[1:] += g
            up = np.zeros(N); lo = np.zeros(N)
            up[:-1] = -g
            lo[1:] = -g
            rhs[1:] += Ki / dz                 # gravity flux in from above
            rhs[:-1] -= Ki / dz                # gravity flux out below
            rhs[0] += q_top / dz
            rhs[-1] -= Km[-1] / dz             # free drainage
            A = np.zeros((3, N))
            A[0, 1:] = up[:-1]
            A[1] = diag
            A[2, :-1] = lo[1:]
            hn = solve_banded((1, 1), A, rhs)
            err = np.max(np.abs(hn - hm))
            hm = hn
            if err < tol:
                ok = True
                break
        if not ok:
            dt *= 0.5
            if dt < 1e-4:
                raise RuntimeError("time step collapsed")
            continue
        q_bot = col.k(hm)[-1]
        h = hm
        t += dt
        cum_in += q_top * dt
        cum_out += q_bot * dt
        if t >= out_t[-1] + 3600.0 - 1e-6 or t >= t_end - 1e-9:
            out_t.append(t); out_th.append(col.theta(h)); out_q.append(q_bot)
        dt = min(dt * (1.25 if it < 6 else (0.7 if it > 15 else 1.0)), dt_max)
    w1 = col.theta(h).sum() * dz
    return dict(t=np.array(out_t), theta=np.array(out_th), q_bot=np.array(out_q), cum_in=cum_in, cum_out=cum_out,
                balance_error=(w1 - w0) - (cum_in - cum_out))


def gravity_only(col, melt, t_end, h0=-1.0, cfl=0.4, q_ref=None):
    """Capillarity neglected: water moves down at K(theta), a cell cannot exceed saturation (excess waits above).
    Explicit, upwind in depth; same hydraulic functions and initial water content as richards()."""
    N, dz = col.N, col.dz
    th = col.theta(np.full(N, h0))
    t = 0.0
    out_t, out_th, out_q = [0.0], [th.copy()], [0.0]
    w0 = th.sum() * dz
    cum_in = cum_out = 0.0
    eps = 1e-6
    while t < t_end - 1e-9:
        se = col.se_theta(th)
        K = col.k_se(se)
        # wave speed dK/dtheta, numerically, in cells where flow is not limited by a saturated zone below
        # (K below 10 x the reference flux); perched saturated cells are flux-limited by the rule further down
        dK = (col.k_se(np.clip(se + eps, 0, 1)) - K) / (eps * (col.theta_s - col.theta_r))
        free = K < 10 * (q_ref if q_ref else max(melt(t), 1e-9))
        c = dK[free].max() if free.any() else 1e-12
        dt = min(cfl * dz / max(c, 1e-12), 600.0, t_end - t)
        q = np.zeros(N + 1)
        q[0] = melt(t + dt)
        q[1:] = K
        q[-1] = K[-1]
        # a cell cannot fill beyond saturation: limit inflows from the bottom up
        for i in range(N - 1, -1, -1):
            room = (col.theta_s[i] - th[i]) * dz / dt + q[i + 1]
            if q[i] > room:
                q[i] = room
        th = th + (q[:-1] - q[1:]) * dt / dz
        t += dt
        cum_in += q[0] * dt
        cum_out += q[-1] * dt
        if t >= out_t[-1] + 3600.0 - 1e-6 or t >= t_end - 1e-9:
            out_t.append(t); out_th.append(th.copy()); out_q.append(q[-1])
    w1 = th.sum() * dz
    return dict(t=np.array(out_t), theta=np.array(out_th), q_bot=np.array(out_q), cum_in=cum_in, cum_out=cum_out,
                balance_error=(w1 - w0) - (cum_in - cum_out))
