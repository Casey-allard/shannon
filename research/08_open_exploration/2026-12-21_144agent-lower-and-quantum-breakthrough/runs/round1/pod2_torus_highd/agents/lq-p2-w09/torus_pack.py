#!/usr/bin/env python3
"""Core numerical routines for continuous-torus packing in d=5.

Conventions (scaled unit torus):
    y = x / L  in [0,1)^d,  L = 7/2.
    cyclic coordinate distance delta_k = min(|y_i-y_j|, 1-|y_i-y_j|)
    d_inf = max_k delta_k  (in scaled units)
    original cyclic distance = L * d_inf ; requirement >= 1  <=>  d_inf >= R = 2/7.
Discovery only (floats). Exact certification is done via pod2_exact.verify_torus.
"""
from __future__ import annotations

import numpy as np

L = 3.5
D = 5
R_TARGET = 1.0 / L  # 2/7 scaled


def wrap_diff(y):
    """Signed wrapped differences D[i,j,k] = wrap(y_i - y_j) in [-0.5, 0.5]."""
    Dm = y[:, None, :] - y[None, :, :]
    Dm -= np.round(Dm)
    return Dm


def min_sep_scaled(y):
    """Exact float cyclic L_inf minimum separation in scaled units."""
    Dm = wrap_diff(y)
    delta = np.abs(Dm)
    dinf = delta.max(axis=2)
    np.fill_diagonal(dinf, np.inf)
    return float(dinf.min())


def min_sep_original(y):
    return L * min_sep_scaled(y)


def all_dists_original(y):
    Dm = wrap_diff(y)
    dinf = np.abs(Dm).max(axis=2)
    return L * dinf


def pair_energy_grad(y, r, tau=None):
    """E = sum_{i<j} max(0, r - d)^2, d = softmax over coords of cyclic distances.

    tau=None uses the hard max and its subgradient (argmax coordinate).
    Otherwise d_soft = tau*log(sum_k exp(delta_k/tau)) (>= d_inf).
    Returns (E, gradient array (M,d)).
    """
    M, dim = y.shape
    Dm = y[:, None, :] - y[None, :, :]
    Dm -= np.round(Dm)
    delta = np.abs(Dm)  # (M,M,dim)
    if tau is None:
        idx = delta.argmax(axis=2)  # (M,M)
        dinf = np.take_along_axis(delta, idx[:, :, None], axis=2)[:, :, 0]
        w = np.zeros_like(delta)
        np.put_along_axis(w, idx[:, :, None], 1.0, axis=2)
    else:
        z = delta / tau
        zmax = z.max(axis=2, keepdims=True)
        e = np.exp(z - zmax)
        s = e.sum(axis=2, keepdims=True)
        dinf = tau * (zmax[:, :, 0] + np.log(s[:, :, 0]))
        w = e / s
    u = r - dinf
    mask = u > 0
    np.fill_diagonal(mask, False)
    uu = np.where(mask, u, 0.0)
    E = 0.5 * float(np.sum(uu * uu))
    P = -2.0 * uu  # derivative wrt dinf
    sgn = np.sign(Dm)
    T = P[:, :, None] * w * sgn
    G = T.sum(axis=1)  # sum over j of P_ij w_ijk sign(D_ijk)
    return E, G


def energy_only(y, r, tau=None):
    M, dim = y.shape
    Dm = y[:, None, :] - y[None, :, :]
    Dm -= np.round(Dm)
    delta = np.abs(Dm)
    if tau is None:
        d = delta.max(axis=2)
    else:
        z = delta / tau
        zmax = z.max(axis=2, keepdims=True)
        d = tau * (zmax[:, :, 0] + np.log(np.exp(z - zmax).sum(axis=2)))
    u = np.maximum(0.0, r - d)
    np.fill_diagonal(u, 0.0)
    return 0.5 * float(np.sum(u * u))


def relax(y, r, tau=None, maxiter=400, scale=None, verbose=False):
    """L-BFGS-B on pair_energy_grad at fixed target r. Returns y, E, nit."""
    from scipy.optimize import minimize
    M, dim = y.shape
    if scale is None:
        scale = max(1.0, float(M) * float(M) / 16.0)
    x0 = np.asarray(y, dtype=np.float64).ravel()

    def fg(x):
        yy = x.reshape(M, dim)
        E, G = pair_energy_grad(yy, r, tau=tau)
        return E * scale, (G * scale).ravel()

    res = minimize(fg, x0, jac=True, method="L-BFGS-B",
                   options={"maxiter": maxiter, "maxcor": 30, "ftol": 0.0,
                            "gtol": 1e-12, "maxls": 40})
    yy = res.x.reshape(M, dim)
    E = energy_only(yy, r, tau=tau)
    if verbose:
        print(f"   relax r={r:.6f} tau={tau} E={E:.3e} nit={res.nit} "
              f"minsep={min_sep_scaled(yy):.6f} msg={res.message}", flush=True)
    return yy, E, res.nit


def anneal_radius(y, r_goal, tau=None, step=0.002, maxiter=250, r_start=None,
                  log=None):
    """Iteratively inflate the target radius r while keeping energy ~zero."""
    yy = y.copy()
    if r_start is None:
        r_start = min_sep_scaled(yy) + 1e-6
    r = r_start
    hist = []
    while r < r_goal + 1e-12:
        yy, E, nit = relax(yy, r + step, tau=tau, maxiter=maxiter)
        m = min_sep_scaled(yy)
        hist.append((r + step, E, m, nit))
        if log is not None:
            log(f"inflate r={r+step:.5f} E={E:.3e} minsep={m:.6f} nit={nit}")
        if E > 1e-14:
            # failed to reach this radius; keep best feasible y
            break
        r = r + step
    return yy, r, hist


def random_uniform(M, d=5, rng=None):
    if rng is None:
        rng = np.random.default_rng()
    return rng.random((M, d))


def load_seed(path):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(t) for t in s.split()]
            pts.append(vals)
    P = np.array(pts, dtype=np.int64)
    return P


def seed_to_torus(P):
    """Map Z_7^d integer points to the torus via x -> x/2 (original units),
    then scale to unit torus (divide by L=3.5): y = x/7."""
    return np.asarray(P, dtype=np.float64) / 7.0


def best_hole(y, n_samples=60000, rng=None):
    """Sample uniform candidate points; return the one with largest distance to y."""
    if rng is None:
        rng = np.random.default_rng(0)
    M, d = y.shape
    cand = rng.random((n_samples, d))
    # chunk over candidates
    best_val = -1.0
    best_pt = None
    chunk = 4000
    for s in range(0, n_samples, chunk):
        c = cand[s:s + chunk]
        Dm = c[:, None, :] - y[None, :, :]
        Dm -= np.round(Dm)
        delta = np.abs(Dm).max(axis=2)  # (chunk, M)
        mn = delta.min(axis=1)
        i = int(mn.argmax())
        if mn[i] > best_val:
            best_val = float(mn[i])
            best_pt = c[i].copy()
    return best_pt, best_val


def insert_points(y, k, rng, n_samples=60000):
    """Greedily insert k points at sampled largest holes (no relaxation)."""
    cur = y.copy()
    for _ in range(k):
        pt, val = best_hole(cur, n_samples=n_samples, rng=rng)
        cur = np.vstack([cur, pt[None, :]])
    return cur


def save_checkpoint(path, y, meta=None):
    np.savez(path, y=y, meta=np.array([str(meta or "")]))


def load_checkpoint(path):
    z = np.load(path, allow_pickle=False)
    return z["y"]


def maximin_energy_grad(y, beta, tau=None):
    """Smooth approximation F ~ -min_{i<j} d_inf(i,j).

    F = -(1/beta) log sum_{i<j} exp(-beta * d_soft(i,j))   (with d_soft from
    softmax over coordinates, temperature tau; tau=None -> hard max).
    Minimising F maximises the minimum distance.
    Returns (F, gradient (M,d)).
    """
    M, dim = y.shape
    Dm = y[:, None, :] - y[None, :, :]
    Dm -= np.round(Dm)
    delta = np.abs(Dm)
    if tau is None:
        idx = delta.argmax(axis=2)
        dinf = np.take_along_axis(delta, idx[:, :, None], axis=2)[:, :, 0]
        w = np.zeros_like(delta)
        np.put_along_axis(w, idx[:, :, None], 1.0, axis=2)
    else:
        z = delta / tau
        zmax = z.max(axis=2, keepdims=True)
        e = np.exp(z - zmax)
        s = e.sum(axis=2, keepdims=True)
        dinf = tau * (zmax[:, :, 0] + np.log(s[:, :, 0]))
        w = e / s
    iu = np.triu_indices(M, 1)
    vals = dinf[iu]
    vmin = vals.min()
    ex = np.exp(-beta * (vals - vmin))
    Z = ex.sum()
    E = -vmin + (1.0 / beta) * np.log(Z)   # -softmin(d); minimizing maximizes min d (E -> -min d)
    q = ex / Z  # weights for unordered pairs
    Q = np.zeros((M, M))
    Q[iu] = q
    Q = Q + Q.T
    sgn = np.sign(Dm)
    G = -(Q[:, :, None] * w * sgn).sum(axis=1)
    return float(E), G
