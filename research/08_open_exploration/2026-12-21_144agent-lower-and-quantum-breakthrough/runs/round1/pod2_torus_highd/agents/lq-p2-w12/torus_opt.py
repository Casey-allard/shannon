#!/usr/bin/env python3
"""Continuous-torus soft-cube relaxation utilities for (R/(7/2)Z)^d.

Discovery-only float code (numpy/scipy).  Exact certification is done by
pod2_exact.verify_torus on rational coordinates written by snap.py.

Energy model
------------
points X (n,d) live on the flat torus side BOX = 3.5.
For a pair (i,j) let delta = X_i - X_j wrapped into [-BOX/2, BOX/2).
d_inf(i,j) = max_k |delta_k|.
Soft energy for target separation R (default 1.0):
    E = sum_{i<j} max(0, R - d_inf(i,j))^2
Gradient wrt the argmax coordinate of delta (subgradient of the L_inf max).
Pairs are enumerated with scipy cKDTree periodic boxsize=BOX (p=inf).

Coordinates are always wrapped to [0, BOX) in the returned state.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

BOX = 3.5


def wrap(X):
    return np.mod(X, BOX)


def load_seed(path, d):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(t) for t in s.replace(",", " ").split()]
            if len(vals) != d:
                raise ValueError(f"bad seed line in {path}: {s[:60]}")
            pts.append(vals)
    return np.asarray(pts, dtype=np.int64)


def seed_to_torus(seed_int):
    """Discrete Z_7^d seed -> torus centers x/2 in [0, 3.5)."""
    return (np.asarray(seed_int, dtype=np.float64) * 0.5) % BOX


def neighbor_pairs(X, r, p=np.inf):
    """All pairs with cyclic L_inf distance <= r (r < BOX/2)."""
    tree = cKDTree(wrap(X), boxsize=BOX)
    pr = tree.query_pairs(r=r, p=p, output_type="ndarray")
    return pr


def energy_grad(X, R=1.0, eps=0.0, need_grad=True, pairs=None, return_stats=False):
    """Soft-cube energy and gradient.

    X       : (n,d) float64, torus coords (will be wrapped for distance math)
    R       : target separation (>=1 for pushing; E=0 at min sep >= R)
    eps     : extra neighbor-list radius (pairs within R+eps are considered;
              since only pairs with d_inf < R contribute, any eps>=0 is exact
              as long as tree finds all pairs with d_inf < R).
    pairs   : optional precomputed pair array (if neighbor list is reused)
    """
    Xm = wrap(X)
    n, d = Xm.shape
    if pairs is None:
        pairs = neighbor_pairs(Xm, R, p=np.inf)
    if pairs.size == 0:
        E = 0.0
        if return_stats:
            return E, np.zeros_like(Xm), {"npairs": 0, "nactive": 0, "dmin": R, "pairs": pairs}
        return (E, np.zeros_like(Xm)) if need_grad else E
    ii = pairs[:, 0]
    jj = pairs[:, 1]
    dx = Xm[ii] - Xm[jj]
    # wrap to [-BOX/2, BOX/2]
    dx -= BOX * np.round(dx / BOX)
    ad = np.abs(dx)
    dinf = ad.max(axis=1)
    active = dinf < R
    if not active.any():
        E = 0.0
        if return_stats:
            return E, np.zeros_like(Xm), {"npairs": len(pairs), "nactive": 0,
                                          "dmin": float(dinf.min()) if len(pairs) else None,
                                          "pairs": pairs}
        return (E, np.zeros_like(Xm)) if need_grad else E
    ai = ii[active]
    aj = jj[active]
    adx = dx[active]
    aad = ad[active]
    adinf = dinf[active]
    ov = R - adinf
    E = float(np.sum(ov * ov))
    if need_grad:
        k = np.argmax(aad, axis=1)
        rows = np.arange(len(ai))
        vals = adx[rows, k]
        sgn = np.where(vals >= 0, 1.0, -1.0)
        # dE/dx_i,k = -2*ov*sgn ; dE/dx_j,k = +2*ov*sgn
        c = (-2.0 * ov * sgn).astype(np.float64)
        g = np.zeros(n * d, dtype=np.float64)
        flat_i = ai.astype(np.int64) * d + k
        flat_j = aj.astype(np.int64) * d + k
        g += np.bincount(flat_i, weights=c, minlength=n * d)
        g -= np.bincount(flat_j, weights=c, minlength=n * d)
        g = g.reshape(n, d)
    else:
        g = None
    if return_stats:
        return E, g, {"npairs": len(pairs), "nactive": int(active.sum()),
                      "dmin": float(dinf.min()), "pairs": pairs}
    return (E, g) if need_grad else E


def min_sep(X):
    """Exact float cyclic L_inf minimum separation (via KDTree pair list)."""
    Xm = wrap(X)
    n = len(Xm)
    if n < 2:
        return float("inf")
    # neighbor radius slightly > 1; but if min sep >1 we must query larger.
    # Use a moderate r; callers wanting the true min can pass explicit r.
    pairs = neighbor_pairs(Xm, 1.0, p=np.inf)
    if pairs.size == 0:
        return float("inf")
    dx = Xm[pairs[:, 0]] - Xm[pairs[:, 1]]
    dx -= BOX * np.round(dx / BOX)
    return float(np.abs(dx).max(axis=1).min())


def min_sep_multi(X, radii=(1.0,)):
    """Minimum separation using expanding neighbor radius; returns (dmin, npairs)."""
    Xm = wrap(X)
    r = 1.0
    dmin = float("inf")
    npairs = 0
    for r in radii:
        pairs = neighbor_pairs(Xm, r, p=np.inf)
        if pairs.size:
            dx = Xm[pairs[:, 0]] - Xm[pairs[:, 1]]
            dx -= BOX * np.round(dx / BOX)
            dmin = min(dmin, float(np.abs(dx).max(axis=1).min()))
            npairs = len(pairs)
    return dmin, npairs


def fire_minimize(X, R=1.0, max_iter=2000, dt=0.05, dt_max=0.5,
                  alpha_start=0.1, n_min=5, f_inc=1.1, f_dec=0.5,
                  f_alpha=0.99, max_step=None, verbose_every=0, log=None):
    """FIRE-style damped dynamics on the soft-cube energy.

    Returns (X, E, history) with X wrapped.
    """
    X = wrap(np.array(X, dtype=np.float64, copy=True))
    n, d = X.shape
    v = np.zeros_like(X)
    alpha = alpha_start
    dt_loc = dt
    n_pos = 0
    E, g, st = energy_grad(X, R=R, return_stats=True)
    hist = [E]
    for it in range(max_iter):
        F = -g
        if E <= 0.0:
            break
        # velocity verlet-ish Euler with FIRE
        v += dt_loc * F
        P = float(np.sum(F * v))
        f_norm = float(np.sqrt(np.sum(F * F)))
        v_norm = float(np.sqrt(np.sum(v * v)))
        if P > 0:
            n_pos += 1
            if n_pos > n_min:
                dt_loc = min(dt_loc * f_inc, dt_max)
                alpha *= f_alpha
            if f_norm > 0:
                v = (1.0 - alpha) * v + alpha * (v_norm / f_norm) * F
        else:
            n_pos = 0
            dt_loc = max(dt_loc * f_dec, 1e-4)
            v[:] = 0.0
            alpha = alpha_start
        step = dt_loc * v
        if max_step is not None:
            sn = float(np.max(np.abs(step)))
            if sn > max_step:
                step *= max_step / sn
        X = wrap(X + step)
        E, g, st = energy_grad(X, R=R, return_stats=True)
        hist.append(E)
        if verbose_every and (it + 1) % verbose_every == 0:
            msg = f"[fire] it={it+1} E={E:.6g} dmin={st['dmin']:.5f} nact={st['nactive']}"
            if log:
                log(msg)
            else:
                print(msg, flush=True)
    return X, E, hist


def lbfgs_minimize(X, R=1.0, max_iter=500, maxfun=500, ftol=1e-14, gtol=1e-8,
                   m=10, verbose=True, log=None):
    """L-BFGS-B on the periodic soft-cube energy (unbounded variables on torus)."""
    from scipy.optimize import minimize

    X0 = np.asarray(X, dtype=np.float64).reshape(-1)
    shape = np.asarray(X).shape

    def fun(x):
        Xm = x.reshape(shape)
        e, g = energy_grad(Xm, R=R, need_grad=True)
        return e, g.reshape(-1)

    it = [0]

    def cb(xk):
        it[0] += 1
        if verbose and (it[0] % 10 == 0 or it[0] == 1):
            Xm = xk.reshape(shape)
            st = energy_grad(Xm, R=R, need_grad=False, return_stats=True)
            msg = f"[lbfgs] it={it[0]} E={st[0]:.6g} dmin={st[2]['dmin']:.5f} nact={st[2]['nactive']}"
            if log:
                log(msg)
            else:
                print(msg, flush=True)

    res = minimize(fun, X0, jac=True, method="L-BFGS-B",
                   options={"maxiter": max_iter, "maxfun": maxfun,
                            "ftol": ftol, "gtol": gtol, "maxcor": m,
                            "maxls": 30},
                   callback=cb)
    Xout = wrap(res.x.reshape(shape))
    Eout, _, st = energy_grad(Xout, R=R, need_grad=False, return_stats=True)
    return Xout, Eout, res, st


def insert_farthest(X, k, rng, n_trials=2000, d=None, box=BOX):
    """Greedy best-candidate insertion: sample n_trials uniform points, pick
    the one maximizing distance to existing points; repeat k times.

    Returns expanded X.  Distance is exact cyclic L_inf to current points.
    """
    X = wrap(np.array(X, dtype=np.float64, copy=True))
    n, d = X.shape
    for _ in range(k):
        cand = rng.random((n_trials, d)) * box
        # distances to existing points via KDTree query, p=inf, cyclic
        tree = cKDTree(X, boxsize=box)
        dd, _ = tree.query(cand, k=1, p=np.inf)
        idx = int(np.argmax(dd))
        X = np.vstack([X, cand[idx:idx + 1]])
    return X


def insert_random(X, k, rng, box=BOX):
    n, d = X.shape
    cand = rng.random((k, d)) * box
    return wrap(np.vstack([X, cand]))
