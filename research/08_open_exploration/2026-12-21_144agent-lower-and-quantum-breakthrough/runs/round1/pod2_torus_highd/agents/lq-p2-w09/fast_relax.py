#!/usr/bin/env python3
"""Robust relaxation routines: L-BFGS restarts and Adam for soft-cube packing."""
import numpy as np
import torus_pack as tp


def relax_soft(y, r, tau, maxiter=400, scale=None, restarts=1, verbose=False):
    """L-BFGS-B with restarts on the soft-max energy at fixed (r, tau).

    Returns y, E(final). Stops early if E==0.
    """
    from scipy.optimize import minimize
    M, dim = y.shape
    if scale is None:
        scale = max(1.0, float(M) * float(M) / 16.0)
    yy = np.asarray(y, dtype=np.float64).copy()
    E = tp.energy_only(yy, r, tau=tau)
    for rep in range(restarts):
        if E <= 1e-16:
            break
        x0 = yy.ravel()

        def fg(x):
            Y = x.reshape(M, dim)
            E0, G = tp.pair_energy_grad(Y, r, tau=tau)
            return E0 * scale, (G * scale).ravel()

        res = minimize(fg, x0, jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "maxcor": 40, "ftol": 0.0,
                                "gtol": 1e-14, "maxls": 50})
        yy = res.x.reshape(M, dim)
        E = tp.energy_only(yy, r, tau=tau)
        if verbose:
            ms = tp.min_sep_scaled(yy)
            print(f"     lbfgs rep={rep} E={E:.3e} minsep={ms:.6f} nit={res.nit} msg={res.message}", flush=True)
        if E > 0 and res.nit == 0:
            break
    return yy, E


def relax_adam(y, r, tau, steps=2000, lr=0.02, b1=0.9, b2=0.999, eps=1e-8,
               verbose=False, scale=None):
    """Adam ascent on a smooth soft-min margin proxy.

    We minimize the same soft penalty; Adam is less brittle to gradient kinks.
    """
    M, dim = y.shape
    if scale is None:
        scale = max(1.0, float(M) * float(M) / 16.0)
    yy = np.asarray(y, dtype=np.float64).copy()
    m = np.zeros_like(yy)
    v = np.zeros_like(yy)
    Ebest = None
    ybest = None
    for t in range(1, steps + 1):
        E, G = tp.pair_energy_grad(yy, r, tau=tau)
        g = G * scale
        m = b1 * m + (1 - b1) * g
        v = b2 * v + (1 - b2) * (g * g)
        mh = m / (1 - b1 ** t)
        vh = v / (1 - b2 ** t)
        yy = yy - lr * mh / (np.sqrt(vh) + eps)
        if E <= 1e-16:
            break
        if verbose and (t % 200 == 0):
            print(f"     adam t={t} E={E:.3e} minsep={tp.min_sep_scaled(yy):.6f}", flush=True)
    E = tp.energy_only(yy, r, tau=tau)
    return yy, E


def inflate(y, r_goal, tau=None, step=0.002, maxiter=300, restarts=1,
            verbose=True, r_start=None):
    """Increase target radius r in steps; each step relax. Return best feasible y."""
    yy = y.copy()
    if r_start is None:
        r_start = tp.min_sep_scaled(yy)
    r = min(r_start, r_goal) if r_start < r_goal else r_goal
    # first bring current config to feasibility at r = r_start? skip
    best = yy.copy()
    best_r = tp.min_sep_scaled(yy)
    while r < r_goal - 1e-12:
        r_new = min(r_goal, r + step)
        cand, E = relax_soft(yy, r_new, tau=tau, maxiter=maxiter,
                             restarts=restarts, verbose=False)
        ms = tp.min_sep_scaled(cand)
        if verbose:
            print(f"    inflate r={r_new:.5f} E={E:.3e} minsep={ms:.6f}", flush=True)
        if E <= 1e-16:
            yy = cand
            r = r_new
            best = yy.copy()
            best_r = ms
        else:
            # accept partial progress only if minsep improved
            if ms > best_r + 1e-6:
                yy = cand
                best = cand.copy()
                best_r = ms
                r = min(r_new, best_r)
            else:
                break
    return best, best_r
