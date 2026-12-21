#!/usr/bin/env python3
"""Smooth maximin (soft-min of pairwise distances) packing search.

Minimizes F_beta(X) = -(1/beta) log sum_{i<j} exp(-beta * d_ij)
with d_ij the exact cyclic L_inf distance on the torus side BOX=3.5.
As beta grows this approaches -min_{i<j} d_ij, so L-BFGS drives the minimum
separation up.  All pairs are used explicitly; intended for small/medium n
(cheap in d<=5 and for product seeds); for large d=8 use the KD-tree code.
"""
from __future__ import annotations

import numpy as np
from torus_opt import BOX, wrap


def all_pair_deltas(X):
    n, d = X.shape
    ii, jj = np.triu_indices(n, 1)
    dx = X[ii] - X[jj]
    dx -= BOX * np.round(dx / BOX)
    return ii, jj, dx


def maximin_fg(X, beta, ii=None, jj=None, dx=None, return_dmin=False):
    Xm = wrap(X)
    n, d = Xm.shape
    if ii is None:
        ii, jj = np.triu_indices(n, 1)
        dx = Xm[ii] - Xm[jj]
        dx -= BOX * np.round(dx / BOX)
    ad = np.abs(dx)
    dinf = ad.max(axis=1)
    dmin = float(dinf.min())
    # softmin over all pairs
    z = -beta * (dinf - dmin)  # <= 0, max = 0 (shifted for stability)
    w = np.exp(z)
    sw = w.sum()
    F = dmin - np.log(sw) / beta
    w = w / sw
    # gradient: dF/ddin_ij = w_ij * d(d_ij)/dX
    g = np.zeros((n, d))
    mx = dinf[:, None]
    tie = ad >= (mx - 1e-12)
    tcnt = tie.sum(axis=1)
    coef = (w / tcnt)[:, None] * np.sign(dx) * tie  # (P,d)
    # scatter: X_i gets +coef, X_j gets -coef
    for k in range(d):
        ck = coef[:, k]
        g[:, k] += np.bincount(ii, weights=ck, minlength=n)
        g[:, k] -= np.bincount(jj, weights=ck, minlength=n)
    if return_dmin:
        return F, g, dmin
    return F, g


def maximize_sep(X, betas=(8, 16, 32, 64, 128, 256, 512), maxiter=400,
                 verbose=True, log=None):
    """Stagewise softmin maximization; returns (X, dmin)."""
    from scipy.optimize import minimize
    X = wrap(np.array(X, dtype=np.float64, copy=True))
    n, d = X.shape
    for beta in betas:
        ii, jj = np.triu_indices(n, 1)

        def cache(x):
            Xm = x.reshape(n, d)
            dx = wrap(Xm[ii] - Xm[jj])
            dx -= BOX * np.round(dx / BOX)
            return Xm, dx

        state = {}

        def fun(x):
            Xm, dx = cache(x)
            F, g, dm = maximin_fg(Xm, beta, ii=ii, jj=jj, dx=dx, return_dmin=True)
            state["dmin"] = dm
            return -F, -g.reshape(-1)

        res = minimize(fun, X.reshape(-1), jac=True, method="L-BFGS-B",
                       options={"maxiter": maxiter, "maxfun": maxiter * 2,
                                "ftol": 1e-15, "gtol": 1e-9, "maxcor": 20,
                                "maxls": 50})
        X = wrap(res.x.reshape(n, d))
        Xm, dx = cache(res.x)
        w = np.abs(dx).max(axis=1)
        dm = float(w.min())
        if verbose:
            msg = f"[maximin] beta={beta} dmin={dm:.6f} G={res.fun:.5f} nit={res.nit}"
            if log:
                log(msg)
            else:
                print(msg, flush=True)
    return X, dm


def dmin_all(X):
    Xm = wrap(X)
    n = len(Xm)
    ii, jj = np.triu_indices(n, 1)
    dx = Xm[ii] - Xm[jj]
    dx -= BOX * np.round(dx / BOX)
    return float(np.abs(dx).max(axis=1).min())
