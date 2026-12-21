#!/usr/bin/env python3
"""Packing search helpers: relaxation, adaptive pressure continuation, insertion.

All discovery-only floats on the torus side BOX=3.5.
"""
from __future__ import annotations

import numpy as np
from torus_opt import (BOX, wrap, energy_grad, fire_minimize, lbfgs_minimize,
                       neighbor_pairs, insert_farthest, insert_random)


def relax(X, R=1.0, rounds=3, fire_iters=1500, lbfgs_iter=300,
          fire_kwargs=None, tol=1e-12, verbose=False):
    """Relax soft-cube energy at target separation R."""
    fk = dict(dt=0.05, dt_max=0.4, max_step=0.15)
    if fire_kwargs:
        fk.update(fire_kwargs)
    X = wrap(np.array(X, dtype=np.float64, copy=True))
    E, _, st = energy_grad(X, R=R, need_grad=False, return_stats=True)
    for rd in range(rounds):
        if E <= tol:
            break
        X, E, hist = fire_minimize(X, R=R, max_iter=fire_iters, verbose_every=0, **fk)
        if E <= tol:
            break
        X, E, res, st = lbfgs_minimize(X, R=R, max_iter=lbfgs_iter,
                                       ftol=1e-16, gtol=1e-10, verbose=False)
        if verbose:
            print(f"  relax rd={rd} E={E:.4g} dmin={st['dmin']:.5f}")
        if E <= tol:
            break
    return X, E


def dmin_report(X, R=1.0):
    E, _, st = energy_grad(X, R=R, need_grad=False, return_stats=True)
    return E, st["dmin"], st["npairs"], st["nactive"]


def compress(X, R_start=1.0, dR=0.01, dR_min=1e-5, max_steps=400,
             fire_iters=1000, lbfgs_iter=250, tol=1e-10, verbose=False,
             log=None):
    """Adaptive pressure continuation: find max R with E(R)=0 from basin.

    Returns (X, Rmax, E) with X feasible at R_start and Rmax the largest
    separation reached.
    """
    X = wrap(np.array(X, dtype=np.float64, copy=True))
    E, _, st = energy_grad(X, R=R_start, need_grad=False, return_stats=True)
    if E > tol:
        X, E = relax(X, R=R_start, fire_iters=fire_iters, lbfgs_iter=lbfgs_iter)
    R = R_start
    step = dR
    nsteps = 0
    while step >= dR_min and nsteps < max_steps:
        Rt = R + step
        Xt, Et = relax(X, R=Rt, fire_iters=fire_iters, lbfgs_iter=lbfgs_iter, tol=tol)
        if Et <= tol:
            X = Xt
            R = Rt
            nsteps += 1
            # grow step slowly
            step = min(step * 1.15, dR)
            if verbose:
                msg = f"[compress] accept R={R:.6f} E={Et:.2g}"
                if log:
                    log(msg)
                else:
                    print(msg, flush=True)
        else:
            step *= 0.5
    E, dm, npairs, nact = dmin_report(X, R=R)
    return X, R, E


def insertion_search(X, n_add, rng, R=1.0, n_trials=3000, fire_iters=1200,
                     lbfgs_iter=250, tol=1e-9, verbose=True, log=None):
    """Sequentially insert points in farthest voids and relax at R.

    Returns (X, n_added, failures, history).
    """
    X = wrap(np.array(X, dtype=np.float64, copy=True))
    added = 0
    fails = 0
    hist = []
    for t in range(n_add):
        Xc = insert_farthest(X, 1, rng, n_trials=n_trials)
        # distance of new point to old set
        newp = Xc[-1]
        Xt, Et = relax(Xc, R=R, fire_iters=fire_iters, lbfgs_iter=lbfgs_iter, tol=tol)
        if Et <= tol:
            X = Xt
            added += 1
            hist.append(("ok", added))
            if verbose:
                msg = f"[insert] ok {added}/{n_add} M={len(X)}"
                if log:
                    log(msg)
                else:
                    print(msg, flush=True)
        else:
            fails += 1
            hist.append(("fail", Et))
            if verbose:
                msg = f"[insert] fail {added}/{n_add} E={Et:.3g} M={len(X)}"
                if log:
                    log(msg)
                else:
                    print(msg, flush=True)
    return X, added, fails, hist


def basin_hop(X, rng, R=1.0, n_hops=200, sigma=0.05, frac=0.1,
              fire_iters=800, lbfgs_iter=200, tol=1e-10):
    """Basin hopping: perturb a subset of points, re-quench; keep if E improves."""
    X = wrap(np.array(X, dtype=np.float64, copy=True))
    E, _, st = energy_grad(X, R=R, need_grad=False, return_stats=True)
    bestE = E
    bestX = X.copy()
    for h in range(n_hops):
        if bestE <= tol:
            break
        n = len(X)
        k = max(1, int(frac * n))
        idx = rng.choice(n, size=k, replace=False)
        Xp = X.copy()
        Xp[idx] = wrap(Xp[idx] + rng.normal(0, sigma, (k, X.shape[1])))
        Xt, Et = relax(Xp, R=R, fire_iters=fire_iters, lbfgs_iter=lbfgs_iter, tol=tol)
        if Et < E:
            X, E = Xt, Et
            if E < bestE:
                bestE, bestX = E, X.copy()
    return bestX, bestE
