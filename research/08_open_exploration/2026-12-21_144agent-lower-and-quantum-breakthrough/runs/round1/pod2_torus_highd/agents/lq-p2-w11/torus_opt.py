#!/usr/bin/env python3
"""Continuous-torus L_inf packing optimizer (discovery only; floats).

Energy model on (R / L Z)^d with L = 7/2:
    s_ij = smooth L_inf cyclic distance (p-norm of cyclic coordinate gaps)
    E(X) = sum_{i<j, s_ij < target} (target - s_ij)^2
Gradient is analytic and computed from cKDTree neighbor pairs.
"""
from __future__ import annotations
import numpy as np
from scipy.spatial import cKDTree

L = 3.5


def smooth_dist_grad(X, d, p, r, target, extra=0.0):
    """Return (E, grad, stats) for points X (M,d) in [0,L)^d."""
    M = X.shape[0]
    grad = np.zeros_like(X)
    tree = cKDTree(X, boxsize=L)
    pairs = tree.query_pairs(r, p=np.inf, output_type="ndarray")
    if pairs.shape[0] == 0:
        return 0.0, grad, {"npairs": 0, "minsep": L / 2, "conf": 0}
    i = pairs[:, 0]
    j = pairs[:, 1]
    diff = X[i] - X[j]
    diff = diff - L * np.round(diff / L)
    cyc = np.abs(diff)  # (P,d)
    # p-norm smooth max
    if p >= 200:
        s = cyc.max(axis=1)
        w = np.zeros_like(cyc)
        am = cyc.argmax(axis=1)
        w[np.arange(len(am)), am] = 1.0
    else:
        # scale for stability
        mx = cyc.max(axis=1)
        # (sum (cyc/mx)^p)^(1/p) * mx, mx=0 handled
        mx_safe = np.where(mx > 0, mx, 1.0)
        ratio = cyc / mx_safe[:, None]
        rp = ratio ** p
        tot = rp.sum(axis=1)
        s = mx * tot ** (1.0 / p)
        w = rp * ratio ** (p - 1) / tot[:, None]  # ds/dcyc
        # numerically: d s / d cyc_k = (cyc_k/s)^(p-1) * ... check: s=mx*tot^(1/p)
        # d s/d cyc = tot^(1/p-1) * (cyc/mx)^(p-1) = (cyc/s)^(p-1)? use robust
        # recompute directly: ds/dcyc_k = (cyc_k/s)^(p-1) * (mx/s)... use formula:
        w = (ratio ** (p - 1)) / tot[:, None] * (mx_safe / np.where(s > 0, s, 1.0))[:, None] ** 0
        # Actually d s/d cyc_k = (cyc_k / s)^(p-1). Use that:
        w = (cyc / np.where(s > 0, s, 1.0)[:, None]) ** (p - 1)
    # energy
    deficit = target - s
    active = deficit > 0
    nconf = int((s < 1.0).sum())
    minsep = float(s.min())
    if not active.any():
        return 0.0, grad, {"npairs": int(len(s)), "minsep": minsep, "conf": nconf}
    a = np.nonzero(active)[0]
    deficit = deficit[a]
    E = float((deficit ** 2).sum())
    dE_ds = -2.0 * deficit  # (A,)
    # accumulate gradients
    ii = i[a]
    jj = j[a]
    gcoef = (dE_ds[:, None] * w[a]) * np.sign(diff[a])  # (A,d)
    np.add.at(grad, ii, gcoef)
    np.add.at(grad, jj, -gcoef)
    return E, grad, {"npairs": int(len(s)), "minsep": minsep, "conf": nconf}


def energy_grad_flat(xflat, M, d, p, r, target):
    X = xflat.reshape(M, d)
    E, g, _ = smooth_dist_grad(X, d, p, r, target)
    return E, g.ravel()


def lbgfs_pack(X, p=40, target=1.0, maxiter=200, verbose=False, r=None):
    from scipy.optimize import minimize
    M, d = X.shape
    if r is None:
        # L_inf distance <= target means coordinate gaps <= target;
        # euclidean distance <= sqrt(d)*target; use a bit more for smoothing
        r = target * np.sqrt(d) * 1.15 + 1e-9
    def fg(xf):
        Xw = xf.reshape(M, d) % L
        E, g, st = smooth_dist_grad(Xw, d, p, r, target)
        return E, g.ravel()
    res = minimize(fg, X.ravel(), jac=True, method="L-BFGS-B",
                   options={"maxiter": maxiter, "maxfun": maxiter * 2,
                            "ftol": 1e-18, "gtol": 1e-12, "maxcor": 20})
    Xn = res.x.reshape(M, d) % L
    E, g, st = smooth_dist_grad(Xn, d, p, r, target)
    return Xn, E, st, res


def fire_pack(X, p=40, target=1.0, steps=3000, dt0=0.05, dtmax=0.2, r=None,
              verbose=False, v=None):
    """FIRE (Fast Inertial Relaxation Engine) for soft-cube packing."""
    M, d = X.shape
    if r is None:
        r = target * np.sqrt(d) * 1.15 + 1e-9
    if v is None:
        v = np.zeros_like(X)
    dt = dt0
    alpha = 0.1
    n_pos = 0
    for step in range(steps):
        E, g, st = smooth_dist_grad(X, d, p, r, target)
        if E == 0.0:
            break
        F = -g
        P = float((F * v).sum())
        if P > 0:
            n_pos += 1
            vnorm = float(np.sqrt((v * v).sum()))
            fnorm = float(np.sqrt((F * F).sum()))
            if fnorm > 0:
                v = (1 - alpha) * v + alpha * vnorm * F / fnorm
            # velocity Verlet-ish update
            v = v + dt * F
            X = X + dt * v
        else:
            v[:] = 0.0
            n_pos = 0
            dt *= 0.5
        if n_pos > 5:
            dt = min(dt * 1.1, dtmax)
            alpha *= 0.99
        X %= L
        if verbose and step % 200 == 0:
            print(f"  fire {step}: E={E:.6g} minsep={st['minsep']:.5f} conf={st['conf']}")
    E, g, st = smooth_dist_grad(X, d, p, r, target)
    return X, E, st, v


def hard_stats(X, d):
    """Exact-float L_inf stats: min cyclic L_inf distance over pairs via KDTree."""
    tree = cKDTree(X, boxsize=L)
    pairs = tree.query_pairs(1.0, p=np.inf, output_type="ndarray")
    if pairs.shape[0] == 0:
        return {"minsep_le1": None, "n_pairs_le1": 0}
    diff = X[pairs[:, 0]] - X[pairs[:, 1]]
    diff -= L * np.round(diff / L)
    s = np.abs(diff).max(axis=1)
    return {"minsep_le1": float(s.min()), "n_pairs_le1": int(len(s)),
            "n_strict_below_1": int((s < 1.0).sum()),
            "n_equal_1_exact": int((np.abs(s - 1.0) < 1e-15).sum())}


if __name__ == "__main__":
    import sys, time
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    M = int(sys.argv[2]) if len(sys.argv) > 2 else 11
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    rng = np.random.default_rng(seed)
    X = rng.random((M, d)) * L
    t0 = time.time()
    X, E, st, res = lbgfs_pack(X, p=40, target=1.02, maxiter=600)
    print(d, M, "E=", E, st, "time", time.time() - t0)
    print(hard_stats(X, d))


def continuation_pack(X, d, p=20, targets=None, maxiter=250, seed_jitter=0.0):
    """Gradually increase target separation to compress the packing."""
    import numpy as np
    if targets is None:
        targets = [0.55, 0.65, 0.75, 0.82, 0.88, 0.93, 0.97, 1.0, 1.01, 1.02]
    M = X.shape[0]
    rng = np.random.default_rng(12345)
    X = X.copy()
    E = None
    st = None
    for t in targets:
        # warm start with random small jitter to escape symmetric saddles
        if seed_jitter > 0:
            X = (X + rng.normal(0, seed_jitter, X.shape)) % L
        X, E, st, res = lbgfs_pack(X, p=p, target=t, maxiter=maxiter)
        X %= L
    return X, E, st
