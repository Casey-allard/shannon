#!/usr/bin/env python3
"""Soft-cube torus packing tools for lq-p2-w10 (d=6 continuous torus, L=7/2).

All certification is done separately with exact Fractions (pod2_exact.verify_torus).
Everything here is float discovery only.
"""
from __future__ import annotations

import math
import numpy as np

L = 3.5
D = 6
LOG2 = math.log(2.0)


# ----------------------------------------------------------------------------
# distances
# ----------------------------------------------------------------------------
def wrap_signed(diff):
    """Wrap coordinate differences into [-L/2, L/2)."""
    return diff - L * np.round(diff / L)


def dist_dense(X):
    """Return Dmax (n,n) cyclic L_inf distance matrix (diagonal 0)."""
    n, d = X.shape
    diff = X[:, None, :] - X[None, :, :]
    diff = wrap_signed(diff)
    ad = np.abs(diff)
    return ad.max(axis=2)


def min_sep_dense(X):
    """Exact-float minimum pairwise cyclic L_inf separation (off diagonal)."""
    n = X.shape[0]
    if n < 2:
        return float("inf")
    Dm = dist_dense(X)
    Dm[np.arange(n), np.arange(n)] = np.inf
    return float(Dm.min())


def exact_contact_list(X, r):
    """All pairs i<j with cyclic L_inf distance <= r (dense O(n^2))."""
    n = X.shape[0]
    diff = X[:, None, :] - X[None, :, :]
    diff = wrap_signed(diff)
    ad = np.abs(diff)
    Dm = ad.max(axis=2)
    ii, jj = np.where(np.triu(Dm <= r, 1))
    return ii, jj, ad[ii, jj], np.sign(diff[ii, jj])


# ----------------------------------------------------------------------------
# energy / gradient, dense (exact max or smoothed max)
# ----------------------------------------------------------------------------
def energy_grad_dense(X, mu, beta=20.0, exact=False, potential="quad"):
    """E = sum_{i<j} phi(mu - dtilde_ij) with phi(t)=0.5*t^2 for t>0.

    dtilde = exact max_k |s_k| when exact=True else logsumexp(beta*|s_k|)/beta.
    Returns (energy, grad (n,d), dtilde_max_contact, min_sep_exact).
    """
    n, d = X.shape
    diff = X[:, None, :] - X[None, :, :]
    diff = wrap_signed(diff)
    ad = np.abs(diff)
    if exact:
        am = ad.argmax(axis=2)
        Dm = np.take_along_axis(ad, am[:, :, None], axis=2)[:, :, 0]
    else:
        logits = beta * ad
        mx = logits.max(axis=2)
        e = np.exp(logits - mx[:, :, None])
        S = e.sum(axis=2)
        Dm = mx / beta + np.log(S) / beta
        am = None

    # only i<j
    iu, ju = np.triu_indices(n, 1)
    Dp = Dm[iu, ju]
    t = mu - Dp
    act = t > 0
    if potential == "quad":
        E = float(0.5 * np.sum(t[act] ** 2))
        coef = -t[act]
    elif potential == "cubic":
        # phi(t) = t^3/3 ; derivative t^2
        E = float(np.sum(t[act] ** 3) / 3.0)
        coef = -(t[act] ** 2)
    else:
        raise ValueError(potential)

    grad = np.zeros((n, d), dtype=np.float64)
    if act.any():
        I = iu[act]
        J = ju[act]
        if exact:
            kk = am[I, J]
            sgn = np.sign(diff[I, J, kk])
            # add coef*sgn to coord kk of I, opposite to J
            np.add.at(grad, (I, kk), coef * sgn)
            np.add.at(grad, (J, kk), -coef * sgn)
        else:
            eS = e[I, J, :] / S[I, J][:, None]
            sgn = np.sign(diff[I, J, :])
            contrib = (coef[:, None] * eS) * sgn
            for k in range(d):
                grad[:, k] += np.bincount(I, weights=contrib[:, k], minlength=n)
                grad[:, k] -= np.bincount(J, weights=contrib[:, k], minlength=n)

    Dtrue = ad.max(axis=2)
    Dtrue[np.arange(n), np.arange(n)] = np.inf
    return E, grad, Dp, float(Dtrue.min())


# ----------------------------------------------------------------------------
# energy / gradient, sparse via cKDTree on the periodic torus
# ----------------------------------------------------------------------------
def neighbor_pairs(X, r, k=320, workers=8):
    """All torus L_inf pairs i<j with distance <= r, via vectorized KDTree query."""
    from scipy.spatial import cKDTree

    n, d = X.shape
    X = np.mod(X, L)
    X = np.where(X >= L, 0.0, X)
    tree = cKDTree(X, boxsize=L)
    dd, ii = tree.query(X, k=min(k, n), p=np.inf,
                        distance_upper_bound=r + 1e-12, workers=workers)
    if n == 1:
        return np.zeros((0, 2), dtype=np.int64)
    # saturation check: some row's k-th returned point is within bound -> may miss pairs
    if np.any(np.isfinite(dd[:, -1]) & (dd[:, -1] <= r + 1e-12)):
        pairs = tree.query_pairs(r=r + 1e-12, p=np.inf, output_type="ndarray")
        return pairs.astype(np.int64)
    I = np.repeat(np.arange(n, dtype=np.int64), dd.shape[1])
    J = ii.ravel().astype(np.int64)
    D = dd.ravel()
    m = (J < n) & (I < J) & (D <= r + 1e-12)
    return np.stack([I[m], J[m]], axis=1)


def energy_grad_sparse(X, mu, beta=20.0, exact=False, potential="quad",
                       workers=8, k=320):
    """Sparse version: only pairs within (approximately) mu are queried.

    For exact=False, dtilde >= max_k, so any pair with dtilde < mu has
    max_k < mu and is returned by the neighbor query at radius mu.
    For exact=True only pairs with max_k < mu are needed.
    """
    n, d = X.shape
    Xc = np.mod(X, L)
    Xc = np.where(Xc >= L, 0.0, Xc)
    pairs = neighbor_pairs(Xc, mu, k=k, workers=workers)
    grad = np.zeros((n, d), dtype=np.float64)
    if len(pairs) == 0:
        return 0.0, grad, None, None
    I = pairs[:, 0].astype(np.int64)
    J = pairs[:, 1].astype(np.int64)
    s = Xc[I] - Xc[J]
    s = wrap_signed(s)
    ad = np.abs(s)

    if exact:
        kk = ad.argmax(axis=1)
        dt = ad[np.arange(len(I)), kk]
    else:
        logits = beta * ad
        mx = logits.max(axis=1)
        e = np.exp(logits - mx[:, None])
        S = e.sum(axis=1)
        dt = mx / beta + np.log(S) / beta

    t = mu - dt
    act = t > 0
    if not act.any():
        return 0.0, grad, dt, None
    I = I[act]; J = J[act]; s = s[act]; t = t[act]
    if potential == "quad":
        E = float(0.5 * np.sum(t ** 2)); coef = -t
    elif potential == "cubic":
        E = float(np.sum(t ** 3) / 3.0); coef = -(t ** 2)
    else:
        raise ValueError(potential)

    if exact:
        kk = kk[act]
        sgn = np.sign(s[np.arange(len(I)), kk])
        contrib = coef * sgn
        for k in range(d):
            m = kk == k
            if not m.any():
                continue
            grad[:, k] += np.bincount(I[m], weights=contrib[m], minlength=n)
            grad[:, k] -= np.bincount(J[m], weights=contrib[m], minlength=n)
    else:
        ea = e[act]
        Sa = S[act]
        pk = ea / Sa[:, None]
        sgn = np.sign(s)
        contrib = (coef[:, None] * pk) * sgn
        for k in range(d):
            grad[:, k] += np.bincount(I, weights=contrib[:, k], minlength=n)
            grad[:, k] -= np.bincount(J, weights=contrib[:, k], minlength=n)
    return E, grad, dt, None


# ----------------------------------------------------------------------------
# optimizers
# ----------------------------------------------------------------------------
def run_lbfgs(X0, mu, beta=20.0, exact=False, maxiter=600, maxfun=200000,
              ftol=1e-16, gtol=1e-12, sparse=True, verbose=False,
              callback=None, potential="quad", workers=8, k=320):
    from scipy.optimize import minimize

    n, d = X0.shape
    hist = {"evals": 0, "best_E": float("inf"), "best_X": None}

    def eval_eg(X, exact_flag):
        if sparse:
            return energy_grad_sparse(X, mu, beta=beta, exact=exact_flag,
                                      potential=potential, workers=workers, k=k)
        return energy_grad_dense(X, mu, beta=beta, exact=exact_flag,
                                 potential=potential)

    def fg(flat):
        X = flat.reshape(n, d)
        E, g, _, _ = eval_eg(X, exact)
        hist["evals"] += 1
        if E < hist["best_E"]:
            hist["best_E"] = E
            hist["best_X"] = X.copy()
        return E, g.ravel()

    def cb(xk):
        if callback is not None:
            callback(xk.reshape(n, d), hist)

    res = minimize(fg, X0.ravel(), jac=True, method="L-BFGS-B",
                   callback=cb if callback is not None else None,
                   options={"maxiter": maxiter, "maxfun": maxfun,
                            "ftol": ftol, "gtol": gtol, "maxls": 80,
                            "maxcor": 20})
    Xbest = hist["best_X"] if hist["best_X"] is not None else res.x.reshape(n, d)
    Ebest, gbest, _, _ = eval_eg(Xbest, exact)
    return Xbest, Ebest, res, hist


def run_adam(X0, mu, beta=20.0, exact=False, steps=2000, lr=0.01,
             sparse=True, potential="quad", verbose=False):
    """Adam with cosine lr decay. Returns X, last energy."""
    n, d = X0.shape
    X = X0.copy()
    m = np.zeros_like(X)
    v = np.zeros_like(X)
    eg = energy_grad_sparse if sparse else energy_grad_dense
    for t in range(1, steps + 1):
        E, g, _, _ = eg(X, mu, beta=beta, exact=exact, potential=potential)
        m = 0.9 * m + 0.1 * g
        v = 0.999 * v + 0.001 * g * g
        mh = m / (1 - 0.9 ** t)
        vh = v / (1 - 0.999 ** t)
        cur_lr = lr * (0.5 * (1 + math.cos(math.pi * t / steps)))
        X = X - cur_lr * mh / (np.sqrt(vh) + 1e-8)
        X %= L
        if verbose and (t % 200 == 0 or t == steps):
            print(f"  adam {t} E={E:.6f} minsep={min_sep_dense(X):.5f}", flush=True)
    E, g, _, _ = eg(X, mu, beta=beta, exact=exact, potential=potential)
    return X, E


def run_fire(X0, mu, beta=20.0, exact=False, steps=2000, dt=0.02,
             dtmax=0.1, sparse=True, potential="quad", verbose=False,
             callback=None):
    """FIRE (Fast Inertial Relaxation Engine) minimizer."""
    n, d = X0.shape
    X = X0.copy()
    v = np.zeros_like(X)
    eg = energy_grad_sparse if sparse else energy_grad_dense
    alpha = 0.1
    npos = 0
    nmin = 5
    finc = 1.1
    fdec = 0.5
    alpha0 = 0.1
    f_alpha = 0.99
    E = float("inf")
    minsep = min_sep_dense(X)
    bestE = float("inf"); bestX = X.copy()
    for t in range(steps):
        E, g, _, _ = eg(X, mu, beta=beta, exact=exact, potential=potential)
        if E < bestE:
            bestE = E; bestX = X.copy()
        F = -g
        v += dt * F
        P = float(np.sum(F * v))
        if P > 0:
            npos += 1
            vnorm = float(np.linalg.norm(v))
            fnorm = float(np.linalg.norm(F))
            if fnorm > 0:
                v = (1 - alpha) * v + alpha * F * (vnorm / fnorm)
            if npos > nmin:
                dt = min(dt * finc, dtmax)
                alpha *= f_alpha
                npos = 0
        else:
            npos = 0
            v[:] = 0.0
            dt *= fdec
            alpha = alpha0
        X = X + dt * v
        X %= L
        if verbose and (t % 200 == 0):
            print(f"  fire {t} E={E:.6f} minsep={min_sep_dense(X):.5f} dt={dt:.4f}", flush=True)
        if callback is not None and (t % 200 == 0):
            callback(X, E, t)
    E, g, _, _ = eg(X, mu, beta=beta, exact=exact, potential=potential)
    return X, E, bestX, bestE


# ----------------------------------------------------------------------------
# initialization helpers
# ----------------------------------------------------------------------------
def load_seed(path, d=D):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(t) for t in s.replace(",", " ").split()]
            if len(vals) == d:
                pts.append(vals)
    return np.array(pts, dtype=np.float64)


def sobol_uniform(M, d, seed=0):
    from scipy.stats import qmc
    m = int(math.ceil(math.log2(max(M, 2))))
    so = qmc.Sobol(d=d, scramble=True, seed=seed)
    pts = so.random_base2(m)
    if pts.shape[0] < M:
        pts = np.vstack([pts, so.random(1)])
    return (pts[:M] * L).astype(np.float64)


def hole_candidates(X, n_cand=2000, rng=None, mode="random"):
    """Pick candidate insertion points maximising distance to X (float)."""
    d = X.shape[1]
    if mode == "grid":
        # half-integer lattice (2*7^d points would be too many for d=6); subsample
        q = 2
        g = np.arange(0, int(L * q)) / q
        rng = rng or np.random.default_rng(0)
        Y = g[rng.integers(0, len(g), size=n_cand)]
        C = np.stack([g[rng.integers(0, len(g), size=n_cand)] for _ in range(d)], axis=1)
    else:
        rng = rng or np.random.default_rng(0)
        C = rng.random((n_cand, d)) * L
    # chunked nearest distance
    best = np.full(len(C), np.inf)
    for i in range(0, len(X), 128):
        chunk = X[i:i + 128]
        diff = C[:, None, :] - chunk[None, :, :]
        diff = wrap_signed(diff)
        dd = np.abs(diff).max(axis=2)
        best = np.minimum(best, dd.min(axis=1))
    idx = int(np.argmax(best))
    return C[idx], float(best[idx])


def scale_seed_to_sep(points_half_int):
    """d6_M1118 is integer in Z7^6; map x -> x/2 into torus [0,3.5)."""
    return np.array(points_half_int, dtype=np.float64) / 2.0


# ----------------------------------------------------------------------------
# snapping to exact rationals and verification
# ----------------------------------------------------------------------------
def snap_grid(X, q):
    """Round each coordinate to nearest multiple of 1/q on the cyclic torus.

    q must be even so that L*q = 7q/2 is an integer.  Returns integer array U
    with coordinates in [0, L*q) (i.e. x = U/q).
    """
    assert q % 2 == 0, "q must be even so L*q is an integer"
    P = int(round(L * q))  # 7q/2
    U = np.rint(X * q).astype(np.int64)
    U %= P
    return U, P


def U_to_frac_strings(U, q):
    from fractions import Fraction
    out = []
    for row in U:
        r = []
        for v in row:
            f = Fraction(int(v), q)
            r.append(str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}")
        out.append(r)
    return out


def U_min_sep_exact_float(U, q):
    """Float evaluation of the exact difference on integer grid U (period P)."""
    P = int(round(L * q))
    n, d = U.shape
    X = U.astype(np.float64)
    best = float("inf")
    for i in range(n - 1):
        diff = np.abs(X[i + 1:] - X[i])
        cyc = np.minimum(diff, P - diff)
        rowmin = cyc.max(axis=1)
        best = min(best, float(rowmin.min()))
    return best / q
