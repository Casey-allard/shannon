#!/usr/bin/env python3
"""Shared helpers for the TEMPORAL seat scripts (temporal_*.py).  Written from the definitions; no code is imported from
other campaigns.  States of C7^n are tuples in Z7^n, indexed base-7 with the first coordinate most significant
(index = 49 x1 + 7 x2 + x3 at n = 3, 7a + b at n = 2), the repository convention.

W = (I + s A(C7))^{tensor n};  m(p) = p^T W p on the simplex;  KKT at support S: W_SS p_S = m 1, (W p)_y >= m off S.
lam_min(K_T): smallest eigenvalue of sqrt(p) W_SS sqrt(p) / m on the orthogonal complement of sqrt(p) (the convention
of golden_n3.py).  For a KKT point, lam_min(K_T) > 0  <=>  W_SS is positive definite (seat file, Lemma 2).
"""
import itertools
import math
from fractions import Fraction as Fr

import numpy as np

U1 = 1 / (2 * math.cos(math.pi / 7))
PHI_INV = (5 ** 0.5 - 1) / 2
A7 = np.zeros((7, 7))
for _i in range(7):
    A7[_i, (_i + 1) % 7] = A7[_i, (_i - 1) % 7] = 1


def sigma(k):
    """Positive-definiteness threshold of a run of k consecutive symbols: T_k = I + sA(P_k) > 0 iff s < sigma(k).
    k = 7 means a full 7-cycle fibre (threshold u1, equal to sigma(6))."""
    if k <= 1:
        return math.inf
    if k >= 7:
        return U1
    return 1 / (2 * math.cos(math.pi / (k + 1)))


def W1(s):
    return np.eye(7) + s * A7


def Wn(s, n):
    out = W1(s)
    for _ in range(n - 1):
        out = np.kron(out, W1(s))
    return out


def dWn(s, n):
    """d/ds of W_s^{tensor n} (product rule), used for the one-sided derivatives m'(s+-) = p^T W' p (Danskin)."""
    tot = np.zeros((7 ** n, 7 ** n))
    for i in range(n):
        f = None
        for j in range(n):
            blk = A7 if j == i else W1(s)
            f = blk if f is None else np.kron(f, blk)
        tot += f
    return tot


def states(n):
    return list(itertools.product(range(7), repeat=n))


def kkt(W, S, maxit=2000, tol_neg=1e-13, tol_slack=1e-12):
    """Active-set iteration for a first-order KKT point starting from support S (drop most negative weight, add most
    violated outside state).  Returns (p, m, support) or None.  It does not enforce second-order conditions."""
    S = set(int(i) for i in S)
    N = len(W)
    for _ in range(maxit):
        idx = np.array(sorted(S))
        try:
            z = np.linalg.solve(W[np.ix_(idx, idx)], np.ones(len(idx)))
        except np.linalg.LinAlgError:
            return None
        if z.sum() <= 0:
            return None
        ps, m = z / z.sum(), 1 / z.sum()
        if ps.min() < -tol_neg:
            S.discard(int(idx[np.argmin(ps)]))
            continue
        p = np.zeros(N)
        p[idx] = np.maximum(ps, 0)
        sl = W @ p - m
        sl[idx] = np.inf
        if sl.min() < -tol_slack:
            S.add(int(np.argmin(sl)))
            continue
        return p, m, tuple(idx.tolist())
    return None


def lam_min_KT(p, W):
    S = np.flatnonzero(p > 0)
    sq = np.sqrt(p[S])
    m = p @ W @ p
    M = sq[:, None] * W[np.ix_(S, S)] * sq[None, :] / m
    Q, _ = np.linalg.qr(np.column_stack([sq, np.eye(len(S))[:, :len(S) - 1]]))
    B = Q[:, 1:]
    ev, V = np.linalg.eigh(B.T @ M @ B)
    # y = B V[:,0] is the eigenvector in sqrt(p)-scaled coordinates; v = sqrt(p) * y is the direction in p-coordinates
    # (sum v = sqrt(p).y = 0 and v^T W_SS v = m * ev[0] * |y|^2)
    return float(ev[0]), sq * (B @ V[:, 0])


def min_slack(p, W):
    m = p @ W @ p
    sl = W @ p - m
    sl[p > 0] = np.inf
    return float(sl.min())


def c1(p, W, n):
    """C1 = 2 Var_p(h) + E - Var_q(r) (W4_C1N3 section 1), float."""
    S = np.flatnonzero(p > 0)
    X = states(n)
    ps, Ws = p[S], W[np.ix_(S, S)]
    As = np.array([[sum(1 for u, v in zip(X[i], X[j]) if (u - v) % 7 in (1, 6)) for j in S] for i in S], dtype=float)
    m = ps @ Ws @ ps
    Q = np.outer(ps, ps) * Ws / m
    h = (Ws * As) @ ps / m
    E = (Q * As).sum()
    R = As - h[:, None] - h[None, :] + E
    return float(2 * (ps * (h - E) ** 2).sum() + E - (Q * R * R).sum())


def runs_of(symbols):
    """Maximal cyclic runs of consecutive symbols in a subset of Z7; returns list of lengths (7 for the full cycle)."""
    sset = set(symbols)
    if len(sset) == 7:
        return [7]
    out = []
    for a in sset:
        if (a - 1) % 7 in sset:
            continue
        L = 1
        while (a + L) % 7 in sset:
            L += 1
        out.append(L)
    return sorted(out, reverse=True)


def run_profile(support, n):
    """For each coordinate direction i: histogram of run lengths over all lines (other coordinates fixed).
    Returns ({i: {length: count}}, max run, list of (direction, line, run) witnesses of the max run)."""
    X = states(n)
    pts = [X[j] for j in support]
    prof, mx, wit = {}, 0, []
    for i in range(n):
        lines = {}
        for x in pts:
            key = x[:i] + x[i + 1:]
            lines.setdefault(key, []).append(x[i])
        hist = {}
        for key, syms in lines.items():
            for L in runs_of(syms):
                hist[L] = hist.get(L, 0) + 1
                if L > mx:
                    mx, wit = L, []
                if L == mx:
                    wit.append((i, key, sorted(syms)))
        prof[i] = dict(sorted(hist.items()))
    return prof, mx, wit


def exact_pd(support, n, s_frac):
    """Exact positive-definiteness of W_SS at rational s = a/b.  The matrix b^n W_SS has integer entries
    b^(n-w) a^w; fraction-free Bareiss elimination without pivoting returns its leading principal minors M_1, M_2, ...
    exactly (integers).  Sylvester: PD iff all of them are > 0.  Returns (is_pd, smallest LDL pivot M_j/M_{j-1} as a
    Fraction, number of negative pivots) -- the pivot signs give the inertia when no minor vanishes."""
    X = states(n)
    S = list(support)
    k = len(S)
    a_, b_ = s_frac.numerator, s_frac.denominator
    ent = [b_ ** (n - w) * a_ ** w for w in range(n + 1)]
    M = [[0] * k for _ in range(k)]
    for i in range(k):
        for j in range(k):
            w, ok = 0, True
            for u, v in zip(X[S[i]], X[S[j]]):
                d = (u - v) % 7
                if d in (1, 6):
                    w += 1
                elif d:
                    ok = False
                    break
            M[i][j] = ent[w] if ok else 0
    minors = []
    prev = 1
    for j in range(k):
        if M[j][j] == 0:
            return False, Fr(0), None
        minors.append(M[j][j])
        piv = M[j][j]
        for i in range(j + 1, k):
            Mi, Mj, mij = M[i], M[j], M[i][j]
            for l in range(j + 1, k):
                Mi[l] = (piv * Mi[l] - mij * Mj[l]) // prev     # exact division (Bareiss)
        prev = piv
    pivots = [Fr(minors[0])] + [Fr(minors[j], minors[j - 1]) for j in range(1, k)]
    neg = sum(1 for v in pivots if v < 0)
    return neg == 0, min(pivots), neg


def proj_simplex_rows(V):
    U = -np.sort(-V, axis=1)
    css = np.cumsum(U, axis=1) - 1
    k = np.arange(1, V.shape[1] + 1)
    rho = V.shape[1] - 1 - np.argmax((U - css / k > 0)[:, ::-1], axis=1)
    th = css[np.arange(V.shape[0]), rho] / (rho + 1)
    return np.maximum(V - th[:, None], 0)


def fista_batch(W, P0, iters=4000):
    """Projected accelerated gradient with adaptive restart on many starting points at once (rows of P0)."""
    L = 2 * np.linalg.eigvalsh(W)[-1]
    x, y, t = P0.copy(), P0.copy(), np.ones(len(P0))
    fx = ((x @ W) * x).sum(axis=1)
    for _ in range(iters):
        xn = proj_simplex_rows(y - (2 / L) * (y @ W))
        fn = ((xn @ W) * xn).sum(axis=1)
        tn = (1 + np.sqrt(1 + 4 * t * t)) / 2
        bad = fn > fx
        y = np.where(bad[:, None], xn, xn + ((t - 1) / tn)[:, None] * (xn - x))
        t = np.where(bad, 1.0, tn)
        x, fx = xn, fn
    return x, fx


def local_min_from(W, p0, rng, max_rounds=40, iters=3000):
    """From a starting point: FISTA, active-set KKT refinement, then a second-order check; if lam_min(K_T) <= 0 step
    along the negative-curvature direction and repeat.  Returns (p, m, support, lam_min) of a strict local minimiser
    (lam_min > 0 and all off-support slacks >= 0), or None."""
    x = p0.copy()
    for _ in range(max_rounds):
        xb, _ = fista_batch(W, x[None, :], iters)
        r = kkt(W, np.flatnonzero(xb[0] > 1e-10))
        if r is None:
            x = np.abs(xb[0] + 1e-3 * rng.random(len(x)))
            x /= x.sum()
            continue
        p, m, S = r
        lm, vdir = lam_min_KT(p, W)
        if lm > 1e-10:
            return p, m, S, lm
        # saddle (or degenerate): move along the negative-curvature direction, keeping p >= 0
        Sx = np.flatnonzero(p > 0)
        v = np.zeros(len(p))
        v[Sx] = vdir
        neg = v < 0
        tmax = np.min(p[neg] / -v[neg]) if neg.any() else 1.0
        x = np.maximum(p + 0.5 * tmax * v, 0)
        x += 1e-6 * rng.random(len(x))
        x /= x.sum()
    return None
