#!/usr/bin/env python3
"""Q-Psi closure library: D7 wr S_d symmetrised Delsarte type-LP data for C7^d.

Independent reimplementation for socratic_step21_breakthrough/qpsi_cert.

One-dimensional eigenvalues (C7):
    lam_0(j) = 1;  lam_i(0) = 2 (i>=1);  lam_i(j) = 2 cos(2 pi i j / 7)  (i,j>=1).
Field: Q(alpha), alpha = 2 cos(2 pi/7), alpha^3 + alpha^2 - 2 alpha - 1 = 0
(basis 1, alpha, alpha^2, integer triples for algebraic integers).

K_m(t) = [y^m x^t] (sum_{i,j} lam_i(j) y_i x_j)^d / Mult(d;t)   (m = freq type, t = difference type).
It equals sum_{omega in Omega_m} exp(2 pi i <omega,x>/7) for any x of type t.
"""
import math
import numpy as np


def types(k, nc):
    """All compositions of k into nc parts (ordered), deterministic."""
    out = []
    def rec(pos, rem, cur):
        if pos == nc - 1:
            out.append(tuple(cur + [rem]))
            return
        for v in range(rem + 1):
            rec(pos + 1, rem - v, cur + [v])
    rec(0, k, [])
    return out


def multinom(d, t):
    r = math.factorial(d)
    for x in t: r //= math.factorial(x)
    return r


# ---------- exact Q(alpha) arithmetic for q=7 ----------
# element = c0 + c1*alpha + c2*alpha^2, alpha^3 = 1 + 2 alpha - alpha^2.
# alpha^4 = -1 - alpha + 3 alpha^2.
def alg_mul(x, y):
    x0, x1, x2 = x; y0, y1, y2 = y
    t = x1 * y2 + x2 * y1
    z = x2 * y2
    return (x0 * y0 + t - z,
            x0 * y1 + x1 * y0 + 2 * t - z,
            x0 * y2 + x1 * y1 + x2 * y0 - t + 3 * z)


def lam_triple(i, j, q=7):
    """lam_i(j) as integer triple in basis (1, alpha, alpha^2) for q=7."""
    if i == 0: return (1, 0, 0)
    if j == 0: return (2, 0, 0)
    c = (i * j) % 7
    if c in (1, 6): return (0, 1, 0)          # alpha
    if c in (2, 5): return (-2, 0, 1)          # alpha^2 - 2
    if c in (3, 4): return (1, -1, -1)         # 1 - alpha - alpha^2
    raise ValueError((i, j))


def lam_float(i, j, q=7):
    if i == 0: return 1.0
    if j == 0: return 2.0
    return 2.0 * math.cos(2.0 * math.pi * i * j / q)


def build_K(d, q=7, exact=False):
    """Build K[m,t] = [y^m x^t] P^d / Mult(d;t).

    Returns dict with: types (list of tuples), K (n_m x n_t float), N (orbit sizes),
    Mult (multinomials), and for exact=True K_alg (3 int arrays, n_m x n_t).
    exact only for q=7.
    """
    nc = (q + 1) // 2
    tss = [types(k, nc) for k in range(d + 1)]
    idx = [{t: i for i, t in enumerate(ts)} for ts in tss]
    nm = [len(ts) for ts in tss]
    n = nm[d]
    if exact:
        assert q == 7
        A = (np.ones((1, 1), dtype=np.int64), np.zeros((1, 1), dtype=np.int64), np.zeros((1, 1), dtype=np.int64))
    else:
        A = np.ones((1, 1), dtype=np.float64)
    for k in range(d):
        nn = nm[k + 1]
        if exact:
            An = [np.zeros((nn, nn), dtype=np.int64) for _ in range(3)]
        else:
            An = np.zeros((nn, nn), dtype=np.float64)
        for i in range(nc):
            for j in range(nc):
                nt = np.array([idx[k + 1][tuple(t[a] + (1 if a == j else 0) for a in range(nc))] for t in tss[k]], dtype=np.int64)
                mm = np.array([idx[k + 1][tuple(t[a] + (1 if a == i else 0) for a in range(nc))] for t in tss[k]], dtype=np.int64)
                flat = (nt[:, None] * nn + mm[None, :]).ravel()
                if exact:
                    L = lam_triple(i, j)
                    a0, a1, a2 = A
                    # multiply each triple by L (vectorised via alg_mul expansion)
                    t_ = L[1] * a2 + L[2] * a1
                    z_ = L[2] * a2
                    c0 = L[0] * a0 + t_ - z_
                    c1 = L[0] * a1 + L[1] * a0 + 2 * t_ - z_
                    c2 = L[0] * a2 + L[1] * a1 + L[2] * a0 - t_ + 3 * z_
                    for cc, src in zip(An, (c0, c1, c2)):
                        np.add.at(cc.ravel(), flat, src.ravel())
                else:
                    L = lam_float(i, j, q)
                    np.add.at(An.ravel(), flat, L * A.ravel())
        A = An if not exact else tuple(An)
    tt = tss[d]
    Mult = np.array([multinom(d, t) for t in tt], dtype=np.int64)
    # orbit sizes N_t = Mult(d;t) * 2^{sum t_i, i>=1} for q=7 (mod q: classes i and -i)
    N = np.array([multinom(d, t) * (2 ** sum(t[1:])) for t in tt], dtype=np.int64) if q == 7 else None
    # note: for q=5,2 is still 2; general q: (q-1) signs per class
    if q != 7:
        N = np.array([multinom(d, t) * ((q - 1) ** sum(t[1:])) for t in tt], dtype=np.int64)
    if exact:
        assert np.all(A[0] % Mult[:, None] == 0) and np.all(A[1] % Mult[:, None] == 0) and np.all(A[2] % Mult[:, None] == 0)
        K_alg = tuple((a // Mult[:, None]).T for a in A)  # indexed [m,t]
        out = dict(d=d, q=q, types=tt, Mult=Mult, N=N, K_alg=K_alg, nc=nc)
    out = dict(d=d, q=q, types=tt, Mult=Mult, N=N, nc=nc, K=(A / Mult[:, None]).T.astype(np.float64)).copy() if not exact else out
    if exact:
        alpha = 2.0 * math.cos(2.0 * math.pi / 7.0)
        out['K'] = (K_alg[0].astype(float) + K_alg[1].astype(float) * alpha + K_alg[2].astype(float) * alpha ** 2)
    return out


def phi_from_K(K, N):
    """Normalised character-sum matrix phi_m(t) = K_m(t)/N_m (entries in [-1,1], symmetric)."""
    return K / N[:, None]


def edge_mask(ty, q=7):
    """True for difference types that are edges of C_q^d (all coords in 0,+-1, not all 0)."""
    nc = (q + 1) // 2
    return np.array([(sum(t[1:]) > 0 and all(x == 0 for x in t[2:])) for t in ty], dtype=bool)


def pair_type_law_from_set(words, q=7, d=None):
    """Empirical a_t = (#ordered pairs with diff type t)/|S| for a set of words in Z_q^d."""
    words = [tuple(w) for w in words]
    if d is None: d = len(words[0])
    nc = (q + 1) // 2
    ty = types(d, nc)
    ti = {t: i for i, t in enumerate(ty)}
    n = len(words)
    cnt = np.zeros(len(ty), dtype=np.float64)
    for x in words:
        for y in words:
            diff = [(a - b) % q for a, b in zip(x, y)]
            t = [0] * nc
            for v in diff:
                t[min(v, q - v)] += 1
            cnt[ti[tuple(t)]] += 1
    return ty, cnt / n
