#!/usr/bin/env python3
"""Wedge B / Track B2: numerical minimum slice rank of indep_zero 3-tensors.

indep_zero(G): T(u,u,u) = 1 (WLOG by per-vertex rescaling of coordinate 1),
               T(x,y,z) = 0 whenever {x,y,z} is an independent set of G of size >= 2.
Slice decomposition with split (r1,r2,r3):
  S = sum_k a_k(x) B_k(y,z) + sum_k c_k(y) D_k(x,z) + sum_k e_k(z) F_k(x,y).
Minimise squared residual on the constrained entries with L-BFGS, many restarts.
Since {SR <= r} is Zariski-closed, residual -> 0 (with bounded diag) certifies numerically
that an indep_zero tensor of slice rank <= r exists (up to numerical tolerance).
Usage: wb_b2_minsr.py <graph> <r> [restarts]
graphs: C5, C7, C7c, C5x2, C7x2
"""
import sys, json, itertools, time
import numpy as np
from scipy.optimize import minimize


def cycle_adj(n):
    A = np.zeros((n, n), bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = True
    return A


def strong(A, B):
    n, m = len(A), len(B)
    IA = A | np.eye(n, dtype=bool)
    IB = B | np.eye(m, dtype=bool)
    C = np.kron(IA, IB).astype(bool)
    np.fill_diagonal(C, False)
    return C


def disjoint(A, B):
    n, m = len(A), len(B)
    C = np.zeros((n + m, n + m), bool)
    C[:n, :n] = A; C[n:, n:] = B
    return C


def join(A, B):
    C = disjoint(A, B)
    n = len(A)
    C[:n, n:] = True; C[n:, :n] = True
    return C


def petersen():
    from itertools import combinations
    V = list(combinations(range(5), 2))
    A = np.array([[len(set(a) & set(b)) == 0 for b in V] for a in V], bool)
    return A


def kneser(n, k):
    from itertools import combinations
    V = list(combinations(range(n), k))
    return np.array([[len(set(a) & set(b)) == 0 for b in V] for a in V], bool)


def graph(name):
    if name == "K72":
        return kneser(7, 2)
    if name.startswith("Cyc"):
        return cycle_adj(int(name[3:]))
    if name == "C5uC5":
        return disjoint(cycle_adj(5), cycle_adj(5))
    if name == "C5jC5":
        return join(cycle_adj(5), cycle_adj(5))
    if name == "C5uC7":
        return disjoint(cycle_adj(5), cycle_adj(7))
    if name == "Pet":
        return petersen()
    if name.startswith("rand"):  # rand<n>_<p>_<seed>
        n, p, sd = name[4:].split('_')
        rng = np.random.default_rng(int(sd))
        U = np.triu(rng.random((int(n), int(n))) < float(p), 1)
        return U | U.T
    if name == "C5":
        return cycle_adj(5)
    if name == "C7":
        return cycle_adj(7)
    if name == "C7c":
        A = cycle_adj(7)
        C = ~A
        np.fill_diagonal(C, False)
        return C
    if name == "C5x2":
        return strong(cycle_adj(5), cycle_adj(5))
    if name == "C7x2":
        return strong(cycle_adj(7), cycle_adj(7))
    raise ValueError(name)


def masks(A):
    n = len(A)
    NA = ~A
    np.fill_diagonal(NA, False)  # NA[x,y]: distinct non-adjacent
    E = np.eye(n, dtype=bool)
    # pairwise "independent-or-equal": eq or nonadjacent
    P = NA | E
    Z = P[:, :, None] & P[:, None, :] & P[None, :, :]  # all pairs eq-or-nonadj
    D = np.zeros((n, n, n), bool)
    for u in range(n):
        D[u, u, u] = True
    Z &= ~D  # range size >= 2 and independent
    return Z, D


def unpack(theta, n, r):
    r1, r2, r3 = r
    i = 0
    out = []
    for rk in (r1, r2, r3):
        v = theta[i:i + rk * n].reshape(rk, n); i += rk * n
        M = theta[i:i + rk * n * n].reshape(rk, n, n); i += rk * n * n
        out.append((v, M))
    return out


def build(parts):
    (a, B), (c, Dm), (e, F) = parts
    S = np.einsum('kx,kyz->xyz', a, B) + np.einsum('ky,kxz->xyz', c, Dm) + np.einsum('kz,kxy->xyz', e, F)
    return S


def fg(theta, n, r, Z, Dg, lam):
    parts = unpack(theta, n, r)
    S = build(parts)
    R = np.zeros_like(S)
    R[Z] = S[Z]
    R[Dg] = S[Dg] - 1.0
    f = (R ** 2).sum() + lam * (theta ** 2).sum()
    G = 2 * R
    (a, B), (c, Dm), (e, F) = parts
    ga = np.einsum('xyz,kyz->kx', G, B); gB = np.einsum('xyz,kx->kyz', G, a)
    gc = np.einsum('xyz,kxz->ky', G, Dm); gD = np.einsum('xyz,ky->kxz', G, c)
    ge = np.einsum('xyz,kxy->kz', G, F); gF = np.einsum('xyz,kz->kxy', G, e)
    g = np.concatenate([ga.ravel(), gB.ravel(), gc.ravel(), gD.ravel(), ge.ravel(), gF.ravel()])
    g += 2 * lam * theta
    return f, g


def splits(r):
    out = []
    for r1 in range(r, -1, -1):
        for r2 in range(min(r1, r - r1), -1, -1):
            r3 = r - r1 - r2
            if r3 <= r2:
                out.append((r1, r2, r3))
    return out


def run(name, r, restarts=6, seed=0, maxiter=4000):
    A = graph(name)
    n = len(A)
    Z, Dg = masks(A)
    rng = np.random.default_rng(seed)
    best = {}
    for sp in splits(r):
        dim = sum(rk * (n + n * n) for rk in sp)
        bres = np.inf
        for t in range(restarts):
            th = rng.standard_normal(dim) * 0.5
            lam = 1e-6
            res = minimize(fg, th, args=(n, sp, Z, Dg, lam), jac=True, method='L-BFGS-B',
                           options={'maxiter': maxiter, 'ftol': 1e-16, 'gtol': 1e-12})
            S = build(unpack(res.x, n, sp))
            resid = float(np.sqrt((S[Z] ** 2).sum() + ((S[Dg] - 1) ** 2).sum()))
            norm = float(np.abs(res.x).max())
            if resid < bres:
                bres = resid; bnorm = norm
            if bres < 1e-6:
                break
        best[str(sp)] = (bres, bnorm)
    return n, int(Z.sum()), best


if __name__ == "__main__":
    name = sys.argv[1]; r = int(sys.argv[2])
    restarts = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    t0 = time.time()
    n, nz, best = run(name, r, restarts)
    mn = min(v[0] for v in best.values())
    print(json.dumps({"graph": name, "n": n, "zero_constraints": nz, "r": r,
                      "min_resid": mn, "by_split": {k: [round(v[0], 8), round(v[1], 3)] for k, v in best.items()},
                      "secs": round(time.time() - t0, 1)}), flush=True)
