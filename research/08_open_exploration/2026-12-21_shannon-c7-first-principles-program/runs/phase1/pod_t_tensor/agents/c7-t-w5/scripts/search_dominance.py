#!/usr/bin/env python3
"""Search for an exact dominance point: T in a 77/P3/K3 fitting support, maps
A,B,C: F^7 -> F^4 with (A x B x C)T = D4, and maps-only Jacobian rank 64.

If maps-only derivative rank = 64 at (T0,A0,B0,C0), the implicit function
theorem gives: for every T near T0 there are maps with D4 <= T, so Q(T)>=4
on a nonempty Zariski-open subset of the fitting linear space.
"""
import sys
sys.dont_write_bytecode = True
import os, json, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
sys.path.insert(0, HERE)
import numpy as np
from lib_exact import cycle_adj, rank_mod_p

A7 = cycle_adj(7)
N = 7
P = 1000003

def adj(u, v):
    return bool(u == v or A7[u, v])

def masks(t):
    r = 0
    if adj(t[0], t[1]): r |= 1
    if adj(t[0], t[2]): r |= 2
    if adj(t[1], t[2]): r |= 4
    return r

ALL = list(itertools.product(range(N), repeat=3))
SUP = {}
SUP["K3"] = [t for t in ALL if (masks(t) & 7) == 7]
SUP["P3_1"] = [t for t in ALL if (masks(t) & 3) == 3]  # centre mode0: edges 12,13
SUP["F77_357"] = [t for t in ALL if any((masks(t) & m) == m for m in (3, 5, 7))]
SUP["F77_367"] = [t for t in ALL if any((masks(t) & m) == m for m in (3, 6, 7))]
SUP["F77_567"] = [t for t in ALL if any((masks(t) & m) == m for m in (5, 6, 7))]

def vec_idx():
    return [(i, j, k) for i in range(4) for j in range(4) for k in range(4)]

def build_L(A, B, C, sup):
    """64 x n matrix of columns A[:,a] outer B[:,b] outer C[:,c]."""
    cols = []
    for (a, b, c) in sup:
        cols.append(np.einsum('i,j,k->ijk', A[:, a], B[:, b], C[:, c]).reshape(64))
    return np.array(cols, dtype=np.int64).T  # 64 x n

def solve_mod(Amat, b, p):
    """Solve Amat x = b mod p. Amat m x n (m<=n). Return x or None (assumes full row rank)."""
    m, n = Amat.shape
    aug = [[int(Amat[i, j]) % p for j in range(n)] + [int(b[i]) % p] for i in range(m)]
    piv = []
    r = 0
    for c in range(n):
        pr = next((i for i in range(r, m) if aug[i][c] % p), None)
        if pr is None:
            continue
        if pr != r:
            aug[r], aug[pr] = aug[pr], aug[r]
        inv = pow(aug[r][c] % p, p - 2, p)
        aug[r] = [(v * inv) % p for v in aug[r]]
        for i in range(m):
            if i != r and aug[i][c] % p:
                f = aug[i][c]
                aug[i] = [(aug[i][j] - f * aug[r][j]) % p for j in range(n + 1)]
        piv.append(c)
        r += 1
        if r == m:
            break
    if r < m:
        return None
    for i in range(r, m):
        if aug[i][n] % p:
            return None
    x = np.zeros(n, dtype=np.int64)
    for ri, c in enumerate(piv):
        x[c] = aug[ri][n] % p
    return x

def maps_jacobian_rank(A, B, C, T, p):
    cols = []
    for which in range(3):
        for row in range(4):
            for a in range(N):
                d = np.zeros((4, N), dtype=np.int64)
                d[row, a] = 1
                if which == 0:
                    R = np.einsum('ia,jb,kc,abc->ijk', d, B, C, T)
                elif which == 1:
                    R = np.einsum('ia,jb,kc,abc->ijk', A, d, C, T)
                else:
                    R = np.einsum('ia,jb,kc,abc->ijk', A, B, d, T)
                cols.append(R.reshape(64) % p)
    return rank_mod_p(np.array(cols, dtype=np.int64).T % p, p)

def T_array(x, sup):
    T = np.zeros((N, N, N), dtype=np.int64)
    for v, t in zip(x, sup):
        T[t] = int(v)
    return T

def search(support_name, ntries=200, seed=0, need_diag=True):
    sup = SUP[support_name]
    rng = np.random.default_rng(seed)
    d = np.zeros((4, 4, 4), dtype=np.int64)
    for i in range(4):
        d[i, i, i] = 1
    b = d.reshape(64)
    tried = 0
    for tr in range(ntries):
        # random small integer maps, full row rank likely
        A = rng.integers(-2, 3, size=(4, N)).astype(np.int64)
        B = rng.integers(-2, 3, size=(4, N)).astype(np.int64)
        C = rng.integers(-2, 3, size=(4, N)).astype(np.int64)
        if rank_mod_p(A % P, P) < 4 or rank_mod_p(B % P, P) < 4 or rank_mod_p(C % P, P) < 4:
            continue
        L = build_L(A, B, C, sup)
        if rank_mod_p(L % P, P) < 64:
            continue
        tried += 1
        x = solve_mod(L % P, b % P, P)
        if x is None:
            continue
        if need_diag and any(int(x[sup.index((v, v, v))]) % P == 0 for v in range(N)):
            # try to add a kernel vector to fix diagonal; first simple retry with kernel
            pass
        if need_diag and any(int(x[sup.index((v, v, v))]) % P == 0 for v in range(N)):
            continue
        T = T_array(x, sup)
        rk = maps_jacobian_rank(A, B, C, T, P)
        if tr < 5 or rk == 64:
            print(f"{support_name} tr={tr} solvable#{tried} maps-rank={rk} nnz={int(np.count_nonzero(x))}", flush=True)
        if rk == 64:
            return {"support": support_name, "trial": tr, "p": P, "maps_rank": int(rk),
                    "A": A.tolist(), "B": B.tolist(), "C": C.tolist(),
                    "x_mod_p": [int(v) for v in x], "nnz": int(np.count_nonzero(x)),
                    "diag": [int(x[sup.index((v, v, v))]) for v in range(N)],
                    "rank_L_mod_p": int(rank_mod_p(L % P, P))}
    return None

if __name__ == "__main__":
    out = {}
    for name, seed in [("F77_357", 1), ("F77_367", 2), ("F77_567", 3), ("K3", 4), ("P3_1", 5)]:
        r = search(name, ntries=120, seed=seed)
        print("RESULT", name, None if r is None else (r["trial"], r["maps_rank"], r["nnz"]))
        if r is not None:
            out[name] = r
        with open(os.path.join(OUT, "dominance_points.json"), "w") as f:
            json.dump(out, f, indent=1)
