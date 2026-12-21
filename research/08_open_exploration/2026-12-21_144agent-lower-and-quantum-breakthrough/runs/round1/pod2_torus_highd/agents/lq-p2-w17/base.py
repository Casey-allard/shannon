#!/usr/bin/env python3
"""Blow-up reduction of the k=4 quotient graph to a 343-vertex base graph.

The image F of the cube in G=F7^6 has |F|=9261 and Fourier support size 343,
so F is invariant under a subgroup K of order 343, K subset F.  Any
independent set I in G meets each K-coset at most once, hence projects to an
independent set in the base Cayley graph on G/K = F7^3 with connection set
Fbar = F/K of size 27.  alpha(G,F) = alpha(base).

This script computes K, Fbar, solves max independent set exactly with
scipy.optimize.milp (HiGHS), and writes base_graph.json + base_I.json.
"""
from __future__ import annotations
import json, sys, time
import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import quot, ig

D, T = 10, 6
N = 7 ** T


def nullspace_f7(M):
    """Basis of {x in F7^m : M x = 0}; M is (r,m) over F7."""
    M = np.array(M, dtype=np.int64) % 7
    r, m = M.shape
    piv = []
    row = 0
    for c in range(m):
        p = None
        for i in range(row, r):
            if M[i, c] % 7:
                p = i; break
        if p is None:
            continue
        M[[row, p]] = M[[p, row]]
        inv = pow(int(M[row, c]), -1, 7)
        M[row] = (M[row] * inv) % 7
        for i in range(r):
            if i != row and M[i, c]:
                M[i] = (M[i] - int(M[i, c]) * M[row]) % 7
        piv.append(c); row += 1
        if row == r:
            break
    free = [c for c in range(m) if c not in piv]
    basis = []
    for f in free:
        x = np.zeros(m, dtype=np.int64); x[f] = 1
        for i, c in enumerate(piv):
            x[c] = (-M[i, f]) % 7
        basis.append(x % 7)
    return np.array(basis, dtype=np.int64)


def main():
    rows, pivots, nonpiv, F = ig.load_H()
    # Fourier support
    ind = np.zeros(N); ind[F] = 1.0
    ev = np.fft.fftn(ind.reshape((7,) * T)).real
    nz = np.flatnonzero(np.abs(ev) > 1e-6)
    print("Fourier support size", len(nz), "|F|", len(F))
    yd = ig.digits_of(nz)
    # G digits order: label = sum d[j] * 7^(5-j).  dual pairing y.g = sum y_j g_j.
    # Nullspace of yd (as rows) over F7 gives K in digit coordinates.
    Kb = nullspace_f7(yd)
    print("K basis digits:\n", Kb, "dim", len(Kb))
    # K elements, check invariance and K subset F
    coeffs = np.array(np.meshgrid(*([range(7)] * len(Kb)), indexing="ij")).reshape(len(Kb), -1).T
    Kd = (coeffs @ Kb) % 7
    Klab = ig.encode(Kd)
    print("|K|", len(np.unique(Klab)), "K subset F:", np.all(np.isin(Klab, F)))
    # verify invariance F+K=F
    Fd = ig.digits_of(F)
    chk = np.sort(ig.encode((Fd[:100, None, :] + Kd[None, :, :]).reshape(-1, T) % 7))
    print("spot invariance ok:", np.all(np.isin(chk, F)))
    # quotient map G -> G/K: coordinates in a complement. Use basis completion of Kb.
    # Build canonical coset label by reducing along K basis rows (RREF of K).
    Kr, Kpiv = quot.rref(Kb) if False else (None, None)
    # RREF over F7 on length-6 rows
    def rref6(basis):
        rows6 = [np.array(v, dtype=np.int64) % 7 for v in basis]
        piv = []; r = 0
        for c in range(T):
            p = None
            for i in range(r, len(rows6)):
                if rows6[i][c] % 7:
                    p = i; break
            if p is None:
                continue
            rows6[r], rows6[p] = rows6[p], rows6[r]
            inv = pow(int(rows6[r][c]), -1, 7)
            rows6[r] = (rows6[r] * inv) % 7
            for i in range(len(rows6)):
                if i != r and rows6[i][c]:
                    rows6[i] = (rows6[i] - int(rows6[i][c]) * rows6[r]) % 7
            piv.append(c); r += 1
        return rows6[:r], piv

    Kr, Kp = rref6(Kb)
    print("K rref", Kr, "pivots", Kp)
    nonp = [j for j in range(T) if j not in Kp]
    def qmap(digits):
        V = np.array(digits, dtype=np.int64) % 7
        V = V.copy()
        for i, p in enumerate(Kp):
            c = V[:, p]
            V = (V - c[:, None] * Kr[i][None, :]) % 7
        lab = np.zeros(len(V), dtype=np.int64)
        for j in nonp:
            lab = lab * 7 + V[:, j]
        return lab
    kl = qmap(Kd)
    print("qmap(K) unique:", np.unique(kl))
    Fl = np.unique(qmap(Fd))
    print("|Fbar|", len(Fl), "Fbar:", Fl.tolist())
    # base graph adjacency: on 343 vertices, u-v in Fbar (digitwise mod 7)
    nb = 343
    Fb_d = ig.digits_of(Fl, t=3)
    base_adj = [set() for _ in range(nb)]
    # digits for base labels
    Bd = np.zeros((nb, 3), dtype=np.int64)
    for l in range(nb):
        x = l
        for j in range(2, -1, -1):
            Bd[l, j] = x % 7; x //= 7
    for u in range(nb):
        labs = (Bd[u][None, :] + Fb_d) % 7
        enc = labs @ np.array([49, 7, 1], dtype=np.int64)
        for v in enc:
            v = int(v)
            if v != u:
                base_adj[u].add(v)
    edges = [(u, v) for u in range(nb) for v in base_adj[u] if u < v]
    deg = {len(a) for a in base_adj}
    print("base vertex count", nb, "edges", len(edges), "degrees", deg)
    # solve max independent set via scipy milp
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix
    c = -np.ones(nb)
    A = lil_matrix((len(edges), nb))
    for i, (u, v) in enumerate(edges):
        A[i, u] = 1; A[i, v] = 1
    A = A.tocsr()
    lc = LinearConstraint(A, -np.inf, 1.0)
    t0 = time.time()
    res = milp(c=c, integrality=np.ones(nb), bounds=Bounds(0, 1), constraints=lc,
               options={"time_limit": 120.0, "mip_rel_gap": 0.0})
    print("milp status", res.status, res.message, "obj", -res.fun, "t", time.time() - t0)
    x = np.round(res.x).astype(int)
    S = [int(i) for i in range(nb) if x[i] == 1]
    # verify independence exactly
    bad = 0
    for i in range(len(S)):
        for j in range(i):
            if S[j] in base_adj[S[i]]:
                bad += 1
    print("independent set size", len(S), "conflicts", bad)
    out = {"K_basis_digits": Kb.tolist(), "K_size": int(len(np.unique(Klab))),
           "Fbar": Fl.tolist(), "base_N": nb, "base_edges": len(edges),
           "base_deg": sorted(deg), "alpha_base": len(S), "I_base": sorted(S),
           "milp_status": int(res.status), "milp_obj": float(-res.fun),
           "milp_time": time.time() - t0, "nonpiv_K": nonp}
    with open("base_graph.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print("wrote base_graph.json")


if __name__ == "__main__":
    main()
