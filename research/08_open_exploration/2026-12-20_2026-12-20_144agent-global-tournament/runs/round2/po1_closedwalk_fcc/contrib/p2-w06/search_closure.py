#!/usr/bin/env python3
"""Search for an explicit counterexample to C(G) (x) C(H) subset C(G x H)
for P2-W04-CLOSEDWALK-FCC.  Numeric LP sampling first; any candidate violation
is verified directly by LP (QSTAB separation) and exact/rational re-check later.
"""
from __future__ import annotations
import itertools, math, random
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

A4, A5 = 3.0, -2.23

def cycle(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1
    return A

def path(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A

def complete(n):
    A = np.ones((n, n), dtype=int); np.fill_diagonal(A, 0); return A

def empty(n):
    return np.zeros((n, n), dtype=int)

def complement(A):
    C = 1 - A.copy(); np.fill_diagonal(C, 0); return C

def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int))
    np.fill_diagonal(M, 0)
    return M

def petersen():
    A = np.zeros((10, 10), dtype=int)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = 1
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = 1
        A[i, 5 + i] = A[5 + i, i] = 1
    return A

def weights(A):
    n = A.shape[0]
    N = A.astype(object) + np.eye(n, dtype=object)
    def mp(k):
        R = np.eye(n, dtype=object)
        for _ in range(k):
            R = R @ N
        return R
    c4 = np.array([float(mp(4)[i, i]) for i in range(n)])
    c5 = np.array([float(mp(5)[i, i]) for i in range(n)])
    return (c4 ** A4) * (c5 ** A5)

def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1)); return
        ux = P | X; best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u; v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt: best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand; v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b; X |= b; cand &= ~b
    bk(0, (1 << n) - 1, 0)
    return out

def qstab_constraints(A):
    cliques = [c for c in maximal_cliques(A) if c]
    n = A.shape[0]
    M = np.zeros((len(cliques), n))
    for r, C in enumerate(cliques):
        for v in C:
            M[r, v] = 1.0
    return M

def sample_qstab_vertices(A, rng, trials=120):
    n = A.shape[0]
    M = qstab_constraints(A)
    verts = []
    seen = set()
    objs = [np.ones(n), -np.ones(n)] + [rng.normal(size=n) for _ in range(trials)]
    objs += [np.eye(n)[i] for i in range(n)]
    for obj in objs:
        res = linprog(-obj, A_ub=M, b_ub=np.ones(len(M)), bounds=(0, None), method="highs")
        if res.success:
            x = np.round(res.x, 10)
            key = tuple(x)
            if key not in seen:
                seen.add(key); verts.append(x)
    return verts, M

def C_constraints(A, w, qverts):
    """rows for A_ub b <= b_ub (besides b>=0) describing C(G)."""
    n = A.shape[0]
    rows = []; rhs = []
    # STAB(G)^o: independent sets = cliques of complement (maximal suffice)
    for I in maximal_cliques(complement(A)):
        r = np.zeros(n); r[list(I)] = 1.0
        rows.append(r); rhs.append(1.0)
    # QSTAB weighted: (b/w) . x <= 1 for all x in QSTAB(G)
    for x in qverts:
        r = x / w
        rows.append(r); rhs.append(1.0)
    return np.array(rows), np.array(rhs)

def separate_qstab(A, w, b, M):
    """max_x (b/w).x over QSTAB(A): returns (value, x)."""
    obj = b / w
    res = linprog(-obj, A_ub=M, b_ub=np.ones(len(M)), bounds=(0, None), method="highs")
    return -res.fun, res.x

def C_vertices(A, w, rng, n_trials=200):
    n = A.shape[0]
    qverts, M = sample_qstab_vertices(A, rng)
    # iterative separation: generate constraints from qstab vertices
    rows, rhs = C_constraints(A, w, qverts)
    objs = [np.ones(n), -np.ones(n)] + [rng.normal(size=n) for _ in range(n_trials)]
    objs += list(np.eye(n)) + [-np.eye(n)[i] for i in range(n)]
    verts = []; seen = set()
    for obj in objs:
        res = linprog(-obj, A_ub=rows, b_ub=rhs, bounds=(0, None), method="highs")
        if not res.success:
            continue
        b = res.x
        # verify separation against true QSTAB
        val, xq = separate_qstab(A, w, b, M)
        if val > 1 + 1e-8:
            # add cut and re-solve once
            rows = np.vstack([rows, xq / w]); rhs = np.append(rhs, 1.0)
            res = linprog(-obj, A_ub=rows, b_ub=rhs, bounds=(0, None), method="highs")
            if not res.success:
                continue
            b = res.x
            val, xq = separate_qstab(A, w, b, M)
            if val > 1 + 1e-8:
                continue
        key = tuple(np.round(b, 9))
        if key not in seen:
            seen.add(key); verts.append(b)
    return verts

def mwis_weights(P, W):
    """max weight independent set of graph adj P with positive weights W (n<=49) via MILP."""
    n = P.shape[0]
    # edge constraints x_u + x_v <= 1
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if P[i, j]]
    if not edges:
        return float(W.sum()), np.ones(n)
    A = np.zeros((len(edges), n))
    for r, (i, j) in enumerate(edges):
        A[r, i] = A[r, j] = 1.0
    res = milp(c=-np.asarray(W, dtype=float), integrality=np.ones(n),
               bounds=Bounds(np.zeros(n), np.ones(n)),
               constraints=LinearConstraint(A, -np.inf * np.ones(len(edges)), np.ones(len(edges))),
               options={"time_limit": 20})
    if res.x is None:
        return None, None
    return float(-res.fun), res.x

def test_pair(nameG, AG, nameH, AH, vertsG, vertsH, max_extremes=12):
    P = strong(AG, AH)
    nG, nH = AG.shape[0], AH.shape[0]
    best = (1.0, None)
    # reduce vertices: take those with max mass/coordinate variety; just all up to max
    for b in vertsG[:max_extremes]:
        for c in vertsH[:max_extremes]:
            W = np.kron(b, c)
            val, sol = mwis_weights(P, W)
            if val is not None and val > best[0] + 1e-9:
                best = (val, (b, c, sol))
                if val > 1 + 1e-7:
                    return best
    return best

if __name__ == "__main__":
    rng = np.random.RandomState(12345)
    graphs = {
        "K2": complete(2), "Kbar2": empty(2), "P3": path(3), "K3": complete(3),
        "Kbar3": empty(3), "C4": cycle(4), "P4": path(4), "K13": np.array([[0,1,1,1],[1,0,0,0],[1,0,0,0],[1,0,0,0]]),
        "C5": cycle(5), "Cbar5": cycle(5), "C7": cycle(7), "Cbar7": complement(cycle(7)),
        "P6": path(6), "C6": cycle(6), "Cbar6": complement(cycle(6)),
    }
    data = {}
    for name, A in graphs.items():
        w = weights(A)
        verts = C_vertices(A, w, rng, n_trials=120)
        data[name] = (A, w, verts)
        print(name, "n", A.shape[0], "w range", round(float(w.min()), 5), round(float(w.max()), 5), "C vertices sampled", len(verts))
    names = list(graphs)
    best_all = (1.0, None)
    for i, ng in enumerate(names):
        for nh in names[i:]:
            if ng == nh and len(data[ng][2]) < 2:
                pass
            AG, wG, vG = data[ng]; AH, wH, vH = data[nh]
            val, info = test_pair(ng, AG, nh, AH, vG, vH, max_extremes=20)
            if val > best_all[0]:
                best_all = (val, (ng, nh, info))
                print("BEST", val, ng, nh, "violation" if val > 1 + 1e-7 else "")
    print("FINAL BEST", best_all[0], best_all[1][:2] if best_all[1] else None)
    if best_all[1] and best_all[0] > 1 + 1e-7:
        ng, nh, info = best_all[1]
        b, c, sol = info
        print("WITNESS b", ng, b.tolist())
        print("WITNESS c", nh, c.tolist())
        print("I", [int(k) for k in np.where(sol > 0.5)[0]])
