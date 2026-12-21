#!/usr/bin/env python3
"""Exploration for PO-1: vertices of C(G)=D_w QSTAB(G)^o cap STAB(G)^o and
tensor-closure violation search on products."""
from __future__ import annotations
import itertools, math, time
import numpy as np
from scipy.spatial import HalfspaceIntersection
from scipy.optimize import milp, LinearConstraint, Bounds
from fractions import Fraction

from explore_po2 import cycle, complement, strong_product, path, petersen


def max_cliques(A):
    n = A.shape[0]
    nbr = [sum(1 << j for j in range(n) if A[i, j]) for i in range(n)]
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1)); return
        ux = P | X; bu = -1; bc = -1; u = ux
        while u:
            b = u & -u; v = b.bit_length() - 1
            c = (P & nbr[v]).bit_count()
            if c > bc: bc = c; bu = v
            u &= ~b
        cand = P & ~nbr[bu] if bu >= 0 else P
        while cand:
            b = cand & -cand; v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b; X |= b; cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def closed_walk_ints(A):
    n = A.shape[0]
    N = A.astype(np.int64) + np.eye(n, dtype=np.int64)
    def ipow(M, k):
        R = np.eye(len(M), dtype=object); M = M.astype(object)
        while k:
            if k & 1: R = R @ M
            M = M @ M; k >>= 1
        return R
    c4 = [int(v) for v in np.diag(ipow(N, 4))]
    c5 = [int(v) for v in np.diag(ipow(N, 5))]
    return c4, c5


def weights(A):
    c4, c5 = closed_walk_ints(A)
    return np.array([float(c4[i]) ** 3 * float(c5[i]) ** (-2.23) for i in range(len(c4))])


def qstab_vertices(A):
    n = A.shape[0]
    cl = [c for c in max_cliques(A) if c]
    hs = []
    for i in range(n):
        a = np.zeros(n); a[i] = -1.0; hs.append(np.r_[a, 0.0])
    for c in cl:
        a = np.zeros(n); a[list(c)] = 1.0; hs.append(np.r_[a, -1.0])
    hi = HalfspaceIntersection(np.array(hs), np.ones(n) * 1e-3)
    V = np.unique(np.round(hi.intersections, 12), axis=0)
    V = V[np.all(V >= -1e-9, axis=1)]
    return V


def c_vertices(A, w=None):
    n = A.shape[0]
    if w is None:
        w = weights(A)
    V = qstab_vertices(A)
    mis = [c for c in max_cliques(complement(A)) if c]
    hs = []
    for i in range(n):
        a = np.zeros(n); a[i] = -1.0; hs.append(np.r_[a, 0.0])
    for q in V:
        a = q / w; hs.append(np.r_[a, -1.0])
    for I in mis:
        a = np.zeros(n); a[list(I)] = 1.0; hs.append(np.r_[a, -1.0])
    hi = HalfspaceIntersection(np.array(hs), np.ones(n) * 1e-5)
    X = np.unique(np.round(hi.intersections, 12), axis=0)
    X = X[np.all(X >= -1e-9, axis=1)]
    return X


def weighted_mis(A, wts):
    """Exact max weight independent set via HiGHS MILP."""
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if not edges:
        return float(np.sum(wts))
    m = len(edges)
    import scipy.sparse as sp
    rows = np.array([k for k in range(m)] * 2)
    cols = np.array([e[0] for e in edges] + [e[1] for e in edges])
    data = np.ones(2 * m)
    C = sp.csr_matrix((data, (rows, cols)), shape=(m, n))
    cons = LinearConstraint(C, -np.inf * np.ones(m), np.ones(m))
    res = milp(c=-wts, integrality=np.ones(n), bounds=Bounds(0, 1), constraints=cons)
    if not res.success:
        raise RuntimeError(res.message)
    return float(-res.fun)


def test_pair(nameG, G, wG, nameH, H, wH, verbose=True):
    X = c_vertices(G, wG)
    Y = c_vertices(H, wH)
    Ah = strong_product(G, H)
    nG, nH = len(G), len(H)
    best = (-1.0, None)
    # iterate vertex pairs
    for ix, x in enumerate(X):
        for iy, y in enumerate(Y):
            wt = np.kron(x, y)
            if wt.max() <= 0:
                continue
            if wt.sum() <= 1.0 + 1e-12:
                # weighted MIS <= sum weights <= 1
                val = wt.sum()
            else:
                val = weighted_mis(Ah, wt)
            if val > best[0]:
                best = (val, (x.copy(), y.copy(), ix, iy))
    if verbose:
        print(f"{nameG} x {nameH}: #V=({len(X)},{len(Y)}) max alpha_w={best[0]:.9f} "
              f"violation={best[0] - 1.0:+.3e}", flush=True)
    return best


if __name__ == "__main__":
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    graphs = {"C5": C5, "C7": C7, "Cbar7": C7b,
              "C5_sq": strong_product(C5, C5),
              "C7_sq": strong_product(C7, C7),
              "C7_x_Cbar7": strong_product(C7, C7b)}
    ws = {k: weights(A) for k, A in graphs.items()}
    for k, A in graphs.items():
        print(k, "w", ws[k][:3], "const?", np.allclose(ws[k], ws[k][0]))
    pairs = [("C5", "C5"), ("C5", "C7"), ("C5", "Cbar7"), ("C7", "C7"),
             ("C7", "Cbar7"), ("Cbar7", "Cbar7")]
    t0 = time.time()
    for a, b in pairs:
        best = test_pair(a, graphs[a], ws[a], b, graphs[b], ws[b])
        if best[0] > 1.0 + 1e-9:
            print("  VIOLATION witness x,y:", best[1][0], best[1][1], flush=True)
    print("done", time.time() - t0)
