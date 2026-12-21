#!/usr/bin/env python3
"""PO-1 p2-w08 exploration: weighted fractional clique/independence cover
product inequality for C(G)=D_w QSTAB(G)^o cap STAB(G)^o.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error explore.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

HERE = Path(__file__).resolve().parent


# ---------------- graphs ----------------
def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A, B):
    M = np.kron(A | np.eye(A.shape[0], dtype=bool), B | np.eye(B.shape[0], dtype=bool))
    np.fill_diagonal(M, False)
    return M


def all_graphs():
    C5, C7 = cycle(5), cycle(7)
    C7b = complement(C7)
    return {
        "Kbar_2": np.zeros((2, 2), bool), "Kbar_3": np.zeros((3, 3), bool),
        "Kbar_4": np.zeros((4, 4), bool), "P3": path(3), "C4": cycle(4),
        "P6": path(6), "C9": cycle(9), "Pet": petersen(),
        "C5": C5, "C7": C7, "Cbar7": C7b,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, C7b),
    }


def maximal_cliques(A):
    n = A.shape[0]
    nb = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nb[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        bu, bc = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            c = (P & nb[v]).bit_count()
            if c > bc:
                bc, bu = c, v
            u &= ~b
        cand = P & ~nb[bu] if bu >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nb[v], X & nb[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return [c for c in out if c]


def closed_walk_weights(A):
    n = A.shape[0]
    N = A.astype(np.int64) + np.eye(n, dtype=np.int64)
    P4 = np.linalg.matrix_power(N, 4)
    P5 = np.linalg.matrix_power(N, 5)
    c4 = np.diag(P4).astype(np.float64)
    c5 = np.diag(P5).astype(np.float64)
    return (c4 ** 3.0) * (c5 ** (-2.23))


# ---------------- C(G) linear optimization ----------------
class Corner:
    def __init__(self, A, w=None):
        self.A = A
        self.n = A.shape[0]
        self.cliques = maximal_cliques(A)
        self.mis = maximal_cliques(complement(A))
        self.w = closed_walk_weights(A) if w is None else np.asarray(w, float)
        self.m = len(self.cliques)
        # incidence matrix cliques x vertices: rows cliques, cols vertices
        self.T = np.zeros((self.m, self.n))
        for j, c in enumerate(self.cliques):
            self.T[j, list(c)] = 1.0
        # independent set incidence rows
        self.I = np.zeros((len(self.mis), self.n))
        for j, I in enumerate(self.mis):
            self.I[j, list(I)] = 1.0
        # variables: [lambda (m), b (n)]
        self.nv = self.m + self.n

    def max_linear(self, q):
        """max q.b over C(G); returns (value, b, lam, success)."""
        n, m = self.n, self.m
        c = np.zeros(self.nv)
        c[m:] = -np.asarray(q, float)   # minimize -q.b
        A_ub = []
        b_ub = []
        # sum lambda <= 1
        row = np.zeros(self.nv)
        row[:m] = 1.0
        A_ub.append(row); b_ub.append(1.0)
        # b_v - w_v sum_{C ni v} lambda_C <= 0  => T^T lambda - b/w ? keep w:
        for v in range(n):
            row = np.zeros(self.nv)
            row[:m] = -self.w[v] * self.T[:, v]
            row[m + v] = 1.0
            A_ub.append(row); b_ub.append(0.0)
        # independent set constraints b(I) <= 1
        for I in self.I:
            row = np.zeros(self.nv)
            row[m:] = I
            A_ub.append(row); b_ub.append(1.0)
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      bounds=[(0, None)] * self.nv, method="highs")
        if not res.success:
            return None, None, None, False
        lam = res.x[:m]
        b = res.x[m:]
        return float(-res.fun), b, lam, True

    def membership_margin(self, b, tol=1e-8):
        """Check b in C(G): return max violation (positive = outside)."""
        b = np.asarray(b, float)
        if np.any(b < -tol):
            return float(-b.min())
        # LP feasibility: max t s.t. b_v + t <= w_v (T lam)_v, sum lam<=1, t<=0, b(I)<=1
        n, m = self.n, self.m
        # variables lam (m), t (1); minimize -t? maximize min slack t where b_v + t <= w_v T lam
        c = np.zeros(m + 1)
        c[-1] = -1.0
        A_ub = []
        b_ub = []
        row = np.zeros(m + 1); row[:m] = 1.0
        A_ub.append(row); b_ub.append(1.0)
        for v in range(n):
            row = np.zeros(m + 1)
            row[:m] = -self.w[v] * self.T[:, v]
            row[-1] = 1.0
            A_ub.append(row); b_ub.append(-b[v])
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      bounds=[(0, None)] * m + [(None, 0.0)], method="highs")
        if not res.success:
            return float("inf")
        t = res.x[-1]
        viol = -t
        # independent set violations
        iv = self.I @ b - 1.0
        viol = max(viol, float(iv.max()) if iv.size else 0.0)
        return float(viol)


# ---------------- weighted independent set on product ----------------
def max_weight_independent_set(A, weights):
    """Exact max weight independent set via scipy milp (HiGHS)."""
    n = A.shape[0]
    w = np.asarray(weights, float)
    c = -w
    constraints = []
    # x_u+x_v<=1 for edges
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if edges:
        M = np.zeros((len(edges), n))
        for k, (i, j) in enumerate(edges):
            M[k, i] = M[k, j] = 1.0
        constraints = [LinearConstraint(M, -np.inf, 1.0)]
    res = milp(c, integrality=np.ones(n), bounds=Bounds(0, 1), constraints=constraints,
               options={"time_limit": 20.0})
    if not res.success:
        return None, None
    x = np.round(res.x).astype(int)
    return float(-res.fun), tuple(i for i in range(n) if x[i])


def product_violation(cG: Corner, cH: Corner, b, c, return_set=False):
    n, m = cG.n, cH.n
    P = strong_product(cG.A, cH.A)
    weights = np.outer(b, c).reshape(-1)
    val, J = max_weight_independent_set(P, weights)
    return val, J


def sample_extremes(corner: Corner, trials=60, seed=0):
    rng = np.random.default_rng(seed)
    pts = []
    for _ in range(trials):
        q = rng.normal(size=corner.n)
        q = np.abs(q) + 0.01 * rng.normal(size=corner.n)
        val, b, lam, ok = corner.max_linear(q)
        if ok:
            pts.append(b)
    # dedupe
    out = []
    for p in pts:
        if not any(np.allclose(p, q, atol=1e-7) for q in out):
            out.append(p)
    return out


def main():
    G = all_graphs()
    print("weights:")
    for k, A in G.items():
        w = closed_walk_weights(A)
        print(f"  {k:12s} n={A.shape[0]:2d} w_min={w.min():.8f} w_max={w.max():.8f} unique={len(np.unique(np.round(w,10)))}")
    print()
    # build corners for selected graphs and check uniform max
    names = ["C4", "C5", "C7", "Cbar7", "C9", "P3", "P6", "Pet"]
    corners = {k: Corner(G[k]) for k in names}
    for k in names:
        c = corners[k]
        t0 = 1.0 / (c.max_linear(np.ones(c.n))[0] / c.n) if False else None
        val, b, lam, ok = c.max_linear(np.ones(c.n))
        print(f"{k:6s}: max sum b = {val:.8f}, b_min={b.min():.8f} max_b={b.max():.8f}")
    print()
    # Test pairs on old small graphs, sampling extremes and maximizing product violation
    pairs = [("C5", "C5"), ("C7", "C7"), ("C7", "Cbar7"), ("C7", "C5"), ("Cbar7", "Cbar7"),
             ("C4", "C7"), ("C4", "C5"), ("C5", "Cbar7"), ("P3", "P3"), ("P6", "P6"),
             ("C7", "C9"), ("P3", "C7"), ("P6", "C7")]
    rng = np.random.default_rng(1)
    results = {}
    for gn, hn in pairs:
        if gn not in corners:
            corners[gn] = Corner(G[gn])
        if hn not in corners:
            corners[hn] = Corner(G[hn])
        cG, cH = corners[gn], corners[hn]
        bpts = sample_extremes(cG, trials=40, seed=10)
        cpts = sample_extremes(cH, trials=40, seed=20)
        best = (-1, None, None, None)
        for b in bpts:
            for cc in cpts:
                val, J = product_violation(cG, cH, b, cc)
                if val is not None and val > best[0]:
                    best = (val, b, cc, J)
        results[(gn, hn)] = best
        print(f"pair {gn} x {hn}: best product(J)={best[0]:.8f}  nJ={len(best[3]) if best[3] else None}  exceed={best[0]-1:.2e}")
    # save
    out = {f"{a}x{b}": {"max_J": v[0], "nJ": len(v[3]) if v[3] else None} for (a, b), v in results.items()}
    (HERE / "explore_results.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
