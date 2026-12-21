#!/usr/bin/env python3
"""Round-2 PO-1 exploration: closed-walk corner C(G), tensor closure hunt."""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

A4, A5 = 3, Fraction(-223, 100)


def adj_cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = A[i, (i - 1) % n] = True
    return A


def adj_path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def adj_complete(n):
    A = np.ones((n, n), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def adj_empty(n):
    return np.zeros((n, n), dtype=bool)


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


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
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def closed_walk_counts(A):
    n = A.shape[0]
    N = A.astype(object) + np.eye(n, dtype=object)
    # integer matrix power
    def matmul(X, Y):
        return [[sum(X[i][k] * Y[k][j] for k in range(n)) for j in range(n)] for i in range(n)]
    # faster numpy object power
    Np = N.copy()
    Npow = np.eye(n, dtype=object)
    for _ in range(5):
        Npow = np.array(matmul(Npow.tolist(), Np.tolist()), dtype=object)
        if _ == 3:
            c4 = [int(Npow[i, i]) for i in range(n)]
        if _ == 4:
            c5 = [int(Npow[i, i]) for i in range(n)]
    return c4, c5


def weights(A):
    c4, c5 = closed_walk_counts(A)
    w = [float(Fraction(c4[i]) ** 3 / Fraction(c5[i]) ** Fraction(223, 100)) for i in range(len(c4))]
    return c4, c5, w


class Corner:
    def __init__(self, A, name=""):
        self.A = A
        self.name = name
        self.n = A.shape[0]
        self.c4, self.c5, self.w = weights(A)
        self.cliques = [c for c in maximal_cliques(A) if c]
        self.mis = [c for c in maximal_cliques(complement(A)) if c]
        self.m = len(self.cliques)
        # variables: lambda_j (m), b_v (n)
        self.nvar = self.m + self.n

    def max_linear(self, d, return_sol=False):
        """Maximize d . b over b in C(G); returns objective (float) and optionally b."""
        n, m = self.n, self.m
        d = np.asarray(d, dtype=float)
        c = np.zeros(self.nvar)
        c[m:] = -d
        A_ub = []
        b_ub = []
        # sum lambda <= 1
        row = np.zeros(self.nvar)
        row[:m] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
        # b_v - w_v sum_{j containing v} lambda_j <= 0
        for v in range(n):
            row = np.zeros(self.nvar)
            row[m + v] = 1.0
            for j, C in enumerate(self.cliques):
                if v in C:
                    row[j] -= self.w[v]
            A_ub.append(row)
            b_ub.append(0.0)
        # STAB constraints on maximal independent sets
        for I in self.mis:
            row = np.zeros(self.nvar)
            for v in I:
                row[m + v] = 1.0
            A_ub.append(row)
            b_ub.append(1.0)
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      bounds=[(0, None)] * self.nvar, method="highs")
        if not res.success:
            raise RuntimeError(res.message)
        val = float(d @ res.x[m:])
        if return_sol:
            return val, np.array(res.x[m:], dtype=float), res
        return val

    def max_min(self, return_sol=False):
        n, m = self.n, self.m
        nvar = self.nvar + 1
        c = np.zeros(nvar)
        c[-1] = -1.0
        A_ub = []
        b_ub = []
        row = np.zeros(nvar)
        row[:m] = 1.0
        A_ub.append(row)
        b_ub.append(1.0)
        for v in range(n):
            row = np.zeros(nvar)
            row[m + v] = 1.0
            for j, C in enumerate(self.cliques):
                if v in C:
                    row[j] -= self.w[v]
            A_ub.append(row)
            b_ub.append(0.0)
        for I in self.mis:
            row = np.zeros(nvar)
            for v in I:
                row[m + v] = 1.0
            A_ub.append(row)
            b_ub.append(1.0)
        for v in range(n):
            row = np.zeros(nvar)
            row[m + v] = -1.0
            row[-1] = 1.0
            A_ub.append(row)
            b_ub.append(0.0)
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      bounds=[(0, None)] * (self.nvar) + [(None, None)], method="highs")
        if not res.success:
            raise RuntimeError(res.message)
        t = float(res.x[-1])
        if return_sol:
            return 1.0 / t, np.array(res.x[m:m + n], dtype=float)
        return 1.0 / t

    def random_vertex(self, rng):
        d = rng.normal(size=self.n)
        val, b, res = self.max_linear(d, return_sol=True)
        return b


def max_weight_independent_set(A, weight, time_limit=30.0):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if not edges:
        return [i for i in range(n) if weight[i] > 0], sum(max(0.0, float(weight[i])) for i in range(n))
    M = lil_matrix((len(edges), n))
    for k, (i, j) in enumerate(edges):
        M[k, i] = 1.0
        M[k, j] = 1.0
    res = milp(c=-np.asarray(weight, dtype=float), integrality=np.ones(n),
               bounds=Bounds(0, 1), constraints=LinearConstraint(M.tocsr(), -np.inf, 1.0),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    if res.x is None:
        raise RuntimeError("MILP failed: " + str(res.message))
    x = np.rint(res.x).astype(int)
    sol = [i for i in range(n) if x[i] == 1]
    return sol, float(sum(weight[i] for i in sol))


def tensor_independence_check(G, H, iters=40, starts=8, seed=0):
    rng = np.random.default_rng(seed)
    A = strong_product(G.A, H.A)
    nG, nH = G.n, H.n
    best = None
    for st in range(starts):
        # start from random vertex of C(G) and C(H), or uniform-ish
        b = G.random_vertex(rng) if st else np.full(nG, 1.0 / G.max_min())
        c = H.random_vertex(rng) if st else np.full(nH, 1.0 / H.max_min())
        for it in range(iters):
            wprod = np.outer(b, c).ravel()
            J, val = max_weight_independent_set(A, wprod)
            # optimize b given c,J
            d = np.zeros(nG)
            for (u, v) in [(j // nH, j % nH) for j in J]:
                d[u] += c[v]
            _, b, rb = G.max_linear(d, return_sol=True)
            # optimize c given b,J
            e = np.zeros(nH)
            for (u, v) in [(j // nH, j % nH) for j in J]:
                e[v] += b[u]
            _, c, rc = H.max_linear(e, return_sol=True)
            wprod = np.outer(b, c).ravel()
            J2, val2 = max_weight_independent_set(A, wprod)
            # val2 >= val
            if best is None or val2 > best[0]:
                best = (val2, J2, b.copy(), c.copy(), st, it)
            if val2 <= val + 1e-11:
                break
    return best


def main():
    t0 = time.time()
    C5, C7, C4, P3, P6 = adj_cycle(5), adj_cycle(7), adj_cycle(4), adj_path(3), adj_path(6)
    graphs = {
        "K2": adj_complete(2), "K3": adj_complete(3), "K4": adj_complete(4),
        "Kbar2": adj_empty(2), "P3": P3, "P4": adj_path(4), "P6": P6,
        "C4": C4, "C5": C5, "C7": C7, "Cbar7": complement(C7),
    }
    corners = {}
    for name, A in graphs.items():
        c4, c5, w = weights(A)
        C = Corner(A, name)
        corners[name] = C
        print(json.dumps({"graph": name, "n": C.n, "c4": c4, "c5": c5,
                          "w": w, "num_cliques": C.m, "num_mis": len(C.mis),
                          "phi": C.max_min()}), flush=True)
    # products of interest
    pairs = [("C5", "C5"), ("C5", "C7"), ("C7", "C7"), ("C7", "Cbar7"),
             ("C4", "C4"), ("P3", "P3"), ("C5", "Cbar7"), ("K2", "C5")]
    for gname, hname in pairs:
        G, H = corners[gname], corners[hname]
        best = tensor_independence_check(G, H, iters=25, starts=4, seed=1)
        print(json.dumps({"pair": [gname, hname], "best_weight": best[0],
                          "J_size": len(best[1]), "start": best[4], "iter": best[5],
                          "b": best[2].tolist(), "c": best[3].tolist()}), flush=True)
    print("elapsed", time.time() - t0)


if __name__ == "__main__":
    main()
