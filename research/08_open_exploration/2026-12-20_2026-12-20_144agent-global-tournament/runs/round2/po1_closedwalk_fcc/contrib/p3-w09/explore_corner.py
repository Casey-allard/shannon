#!/usr/bin/env python3
"""Exploratory PO-1 tools: P2-W04 corner C(G) basic LP + vertex sampling.

Run with CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error.
"""
from __future__ import annotations

import json
import math
import sys
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

A4, A5 = 3, Fraction(-223, 100)


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complete(n):
    A = np.ones((n, n), dtype=bool)
    np.fill_diagonal(A, False)
    return A


def empty(n):
    return np.zeros((n, n), dtype=bool)


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def strong(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False)
    return M


def petersen():
    A = np.zeros((10, 10), dtype=bool)
    for i in range(5):
        A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
        A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
        A[i, 5 + i] = A[5 + i, i] = True
    return A


GRAPHS = {
    "K1": empty(1), "K2": complete(2), "K3": complete(3), "K4": complete(4),
    "C4": cycle(4), "C5": cycle(5), "C6": cycle(6), "C7": cycle(7),
    "Cbar7": complement(cycle(7)), "P3": path(3), "P4": path(4),
    "P5": path(5), "P6": path(6), "Pet": petersen(),
}


def walks(A, upto=8):
    """Exact integer matrices N^j and diagonal c_j."""
    n = A.shape[0]
    N = A.astype(np.int64) + np.eye(n, dtype=np.int64)
    P = np.eye(n, dtype=np.int64)
    diag = {}
    for j in range(1, upto + 1):
        P = P @ N
        diag[j] = np.diag(P).astype(np.int64).copy()
    return diag


def w_float(A):
    c4 = walks(A, 5)[4].astype(float)
    c5 = walks(A, 5)[5].astype(float)
    return (c4 ** 3) * (c5 ** (-2.23))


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


class Corner:
    def __init__(self, A):
        self.A = np.asarray(A, dtype=bool).copy()
        self.n = self.A.shape[0]
        self.w = w_float(self.A)
        self.cliques = [c for c in maximal_cliques(self.A) if c]
        self.mis = [c for c in maximal_cliques(complement(self.A)) if c]
        self.m = len(self.cliques)
        self._build_lp()

    def _build_lp(self):
        n, m, w = self.n, self.m, self.w
        nv = n + m
        rows = []
        rhs = []
        # sum lambda <= 1
        r = np.zeros(nv); r[n:] = 1.0; rows.append(r); rhs.append(1.0)
        # b_v <= w_v * sum_{C ni v} lambda_C
        for v in range(n):
            r = np.zeros(nv); r[v] = 1.0
            for j, C in enumerate(self.cliques):
                if v in C:
                    r[n + j] = -w[v]
            rows.append(r); rhs.append(0.0)
        # STAB^circ: b(I) <= 1 for maximal independent sets
        for I in self.mis:
            r = np.zeros(nv)
            for v in I:
                r[v] = 1.0
            rows.append(r); rhs.append(1.0)
        self.A_ub = np.array(rows)
        self.b_ub = np.array(rhs)
        self.bounds = [(0, None)] * nv

    def maximize(self, c):
        c = np.asarray(c, dtype=float)
        obj = np.zeros(self.n + self.m)
        obj[:self.n] = -c
        res = linprog(obj, A_ub=self.A_ub, b_ub=self.b_ub, bounds=self.bounds,
                      method="highs")
        if not res.success:
            return None
        return res.x[:self.n].copy()

    def feasible(self, b, tol=1e-7):
        """Check membership b in C(G) by LP over lambda for the QSTAB part."""
        b = np.asarray(b, dtype=float)
        if np.any(b < -tol):
            return False, "negative b"
        for I in self.mis:
            if sum(b[v] for v in I) > 1 + tol:
                return False, f"STAB violated on {I}: {sum(b[v] for v in I)}"
        # exists lambda>=0, sum lambda<=1, b_v <= w_v sum_{C ni v} lambda_C
        m = self.m
        A_ub = []
        b_ub = []
        r = np.zeros(m); r[:] = 1.0; A_ub.append(r); b_ub.append(1.0)
        for v in range(self.n):
            r = np.zeros(m)
            for j, C in enumerate(self.cliques):
                if v in C:
                    r[j] = -self.w[v]
            A_ub.append(r); b_ub.append(-b[v])
        res = linprog(np.zeros(m), A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      bounds=[(0, None)] * m, method="highs")
        if res.success:
            return True, "ok"
        # find which STAB? could isolate QSTAB via dual not needed
        return False, "QSTAB part infeasible"

    def sample_vertices(self, seed=0, nsamp=300):
        rng = np.random.default_rng(seed)
        pts = []
        def add(b):
            if b is None:
                return
            if all(np.max(np.abs(b - q)) > 1e-7 for q in pts):
                pts.append(b)
        # coordinate / uniform / random objectives
        add(self.maximize(np.ones(self.n)))
        for v in range(self.n):
            c = np.zeros(self.n); c[v] = 1.0; add(self.maximize(c))
        for k in range(nsamp):
            mode = k % 4
            if mode == 0:
                c = rng.normal(size=self.n)
            elif mode == 1:
                c = rng.exponential(size=self.n)
            elif mode == 2:
                c = rng.normal(size=self.n) * (rng.random(self.n) < 0.4)
            else:
                c = rng.uniform(-1, 1, size=self.n)
            add(self.maximize(c))
        return pts


if __name__ == "__main__":
    out = {}
    for name in ["K1", "K2", "K3", "K4", "C4", "C5", "C6", "C7", "Cbar7", "P3", "P4", "P5", "P6", "Pet"]:
        A = GRAPHS[name]
        co = Corner(A)
        pts = co.sample_vertices(seed=1, nsamp=200)
        print(name, "n", co.n, "w", [round(float(x), 6) for x in co.w],
              "ncliques", co.m, "nmis", len(co.mis), "verts_sampled", len(pts))
        for b in pts[:4]:
            print("   ", np.round(b, 4).tolist())
