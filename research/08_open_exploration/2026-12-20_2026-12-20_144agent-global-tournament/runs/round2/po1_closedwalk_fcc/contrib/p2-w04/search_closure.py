#!/usr/bin/env python3
"""Exploratory search for a tensor-closure violation of the PO-1 corner.

C(G) = { b in STAB(G)^circ : b/w in QSTAB(G)^circ },
w_v(G) = c4(v)^3 * c5(v)^(-2.23), c_j(v)=((I+A)^j)_{vv}.
We sample extreme points b in C(G), c in C(H) via LPs and solve for a maximum
b*c-weighted independent set of G boxtimes H by MILP.  Any value > 1 is a
numerical counterexample candidate to C(G) tensor C(H) subset C(G boxtimes H).
"""
from __future__ import annotations

import os
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
for _e in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_e, "1")

import sys, itertools, math, json
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds

import importlib.util
from pathlib import Path
_gpath = None
for _p in Path(__file__).resolve().parents:
    _cand = _p / "round1/pod2_vrana/shared/graphlib.py"
    if _cand.is_file():
        _gpath = _cand
        break
assert _gpath is not None, "shared graphlib not found"
_spec = importlib.util.spec_from_file_location("shared_graphlib", str(_gpath))
gl = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gl)


def complement(A):
    C = ~A.copy(); np.fill_diagonal(C, False); return C


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A | np.eye(n, dtype=bool), B | np.eye(m, dtype=bool))
    np.fill_diagonal(M, False); return M


def maximal_cliques(A):
    n = A.shape[0]; nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]: nbr[i] |= 1 << j
    out = []
    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1)); return
        ux = P | X; best_u, best_cnt = -1, -1; u = ux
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


def closedwalk_weights(A):
    n = A.shape[0]; N = A.astype(np.int64) + np.eye(n, dtype=np.int64)
    c4 = np.diag(np.linalg.matrix_power(N, 4)).astype(float)
    c5 = np.diag(np.linalg.matrix_power(N, 5)).astype(float)
    return (c4 ** 3.0) * (c5 ** (-2.23))


class Corner:
    def __init__(self, A):
        self.A = A
        self.n = A.shape[0]
        self.cliques = maximal_cliques(A)
        self.mis = maximal_cliques(complement(A))
        self.w = closedwalk_weights(A)
        self.m = len(self.cliques)

    def optimize(self, d):
        """max d.b over C(G). Returns (b, val)."""
        n, m = self.n, self.m
        Nvar = m + n
        c = np.zeros(Nvar); c[m:] = -np.asarray(d, dtype=float)
        A_ub = []; b_ub = []
        row = np.zeros(Nvar); row[:m] = 1.0; A_ub.append(row); b_ub.append(1.0)
        for v in range(n):
            row = np.zeros(Nvar); row[m + v] = 1.0
            for j, C in enumerate(self.cliques):
                if v in C: row[j] -= self.w[v]
            A_ub.append(row); b_ub.append(0.0)
        for I in self.mis:
            row = np.zeros(Nvar)
            for v in I: row[m + v] = 1.0
            A_ub.append(row); b_ub.append(1.0)
        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                      bounds=[(0, None)] * Nvar, method="highs")
        if not res.success:
            raise RuntimeError(res.message)
        b = res.x[m:]
        return b, float(np.dot(d, b))

    def objectives(self, rng, n_rand=8):
        n = self.n
        objs = []
        for i in range(n):
            e = np.zeros(n); e[i] = 1.0; objs.append(e)
        objs.append(np.ones(n))
        objs.append(self.w.copy())
        for _ in range(n_rand):
            objs.append(rng.random(n))
        return objs


def max_weight_is(A, weights):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    if not edges:
        # empty graph: all vertices can be in the independent set
        return float(np.sum(weights)), list(range(n))
    M = np.zeros((len(edges), n))
    for k, (i, j) in enumerate(edges):
        M[k, i] = M[k, j] = 1.0
    res = milp(c=-np.asarray(weights, dtype=float), integrality=np.ones(n),
               bounds=Bounds(0, 1), constraints=LinearConstraint(M, -np.inf, 1.0),
               options={"time_limit": 10})
    if not res.success:
        raise RuntimeError(res.message)
    x = np.round(res.x).astype(int)
    S = [i for i in range(n) if x[i] == 1]
    return float(np.sum(np.asarray(weights)[S])), S


def test_pair(cg, ch, rng, n_rand=8, max_obj=14):
    A = cg.A; B = ch.A
    P = strong_product(A, B)
    nB = B.shape[0]
    objs_g = cg.objectives(rng, n_rand)[:max_obj]
    objs_h = ch.objectives(rng, n_rand)[:max_obj]
    bs = []
    for d in objs_g:
        b, _ = cg.optimize(d); bs.append(b)
    cs = []
    for d in objs_h:
        c, _ = ch.optimize(d); cs.append(c)
    best = (0.0, None)
    for bi, b in enumerate(bs):
        for ci, c in enumerate(cs):
            wts = np.kron(b, c)
            if wts.sum() <= 0: continue
            val, S = max_weight_is(P, wts)
            if val > best[0]:
                best = (val, (bi, ci, S))
    return best


def build_graphs():
    G = {}
    G["C4"] = gl.cycle(4); G["C5"] = gl.cycle(5); G["C6"] = gl.cycle(6); G["C7"] = gl.cycle(7)
    G["Cbar7"] = gl.complement(gl.cycle(7)); G["C9"] = gl.cycle(9); G["Pet"] = gl.petersen()
    for k in (3, 4, 5, 6): G[f"P{k}"] = gl.path(k)
    for k in (3, 4): G[f"K{k}"] = gl.clique_graph(k)
    def Kbip(a, b):
        M = np.zeros((a + b, a + b), dtype=bool); M[:a, a:] = True; M[a:, :a] = True; return M
    G["K2,2"] = Kbip(2, 2); G["K2,3"] = Kbip(2, 3); G["K3,3"] = Kbip(3, 3)
    G["K2,4"] = Kbip(2, 4); G["star4"] = Kbip(1, 3)
    rng = np.random.default_rng(3)
    for n in (4, 5, 6):
        for t in range(4):
            M = rng.random((n, n)) < 0.4; A = np.triu(M, 1); A = A | A.T
            G[f"rnd{n}_{t}"] = A
    return G


def main():
    G = build_graphs()
    corners = {k: Corner(A) for k, A in G.items()}
    # pairs among graphs with some w>1, plus all pairs among small list
    names = list(G)
    rng = np.random.default_rng(123)
    results = []
    best = (0.0, None)
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            if j < i: continue
            # skip huge products (n*m) > 42 to keep MILP quick
            if G[a].shape[0] * G[b].shape[0] > 42: continue
            val, detail = test_pair(corners[a], corners[b], rng, n_rand=3, max_obj=8)
            results.append((val, a, b))
            if val > best[0]:
                best = (val, (a, b, detail))
                print("new best", round(val, 6), a, b)
            if val > 1.0 + 1e-7:
                print("VIOLATION?", val, a, b, detail)
    results.sort(reverse=True)
    print("top 20:")
    for v, a, b in results[:20]:
        print(f"  {v:.6f} {a} x {b}")


if __name__ == "__main__":
    main()
