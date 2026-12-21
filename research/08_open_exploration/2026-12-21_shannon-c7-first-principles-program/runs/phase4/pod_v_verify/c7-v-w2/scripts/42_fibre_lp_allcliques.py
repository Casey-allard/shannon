#!/usr/bin/env python3
"""Independent audit of the row/column-fibre relaxation upper bound for alpha(Q^2)
using ALL maximal cliques of Q (not only one orbit): any independent set in Q^2
has, for every clique C of Q, sum_{x in C} |S_x| <= alpha(Q)=4 (and same for columns).
We build all maximal cliques by Bron-Kerbosch, solve the LP and (if useful) the
0/1 MILP relaxation max sum z_{xy}; any value is a rigorous upper bound on alpha(Q^2).
"""
from __future__ import annotations

import importlib.util
import itertools
import json
import os
import time

import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("q", os.path.join(HERE, "40_qh_verify.py"))
q = importlib.util.module_from_spec(spec)
spec.loader.exec_module(q)
OUT = os.path.dirname(HERE) + "/outputs"


def all_maximal_cliques(A):
    n = len(A)
    adj = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                adj[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(R)
            return
        # pivot
        PX = P | X
        best = -1
        u = None
        t = PX
        while t:
            v = (t & -t).bit_length() - 1
            t &= t - 1
            c = (P & adj[v]).bit_count()
            if c > best:
                best = c
                u = v
        cand = P if u is None else (P & ~adj[u])
        while cand:
            v = (cand & -cand).bit_length() - 1
            cand &= cand - 1
            bk(R | (1 << v), P & adj[v], X & adj[v])
            P &= ~(1 << v)
            X |= 1 << v

    bk(0, (1 << n) - 1, 0)
    return out


def main():
    A = q.build_Q((1, 2, 3))
    masks = all_maximal_cliques(A)
    cliques = [[i for i in range(49) if (m >> i) & 1] for m in masks]
    sizes = {}
    for C in cliques:
        sizes[len(C)] = sizes.get(len(C), 0) + 1
    print("maximal cliques", len(cliques), "size distribution", dict(sorted(sizes.items())), flush=True)
    # variables z_{x,y}: index x*49+y
    rows, cols, vals = [], [], []
    r = 0
    for C in cliques:
        for x in C:
            base = x * 49
            for y in range(49):
                rows.append(r); cols.append(base + y); vals.append(1.0)
        r += 1
    for C in cliques:
        for y in C:
            for x in range(49):
                rows.append(r); cols.append(x * 49 + y); vals.append(1.0)
        r += 1
    M = coo_matrix((vals, (rows, cols)), shape=(r, 2401)).tocsr()
    ub = np.full(r, 4.0)
    print("constraints", r, "nnz", M.nnz, flush=True)
    t = time.time()
    lp = linprog(c=-np.ones(2401), A_ub=M, b_ub=ub, bounds=[(0, None)] * 2401, method="highs")
    print("LP status", lp.status, "opt", -lp.fun if lp.success else None, "time", round(time.time() - t, 2), flush=True)
    out = {"num_maximal_cliques": len(cliques), "size_distribution": sizes,
           "lp_status": int(lp.status), "lp_value": None if not lp.success else float(-lp.fun),
           "lp_time": time.time() - t}
    # integer relaxation
    t = time.time()
    res = milp(c=-np.ones(2401), integrality=np.ones(2401), bounds=Bounds(0, 1),
               constraints=LinearConstraint(M, -np.inf * np.ones(r), ub),
               options={"time_limit": 120, "mip_rel_gap": 0.0})
    dt = time.time() - t
    print("MILP status", res.status, res.message, "obj", None if res.fun is None else -res.fun,
          "dual", getattr(res, "mip_dual_bound", None), "time", round(dt, 2), flush=True)
    out["milp"] = {"status": int(res.status), "message": str(res.message),
                   "obj": None if res.fun is None else float(-res.fun),
                   "dual": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
                   "time": dt}
    if res.x is not None:
        sel = [i for i in range(2401) if res.x[i] > 0.5]
        out["selected_points"] = [[i // 49, i % 49] for i in sel]
        out["selected_size"] = len(sel)
        print("selected", len(sel), flush=True)
    with open(os.path.join(OUT, "42_fibre_lp_allcliques.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote outputs/42_fibre_lp_allcliques.json")


if __name__ == "__main__":
    main()
