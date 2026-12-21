#!/usr/bin/env python3
"""Exact max-independent-set MILP on an allowed vertex pool of Z_7^6 (SciPy/HiGHS).

For a fixed subset P of the current independent set I, define the allowed pool
A = {v in Z_7^6 : v conflicts with no point of P}. Maximizing |S| over
independent S subset A gives the best replacement in the neighbourhood where
only the freed points F = I \\ P may change. Any optimum > |F| improves |I| by
optimum - |F|.

Rows: active maximum-clique inequalities (all active t+{0,1}^6), plus valid
fiber-alpha cuts on the pool (sum over a j-dimensional coordinate fiber <=
alpha_j, alpha_1=3, alpha_2=10, alpha_3=33, alpha_4=121, alpha_5=401).
"""
import itertools
import time
from collections import defaultdict

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

import d6common as C

ALPHA = {1: 3, 2: 10, 3: 33, 4: 121, 5: 401}


def pool_graph(pool_idx):
    m = len(pool_idx)
    pool_pos = np.full(C.N, -1, dtype=np.int32)
    pool_pos[pool_idx] = np.arange(m, dtype=np.int32)
    adj = [None] * m
    for a, v in enumerate(pool_idx.tolist()):
        nb = C.neigh_indices(C.decode(v))
        pos = pool_pos[nb]
        pos = pos[pos >= 0]
        pos = pos[pos != a]
        adj[a] = pos
    return adj, pool_pos


def build_rows(pool_idx, adj, cuts=(1, 2, 3, 4, 5), max_rows=None):
    m = len(pool_idx)
    row_ub = []
    rows_parts = []
    cols_parts = []
    counts = {"clique": 0, "fiber1": 0, "fiber2": 0, "fiber3": 0, "fiber4": 0, "fiber5": 0}
    # ---- active maximum cliques t+{0,1}^6 ----
    tcols = defaultdict(list)
    offs = C.OFFCL.tolist()
    for a, v in enumerate(pool_idx.tolist()):
        p = C.decode(v)
        for s in offs:
            t = tuple((p[i] - s[i]) % 7 for i in range(6))
            tcols[C.encode(t)].append(a)
    for t, lst in tcols.items():
        if len(lst) >= 2:
            r = len(row_ub)
            row_ub.append(1.0)
            rows_parts.append(np.full(len(lst), r, dtype=np.int32))
            cols_parts.append(np.asarray(lst, dtype=np.int32))
            counts["clique"] += 1
    # ---- fiber-alpha cuts ----
    pts = [C.decode(int(v)) for v in pool_idx.tolist()]
    for j in sorted(cuts):
        if j not in ALPHA:
            continue
        alpha = ALPHA[j]
        for vary in itertools.combinations(range(6), j):
            fixed = tuple(c for c in range(6) if c not in vary)
            groups = defaultdict(list)
            for a, p in enumerate(pts):
                key = tuple(p[c] for c in fixed)
                groups[key].append(a)
            added = 0
            for key, lst in groups.items():
                if len(lst) > alpha:
                    r = len(row_ub)
                    row_ub.append(float(alpha))
                    rows_parts.append(np.full(len(lst), r, dtype=np.int32))
                    cols_parts.append(np.asarray(lst, dtype=np.int32))
                    added += 1
            counts[f"fiber{j}"] += added
    if row_ub:
        rows = np.concatenate(rows_parts)
        cols = np.concatenate(cols_parts)
        data = np.ones(len(rows), dtype=np.float64)
        A = sparse.coo_array((data, (rows, cols)), shape=(len(row_ub), m)).tocsc()
        ub = np.asarray(row_ub, dtype=np.float64)
    else:
        rows = np.zeros(0, dtype=np.int32)
        A = sparse.coo_array((np.zeros(0), (rows, rows)), shape=(0, m)).tocsc()
        ub = np.zeros(0, dtype=np.float64)
    stats = {
        "m": int(m),
        "n_rows": int(len(row_ub)),
        "n_nonzeros": int(A.nnz),
        "row_counts": counts,
        "n_conflict_edges_directed": int(sum(len(x) for x in adj)),
    }
    return A, ub, stats


def solve_pool(pool_idx, F_size, time_limit=30.0, cuts=(1, 2, 3, 4, 5), disp=False,
               mip_rel_gap=0.0, objective="max"):
    """Returns dict with solver status/objective and selected pool positions."""
    t0 = time.perf_counter()
    pool_idx = np.asarray(pool_idx, dtype=np.int64)
    m = len(pool_idx)
    adj, pool_pos = pool_graph(pool_idx)
    tg = time.perf_counter()
    A, ub_rows, model_stats = build_rows(pool_idx, adj, cuts=cuts)
    tb = time.perf_counter()
    if objective == "max":
        c = -np.ones(m, dtype=np.float64)
    else:
        c = np.zeros(m, dtype=np.float64)
    res = milp(
        c=c,
        integrality=np.ones(m, dtype=np.uint8),
        bounds=Bounds(np.zeros(m), np.ones(m)),
        constraints=LinearConstraint(A, np.full(len(ub_rows), -np.inf), ub_rows),
        options={"disp": disp, "presolve": True, "time_limit": float(time_limit),
                 "mip_rel_gap": float(mip_rel_gap)},
    )
    ts = time.perf_counter()
    x = getattr(res, "x", None)
    selected_pos = []
    if x is not None:
        selected_pos = [int(j) for j in range(m) if x[j] > 0.5]
    out = {
        "pool_size": int(m),
        "F_size": int(F_size),
        "graph_seconds": tg - t0,
        "build_seconds": tb - tg,
        "solve_seconds": ts - tb,
        "model_stats": model_stats,
        "status": int(res.status),
        "success": bool(res.success),
        "message": str(res.message),
        "fun": None if res.fun is None else float(res.fun),
        "mip_dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
        "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
        "mip_node_count": None if getattr(res, "mip_node_count", None) is None else int(res.mip_node_count),
        "selected_pool_positions": selected_pos,
    }
    if res.fun is not None:
        out["selected_M"] = int(round(-res.fun))
        out["improvement"] = int(out["selected_M"] - F_size)
    else:
        out["selected_M"] = None
        out["improvement"] = None
    return out, adj, pool_pos
