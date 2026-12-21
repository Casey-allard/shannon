#!/usr/bin/env python3
"""Asymmetric/phase-shifted products and projection-layer relaxations for the
d4 M108 x d3 M33 lift.

Part (b):
  * forbidden-shift set F(C) = (C-C) + {-1,0,1}^3.  C and C+delta are
    cross-independent iff delta not in F(C).
  * for the d3 M33 code |F| = 343 (all shifts), so no two translates of the
    full 33-code can sit on adjacent base vertices.
  * punctured codes: for several delta we compute the exact maximum size
    s(delta) of an independent set C' with C' and C'+delta cross-independent
    (MILP formula; known upper bound s <= 16 from 2s <= alpha(C7^3)=33).
Part (c):
  * fixed d4 projection A0: exact maximum total fibre weight = 108*33 = 3564
    (using alpha(C7^3)=33; witness M33 exists, optimality from prior exact
    MILP / public table, our MILP hit time limit with incumbent 33).
  * projection-pool weight relaxation: for pools P containing A0, solve the
    LP/integer relaxation max sum_v s_v subject to s_u+s_v <= 33 on edges of
    P, 0<=s_v<=33.  This is a necessary-condition ceiling for any code whose
    d4-projection is contained in P.
  * theta(C7)^4 ceiling for alpha(C7^4) and the Gao-route ceiling.
Outputs: twist_and_relaxation.json
"""
import itertools
import json
import math
import time

import numpy as np
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

import z7lib as z

AGENT = z.AGENT_DIR


def forbidden_shifts(C, d=3):
    cube = list(itertools.product((-1, 0, 1), repeat=d))
    D = set()
    for a in C:
        for b in C:
            D.add(tuple((a[i] - b[i]) % 7 for i in range(d)))
    F = set()
    for dv in D:
        for e in cube:
            F.add(tuple((dv[i] + e[i]) % 7 for i in range(d)))
    return D, F


def max_translate_pair_code(delta, time_limit=25.0):
    """max |C'| for C' subset Z7^3 independent and C' cross-independent from C'+delta."""
    verts = list(itertools.product(range(7), repeat=3))
    idx = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    # pair conflicts: (u,v) with u,v in C' and [u~v or u~(v+delta)]
    # Build edge set in the conflict graph H_delta.
    edges = set()
    forbidden = set()
    offs = [e for e in itertools.product((-1, 0, 1), repeat=3) if any(e)]
    for i, u in enumerate(verts):
        for e in offs:
            v = tuple((u[j] + e[j]) % 7 for j in range(3))
            j = idx[v]
            edges.add((min(i, j), max(i, j)))
        # cross condition: c=u in C' and c'=v in C' with u ~ (v+delta);
        # u+e = v+delta  =>  v = u+e-delta
        for e in itertools.product((-1, 0, 1), repeat=3):
            v = tuple((u[j] + e[j] - delta[j]) % 7 for j in range(3))
            j = idx[v]
            if i == j:
                forbidden.add(i)
            else:
                edges.add((min(i, j), max(i, j)))
    rows = []
    cols = []
    vals = []
    ub = []
    ri = 0
    for (i, j) in sorted(edges):
        if i == j:
            rows.append(ri)
            cols.append(i)
            vals.append(1.0)
            ub.append(1.0)
            ri += 1
        else:
            rows += [ri, ri]
            cols += [i, j]
            vals += [1.0, 1.0]
            ub.append(1.0)
            ri += 1
    A = csr_matrix((vals, (rows, cols)), shape=(ri, n))
    xub = np.ones(n)
    for i in forbidden:
        xub[i] = 0.0
    t0 = time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(np.zeros(n), xub),
               constraints=LinearConstraint(A, -np.inf, np.array(ub)),
               options={"time_limit": time_limit, "mip_rel_gap": 0.0})
    el = time.time() - t0
    sol = [verts[i] for i in range(n) if res.x is not None and res.x[i] > 0.5]
    ok = z.is_independent(sol, 3) if sol else False
    # verify cross-independence directly
    cross_ok = True
    if sol:
        shifted = [tuple((p[j] + delta[j]) % 7 for j in range(3)) for p in sol]
        for a in sol:
            for b in shifted:
                if z.confusable(a, b, 3):
                    cross_ok = False
    return {
        "delta": list(delta), "status": int(res.status), "message": res.message,
        "elapsed_sec": round(el, 2), "mip_dual_bound": float(getattr(res, "mip_dual_bound", float("nan"))) if getattr(res, "mip_dual_bound", None) is not None else None,
        "mip_gap": float(getattr(res, "mip_gap", float("nan"))) if getattr(res, "mip_gap", None) is not None else None,
        "s": len(sol), "independent_ok": ok, "cross_independent_ok": cross_ok,
        "solution": [list(p) for p in sol],
    }


def pool_weight_relaxation(P_set, A_edges_adj, integer=False, time_limit=60.0):
    """max sum s_v, s_u+s_v<=33 on edges inside P, 0<=s_v<=33."""
    verts = sorted(P_set)
    idx = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    rows = []
    cols = []
    vals = []
    ri = 0
    for v in verts:
        i = idx[v]
        for u in A_edges_adj[v]:
            if u in idx:
                j = idx[u]
                if j > i:
                    rows += [ri, ri]
                    cols += [i, j]
                    vals += [1.0, 1.0]
                    ri += 1
    A = csr_matrix((vals, (rows, cols)), shape=(ri, n))
    c = -np.ones(n)
    if integer:
        res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 33),
                   constraints=LinearConstraint(A, -np.inf, 33 * np.ones(ri)),
                   options={"time_limit": time_limit, "mip_rel_gap": 0.0})
        val = -float(res.fun) if res.fun is not None else None
        return {"n_vertices": n, "n_edges": ri, "status": int(res.status), "value": val,
                "elapsed_sec": None, "message": res.message}
    res = linprog(c=c, A_ub=A, b_ub=33 * np.ones(ri), bounds=[(0, 33)] * n, method="highs")
    return {"n_vertices": n, "n_edges": ri, "status": int(res.status), "value": -float(res.fun) if res.fun is not None else None,
            "message": res.message}


def main():
    t0 = time.time()
    I4 = z.load_seed_txt(AGENT / "input_d4_M108.txt")
    I3, _ = z.load_json_points(AGENT / "input_d3_M33.json")
    I4 = [tuple(p) for p in I4]
    I3 = [tuple(p) for p in I3]
    out = {}

    # ---------------- part (b): rigidity of full-fibre twists ----------------
    D, F = forbidden_shifts(I3, 3)
    allv = set(itertools.product(range(7), repeat=3))
    allowed = allv - F
    out["full_d3_M33_forbidden_shifts"] = {
        "D_size": len(D), "F_size": len(F), "allowed_shifts": sorted(list(a) for a in allowed),
        "note": "C and C+delta are cross-independent iff delta not in F.  F=Z7^3, so every two translates (including delta=0) conflict; full-fibre phase-shifted product cannot use adjacent base vertices.",
    }
    print("[b] full M33 code: |D|", len(D), "|F|", len(F), "allowed", len(allowed))

    # punctured-code translate pairs: exact MILP for a representative delta list
    deltas = [(2, 0, 0), (0, 2, 0), (2, 2, 0), (2, 2, 2), (1, 1, 1), (3, 1, 0), (3, 3, 3)]
    pair_results = []
    for delta in deltas:
        r = max_translate_pair_code(delta, time_limit=30.0)
        print("[b] delta", delta, "s", r["s"], "status", r["status"], "gap", r["mip_gap"], "cross_ok", r["cross_independent_ok"], "t", r["elapsed_sec"])
        pair_results.append(r)
    out["punctured_translate_pairs"] = pair_results
    out["punctured_translate_pair_upper_bound"] = 16
    out["punctured_upper_bound_reason"] = "C' and C'+delta are disjoint independent sets whose union is independent of size 2|C'| <= alpha(C7^3)=33 (C7^3 alpha exact via witness M33 + prior exact MILP); hence |C'|<=16."

    # ---------------- part (c): projection pools and weight relaxation ----------------
    shape = (7,) * 4
    occ = np.zeros(shape, dtype=np.int64)
    for p in I4:
        occ[p] = 1
    cnt = z.box_sum(occ, 4)
    # adjacency lists of full C7^4 graph
    offs4 = [e for e in itertools.product((-1, 0, 1), repeat=4) if any(e)]
    adj_all = {}
    for v in itertools.product(range(7), repeat=4):
        adj_all[v] = set(tuple((v[j] + e[j]) % 7 for j in range(4)) for e in offs4)
    outside = [v for v in itertools.product(range(7), repeat=4) if v not in set(I4)]
    cnt_out = {}
    for v in outside:
        cnt_out[v] = int(cnt[v])
    pool_reports = {}
    for k in [0, 1, 2, 3]:
        P = set(I4) | {v for v in outside if cnt_out[v] <= k}
        lp = pool_weight_relaxation(P, adj_all, integer=False)
        print("[c] pool c<=", k, "n", lp["n_vertices"], "edges", lp["n_edges"], "LP ceiling", lp["value"])
        rec = {"threshold_c": k, "n_vertices": lp["n_vertices"], "n_edges": lp["n_edges"], "lp_ceiling": lp["value"]}
        if k <= 2:
            mi = pool_weight_relaxation(P, adj_all, integer=True, time_limit=120.0)
            rec["integer_ceiling"] = mi
            print("     integer ceiling", mi["value"], "status", mi["status"])
        pool_reports[str(k)] = rec
    out["projection_pool_relaxations"] = pool_reports

    # layer-constant fibre exact ceiling: fix A0=108 codewords, arbitrary
    # independent d3 subset per base word -> 108*33 (no cross-conflicts since
    # A0 is independent).
    alpha3 = 33
    out["fixed_projection_A0"] = {
        "M_max": len(I4) * alpha3,
        "explanation": "A0 is independent in Z7^4, so distinct base words never conflict; each fibre is an independent subset of Z7^3 of size at most alpha(C7^3)=33. 108*33=3564 is attained by the pure product A0 x I3.",
    }
    # theta(Lovasz) numeric bound for alpha(C7^4)
    theta7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    theta4 = theta7 ** 4
    out["lovasz_theta_bounds"] = {
        "theta_C7": theta7,
        "theta_C7_pow4": theta4,
        "alpha_C7_pow4_upper_integer": int(math.floor(theta4)),
        "alpha_C7_pow3_upper_integer": int(math.floor(theta7 ** 3)),
    }
    out["elapsed_sec"] = round(time.time() - t0, 2)
    (AGENT / "twist_and_relaxation.json").write_text(json.dumps(out, indent=1) + "\n")
    print("theta(C7)^4 =", theta4, "-> alpha(C7^4) <=", int(math.floor(theta4)))
    print("wrote twist_and_relaxation.json elapsed", out["elapsed_sec"])


if __name__ == "__main__":
    main()
