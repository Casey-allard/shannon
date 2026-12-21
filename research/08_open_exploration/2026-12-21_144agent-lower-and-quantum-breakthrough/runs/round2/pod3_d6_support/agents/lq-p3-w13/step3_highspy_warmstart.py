#!/usr/bin/env python3
"""Step 3: HiGHS (highspy) solve of the restricted full-pool exchange MILP,
with the base M=1120 solution passed as a warm-start incumbent for the plain
objective (min removals - additions without the target constraint).

The plain model always has the feasible incumbent drop=add=0 (objective 0, M=1120),
which is exactly the base witness.  With warm start HiGHS can use it and report
incumbent / dual bound / gap / node count.
"""
import argparse
import json
import os
import time
import numpy as np
import highspy
from scipy.sparse import coo_matrix
import d6lib
import step2_exchange_milp as s2

HERE = os.path.dirname(os.path.abspath(__file__))


def solve_highspy(k, S_idx, pool_idx, blockers, edges, time_limit, target_constraint=False,
                  warm_start=False, drop_cap=None, presolve="on"):
    t0 = time.time()
    M = len(S_idx)
    npool = len(pool_idx)
    rows, cols, vals, lb, ub, n, meta = s2.build_instance(k, S_idx, pool_idx, blockers, edges)
    c = np.concatenate([np.ones(M), -np.ones(npool)])
    if target_constraint:
        for s in range(M):
            rows.append(len(lb)); cols.append(s); vals.append(1.0)
        for v in range(npool):
            rows.append(len(lb)); cols.append(M + v); vals.append(-1.0)
        lb.append(-np.inf); ub.append(-1.0)
    if drop_cap is not None:
        for s in range(M):
            rows.append(len(lb)); cols.append(s); vals.append(1.0)
        lb.append(-np.inf); ub.append(float(drop_cap))
    A = coo_matrix((vals, (rows, cols)), shape=(len(lb), n)).tocsc()
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("presolve", presolve)
    lp = highspy.HighsLp()
    lp.num_col_ = n
    lp.num_row_ = len(lb)
    lp.col_cost_ = c
    lp.col_lower_ = np.zeros(n)
    lp.col_upper_ = np.ones(n)
    lp.row_lower_ = np.array(lb, dtype=float)
    lp.row_upper_ = np.array(ub, dtype=float)
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = A.indptr.astype(np.int32)
    lp.a_matrix_.index_ = A.indices.astype(np.int32)
    lp.a_matrix_.value_ = A.data
    lp.integrality_ = [highspy.HighsVarType.kInteger] * n
    st = h.passModel(lp)
    ws_status = None
    if warm_start:
        sol = highspy.HighsSolution()
        sol.col_value = [0.0] * n
        sol.value_valid = True
        ws_status = str(h.setSolution(sol))
    t1 = time.time()
    h.run()
    solve_s = time.time() - t1
    info = h.getInfo()
    ms = h.getModelStatus()
    out = {
        "k": k, "target_constraint": bool(target_constraint), "warm_start": bool(warm_start),
        "warm_start_setSolution_status": ws_status,
        "time_limit": float(time_limit), "drop_cap": drop_cap,
        "meta": meta, "pass_model": str(st),
        "model_status": str(ms), "model_status_string": h.modelStatusToString(ms),
        "incumbent_objective": float(info.objective_function_value),
        "mip_dual_bound": float(info.mip_dual_bound),
        "mip_gap": float(info.mip_gap),
        "mip_node_count": int(info.mip_node_count),
        "primal_solution_status": int(info.primal_solution_status),
        "solve_seconds": round(solve_s, 2), "total_seconds": round(time.time() - t0, 2),
        "new_M": None,
    }
    x = np.array(h.getSolution().col_value).round().astype(int)
    if len(x) == n:
        dropped = [int(s) for s in range(M) if x[s] == 1]
        added = [int(v) for v in range(npool) if x[M + v] == 1]
        # only accept as a valid incumbent if constraints truly satisfied (drop/add consistency)
        ok = True
        blocked_ok = all(all(s in set(dropped) for s in blockers[v]) for v in added)
        out.update({"dropped": dropped, "added_local": added,
                    "n_dropped": len(dropped), "n_added": len(added),
                    "new_M": M - len(dropped) + len(added),
                    "incumbent_consistent": blocked_ok})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ks", type=int, nargs="+", default=[1, 2, 3, 4])
    ap.add_argument("--time-limit", type=float, default=60.0)
    ap.add_argument("--target", type=int, default=0)
    ap.add_argument("--warm-start", type=int, default=1)
    ap.add_argument("--drop-cap", type=int, default=None)
    ap.add_argument("--out", default="highspy_summary.json")
    ap.add_argument("--presolve", default="on")
    a = ap.parse_args()
    w, pts = d6lib.load_points()
    S_idx = d6lib.encode(pts)
    bcnt, nbr = d6lib.blocker_counts(S_idx)
    summary = {"base_M": len(pts), "time_limit": a.time_limit, "target_constraint": bool(a.target),
               "warm_start": bool(a.warm_start), "drop_cap": a.drop_cap, "presolve": a.presolve, "results": {}}
    summary_path = os.path.join(HERE, a.out)
    if os.path.exists(summary_path):
        try:
            with open(summary_path) as f:
                summary = json.load(f)
        except Exception:
            pass
    for k in a.ks:
        pool_idx = d6lib.pool_for_k(S_idx, bcnt, k)
        pool_id, blockers, edges = d6lib.build_pool_data(S_idx, pool_idx, nbr)
        if a.drop_cap is not None:
            pool_idx, blockers, edges = s2.restrict_pool(pool_idx, blockers, edges, a.drop_cap)
        print(f"=== highspy k={k} pool_used={len(pool_idx)} edges={len(edges)} target={a.target} ws={a.warm_start} ===", flush=True)
        r = solve_highspy(k, S_idx, pool_idx, blockers, edges, a.time_limit,
                          target_constraint=bool(a.target), warm_start=bool(a.warm_start), drop_cap=a.drop_cap, presolve=a.presolve)
        print(f"status={r['model_status_string']} obj={r['incumbent_objective']} dual={r['mip_dual_bound']} "
              f"gap={r['mip_gap']} nodes={r['mip_node_count']} new_M={r['new_M']} solve_s={r['solve_seconds']}", flush=True)
        summary["results"][f"k{k}"] = r
        with open(summary_path, "w") as f:
            json.dump(summary, f, indent=1)


if __name__ == "__main__":
    main()
