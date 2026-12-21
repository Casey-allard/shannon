#!/usr/bin/env python3
"""Exact HiGHS MILP for the auxiliary set X in a high-t d5 Gao gadget.

For a chosen valid orientation (t private pairs -> independent transversals
PH, PV), Z = N(PH) cap N(PV).  We need an independent set X subset Z_7^5 \ Z
(and then profile (367,t,|X|,o,h,v)).  The MILP is

    max  sum_v x_v
    s.t. sum_{v in {b,b+1}^5} x_v <= 1   for all 16807 clique translates b
         x_v = 0 for v in Z
         x_v in {0,1}

Optional --target T adds the cardinality row sum_v x_v >= T (feasibility
search).  Returns exact HiGHS status / dual bound / incumbent.  Every incumbent
X is re-verified independently (explicit conflict check, disjointness from Z).
"""
from pathlib import Path
import argparse
import json
import sys
import time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
sys.path.insert(0, str(HERE))
import d5lib as L

OUT = R2 / "outputs"
OUT.mkdir(exist_ok=True)


def get_high_t_states(t):
    lib = L.load_census_library(str(R2 / "inputs" / "prior_codes_census.json"))
    X5 = [c for c in lib if c["hash12"] == "09358577e9e3"][0]
    I = X5["points"]
    pairs = L.private_pairs(I)
    vs, by_t = L.state_orientations(pairs)
    out = []
    for k, s in enumerate(vs):
        if int(np.count_nonzero(s)) != t:
            continue
        PH, PV = L.orientation_endpoints(pairs, s)
        Z = L.neighbourhood_mask(PH) & L.neighbourhood_mask(PV)
        out.append({"t": t, "state_index": int(k), "state": [int(x) for x in s],
                    "Z_size": int(Z.sum()), "Z": Z, "PH": PH, "PV": PV})
    out.sort(key=lambda r: r["Z_size"])
    return I, pairs, out


def build_problem(Z, target=None):
    allowed = ~Z
    idx = np.flatnonzero(allowed)
    n = len(idx)
    vmap = np.full(L.N, -1, dtype=np.int32)
    vmap[idx] = np.arange(n, dtype=np.int32)
    cl_flat = ((L.COORDS[:, None, :] + L.CLIQUE[None, :, :]) % 7) @ L.BASE  # (N,32)
    cols = vmap[cl_flat]
    mask = cols >= 0
    rows = np.repeat(np.arange(L.N, dtype=np.int32), L.CLIQUE.shape[0])[mask.ravel()]
    cc = cols.ravel()[mask.ravel()]
    A = coo_matrix((np.ones(len(cc), dtype=np.float64), (rows, cc)),
                   shape=(L.N, n)).tocsc()
    b_ub = np.ones(L.N, dtype=np.float64)
    if target is not None:
        # sum x >= target  <=>  -sum x <= -target
        extra = coo_matrix((-np.ones(n, dtype=np.float64),
                            (np.zeros(n, dtype=np.int32), np.arange(n, dtype=np.int32))),
                           shape=(1, n)).tocsc()
        from scipy.sparse import vstack as spvstack
        A = spvstack([A, extra]).tocsc()
        b_ub = np.concatenate([b_ub, np.array([-float(target)])])
    return idx, vmap, A, b_ub


def solve_state(Z, target, time_limit, mip_rel_gap=0.0, node_limit=None):
    t0 = time.time()
    idx, vmap, A, b_ub = build_problem(Z, target=target)
    n = len(idx)
    opts = {"time_limit": float(time_limit), "mip_rel_gap": float(mip_rel_gap),
            "presolve": True, "disp": False}
    if node_limit is not None:
        opts["node_limit"] = int(node_limit)
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, b_ub), options=opts)
    dt = time.time() - t0
    rec = {"status": int(res.status), "message": str(res.message),
           "seconds": round(dt, 2), "target": target,
           "fun": (float(res.fun) if res.fun is not None else None),
           "mip_dual_bound": (float(res.mip_dual_bound) if getattr(res, "mip_dual_bound", None) is not None else None),
           "mip_gap": (float(res.mip_gap) if getattr(res, "mip_gap", None) is not None else None),
           "mip_node_count": int(res.mip_node_count) if getattr(res, "mip_node_count", None) is not None else None}
    X = None
    if res.x is not None:
        sel = idx[res.x > 0.5]
        pts = L.COORDS[sel].astype(np.int64)
        count = int(len(pts))
        indep = L.independent(pts)
        disj = bool(not Z[sel].any())
        rec.update({"incumbent_count": count, "incumbent_independent": bool(indep),
                    "incumbent_disjoint_Z": disj})
        if indep and disj:
            X = pts
    return rec, X


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--t", type=int, default=10)
    ap.add_argument("--top", type=int, default=3)
    ap.add_argument("--time_limit", type=float, default=60.0)
    ap.add_argument("--target", type=int, default=None)
    ap.add_argument("--tag", default="milp_aux")
    ap.add_argument("--max_states", type=int, default=100)
    ap.add_argument("--node_limit", type=int, default=None)
    args = ap.parse_args()
    I, pairs, states = get_high_t_states(args.t)
    order = states[:args.max_states]
    results = []
    best_X = None
    best_X_state = None
    best_count = -1
    for rank, st in enumerate(order):
        if args.top and rank >= args.top:
            break
        rec, X = solve_state(st["Z"], args.target, args.time_limit,
                             node_limit=args.node_limit)
        rec.update({"t": args.t, "rank_by_Z": rank, "state_index": st["state_index"],
                    "state": st["state"], "Z_size": st["Z_size"]})
        results.append(rec)
        print(f"[milp t={args.t} rank={rank}] Z={st['Z_size']} state_idx={st['state_index']} "
              f"status={rec['status']} incumbent={rec.get('incumbent_count')} "
              f"dual={rec['mip_dual_bound']} gap={rec['mip_gap']} "
              f"nodes={rec['mip_node_count']} t={rec['seconds']}s", flush=True)
        if X is not None and rec.get("incumbent_count", -1) > best_count:
            best_count = rec["incumbent_count"]
            best_X = X
            best_X_state = st
            np.save(OUT / f"{args.tag}_best_X_t{args.t}.npy", X)
            with (OUT / f"{args.tag}_best_state.json").open("w") as f:
                json.dump({"t": args.t, "state": st["state"], "state_index": st["state_index"],
                           "Z_size": st["Z_size"], "X_count": best_count}, f, indent=1)
        with (OUT / f"{args.tag}_t{args.t}.json").open("w") as f:
            json.dump({"t": args.t, "target": args.target,
                       "time_limit": args.time_limit, "results": results,
                       "best_incumbent": best_count}, f, indent=1)
        if best_count >= (args.target if args.target is not None else 366):
            # success threshold reached; still continue only if top not exhausted?
            pass
    print("DONE milp_aux: best incumbent", best_count)


if __name__ == "__main__":
    main()
