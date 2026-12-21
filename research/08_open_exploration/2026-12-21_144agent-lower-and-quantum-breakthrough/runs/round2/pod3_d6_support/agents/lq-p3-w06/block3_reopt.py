"""Exact random 2x2x2 multi-slice block reoptimization (bonus local MILP).

Fix 3 coordinates to 2-value subsets A,B,C; freeze outside points; candidates
= block vertices unblocked by frozen; exact MIS via HiGHS.  Samples random
blocks (and all consecutive triples on a sample of coordinate triples).

Usage: CUDA_VISIBLE_DEVICES="" python3 -B -W error block3_reopt.py [num_blocks] [seed] [per_milp_time]
"""
from __future__ import annotations
import itertools, json, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
import d6_core as core

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"
OUT.mkdir(exist_ok=True)
DIG = np.empty((core.N, 6), dtype=np.int8)
_x = np.arange(core.N)
for _k in range(6):
    DIG[:, _k] = (_x // (7 ** _k)) % 7


def solve_mis(idx_pool, time_limit=2.0):
    n = len(idx_pool)
    ii, jj = core.conflict_edges(idx_pool)
    if len(ii) == 0:
        return n, list(range(n)), {"status": 0, "message": "edgeless", "time": 0.0}
    rows = np.arange(len(ii))
    A = coo_matrix((np.ones(2 * len(ii)), (np.concatenate([rows, rows]),
                     np.concatenate([ii, jj]))), shape=(len(ii), n)).tocsr()
    t0 = time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": float(time_limit), "presolve": True, "mip_rel_gap": 0.0})
    dt = time.time() - t0
    info = {"status": int(res.status), "message": str(res.message), "time": dt}
    if res.x is None:
        return None, None, info
    sel = np.flatnonzero(res.x > 0.5).tolist()
    return len(sel), sel, info


def main():
    nblocks = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261221
    per = float(sys.argv[3]) if len(sys.argv) > 3 else 2.0
    rng = np.random.default_rng(seed)
    pts, _ = core.load_points()
    M0 = len(pts)
    cnt = np.zeros(core.N, dtype=np.int16)
    core.nbr_count_add(cnt, pts, 1)
    t0 = time.time()
    best = M0
    recs = []
    triples = list(itertools.combinations(range(6), 3))
    for k in range(nblocks):
        i, j, l = triples[k % len(triples)] if k < len(triples) else sorted(rng.choice(6, size=3, replace=False).tolist())
        sets = []
        for _ in range(3):
            if rng.random() < 0.6:
                a = int(rng.integers(0, 7)); sets.append([a, (a + 1) % 7])
            else:
                sets.append(rng.choice(7, size=2, replace=False).tolist())
        mask = np.isin(DIG[:, i], sets[0]) & np.isin(DIG[:, j], sets[1]) & np.isin(DIG[:, l], sets[2])
        inblock = np.isin(pts[:, i], sets[0]) & np.isin(pts[:, j], sets[1]) & np.isin(pts[:, l], sets[2])
        cur = int(inblock.sum())
        frozen = pts[~inblock]
        fcnt = cnt.copy()
        core.nbr_count_add(fcnt, pts[inblock], -1)
        C = np.flatnonzero(mask & (fcnt == 0)).astype(np.int64)
        opt, sel, info = solve_mis(C, time_limit=per)
        rec = {"k": k, "coords": [i, j, l], "sets": sets, "cur": cur, "cand": int(len(C)),
               "opt": opt, "info": info}
        if opt is not None and opt > cur:
            newpts = np.vstack([frozen, core.decode(C[np.array(sel, dtype=np.int64)])])
            ver = core.verify_two_methods(newpts)
            assert ver["both_ok"], ver
            rec["new_M"] = int(len(newpts))
            rec["verification"] = ver
            if len(newpts) > best:
                best = len(newpts)
                wid = f"lq-p3-w06-d6-M{best}-block3-milp-v1"
                wp = HERE / "witnesses" / f"lq-p3-w06-discrete_z7-d6-M{best}-v1.json"
                core.write_witness(newpts, wp, wid, f"2x2x2 multi-slice exact block MILP, new M={best}")
                rec["witness_path"] = str(wp.relative_to(HERE))
                print("NEW BEST", best, flush=True)
        recs.append(rec)
    summary = {"start_M": M0, "best_M": best, "elapsed_s": time.time() - t0,
               "n_blocks": nblocks, "seed": seed,
               "n_status0": sum(1 for r in recs if r["info"]["status"] == 0),
               "n_gain_blocks": sum(1 for r in recs if r.get("opt") is not None and r["opt"] > r["cur"]),
               "records": recs}
    with open(OUT / "block3_reopt_results.json", "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "records"}, indent=1))


if __name__ == "__main__":
    main()
