"""Restricted candidate-pool MILP-LNS inside 3-layer coordinate bands.

For a band {x_j in vs}, freeze points outside; candidates are band vertices
not blocked by frozen points.  Pick a pool = all current band points +
a (low-blocker / random) sample of free candidates, solve exact maximum
independent set on the induced pool conflict graph with HiGHS, accept
improvements, verify exactly and write a witness.

Usage: CUDA_VISIBLE_DEVICES="" python3 -B -W error pool_milp.py [total_time] [per_milp_time] [seed]
"""
from __future__ import annotations
import json, sys, time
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


def solve_mis(idx_pool, time_limit=10.0):
    n = len(idx_pool)
    ii, jj = core.conflict_edges(idx_pool)
    if len(ii) == 0:
        return n, list(range(n)), {"status": 0, "message": "edgeless", "time": 0.0, "mip_gap": 0.0}
    rows = np.arange(len(ii))
    A = coo_matrix((np.ones(2 * len(ii)), (np.concatenate([rows, rows]),
                     np.concatenate([ii, jj]))), shape=(len(ii), n)).tocsr()
    t0 = time.time()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, 1.0),
               options={"time_limit": float(time_limit), "presolve": True,
                        "mip_rel_gap": 0.0})
    dt = time.time() - t0
    info = {"status": int(res.status), "message": str(res.message), "time": dt,
            "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
            "dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound)}
    if res.x is None:
        return None, None, info
    sel = np.flatnonzero(res.x > 0.5).tolist()
    return len(sel), sel, info


def main():
    total_time = float(sys.argv[1]) if len(sys.argv) > 1 else 120.0
    per_milp = float(sys.argv[2]) if len(sys.argv) > 2 else 12.0
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 20261221
    sample_size = int(sys.argv[4]) if len(sys.argv) > 4 else 140
    rng = np.random.default_rng(seed)
    pts, w = core.load_points()
    M0 = len(pts)
    best_M = M0
    best_pts = pts.copy()
    cur_pts = pts.copy()
    cnt = np.zeros(core.N, dtype=np.int16)
    core.nbr_count_add(cnt, cur_pts, 1)
    t0 = time.time()
    attempts = 0
    improves = 0
    recs = []
    while time.time() - t0 < total_time:
        j = int(rng.integers(0, 6))
        c = int(rng.integers(0, 7))
        vs = [(c + t) % 7 for t in (0, 1, 2)]
        inband = np.isin(cur_pts[:, j], vs)
        cur_idx = core.encode(cur_pts)[inband]
        cur = int(len(cur_idx))
        frozen = cur_pts[~inband]
        fcnt = cnt.copy()
        core.nbr_count_add(fcnt, cur_pts[inband], -1)
        mask = np.isin(DIG[:, j], vs)
        C = np.flatnonzero(mask & (fcnt == 0)).astype(np.int64)
        hits = cnt.astype(np.int32) - fcnt.astype(np.int32)
        curset = set(int(v) for v in cur_idx)
        others = np.array([int(v) for v in C if int(v) not in curset], dtype=np.int64)
        if len(others) == 0:
            continue
        # mix: half low-blocker candidates (hits <= 2), half random
        h = hits[others]
        low = others[h <= 2]
        pool_parts = [cur_idx]
        if len(low) > 0:
            k = min(sample_size // 2, len(low))
            pool_parts.append(rng.choice(low, size=k, replace=False))
        k2 = min(sample_size - sum(len(p) for p in pool_parts[1:]), len(others))
        if k2 > 0:
            pool_parts.append(rng.choice(others, size=k2, replace=False))
        pool = np.unique(np.concatenate(pool_parts)).astype(np.int64)
        opt, sel, info = solve_mis(pool, time_limit=per_milp)
        attempts += 1
        rec = {"attempt": attempts, "coord": j, "values": vs, "cur": cur,
               "cand": int(len(C)), "pool": int(len(pool)), "opt": opt, "info": info}
        if opt is not None and opt > cur:
            newband_idx = pool[np.array(sel, dtype=np.int64)]
            # double check selected independent
            newband_pts = core.decode(newband_idx)
            new_pts = np.vstack([frozen, newband_pts])
            ver = core.verify_two_methods(new_pts)
            assert ver["both_ok"], ver
            oldband_pts = cur_pts[inband]
            core.nbr_count_add(cnt, oldband_pts, -1)
            core.nbr_count_add(cnt, newband_pts, 1)
            cur_pts = new_pts
            improves += 1
            rec["new_M"] = int(len(new_pts))
            rec["verification"] = ver
            if len(new_pts) > best_M:
                best_M = len(new_pts)
                best_pts = cur_pts.copy()
                wid = f"lq-p3-w06-d6-M{best_M}-pool-milp-v1"
                wp = HERE / "witnesses" / f"lq-p3-w06-discrete_z7-d6-M{best_M}-v1.json"
                core.write_witness(best_pts, wp, wid,
                    f"3-layer band restricted candidate-pool MILP-LNS from d6 M1120: coord {j} values {vs}, pool {len(pool)}, +{opt-cur}")
                rec["witness_path"] = str(wp.relative_to(HERE))
                print(f"[{time.time()-t0:6.1f}s] NEW BEST M={best_M} coord={j} vs={vs}", flush=True)
        recs.append(rec)
        if attempts % 5 == 0:
            print(f"[{time.time()-t0:6.1f}s] attempts={attempts} best={best_M} last status={info['status']} time={info['time']:.2f}s opt={opt}", flush=True)
    summary = {"start_M": M0, "best_M": best_M, "elapsed_s": time.time() - t0,
               "attempts": attempts, "improves": improves, "seed": seed,
               "per_milp_time": per_milp, "sample_size": sample_size,
               "records": recs}
    if best_M > M0:
        summary["best_verification"] = core.verify_two_methods(best_pts)
        np.savetxt(OUT / "best_pool_milp_points.txt", best_pts, fmt="%d")
        with open(OUT / "best_pool_milp_points.json", "w") as f:
            json.dump({"points": best_pts.tolist()}, f)
    with open(OUT / "pool_milp_results.json", "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "records"}, indent=1))


if __name__ == "__main__":
    main()
