"""Exact 2x2 slice-block reoptimization (MILP) around d6 M1120.

For each coordinate pair (i,j) and each consecutive value pair
A={a,a+1}, B={b,b+1} mod 7:
  freeze S outside the block B_{A,B} = {x_i in A, x_j in B};
  candidates = block vertices not blocked by the frozen points;
  solve exact maximum independent set on the candidate conflict graph
  (SciPy/HiGHS MILP, 0-1, pairwise conflict rows).
If opt > current block occupancy -> new full d=6 witness (exact verified).

Usage: CUDA_VISIBLE_DEVICES="" python3 -B -W error block_reopt.py [time_per_block] [total_limit]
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


def solve_mis(n, ii, jj, time_limit=10.0):
    if n == 0:
        return 0, [], {"status": 0, "message": "empty", "time": 0.0, "mip_gap": 0.0}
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
    info = {"status": int(res.status), "message": str(res.message),
            "mip_gap": None if getattr(res, "mip_gap", None) is None else float(res.mip_gap),
            "dual_bound": None if getattr(res, "mip_dual_bound", None) is None else float(res.mip_dual_bound),
            "time": dt}
    if res.x is None:
        return None, None, info
    sel = np.flatnonzero(res.x > 0.5).tolist()
    return len(sel), sel, info


def main():
    tlim_each = float(sys.argv[1]) if len(sys.argv) > 1 else 10.0
    total_limit = float(sys.argv[2]) if len(sys.argv) > 2 else 150.0
    pts, w = core.load_points()
    M0 = len(pts)
    best_pts = pts.copy()
    best_M = M0
    DIG = np.empty((core.N, 6), dtype=np.int8)
    x = np.arange(core.N)
    for k in range(6):
        DIG[:, k] = (x // (7 ** k)) % 7
    t_start = time.time()
    summary = {"start_M": M0, "blocks": [], "pairs": {}}
    n_blocks = 0
    n_proved_opt = 0
    n_timelimit = 0
    n_gain = 0
    for i, j in itertools.combinations(range(6), 2):
        pair_stats = {"tested": 0, "gain": 0, "max_cur": 0, "max_cand": 0,
                      "status_counts": {}, "best_gain": 0}
        for a in range(7):
            for b in range(7):
                if time.time() - t_start > total_limit:
                    break
                vs = (a, (a + 1) % 7)
                ws = (b, (b + 1) % 7)
                blockmask = (np.isin(DIG[:, i], vs) & np.isin(DIG[:, j], ws))
                block_idx = np.flatnonzero(blockmask).astype(np.int64)
                # current points in block
                inblock = np.zeros(len(best_pts), dtype=bool)
                for t, p in enumerate(best_pts):
                    if p[i] in vs and p[j] in ws:
                        inblock[t] = True
                cur = int(inblock.sum())
                band_pts = best_pts[inblock]
                frozen = best_pts[~inblock]
                # counts contributed by frozen only
                fcnt = np.zeros(core.N, dtype=np.int16)
                core.nbr_count_add(fcnt, frozen, 1)
                cand_idx = block_idx[fcnt[block_idx] == 0]
                # current block points must be among candidates
                if cur > len(cand_idx):
                    raise RuntimeError("consistency error")
                cand_pts = core.decode(cand_idx)
                ii, jj = core.conflict_edges(cand_idx)
                opt, sel, info = solve_mis(len(cand_idx), ii, jj, time_limit=tlim_each)
                n_blocks += 1
                pair_stats["tested"] += 1
                pair_stats["max_cur"] = max(pair_stats["max_cur"], cur)
                pair_stats["max_cand"] = max(pair_stats["max_cand"], len(cand_idx))
                key = str(info["status"])
                pair_stats["status_counts"][key] = pair_stats["status_counts"].get(key, 0) + 1
                if info["status"] == 0 and info.get("mip_gap") in (0.0, 0.0):
                    n_proved_opt += 1
                elif info["status"] != 0:
                    n_timelimit += 1
                rec = {"pair": [i, j], "a": a, "b": b, "cur": cur, "cand": int(len(cand_idx)),
                       "edges": int(len(ii)), "opt": opt, "info": info}
                if opt is not None and opt > cur:
                    n_gain += 1
                    gain = opt - cur
                    pair_stats["gain"] += 1
                    pair_stats["best_gain"] = max(pair_stats["best_gain"], gain)
                    newblock = cand_pts[sel]
                    newpts = np.vstack([frozen, newblock])
                    rel = core.baseline_relation(len(newpts))
                    rec["new_M"] = int(len(newpts))
                    rec["gain"] = gain
                    rec["beats_baseline"] = rel["beats_baseline"]
                    if len(newpts) > best_M:
                        # exact verify and save
                        ver = core.verify_two_methods(newpts)
                        assert ver["both_ok"], ver
                        best_pts = newpts
                        best_M = len(newpts)
                        wid = f"lq-p3-w06-d6-M{best_M}-block-milp-v1"
                        wp = HERE / "witnesses" / f"lq-p3-w06-discrete_z7-d6-M{best_M}-v1.json"
                        core.write_witness(best_pts, wp, wid,
                            f"2x2 slice block exact MILP reoptimization, block pair {i,j} values {vs}x{ws}, +{gain} over {cur}")
                        rec["witness_path"] = str(wp.relative_to(HERE))
                        rec["witness_sha256_points"] = ver["sha256_points"]
                        summary["new_best"] = {"M": best_M, "block": rec,
                                               "verification": ver}
                summary["blocks"].append(rec)
            if time.time() - t_start > total_limit:
                break
        summary["pairs"][f"{i},{j}"] = pair_stats
        if time.time() - t_start > total_limit:
            break
    summary["end_M"] = best_M
    summary["elapsed_s"] = time.time() - t_start
    summary["n_blocks"] = n_blocks
    summary["n_proved_opt_status0"] = n_proved_opt
    summary["n_nonzero_status"] = n_timelimit
    summary["n_gain_blocks"] = n_gain
    with open(OUT / "block_reopt_results.json", "w") as f:
        json.dump(summary, f, indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k not in ("blocks", "pairs")}, indent=1))
    print("pairs:", json.dumps(summary["pairs"], indent=1))


if __name__ == "__main__":
    main()
