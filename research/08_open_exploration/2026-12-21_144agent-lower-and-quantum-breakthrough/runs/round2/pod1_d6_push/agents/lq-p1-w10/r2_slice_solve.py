"""Round-2 exact full allowed-pool MIS for every single 2-D slice release.

For each coordinate pair (j,k) and values (a,b): R = {p in I: p_j=a, p_k=b},
K = I \\ R, allowed pool = all Z_7^6 cells compatible with K (includes cells
outside the slice).  Solve maximum independent set on the pool conflict graph
with SciPy/HiGHS MILP to optimality.  If opt > |R|, build the new full set,
exact-verify two methods, save WITNESS_FORMAT JSON + .sha256, and iterate.

Writes r2_slice_solve_output.json (and witness_d6_M*.json on improvement).
Invocation:
  TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error r2_slice_solve.py
"""
from __future__ import annotations

import itertools
import json
import time
from pathlib import Path

import numpy as np

import r2lib
import verify_lib

HERE = Path(__file__).resolve().parent
Q = 7
D = 6
MAX_ROUNDS = 25
MILP_TIME_LIMIT = 20.0


def solve_slices_on(pts: np.ndarray, milestone_log: list, round_idx: int) -> tuple[np.ndarray, bool, list]:
    M = len(pts)
    arr = np.zeros((Q,) * D, dtype=np.uint8)
    for p in pts:
        arr[tuple(int(x) for x in p)] = 1
    neigh = r2lib.build_neigh(pts)
    mult = r2lib.coverage(neigh)

    results = []
    best = None
    for j, k in itertools.combinations(range(D), 2):
        for a in range(Q):
            for b in range(Q):
                sel = np.flatnonzero((pts[:, j] == a) & (pts[:, k] == b))
                nR = int(len(sel))
                if nR == 0:
                    continue  # R empty -> pool = uncovered cells only (maximal set: none)
                pool, coords = r2lib.pool_for_release(neigh, mult, sel)
                if len(pool) <= nR:
                    # cannot beat nR with a pool that small
                    results.append({"coords": [j, k], "values": [a, b], "n_removed": nR,
                                    "n_pool": int(len(pool)), "edges": 0, "opt": int(len(pool)),
                                    "pruned_by_pool_size": True})
                    continue
                ii, jj = r2lib.conflict_edges(coords)
                res = r2lib.solve_mis(len(pool), ii, jj, time_limit=MILP_TIME_LIMIT)
                rec = {"coords": [j, k], "values": [a, b], "n_removed": nR,
                       "n_pool": int(len(pool)), "edges": int(len(ii)),
                       "opt": res["opt"], "status": res["status"], "time": res["time"],
                       "mip_gap": res.get("mip_gap"), "mip_dual_bound": res.get("mip_dual_bound"),
                       "internal_conflicts": res.get("selected_internal_conflicts")}
                results.append(rec)
                if res["opt"] is not None and res["opt"] > nR:
                    if res.get("selected_internal_conflicts", 0) == 0:
                        delta = res["opt"] - nR
                        cand = (delta, res["time"], j, k, a, b, sel, pool, coords, res["selected"], rec)
                        if best is None or delta > best[0]:
                            best = cand

    improving = [r for r in results if r.get("opt") is not None and r["opt"] > r["n_removed"]]
    summ = {
        "round": round_idx, "M": int(M),
        "total_slices_evaluated": len(results),
        "slices_skipped_empty": 735 - len(results),
        "slices_pruned_by_pool_size": int(sum(1 for r in results if r.get("pruned_by_pool_size"))),
        "improving_slices": len(improving),
        "improving_records": improving,
        "max_delta": max([r["opt"] - r["n_removed"] for r in improving], default=0),
        "max_pool": max([r["n_pool"] for r in results], default=0),
        "not_optimal": int(sum(1 for r in results if not r.get("pruned_by_pool_size") and
                               (r.get("status") is None or not str(r.get("status", "")).startswith("0:")))),
    }
    print(f"[round {round_idx}] M={M} slices={len(results)} improving={len(improving)} "
          f"max_delta={summ['max_delta']} not_optimal={summ['not_optimal']}", flush=True)

    if best is None:
        return pts, False, results

    delta, tt, j, k, a, b, sel, pool, coords, selected, rec = best
    keep_mask = np.ones(M, dtype=bool)
    keep_mask[sel] = False
    frozen = pts[keep_mask]
    new_sel_coords = coords[np.asarray(selected, dtype=int)]
    newpts = np.vstack([frozen, new_sel_coords.astype(np.int64)])
    assert len(newpts) == M + delta, (len(newpts), M + delta)
    # dual-method exact verification
    v = verify_lib.verify_both([tuple(int(x) for x in p) for p in newpts], D)
    assert v["ok"], "improved set failed exact verification!"
    Mnew = int(len(newpts))
    src = {
        "pod": "pod1_d6_push",
        "agent": "lq-p1-w10",
        "method": "full allowed-pool single 2D-slice release + exact HiGHS MILP MIS (Round 2)",
        "round": round_idx,
        "previous_M": int(M),
        "released_slice": {"coords": [j, k], "values": [a, b], "n_removed": int(rec["n_removed"])},
        "pool": {"n_pool": int(rec["n_pool"]), "edges": int(rec["edges"])},
        "milp": {"opt": rec["opt"], "status": rec["status"], "time": rec["time"]},
        "two_method_verification": v,
    }
    notes = (f"Intermediate d=6 integer record M={Mnew} from M={M} (+{delta}); "
             f"NOT beating certified baseline (needs M>=1198).")
    res_save = verify_lib.save_witness(newpts, HERE / f"witness_d6_M{Mnew}.json",
                                       witness_id=f"lq-p1-w10-d6-M{Mnew}-slice-milp-v1",
                                       d=D, source=src, notes=notes)
    rec2 = dict(rec)
    rec2.update({"chosen": True, "new_M": Mnew, "delta": delta, "witness": res_save})
    milestone_log.append({"round": round_idx, "new_M": Mnew, "delta": delta,
                          "released_slice": rec["coords"] + rec["values"], "witness": res_save})
    print(f"  *** IMPROVEMENT +{delta}: M {M} -> {Mnew}; witness {res_save['path']} sha256 {res_save['sha256']}", flush=True)
    return newpts, True, results


def main() -> None:
    t0 = time.time()
    pts = r2lib.load_start_pts()
    milestone_log: list = []
    all_rounds: list = []
    for r in range(MAX_ROUNDS):
        newpts, improved, results = solve_slices_on(pts, milestone_log, r)
        all_rounds.append({"round": r, "M_before": int(len(pts)), "improved": bool(improved),
                           "improving": [x for x in results if x.get("opt") is not None and x["opt"] > x["n_removed"]][:20],
                           "num_records": len(results),
                           "max_pool": max([x["n_pool"] for x in results], default=0)})
        if improved:
            pts = newpts
            # persist after each improvement
            out_now = {"start": str(r2lib.START), "current_M": int(len(pts)),
                       "milestones": milestone_log, "rounds": all_rounds,
                       "elapsed_s": round(time.time() - t0, 3)}
            (HERE / "r2_slice_solve_output.json").write_text(json.dumps(out_now, indent=1) + "\n")
        else:
            break
    out = {"start": str(r2lib.START), "best_M": int(len(pts)), "milestones": milestone_log,
           "rounds": all_rounds, "elapsed_s": round(time.time() - t0, 3)}
    (HERE / "r2_slice_solve_output.json").write_text(json.dumps(out, indent=1) + "\n")
    # always save full final point list for continuation
    np.savetxt(HERE / "r2_slice_best_points.txt", pts, fmt="%d")
    print("done best M", len(pts), "milestones", len(milestone_log), "elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
