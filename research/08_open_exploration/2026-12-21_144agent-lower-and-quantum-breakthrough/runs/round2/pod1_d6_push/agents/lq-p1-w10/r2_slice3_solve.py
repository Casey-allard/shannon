"""Round-2 exact full allowed-pool MIS for every 3-coordinate-fixed 3-D sub-slice release.

Fix a triple of coordinates (j,k,l) to values (a,b,c); R = I intersect that
3-D affine sub-slice (a copy of Z_7^3 inside Z_7^6); K = I \\ R; allowed pool
= all cells compatible with K.  Solve MIS exactly with HiGHS MILP.

Usage: ... r2_slice3_solve.py [time_limit_s] [input_points_txt_or_json]
Writes r2_slice3_solve_output.json (and witness_d6_M*.json on improvement).
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

import r2lib
import verify_lib

HERE = Path(__file__).resolve().parent
Q = 7
D = 6
MAX_ROUNDS = 15


def run_round(pts: np.ndarray, tlim: float, round_idx: int) -> tuple[np.ndarray, bool, dict]:
    M = len(pts)
    neigh = r2lib.build_neigh(pts)
    mult = r2lib.coverage(neigh)
    results = []
    best = None
    n_nonempty = 0
    for fixed in itertools.combinations(range(D), 3):
        for vals in itertools.product(range(Q), repeat=3):
            sel = np.flatnonzero(np.all(pts[:, fixed] == np.asarray(vals)[None, :], axis=1))
            nR = int(len(sel))
            if nR < 2:
                continue  # 0/1 point: 0 trivial; 1 already exactly closed by single-point check
            n_nonempty += 1
            pool, coords = r2lib.pool_for_release(neigh, mult, sel)
            nP = int(len(pool))
            if nP <= nR:
                results.append({"fixed": list(fixed), "values": list(vals), "n_removed": nR,
                                "n_pool": nP, "edges": 0, "opt": nP, "pruned": True})
                continue
            ii, jj = r2lib.conflict_edges(coords)
            res = r2lib.solve_mis(nP, ii, jj, time_limit=tlim)
            rec = {"fixed": list(fixed), "values": list(vals), "n_removed": nR, "n_pool": nP,
                   "edges": int(len(ii)), "opt": res["opt"], "status": res["status"],
                   "time": res["time"], "mip_gap": res.get("mip_gap"),
                   "internal_conflicts": res.get("selected_internal_conflicts")}
            results.append(rec)
            if res["opt"] is not None and res["opt"] > nR and res.get("selected_internal_conflicts", 0) == 0:
                delta = res["opt"] - nR
                if best is None or delta > best[0]:
                    best = (delta, fixed, vals, sel, pool, coords, res, rec)
    improving = [r for r in results if r.get("opt") is not None and r["opt"] > r["n_removed"]]
    notopt = [r for r in results if not r.get("pruned") and not str(r.get("status", "")).startswith("0:")]
    summ = {"round": round_idx, "M": int(M), "n_nonempty_nR>=2": n_nonempty,
            "evaluated": len(results), "improving": len(improving),
            "improving_records": improving[:50], "not_optimal": len(notopt),
            "not_optimal_examples": notopt[:20],
            "max_pool": max([r["n_pool"] for r in results], default=0),
            "max_edges": max([r["edges"] for r in results], default=0),
            "total_milp_time": round(sum(r.get("time", 0.0) for r in results), 3)}
    print(f"[slice3 round {round_idx}] M={M} evaluated={len(results)} improving={len(improving)} "
          f"not_optimal={len(notopt)} max_pool={summ['max_pool']} time={summ['total_milp_time']}s", flush=True)
    if best is None:
        return pts, False, summ
    delta, fixed, vals, sel, pool, coords, res, rec = best
    keep_mask = np.ones(M, dtype=bool)
    keep_mask[sel] = False
    newpts = np.vstack([pts[keep_mask], coords[np.asarray(res["selected"], dtype=int)].astype(np.int64)])
    assert len(newpts) == M + delta
    v = verify_lib.verify_both([tuple(int(x) for x in p) for p in newpts], D)
    assert v["ok"], "improved set failed exact verification!"
    Mnew = int(len(newpts))
    src = {
        "pod": "pod1_d6_push", "agent": "lq-p1-w10",
        "method": "full allowed-pool 3-fixed-coordinate sub-slice release + exact HiGHS MILP MIS (Round 2)",
        "round": round_idx, "previous_M": int(M),
        "released_subslice": {"fixed_coords": list(fixed), "values": list(vals), "n_removed": nR},
        "pool": {"n_pool": rec["n_pool"], "edges": rec["edges"]},
        "milp": {"opt": rec["opt"], "status": rec["status"], "time": rec["time"]},
        "two_method_verification": v,
    }
    notes = f"Intermediate d=6 integer record M={Mnew} from M={M} (+{delta}); NOT beating certified baseline (needs M>=1198)."
    sv = verify_lib.save_witness(newpts, HERE / f"witness_d6_M{Mnew}.json",
                                 witness_id=f"lq-p1-w10-d6-M{Mnew}-slice3-milp-v1",
                                 d=D, source=src, notes=notes)
    summ["chosen"] = {"delta": delta, "new_M": Mnew, "witness": sv, "fixed": list(fixed), "values": list(vals)}
    print(f"  *** IMPROVEMENT +{delta}: M {M} -> {Mnew}; witness {sv['path']} sha256 {sv['sha256']}", flush=True)
    return newpts, True, summ


def main() -> None:
    args = sys.argv[1:]
    tlim = float(args[0]) if len(args) > 0 else 10.0
    inp = Path(args[1]) if len(args) > 1 else r2lib.START
    if inp.suffix == ".json":
        pts = np.array(verify_lib.load_points_json(inp, D), dtype=np.int64)
    else:
        pts = np.array(verify_lib.load_points_text(inp, D), dtype=np.int64)
    t0 = time.time()
    rounds = []
    for r in range(MAX_ROUNDS):
        newpts, improved, summ = run_round(pts, tlim, r)
        rounds.append(summ)
        if improved:
            pts = newpts
            (HERE / "r2_slice3_solve_output.json").write_text(json.dumps(
                {"best_M": int(len(pts)), "rounds": rounds, "elapsed_s": round(time.time() - t0, 3)}, indent=1) + "\n")
        else:
            break
    np.savetxt(HERE / "r2_slice3_best_points.txt", pts, fmt="%d")
    (HERE / "r2_slice3_solve_output.json").write_text(json.dumps(
        {"best_M": int(len(pts)), "rounds": rounds, "elapsed_s": round(time.time() - t0, 3)}, indent=1) + "\n")
    print("done best M", len(pts), "elapsed", round(time.time() - t0, 3), flush=True)


if __name__ == "__main__":
    main()
