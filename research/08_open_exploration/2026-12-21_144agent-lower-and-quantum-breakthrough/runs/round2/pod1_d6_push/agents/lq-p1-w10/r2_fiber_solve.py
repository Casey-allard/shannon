"""Round-2 exact full allowed-pool MIS for single 1-D fiber (5D layer) releases.

For coordinate j and value a: R = {p in I: p_j=a}, K = I \\ R, allowed pool
= all Z_7^6 cells compatible with K (spanning layers a-1,a,a+1, not only the
released layer).  Solve maximum independent set on the pool conflict graph with
SciPy/HiGHS MILP.  If opt > |R|, build the new full set, exact-verify, save
WITNESS_FORMAT JSON + .sha256.

Usage (still pinned interpreter):
  ... r2_fiber_solve.py [n_top] [time_limit_s] [input_points_txt]
Default n_top=42 (all), time_limit_s=120, input = r2lib.START.
Writes r2_fiber_solve_output.json incrementally.
"""
from __future__ import annotations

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


def main() -> None:
    args = sys.argv[1:]
    n_top = int(args[0]) if len(args) > 0 else 42
    tlim = float(args[1]) if len(args) > 1 else 120.0
    inp = Path(args[2]) if len(args) > 2 else r2lib.START
    if inp.suffix == ".json":
        pts = np.array(verify_lib.load_points_json(inp, D), dtype=np.int64)
    else:
        pts = np.array(verify_lib.load_points_text(inp, D), dtype=np.int64)
    M = len(pts)
    t0 = time.time()
    arr = np.zeros((Q,) * D, dtype=np.uint8)
    for p in pts:
        arr[tuple(int(x) for x in p)] = 1
    neigh = r2lib.build_neigh(pts)
    mult = r2lib.coverage(neigh)

    # discover fibers sorted by pool size
    fibers = []
    for j in range(D):
        for a in range(Q):
            sel = np.flatnonzero(pts[:, j] == a)
            if len(sel) == 0:
                continue
            pool, coords = r2lib.pool_for_release(neigh, mult, sel)
            fibers.append({"coord": j, "value": a, "sel": sel, "n_removed": int(len(sel)),
                           "n_pool": int(len(pool))})
    fibers.sort(key=lambda r: -r["n_pool"])
    todo = fibers[:n_top]
    print(f"input {inp} M={M}; fibers total {len(fibers)}, testing top {len(todo)} with tlim={tlim}s", flush=True)

    results = []
    best = None
    out_path = HERE / "r2_fiber_solve_output.json"
    for fi, rec in enumerate(todo):
        j, a, sel = rec["coord"], rec["value"], rec["sel"]
        pool, coords = r2lib.pool_for_release(neigh, mult, sel)
        nR, nP = int(len(sel)), int(len(pool))
        t1 = time.time()
        if nP <= nR:
            r = {"coord": j, "value": a, "n_removed": nR, "n_pool": nP, "edges": 0,
                 "opt": nP, "status": "pruned_pool<=R", "time": 0.0, "delta": 0}
            results.append(r)
            print(f"[{fi+1}/{len(todo)}] fiber x{j}={a}: R={nR} pool={nP} -> pruned", flush=True)
        else:
            ii, jj = r2lib.conflict_edges(coords)
            tedge = time.time() - t1
            res = r2lib.solve_mis(nP, ii, jj, time_limit=tlim)
            r = {"coord": j, "value": a, "n_removed": nR, "n_pool": nP, "edges": int(len(ii)),
                 "opt": res["opt"], "status": res["status"], "time": res["time"],
                 "edge_time": round(tedge, 3),
                 "mip_gap": res.get("mip_gap"), "mip_dual_bound": res.get("mip_dual_bound"),
                 "internal_conflicts": res.get("selected_internal_conflicts"),
                 "delta": (res["opt"] - nR) if res["opt"] is not None else None}
            print(f"[{fi+1}/{len(todo)}] fiber x{j}={a}: R={nR} pool={nP} edges={len(ii)} "
                  f"opt={res['opt']} delta={r['delta']} status={res['status'][:60]} time={res['time']}s", flush=True)
            if res["opt"] is not None and res["opt"] > nR and res.get("selected_internal_conflicts", 0) == 0:
                delta = res["opt"] - nR
                if best is None or delta > best[0]:
                    best = (delta, rec, res, coords, r)
        results.append(r)
        now = {"input": str(inp), "M": M, "tlim": tlim, "attempted": results,
               "elapsed_s": round(time.time() - t0, 3)}
        out_path.write_text(json.dumps(now, indent=1) + "\n")

    out = {"input": str(inp), "M": M, "tlim": tlim, "attempted": results,
           "improved": best is not None, "elapsed_s": round(time.time() - t0, 3)}
    if best is not None:
        delta, rec, res, coords, r = best
        j, a, sel = rec["coord"], rec["value"], rec["sel"]
        keep_mask = np.ones(M, dtype=bool)
        keep_mask[sel] = False
        newpts = np.vstack([pts[keep_mask], coords[np.asarray(res["selected"], dtype=int)].astype(np.int64)])
        Mnew = int(len(newpts))
        assert Mnew == M + delta
        v = verify_lib.verify_both([tuple(int(x) for x in p) for p in newpts], D)
        assert v["ok"], "improved set failed verification"
        src = {
            "pod": "pod1_d6_push", "agent": "lq-p1-w10",
            "method": "full allowed-pool single 5D-layer/fiber release + exact HiGHS MILP MIS (Round 2)",
            "previous_M": int(M),
            "released_fiber": {"coord": j, "value": a, "n_removed": int(rec["n_removed"])},
            "pool": {"n_pool": int(r["n_pool"]), "edges": int(r["edges"])},
            "milp": {"opt": r["opt"], "status": r["status"], "time": r["time"]},
            "two_method_verification": v,
        }
        notes = f"Intermediate d=6 integer record M={Mnew} from M={M} (+{delta}); NOT beating certified baseline (needs M>=1198)."
        sv = verify_lib.save_witness(newpts, HERE / f"witness_d6_M{Mnew}.json",
                                     witness_id=f"lq-p1-w10-d6-M{Mnew}-fiber-milp-v1",
                                     d=D, source=src, notes=notes)
        out["best"] = {"delta": int(delta), "new_M": Mnew, "witness": sv,
                       "released_fiber": [j, a]}
        np.savetxt(HERE / f"r2_fiber_best_M{Mnew}.txt", newpts, fmt="%d")
        print(f"*** IMPROVEMENT +{delta}: M {M} -> {Mnew}; witness {sv['path']} sha256 {sv['sha256']}", flush=True)
    else:
        print("no improving fiber release found in attempted set; elapsed", out["elapsed_s"], flush=True)
    out_path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
