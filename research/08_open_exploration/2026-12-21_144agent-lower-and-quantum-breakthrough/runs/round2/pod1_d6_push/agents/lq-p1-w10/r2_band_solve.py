"""Round-2 exact full allowed-pool MIS for 2-layer (adjacent-fiber band) releases.

Release R = {p in I: p_j in {a,a+1 mod 7}} for coordinate j, 42 bands.
Pool = all cells compatible with K=I\\R.  Sorted ascending by pool size so the
fastest exact subproblems are solved first.  Saves results incrementally.

Usage: ... r2_band_solve.py [n_top] [time_limit_s] [order=asc|desc] [input]
Writes r2_band_solve_output.json (+ witness_d6_M*.json on improvement).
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
    tlim = float(args[1]) if len(args) > 1 else 180.0
    order = args[2] if len(args) > 2 else "asc"
    inp = Path(args[3]) if len(args) > 3 else r2lib.START
    if inp.suffix == ".json":
        pts = np.array(verify_lib.load_points_json(inp, D), dtype=np.int64)
    else:
        pts = np.array(verify_lib.load_points_text(inp, D), dtype=np.int64)
    M = len(pts)
    t0 = time.time()
    neigh = r2lib.build_neigh(pts)
    mult = r2lib.coverage(neigh)

    jobs = []
    for j in range(D):
        for a in range(Q):
            vals = [a, (a + 1) % Q]
            sel = np.flatnonzero(np.isin(pts[:, j], vals))
            if len(sel) == 0:
                continue
            pool, coords = r2lib.pool_for_release(neigh, mult, sel)
            jobs.append({"coord": j, "values": vals, "sel": sel, "n_removed": int(len(sel)),
                         "n_pool": int(len(pool))})
    jobs.sort(key=lambda r: r["n_pool"], reverse=(order == "desc"))
    todo = jobs[:n_top]
    print(f"input {inp} M={M}; bands total {len(jobs)}, order={order}, testing {len(todo)}, tlim={tlim}s", flush=True)

    results = []
    best = None
    out_path = HERE / "r2_band_solve_output.json"
    for fi, rec in enumerate(todo):
        j, vals, sel = rec["coord"], rec["values"], rec["sel"]
        pool, coords = r2lib.pool_for_release(neigh, mult, sel)
        nR, nP = int(len(sel)), int(len(pool))
        if nP <= nR:
            r = {"coord": j, "values": vals, "n_removed": nR, "n_pool": nP, "edges": 0,
                 "opt": nP, "status": "pruned_pool<=R", "time": 0.0, "delta": 0}
            results.append(r)
            continue
        t1 = time.time()
        ii, jj = r2lib.conflict_edges(coords)
        te = time.time() - t1
        res = r2lib.solve_mis(nP, ii, jj, time_limit=tlim)
        r = {"coord": j, "values": vals, "n_removed": nR, "n_pool": nP, "edges": int(len(ii)),
             "opt": res["opt"], "status": res["status"], "time": res["time"],
             "edge_time": round(te, 3), "mip_gap": res.get("mip_gap"),
             "mip_dual_bound": res.get("mip_dual_bound"),
             "internal_conflicts": res.get("selected_internal_conflicts"),
             "delta": (res["opt"] - nR) if res["opt"] is not None else None}
        print(f"[{fi+1}/{len(todo)}] band x{j} in {vals}: R={nR} pool={nP} edges={len(ii)} "
              f"opt={res['opt']} delta={r['delta']} status={res['status'][:55]} time={res['time']}s", flush=True)
        results.append(r)
        if res["opt"] is not None and res["opt"] > nR and res.get("selected_internal_conflicts", 0) == 0:
            delta = res["opt"] - nR
            if best is None or delta > best[0]:
                best = (delta, rec, res, coords, r)
        out_path.write_text(json.dumps({"input": str(inp), "M": M, "tlim": tlim, "order": order,
                                        "attempted": results, "elapsed_s": round(time.time() - t0, 3)}, indent=1) + "\n")

    out = {"input": str(inp), "M": M, "tlim": tlim, "order": order, "improved": best is not None,
           "attempted": results, "elapsed_s": round(time.time() - t0, 3)}
    if best is not None:
        delta, rec, res, coords, r = best
        j, vals, sel = rec["coord"], rec["values"], rec["sel"]
        keep = np.ones(M, dtype=bool)
        keep[sel] = False
        newpts = np.vstack([pts[keep], coords[np.asarray(res["selected"], dtype=int)].astype(np.int64)])
        Mnew = int(len(newpts))
        assert Mnew == M + delta
        v = verify_lib.verify_both([tuple(int(x) for x in p) for p in newpts], D)
        assert v["ok"]
        src = {
            "pod": "pod1_d6_push", "agent": "lq-p1-w10",
            "method": "full allowed-pool 2-layer band release + exact HiGHS MILP MIS (Round 2)",
            "previous_M": int(M), "released_band": {"coord": j, "values": vals, "n_removed": int(rec["n_removed"])},
            "pool": {"n_pool": r["n_pool"], "edges": r["edges"]},
            "milp": {"opt": r["opt"], "status": r["status"], "time": r["time"]},
            "two_method_verification": v,
        }
        notes = f"Intermediate d=6 integer record M={Mnew} from M={M} (+{delta}); NOT beating certified baseline (needs M>=1198)."
        sv = verify_lib.save_witness(newpts, HERE / f"witness_d6_M{Mnew}.json",
                                     witness_id=f"lq-p1-w10-d6-M{Mnew}-band-milp-v1", d=D, source=src, notes=notes)
        out["best"] = {"delta": int(delta), "new_M": Mnew, "witness": sv}
        np.savetxt(HERE / f"r2_band_best_M{Mnew}.txt", newpts, fmt="%d")
        print(f"*** IMPROVEMENT +{delta}: M {M} -> {Mnew}; witness {sv['path']} sha256 {sv['sha256']}", flush=True)
    else:
        print("no improving band release found in attempted set; elapsed", out["elapsed_s"], flush=True)
    out_path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
