#!/usr/bin/env python3
"""Scan many global phases for the Toeplitz6 1296 crystal, small CP-SAT K=2 each."""
import json, time
from pathlib import Path
import numpy as np
import bragg6_search as bs

def main(nph=80, ntrial=30, tlim=45.0, workers=32):
    B = bs.toeplitz_b6()
    det, ptsi, pts = bs.enumerate_lattice_points(B)
    rng = np.random.default_rng(20261219)
    pool = []
    for _ in range(nph):
        phi = rng.random(6)
        e, _ = bs.edges_of_round(pts, phi)
        pool.append((e, phi))
    pool.sort(key=lambda t: t[0])
    cand = pool[:ntrial] + pool[ntrial//2:ntrial//2+8]
    best = (0, None, None)
    out = []
    for j, (e, phi) in enumerate(cand):
        sc, verts = bs.build_phason_candidates(pts, K=2, mode="closest_box", phi=phi)
        t0 = time.time()
        res = bs.solve_phason_cpsat(verts, sc, target=0, max_time_s=tlim, lin_level=0,
                                    workers=workers, enforce_site_amo=True)
        w = res.pop("witness", None)
        rec = {"j": j, "phase_edges": int(e), "phi": phi.tolist(),
               "best_obj": int(res["best_obj"]), "best_bound": float(res["best_bound"]),
               "status": res["status"], "elapsed_s": res["elapsed_s"],
               "num_verts": res["num_verts"], "num_edges": res["num_edges"]}
        out.append(rec)
        print("trial", j, rec, flush=True)
        if res["best_obj"] > best[0]:
            best = (int(res["best_obj"]), rec, w)
    if best[1] is not None:
        rec = dict(best[1]); rec["best_found"] = best[0]
        bs.save_result(rec, "toeplitz_K2_phase_multi", best[2])
    dom = Path(__file__).resolve().parent / "bragg6_phase_multi_results.json"
    dom.write_text(json.dumps({"trials": out, "best": best[0]}, indent=1) + "\n")
    print("BEST", best[0], "PHI", best[1]["phi"] if best[1] else None, flush=True)

if __name__ == "__main__":
    main()
