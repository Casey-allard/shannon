#!/opt/homebrew/opt/python@3.15/bin/python3
"""Full active-set 3-point physical-space P_3 SDP sweep across
k in {13, 14, 15, 16, 17, 18, 20, 26, 31, 32, 33} (pure + w3w5 on k=13,14,15)
with incremental JSON receipt saving and k=13/14 `Solved` status test.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p3_solver as ps
import exp_k14 as ek


def main():
    t_all = time.perf_counter()
    res7 = json.loads((ps.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    fams_use = ["s_ge_0", "s_le_p", "k8_u_C", "slab_u_10", "k8_1m_u_C", "rlt_11x", "rlt_111", "slab_10", "cond_1d_A1"]
    out_path = HERE / "sweep_results.json"
    results = {"tau": tau, "solved_test_k13": [], "sweep": []}

    # 1. Try clean `Solved` Clarabel settings on k = 13 (pure, w3w5) with tol=1e-7!
    print(f"=== PART 1: Clean Solved Test on k=13 (tau={tau:+.9f}) ===", flush=True)
    ctx13 = ek.build_ctx_fast(13, V7)
    for lbl, av in (("pure", a_p), ("w3w5", a_w)):
        for tol, r_it, eq_en, cs in (
            (1e-7, 10, False, True),
            (1e-7, 0, True, False),
        ):
            rec, _ = ps.solve_once(ctx13, av, ruiz_iters=r_it, cost_scale=cs, eq_enable=eq_en, tol=tol, max_iter=300)
            rec["mode"] = lbl
            rec["cfg"] = f"tol={tol:.0e},ruiz={r_it},eq={eq_en},cs={cs}"
            results["solved_test_k13"].append(rec)
            print(f"  k=13 [{lbl:4s}] {rec['cfg']:36s}: st={rec['status']:14s} it={rec['iters']:2d} "
                  f"pv={rec['primal_val']:+.6f} dv={rec['dual_UB_proj']:+.6f} err={rec['err_bnd']:.2e} "
                  f"RIG={rec['RIG_UB']:+.6f} minZ={rec['min_eig_raw']:+.2e} miny={rec['min_y_raw']:+.2e} ({rec['solve_s']:.1f}s)", flush=True)
            if rec["status"] == "Solved" and rec["RIG_UB"] < tau and rec["min_eig_raw"] > 0 and rec["min_y_raw"] > 0:
                break
    out_path.write_text(json.dumps(results, indent=2, allow_nan=False))

    # 2. Active-set 3-pt cutting-plane sweep across k = 13, 14, 15, 16, 17, 18, 20, 26, 31, 32, 33!
    print(f"\n=== PART 2: Active-Set 3pt Physical-Space SDP Sweep ===", flush=True)
    # Use eps_add=1e-4, max_rounds=6, tol=1e-7 for crisp Solved / fast convergence (and 1e-8 on k=14 w3w5 if tight!)
    jobs = [
        (13, [("pure", a_p), ("w3w5", a_w)]),
        (14, [("pure", a_p), ("w3w5", a_w)]),
        (15, [("pure", a_p), ("w3w5", a_w)]),
        (16, [("pure", a_p)]),
        (17, [("pure", a_p)]),
        (18, [("pure", a_p)]),
        (20, [("pure", a_p)]),
        (26, [("pure", a_p)]),
        (31, [("pure", a_p)]),
        (32, [("pure", a_p)]),
        (33, [("pure", a_p)]),
    ]
    for k, modes in jobs:
        ctx = ctx13 if k == 13 else ek.build_ctx_fast(k, V7)
        for lbl, av in modes:
            # Skip w3w5 on k>=15 only if pure >> tau (e.g. > tau + 0.1)
            if lbl == "w3w5" and k >= 15:
                prev_pure = [r for r in results["sweep"] if r["k"] == k and r["mode"] == "pure"]
                if prev_pure and prev_pure[0]["final"]["RIG_UB"] > tau + 0.10:
                    print(f"  (skipping k={k} w3w5 since pure UB={prev_pure[0]['final']['RIG_UB']:+.4f} >> tau)", flush=True)
                    continue
            out = ps.solve_active_set(
                ctx, lbl, av, fams_use,
                max_rounds=6, eps_add=1e-4, max_add_per_round=400,
                ruiz_iters=10, cost_scale=True, eq_enable=False, tol=1e-7, max_iter=300,
            )
            results["sweep"].append(out)
            out_path.write_text(json.dumps(results, indent=2, allow_nan=False))
            rig = out["best_strict_rig"]["RIG_UB"] if out["best_strict_rig"] else float("nan")
            verdict = "PROVED<tau!" if (out["best_strict_rig"] and rig < tau) else "OPEN"
            print(f"  => k={k:2d} [{lbl:4s}] DONE: base_dv={out['history'][0]['dual_UB_proj']:+.6f} "
                  f"final_dv={out['final']['dual_UB_proj']:+.6f} best_RIG={rig:+.6f} "
                  f"drop={out['final']['dual_UB_proj'] - out['history'][0]['dual_UB_proj']:+.6f} {verdict} "
                  f"fams={out['added_by_family']}", flush=True)

    print(f"\nALL SWEEP DONE in {time.perf_counter()-t_all:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
