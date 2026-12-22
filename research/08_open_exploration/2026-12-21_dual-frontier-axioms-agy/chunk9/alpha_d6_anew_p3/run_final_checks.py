#!/opt/homebrew/opt/python@3.15/bin/python3
"""1. Complete P_3 + 3pt + slab_p2 on k in {13, 14} (pure & w3w5).
2. Test Z_2 x D_4 coupled to P_3 + 3pt + slab_p2 on the 5 lowest TRULY OPEN
   k = 31 profiles (of 173) + k=31 witness profile (3,7,3,5,5,3,5) +
   proved benchmark profile (1,1,9,1,9,1,9) (to measure exact tightening!).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(C8))

import p3_solver as ps
import exp_k14 as ek
import exp_p3_plus_slabp2 as ep2
import k31_profile_p3 as k31p
import k31_profiles as kp


def main():
    t0 = time.perf_counter()
    res7 = json.loads((ps.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    V_by_sz = [V7[V7_sz == m] for m in range(11)]
    fams_use = ["s_ge_0", "s_le_p", "k8_u_C", "slab_u_10", "k8_1m_u_C", "rlt_11x", "rlt_111", "slab_10", "cond_1d_A1"]

    sp_path = HERE / "slab_p2_sweep.json"
    out_all = json.loads(sp_path.read_text()) if sp_path.exists() else []
    done = {(r["k"], r["mode"]) for r in out_all}

    # 1. k=13, 14 (pure, w3w5) with slab_p2!
    for k in (13, 14):
        ctx = None
        for lbl, av in (("pure", a_p), ("w3w5", a_w)):
            if (k, lbl) in done:
                continue
            if ctx is None:
                ctx = ek.build_ctx_fast(k, V7)
            print(f"\n=== P_3 + 3pt + slab_p2: k={k} [{lbl}] ===", flush=True)
            rec, _, _ = ep2.solve_with_slab_p2(ctx, lbl, av, V7, fams_use, max_rounds=7, eps_add=1e-4, tol=1e-7)
            out_all.append(rec)
            sp_path.write_text(json.dumps(out_all, indent=2, allow_nan=False))

    # 2. k=31 truly OPEN profile pruning check!
    print(f"\n=== Z_2 x D_4 + P_3 + 3pt + slab_p2 on k=31 Profiles (tau={tau:+.6f}) ===", flush=True)
    ctx31 = ek.build_ctx_fast(31, V7)
    _, exA31, exB31 = ep2.solve_with_slab_p2(ctx31, "pure", a_p, V7, fams_use, max_rounds=5, eps_add=1e-4, tol=1e-7)
    base31 = kp.build_axis0_lp_base(a_p, a_w, V7, k=31)
    P_b3 = k31p.build_p_b3_matrix(base31)

    targets = [
        ((1, 1, 9, 1, 9, 1, 9), "c8_proved_bench", 0.318757),
        ((3, 7, 3, 5, 5, 3, 5), "witness_k31", -0.022205),
        ((1, 4, 6, 1, 9, 1, 9), "open_rank1", 2.712219),
        ((1, 5, 5, 1, 9, 1, 9), "open_rank2", 2.814337),
        ((1, 4, 6, 3, 7, 1, 9), "open_rank3", 3.026122),
        ((1, 4, 6, 2, 8, 1, 9), "open_rank4", 3.077664),
        ((1, 7, 3, 2, 8, 1, 9), "open_rank5", 3.082231),
    ]
    prof_rows = []
    newly_pruned = 0
    for p, tag, lp_ub in targets:
        res_p = k31p.solve_profile_p3(
            ctx31, base31, P_b3, V7, V_by_sz, p, a_p,
            global_3pt_A=exA31, global_3pt_b=exB31,
            max_rounds=5, tol=1e-7,
        )
        fin = res_p["final"]
        res_p["tag"] = tag
        res_p["c8_lp_ub_pure"] = float(lp_ub)
        pruned = False
        if tag.startswith("open_") and fin["minZ"] > 0 and fin["miny"] > 0 and fin["RIG_UB"] < tau:
            res_w = k31p.solve_profile_p3(
                ctx31, base31, P_b3, V7, V_by_sz, p, a_w,
                global_3pt_A=exA31, global_3pt_b=exB31,
                max_rounds=5, tol=1e-7,
            )
            res_p["w3w5"] = res_w
            if res_w["final"]["minZ"] > 0 and res_w["final"]["miny"] > 0 and res_w["final"]["RIG_UB"] < tau:
                pruned = True
                newly_pruned += 1
        res_p["newly_pruned"] = pruned
        prof_rows.append(res_p)
        print(f"  prof {list(p)} [{tag:15s}] LP={lp_ub:+.4f} -> P3+3pt+slp2: dv={fin['dv']:+.6f} "
              f"RIG={fin['RIG_UB']:+.6f} cuts={res_p['n_p2_cuts']} pruned={pruned} "
              f"({sum(h['s'] for h in res_p['history']):.1f}s)", flush=True)
        (HERE / "k31_profile_p3_results.json").write_text(json.dumps({
            "newly_pruned_open_count": newly_pruned,
            "tested_open_count": 5,
            "results": prof_rows,
        }, indent=2, allow_nan=False))

    print(f"\nALL DONE in {time.perf_counter()-t0:.1f}s! Newly pruned OPEN k=31 profiles: {newly_pruned}/5", flush=True)


if __name__ == "__main__":
    main()
