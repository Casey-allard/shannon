#!/opt/homebrew/opt/python@3.15/bin/python3
"""1. Finish P_3 + 3pt + conditioned slab_p2_cuts on k in {16, 17, 18, 32, 33}.
2. Check Chunk 8's lowest-UB OPEN k = 31 profiles with Z_2 x D_4 profile LP
   coupled directly to B_3 P_3 + 3pt + slab_p2 SDP!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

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
    res8 = json.loads((C8 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    V_by_sz = [V7[V7_sz == m] for m in range(11)]
    fams_use = ["s_ge_0", "s_le_p", "k8_u_C", "slab_u_10", "k8_1m_u_C", "rlt_11x", "rlt_111", "slab_10", "cond_1d_A1"]

    # 1. Load existing slab_p2_sweep.json and add k in {16, 17, 18, 32, 33}
    sp_path = HERE / "slab_p2_sweep.json"
    out_all = json.loads(sp_path.read_text()) if sp_path.exists() else []
    done_k = {(r["k"], r["mode"]) for r in out_all}
    for k in (16, 17, 18, 32, 33):
        if (k, "pure") in done_k:
            continue
        print(f"\n=== P_3 + 3pt + slab_p2: k={k} [pure] ===", flush=True)
        ctx = ek.build_ctx_fast(k, V7)
        rec, _, _ = ep2.solve_with_slab_p2(ctx, "pure", a_p, V7, fams_use, max_rounds=7, eps_add=1e-4, tol=1e-7)
        print(f"  => k={k:2d} DONE: final_dv={rec['final']['dual_UB_proj']:+.6f} "
              f"RIG={rec['best_strict_rig']['RIG_UB']:+.6f} p2_cuts={rec['p2_counts']}", flush=True)
        out_all.append(rec)
        sp_path.write_text(json.dumps(out_all, indent=2, allow_nan=False))

    # 2. k = 31 profile pruning with P_3 + 3pt + slab_p2 cuts coupled to Z_2 x D_4!
    print(f"\n=== PART 2: k=31 OPEN Profile Pruning (Z_2xD_4 coupled to P_3+3pt+slab_p2) ===", flush=True)
    ctx31 = ek.build_ctx_fast(31, V7)
    _, exA31, exB31 = ep2.solve_with_slab_p2(ctx31, "pure", a_p, V7, fams_use, max_rounds=5, eps_add=1e-4, tol=1e-7)
    base31 = kp.build_axis0_lp_base(a_p, a_w, V7, k=31)
    P_b3 = k31p.build_p_b3_matrix(base31)

    proved_set = {tuple(p["q"]) for p in res8["k31_partial_exact_enumeration"]["proved_profiles"]}
    profs31 = kp.get_d7_profiles(31)
    open_profs = [p for p in profs31 if p not in proved_set]
    K = len(V7)
    S_sz = np.zeros((11, K))
    for j, sz in enumerate(V7_sz):
        S_sz[sz, j] = 1.0
    m_b = len(base31["b_eq_base"])
    A_eq_c = np.vstack([
        np.hstack([base31["A_eq_base"], np.zeros((m_b, 3 * K))]),
        np.hstack([base31["E2_12"], -V7.T, np.zeros((8, 2 * K))]),
        np.hstack([base31["E2_01"], np.zeros((8, K)), -V7.T, np.zeros((8, K))]),
        np.hstack([np.zeros((1, 40 + K)), np.ones((1, K)), np.zeros((1, K))]),
        np.hstack([base31["E_dx0"], np.zeros((8, 2 * K)), -V7.T]),
        np.hstack([base31["L0"], np.zeros((4, 3 * K))]),
        np.hstack([np.zeros((11, 40)), S_sz, np.zeros((11, 2 * K))]),
        np.hstack([np.zeros((11, 40 + 2 * K)), S_sz]),
    ])
    A_ub_c = np.vstack([
        np.hstack([-base31["F"], np.zeros((40, 3 * K))]),
        np.hstack([base31["R_rlt"], np.zeros((len(base31["R_rlt"]), 3 * K))]),
        np.hstack([-base31["R_rlt"], np.zeros((len(base31["R_rlt"]), 3 * K))]),
        np.hstack([base31["A1_40"], np.zeros((len(base31["A1_40"]), 3 * K))]),
    ])
    b_ub_c = np.concatenate([np.zeros(40), base31["b_rlt_hi"], -base31["b_rlt_lo"], base31["b1_40"]])
    cp_obj = np.zeros(40 + 3 * K); cp_obj[:40] = -base31["ap40"]

    ranked = []
    for p in open_profs:
        Lp, dp, ds = k31p.profile_rhs_and_dists(p)
        b_eq_p = np.concatenate([base31["b_eq_base"], np.zeros(8), np.zeros(8), [1.0], np.zeros(8), Lp, dp, ds])
        r = linprog(cp_obj, A_ub=A_ub_c, b_ub=b_ub_c, A_eq=A_eq_c, b_eq=b_eq_p, bounds=(0, None), method="highs")
        ranked.append((float(-r.fun) if r.success else -1e9, p))
    ranked.sort()
    print(f"Ranked {len(ranked)} OPEN k=31 profiles. Lowest 10 by Chunk 8 d=3 LP:", flush=True)
    for lp_ub, p in ranked[:10]:
        print(f"  {list(p)}: LP_ub = {lp_ub:+.6f}", flush=True)

    # Test witness profile (3,7,3,5,5,3,5) FIRST + lowest 12 OPEN profiles!
    test_profs = [((3, 7, 3, 5, 5, 3, 5), "witness_k31", -0.022205)] + [(p, "open", u) for u, p in ranked[:12]]
    prof_rows = []
    n_newly_pruned = 0
    for p, kind, lp_ub in test_profs:
        res_p = k31p.solve_profile_p3(
            ctx31, base31, P_b3, V7, V_by_sz, p, a_p,
            global_3pt_A=exA31, global_3pt_b=exB31,
            max_rounds=5, tol=1e-7,
        )
        fin = res_p["final"]
        res_p["kind"] = kind
        res_p["c8_lp_ub_pure"] = float(lp_ub)
        # If pure RIG_UB < tau, check w3w5 too!
        pruned = False
        if kind == "open" and fin["minZ"] > 0 and fin["miny"] > 0 and fin["RIG_UB"] < tau:
            res_w = k31p.solve_profile_p3(
                ctx31, base31, P_b3, V7, V_by_sz, p, a_w,
                global_3pt_A=exA31, global_3pt_b=exB31,
                max_rounds=5, tol=1e-7,
            )
            res_p["w3w5"] = res_w
            if res_w["final"]["minZ"] > 0 and res_w["final"]["miny"] > 0 and res_w["final"]["RIG_UB"] < tau:
                pruned = True
                n_newly_pruned += 1
        res_p["newly_pruned"] = pruned
        prof_rows.append(res_p)
        print(f"  prof {list(p)} [{kind:11s}] LP={lp_ub:+.4f} -> P3+3pt+slp2: dv={fin['dv']:+.6f} "
              f"RIG={fin['RIG_UB']:+.6f} cuts={res_p['n_p2_cuts']} pruned={pruned} "
              f"({sum(h['s'] for h in res_p['history']):.1f}s)", flush=True)
        (HERE / "k31_profile_p3_results.json").write_text(json.dumps({
            "newly_pruned_count": n_newly_pruned,
            "tested": prof_rows,
        }, indent=2, allow_nan=False))

    print(f"\nDONE in {time.perf_counter()-t0:.1f}s! Newly pruned k=31 profiles: {n_newly_pruned}/{len(test_profs)-1}", flush=True)


if __name__ == "__main__":
    main()
