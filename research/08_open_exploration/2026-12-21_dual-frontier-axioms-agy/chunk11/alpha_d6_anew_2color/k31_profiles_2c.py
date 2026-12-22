#!/opt/homebrew/opt/python@3.15/bin/python3
"""Test the 5 lowest truly OPEN k = 31 D_7 profiles (+ witness_k31 soundness check)
using B_3 P_3 + 3pt + Exact 2-Color 2-Layer Slab (tc_a0..a3) coupled to the
Z_2 x D_4 40-orbit profile polytope (M_n @ z_B3 + c_n == P_b3 @ n_40).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
for _p in (str(HERE), str(C8), str(C9), str(C10)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import twocolor_slab as tc  # noqa: E402
import exp_2color as e2c  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_solver as ps  # noqa: E402
import k31_profiles as kp  # noqa: E402
import k31_profile_p3 as kp3  # noqa: E402


def main():
    t0 = time.perf_counter()
    res7 = json.loads((ps.C7 / "results.json").read_text())
    res9 = json.loads((C9 / "results.json").read_text())
    res10_k31 = json.loads((C10 / "k31_profiles_joint.json").read_text())
    c10_map = {r["tag"]: r["best_strict_rig"]["RIG_UB"] for r in res10_k31}

    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    V7_sz = np.rint(V7[:, 0] * 49.0).astype(int)
    V_by_sz = [V7[V7_sz == m] for m in range(11)]

    tc.compile_pricing_lib(force=False)
    meta = tc.build_c7sq_meta()
    tcnames = ["tc_a0", "tc_a1", "tc_a2", "tc_a3"]
    tcseps = {}
    for nm in tcnames:
        cov = tc.build_packed_cover(meta, nm, use_z2_sym=True)
        tcseps[nm] = tc.TwoColorSeparator(cov, meta, n_seed=60, n_threads=8)

    base31 = kp.build_axis0_lp_base(a_p, a_w, V7, k=31)
    P_b3 = kp3.build_p_b3_matrix(base31)
    ctx31 = ek.build_ctx_fast(31, V7)
    tcmaps31 = tc.build_2color_maps(ctx31["data"], ctx31["lin"], ctx31["phys"])

    c9_profs = [r for r in res9["k31_profile_pruning"]["summary"] if r["tag"] in (
        "witness_k31", "open_rank1", "open_rank2", "open_rank3", "open_rank4", "open_rank5"
    )]
    out_rows = []
    for row in c9_profs:
        prof = tuple(row["prof"])
        tag = row["tag"]
        c10_rig = c10_map.get(tag, float("nan"))
        print(f"\n=== k=31 profile {list(prof)} [{tag}] (C9 RIG={row['P3_3pt_slabP2_RIG_UB']:+.4f}, C10 RIG={c10_rig:+.4f}) ===", flush=True)
        res_p = e2c.solve_profile_2color(
            ctx31, base31, P_b3, V7, V_by_sz, {}, {}, tcmaps31, tcseps,
            prof, a_p, joint_names=[], tc_names=tcnames, max_rounds=10, tol=1e-7, verbose=True,
        )
        br = res_p["best_strict_rig"]
        print(f"  => [{tag:12s}] C10_RIG={c10_rig:+.4f} -> C11_RIG={br['RIG_UB']:+.4f} "
              f"(dv={res_p['final']['dual_UB_proj']:+.4f}, delta_vs_C10={br['RIG_UB']-c10_rig:+.4f}, "
              f"pruned={br['RIG_UB']<tau}) cuts={res_p['cut_counts']}", flush=True)
        res_p["tag"] = tag
        res_p["c8_lp_ub_pure"] = row["c8_lp_ub_pure"]
        res_p["c9_rig_ub"] = row["P3_3pt_slabP2_RIG_UB"]
        res_p["c10_rig_ub"] = c10_rig
        res_p["newly_pruned"] = bool(br["RIG_UB"] < tau)
        out_rows.append(res_p)
        (HERE / "k31_profiles_2c.json").write_text(json.dumps(out_rows, indent=2, allow_nan=False))

    print(f"\nALL k=31 2-COLOR PROFILES DONE in {time.perf_counter()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
