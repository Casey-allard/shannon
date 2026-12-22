#!/opt/homebrew/opt/python@3.15/bin/python3
"""Fast high-signal k=15 probe with Exact 2-Color 2-Layer Slab polytope (tc_a0..a3)
on Ruiz-10 B_3-symmetric P_3(C_7^3) + 3pt + Joint-16D/17D.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
for _p in (str(HERE), str(C9), str(C10)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import twocolor_slab as tc  # noqa: E402
import exp_2color as e2c  # noqa: E402
import joint_p2 as jp  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_solver as ps  # noqa: E402


def main():
    t0 = time.perf_counter()
    res7 = json.loads((ps.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    tc.compile_pricing_lib(force=False)
    meta = tc.build_c7sq_meta()
    tcseps = {}
    for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3"):
        cov = tc.build_packed_cover(meta, nm, use_z2_sym=True)
        tcseps[nm] = tc.TwoColorSeparator(cov, meta, n_seed=60, n_threads=8)

    poly = jp.enumerate_joint_has0_and_non0(verify_no_sym=False)
    gen17 = jp.enumerate_general_joint17()
    jseps = {
        "has0": jp.PolytopeSeparator(poly["V14_has0"]),
        "non0": jp.PolytopeSeparator(poly["V14_non0"]),
        "gen17": jp.PolytopeSeparator(gen17["V17"]),
    }

    jnames_all = ["lay_a0", "slab_a0", "lay_a1", "lay_a2", "lay_a3", "slab_a1", "slab_a2", "slab_a3"]
    tcnames_all = ["tc_a0", "tc_a1", "tc_a2", "tc_a3"]

    print(f"=== k=15 PROBE: P_3 + 3pt + Joint-16D/17D + 2-Color Slab (tau={tau:+.9f}, C10 RIG=+0.103783) ===", flush=True)
    ctx15 = ek.build_ctx_fast(15, V7)
    jmaps15 = jp.build_joint_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])
    tcmaps15 = tc.build_2color_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])

    rec_p, _, _ = e2c.solve_with_2color(
        ctx15, "pure", a_p, jmaps15, jseps, tcmaps15, tcseps,
        joint_names=jnames_all, tc_names=tcnames_all,
        max_rounds=16, eps_add=1e-4, max_cg_iters=80, tol=1e-7,
    )
    br = rec_p["best_strict_rig"]
    print(f"\n  => k=15 [pure] final_dv={rec_p['final']['dual_UB_proj']:+.6f} "
          f"RIG={br['RIG_UB']:+.6f} (vs C10 +0.103783, vs tau {tau:+.6f}) "
          f"PROVED={br['RIG_UB'] < tau} cuts={rec_p['poly_cut_counts']}", flush=True)
    out = {"k15_pure": rec_p, "tau": tau, "elapsed_s": time.perf_counter() - t0}
    (HERE / "probe_k15_2c.json").write_text(json.dumps(out, indent=2, allow_nan=False))

    # Also test w3w5 on k=15!
    rec_w, _, _ = e2c.solve_with_2color(
        ctx15, "w3w5", a_w, jmaps15, jseps, tcmaps15, tcseps,
        joint_names=jnames_all, tc_names=tcnames_all,
        max_rounds=16, eps_add=1e-4, max_cg_iters=80, tol=1e-7,
    )
    brw = rec_w["best_strict_rig"]
    print(f"  => k=15 [w3w5] final_dv={rec_w['final']['dual_UB_proj']:+.6f} "
          f"RIG={brw['RIG_UB']:+.6f} PROVED_lt0={brw['RIG_UB'] < 0.0} cuts={rec_w['poly_cut_counts']}", flush=True)
    out["k15_w3w5"] = rec_w
    out["elapsed_s"] = time.perf_counter() - t0
    (HERE / "probe_k15_2c.json").write_text(json.dumps(out, indent=2, allow_nan=False))

    for nm in tcnames_all:
        s = tcseps[nm]
        print(f"  seps {nm}: pool={len(s.pool)}, calls={s.total_price_calls}, avg={1000*s.total_price_s/max(1,s.total_price_calls):.1f} ms/call", flush=True)


if __name__ == "__main__":
    main()
