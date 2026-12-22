#!/opt/homebrew/opt/python@3.15/bin/python3
"""Full Chunk 11 sweep:
  Ruiz-10 B_3-symmetric P_3(C_7^3) + 3pt + Exact 2-Color 2-Layer Slab (tc_a0..a3)
  across k in {15, 16, 17, 18, 20, 26, 31, 32, 33}
  (pure + w3w5 on k=15, 16, and any newly proved k < tau).

Note: tc_a0..a3 strictly dominate all 8 single-layer/uncolored-slab polytopes
(lay_a0..a3, slab_a0..a3) while separating ~40x faster via our 8-thread C99 BnB
exact column-generation oracle! We still double-check against joint-16D/17D on k=15
in probe_k15_2c.json to verify zero gap.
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


def main():
    t0 = time.perf_counter()
    res7 = json.loads((ps.C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    tc.compile_pricing_lib(force=False)
    meta = tc.build_c7sq_meta()
    tcnames = ["tc_a0", "tc_a1", "tc_a2", "tc_a3"]
    tcseps = {}
    for nm in tcnames:
        cov = tc.build_packed_cover(meta, nm, use_z2_sym=True)
        tcseps[nm] = tc.TwoColorSeparator(cov, meta, n_seed=60, n_threads=8)

    ks = [15, 16, 17, 18, 20, 26, 31, 32, 33]
    out_path = HERE / "sweep_2color.json"
    recs = json.loads(out_path.read_text()) if out_path.exists() else []
    done = {(r["k"], r["mode"]) for r in recs}

    # Import probe_k15_2c.json if already finished so we don't duplicate k=15!
    p15_path = HERE / "probe_k15_2c.json"
    if p15_path.exists() and (15, "pure") not in done:
        p15 = json.loads(p15_path.read_text())
        if "k15_pure" in p15:
            recs.append(p15["k15_pure"]); done.add((15, "pure"))
        if "k15_w3w5" in p15:
            recs.append(p15["k15_w3w5"]); done.add((15, "w3w5"))
        out_path.write_text(json.dumps(recs, indent=2, allow_nan=False))

    for k in ks:
        modes = [("pure", a_p)]
        if k in (15, 16):
            modes.append(("w3w5", a_w))
        need = [(m, av) for m, av in modes if (k, m) not in done]
        if not need:
            continue
        ctx = ek.build_ctx_fast(k, V7)
        tcmaps = tc.build_2color_maps(ctx["data"], ctx["lin"], ctx["phys"])
        for mode, av in need:
            print(f"\n=== SWEEP 2-COLOR SLAB (tc_a0..a3): k={k} [{mode}] (tau={tau:+.9f}) ===", flush=True)
            rec, _, _ = e2c.solve_with_2color(
                ctx, mode, av, None, None, tcmaps, tcseps,
                joint_names=[], tc_names=tcnames,
                max_rounds=16, eps_add=1e-4, max_cg_iters=80, tol=1e-7,
            )
            br = rec["best_strict_rig"]
            print(f"  => k={k:2d} [{mode:4s}] DONE: final_dv={rec['final']['dual_UB_proj']:+.6f} "
                  f"RIG={br['RIG_UB']:+.6f} err_bnd={br['err_bnd']:.2e} "
                  f"minZ={br['minZ_raw']:+.1e} miny={br['miny_raw']:+.1e} "
                  f"cuts={rec['poly_cut_counts']}", flush=True)
            recs.append(rec)
            out_path.write_text(json.dumps(recs, indent=2, allow_nan=False))
            done.add((k, mode))

            if mode == "pure" and br["RIG_UB"] < tau and (k, "w3w5") not in done:
                rec_w, _, _ = e2c.solve_with_2color(
                    ctx, "w3w5", a_w, None, None, tcmaps, tcseps,
                    joint_names=[], tc_names=tcnames,
                    max_rounds=16, eps_add=1e-4, max_cg_iters=80, tol=1e-7,
                )
                recs.append(rec_w)
                out_path.write_text(json.dumps(recs, indent=2, allow_nan=False))
                done.add((k, "w3w5"))

    print(f"\nFULL 2-COLOR SWEEP DONE in {time.perf_counter()-t0:.1f}s ({len(recs)} runs)", flush=True)


if __name__ == "__main__":
    main()
