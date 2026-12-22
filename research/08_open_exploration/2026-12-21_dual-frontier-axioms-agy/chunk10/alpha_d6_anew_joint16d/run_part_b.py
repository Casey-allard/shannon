#!/opt/homebrew/opt/python@3.15/bin/python3
"""Part B: Complete Ruiz-10 P_3 + 3pt + Joint-16D (lay_a0, slab_a0, lay_a1) +
General Joint-17D (lay_a2, lay_a3, slab_a1, slab_a2, slab_a3) sweep across:
    k in {14, 15, 16, 17, 18, 20, 26, 31, 32, 33}
(pure on all, plus w3w5 on k=14 and any newly proved/borderline k).

Also performs the FULL mandatory audit of gen17 (Q10 on all 32,198 nonzero
pool_v5 vectors + V17 on ALL 6 real C_7^3 witnesses) and saves every full
dual-residual receipt JSON to disk after each solve.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
for _p in (str(HERE), str(C9)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import joint_p2 as jp  # noqa: E402
import exp_joint16d as ej  # noqa: E402
import p3_phys_tools as pt  # noqa: E402
import p3_solver as ps  # noqa: E402
import exp_k14 as ek  # noqa: E402


def run_gen17_full_audit(poly: dict, gen17: dict, seps: dict, res7: dict, res8: dict) -> dict:
    t0 = time.perf_counter()
    print("=== MANDATORY FULL AUDIT: gen17 (Q10 on pool_v5 + V17 on ALL 6 witnesses) ===", flush=True)
    p5 = np.load(ps.C7 / "c7_3_pool_v5.npz")["samp"].astype(np.float64)
    p5_res = jp.verify_pool_v5_q_projections(p5, poly["Q7"], gen17["Q10"])
    for nm, d in p5_res.items():
        if isinstance(d, dict):
            print(f"  pool_v5 {nm:12s}: max_support_viol={d['max_support_viol']:+.3e}  top10_lp={d['top10_exact_lp_viol']:+.3e}", flush=True)

    def l2v(lays):
        return sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)

    witnesses = [
        ("k32", l2v(res7["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k33", l2v(res7["exact_enumeration"]["k33"]["witness"]["layers_u64"])),
        ("k31", res8["verified_exact_witnesses"]["k31"]["verts"]),
        ("k28", res8["verified_exact_witnesses"]["k28"]["verts"]),
        ("k26", res8["verified_exact_witnesses"]["k26"]["verts"]),
        ("k13", res8["verified_exact_witnesses"]["k13"]["verts"]),
    ]
    wit_res = {}
    all_slices = ("lay_a0", "slab_a0", "lay_a1", "lay_a2", "lay_a3", "slab_a1", "slab_a2", "slab_a3")
    for wname, verts in witnesses:
        k = len(verts)
        d_ = ps.ts.build_terwilliger_sdp_data(7, 3, float(k) ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
        l_ = ps.ts._build_objectives_and_linear_constraints(d_)
        ph_ = pt.build_phys_3pt_info(d_)
        jm_ = jp.build_joint_maps(d_, l_, ph_)
        zt, _, _ = pt.witness_moments(verts, d_, ph_)
        sl_res = {}
        mx_all = -1e9
        for nm in all_slices:
            mp = jm_[nm]
            xv = mp["A"] @ zt + mp["c"]
            v, _, _ = seps[mp["poly"]].separate(xv, eps=1e-13)
            assert v <= 1e-12, f"FAIL {wname} {nm}: {v}"
            sl_res[nm] = float(v)
            if v > mx_all:
                mx_all = float(v)
        wit_res[wname] = {"k": k, "max_viol_all_8": mx_all, "slices": sl_res}
        print(f"  WITNESS {wname} (k={k:2d}): max_viol_all_8={mx_all:+.2e}", flush=True)
    return {
        "pool_v5_audit": p5_res,
        "witness_all_8_audit": wit_res,
        "audit_s": time.perf_counter() - t0,
    }


def main():
    t0 = time.perf_counter()
    res7 = json.loads((ps.C7 / "results.json").read_text())
    res8 = json.loads((ps.C8 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()

    poly = jp.enumerate_joint_has0_and_non0(verify_no_sym=True)
    gen17 = jp.enumerate_general_joint17()
    seps = {
        "has0": jp.PolytopeSeparator(poly["V14_has0"]),
        "non0": jp.PolytopeSeparator(poly["V14_non0"]),
        "gen17": jp.PolytopeSeparator(gen17["V17"]),
    }

    audit = run_gen17_full_audit(poly, gen17, seps, res7, res8)
    audit["has0_non0_meta"] = {
        k: poly[k] for k in ("n_nodes_sym", "n_uniq_14d", "n_uniq_q7", "enum_s", "sz_cnt_sym", "verify_no_sym_nodes", "verify_no_sym_exact_match")
    }
    audit["gen17_meta"] = {
        k: gen17[k] for k in ("n_uniq_17d", "n_uniq_q10", "enum_s")
    }
    (HERE / "full_audit.json").write_text(json.dumps(audit, indent=2, allow_nan=False))

    jnames_all = ["lay_a0", "slab_a0", "lay_a1", "lay_a2", "lay_a3", "slab_a1", "slab_a2", "slab_a3"]
    ks = [14, 15, 16, 17, 18, 20, 26, 31, 32, 33]

    # Also compare joint16D-only (has0+non0 + p2 on remaining 5) vs full (has0+non0+gen17)
    # on k=14,15 (we already have k=15 has0+non0 from probe_k15.json!).
    # Wait: run FULL (has0+non0+gen17) across ALL 10 k values + w3w5 on k=14!
    sweep_path = HERE / "part_b_sweep.json"
    out_recs = []
    if sweep_path.exists():
        out_recs = json.loads(sweep_path.read_text())
    done_keys = {(r["k"], r["mode"]) for r in out_recs}

    for k in ks:
        modes = [("pure", a_p)]
        if k == 14:
            modes.append(("w3w5", a_w))
        need = [(m, av) for m, av in modes if (k, m) not in done_keys]
        if not need:
            continue
        ctx = ek.build_ctx_fast(k, V7)
        jmaps = jp.build_joint_maps(ctx["data"], ctx["lin"], ctx["phys"])
        for mode, av in need:
            print(f"\n=== PART B FULL JOINT (16D+17D): k={k} [{mode}] (tau={tau:+.9f}) ===", flush=True)
            rec, _, _ = ej.solve_with_joint16d(
                ctx, mode, av, V7, jmaps, seps,
                joint_names=jnames_all,
                p2_only_names=[],
                max_rounds=10, eps_add=1e-4, tol=1e-7,
            )
            br = rec["best_strict_rig"]
            print(f"  => k={k:2d} [{mode:4s}] DONE: final_dv={rec['final']['dual_UB_proj']:+.6f} "
                  f"RIG={br['RIG_UB']:+.6f} minZ={br['min_eig_raw']:+.1e} miny={br['min_y_raw']:+.1e} "
                  f"cuts={rec['poly_cut_counts']}", flush=True)
            out_recs.append(rec)
            sweep_path.write_text(json.dumps(out_recs, indent=2, allow_nan=False))
            done_keys.add((k, mode))

            # If any new pure k >= 15 drops < tau, immediately certify w3w5!
            if mode == "pure" and k >= 15 and br["RIG_UB"] < tau and (k, "w3w5") not in done_keys:
                rec_w, _, _ = ej.solve_with_joint16d(
                    ctx, "w3w5", a_w, V7, jmaps, seps,
                    joint_names=jnames_all,
                    p2_only_names=[],
                    max_rounds=10, eps_add=1e-4, tol=1e-7,
                )
                out_recs.append(rec_w)
                sweep_path.write_text(json.dumps(out_recs, indent=2, allow_nan=False))
                done_keys.add((k, "w3w5"))

    print(f"\nPART B SWEEP COMPLETE in {time.perf_counter()-t0:.1f}s ({len(out_recs)} runs saved to part_b_sweep.json)!", flush=True)


if __name__ == "__main__":
    main()
