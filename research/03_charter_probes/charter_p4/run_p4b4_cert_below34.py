#!/usr/bin/env python3
r"""
Phase 4B-4: Zero-Tolerance CERT_UB < 34.0 Certification of Las_2(C_7^3) + CLQ_3 + CLQ_4
via Active-Set Scale-Matched Compact-Box L-BFGS-B (CPU-Only, ZERO GPU).

Calibrated directly from SCS Round 1's dual multipliers:
  - Uniform prior w = 1.0 (NO 1/K suppression!)
  - Balanced scales s_CLQ3 = 10.0, s_CLQ4 = 50.0 (2,500x less stiff than Phase 4B-1)
  - Active set seeded from SCS Round 1's 7,511 active CLQ_4 + all 1,291 CLQ_3 cuts,
    followed by an outer cut-refresh scanning all 103,509 CLQ_4 cuts.
"""
import json
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/03_charter_probes/charter_p4")
from run_p4b2_clq_oh7_c73 import (
    build_c73_geometry,
    build_clq_and_oh7_families,
    build_midpoint_las2_vid_d3,
    build_stab_triv_blocks_d3,
    build_witness_33_and_random_is,
    moment_vector_of_iset,
    save_certificate_npz,
    solve_lbfgs_cert,
    strip_pkg,
)

OUT_DIR = "/home/callard/shannon/research/03_charter_probes/charter_p4"
SCS_CERT = os.path.join(OUT_DIR, "p4b3_scs_las2_clq_c73_dual_cert.npz")
OUT_JSON = os.path.join(OUT_DIR, "p4b4_cert_below34_out.json")
CERT_NPZ = os.path.join(OUT_DIR, "p4b4_las2_clq_below34_cert.npz")


def main():
    t_all = time.time()
    os.makedirs(OUT_DIR, exist_ok=True)
    print("=== PHASE 4B-4: Active-Set Scale-Matched L-BFGS-B Certifier (w=1.0, s_CLQ3=10, s_CLQ4=50) ===", flush=True)

    geom = build_c73_geometry()
    data = build_midpoint_las2_vid_d3(geom)
    stab_pkg = build_stab_triv_blocks_d3(geom, data)
    fams = build_clq_and_oh7_families(geom, data)

    S33, _ = build_witness_33_and_random_is(geom)
    y_S33 = moment_vector_of_iset(geom, data, S33)

    clq3_mat, clq3_meta = fams["CLQ_3"]
    clq4_mat, clq4_meta = fams["CLQ_4"]

    # Match SCS Round 1's 7,511 active CLQ_4 cuts back to indices in fams["CLQ_4"]
    d_scs = np.load(SCS_CERT, allow_pickle=False)
    c4_lookup = {(m[1], m[2]): i for i, m in enumerate(clq4_meta)}
    active_c4_idx = []
    scs_types = d_scs["cut_type"]
    scs_T = d_scs["cut_T"]
    scs_ex = d_scs["cut_extra"]
    n_scs_c4 = 0
    for ci in range(len(scs_types)):
        if str(scs_types[ci]) == "CLQ_4":
            n_scs_c4 += 1
            T_tup = tuple(int(v) for v in scs_T[ci] if v >= 0)
            ex_tup = tuple(int(v) for v in scs_ex[ci] if v >= 0)
            idx = c4_lookup.get((T_tup, ex_tup))
            assert idx is not None, f"Unmatched SCS CLQ_4 cut {ci}: {(T_tup, ex_tup)}"
            active_c4_idx.append(idx)
    active_c4_set = set(active_c4_idx)
    assert len(active_c4_set) == n_scs_c4
    print(f"[Active Set] Matched {len(active_c4_set)}/{n_scs_c4} SCS CLQ_4 cuts + all {clq3_mat.shape[1]} CLQ_3 cuts.", flush=True)

    out = {"round1": {}, "round2": {}}

    def save_json():
        out["elapsed_total_s"] = round(time.time() - t_all, 2)
        with open(OUT_JSON, "w") as f:
            json.dump(out, f, indent=2)

    global_best = None
    global_best_specs = None

    def maybe_update(pkg, specs):
        nonlocal global_best, global_best_specs
        if pkg is not None and (global_best is None or pkg["cert_ub"] < global_best["cert_ub"]):
            global_best = pkg
            global_best_specs = specs
            save_certificate_npz(CERT_NPZ, stab_pkg, global_best, global_best_specs)

    def make_active_specs(c4_idx_set, s3=10.0, s4=50.0):
        idx_l = sorted(c4_idx_set)
        sub_c4_mat = clq4_mat[:, idx_l]
        sub_c4_meta = [clq4_meta[i] for i in idx_l]
        return [
            ("CLQ_3", clq3_mat, s3, 1.0, clq3_meta),
            ("CLQ_4", sub_c4_mat, s4, 1.0, sub_c4_meta),
        ]

    # =========================================================================
    # ROUND 1: Active-set L-BFGS-B sweep (w=1.0, s_CLQ3=10, s_CLQ4=50)
    # =========================================================================
    print(f"\n=== ROUND 1: {clq3_mat.shape[1]} CLQ_3 + {len(active_c4_set)} CLQ_4 (w=1.0, s=10/50) ===", flush=True)
    specs1 = make_active_specs(active_c4_set, s3=10.0, s4=50.0)
    y_w = None
    best_r1 = None
    best_raw_r1 = float("inf")
    M_list_1 = [34.5, 34.1, 33.8]
    for M_tgt in M_list_1:
        bp, lp, y_w = solve_lbfgs_cert(
            stab_pkg, specs1, M_target=M_tgt, y_init=y_w,
            beta_sched=((150.0, 1000), (450.0, 1500), (1200.0, 2000), (2500.0, 2500)),
            maxcor=45, tag="R1_Act", y_S33=y_S33,
        )
        out["round1"][f"M{M_tgt:.2f}"] = {"best_cert": strip_pkg(bp), "last_beta": strip_pkg(lp)}
        if bp is not None and (best_r1 is None or bp["cert_ub"] < best_r1["cert_ub"]):
            best_r1 = bp
        if lp is not None and lp["raw_ub"] < best_raw_r1:
            best_raw_r1 = lp["raw_ub"]
        maybe_update(bp, specs1)
        save_json()
        if lp["Lam"] < -1e-5 and lp["w_max"] < 1e-5:
            print(f"  [Round 1] M={M_tgt:.2f} feasible -> stopping M descent.", flush=True)
            break

    # If M=33.8 still had Lam > 0, test M=33.5 as well
    if out["round1"].get("M33.80", {}).get("last_beta", {}).get("Lam", -1.0) > 0:
        bp, lp, y_w = solve_lbfgs_cert(
            stab_pkg, specs1, M_target=33.5, y_init=y_w,
            beta_sched=((150.0, 1000), (450.0, 1500), (1200.0, 2000), (2500.0, 2500)),
            maxcor=45, tag="R1_Act", y_S33=y_S33,
        )
        out["round1"]["M33.50"] = {"best_cert": strip_pkg(bp), "last_beta": strip_pkg(lp)}
        if lp is not None and lp["raw_ub"] < best_raw_r1:
            best_raw_r1 = lp["raw_ub"]
        maybe_update(bp, specs1)
        save_json()

    # Scan ALL 103,509 CLQ_4 cuts against Round 1 primal y_w
    vals_all_c4 = clq4_mat.T @ y_w
    new_viol = [i for i in np.nonzero(vals_all_c4 < -1e-5)[0].tolist() if i not in active_c4_set]
    if len(new_viol) > 8000:
        order = np.argsort(vals_all_c4[new_viol])[:8000]
        new_viol = [new_viol[k] for k in order]
    print(
        f"\n[Round 1 -> 2 Scan] All 103,509 CLQ_4: min={float(np.min(vals_all_c4)):+.4e}, "
        f"new_viol(< -1e-5)={len(new_viol)}",
        flush=True,
    )
    out["round1_scan_all_clq4"] = {"min_val": float(np.min(vals_all_c4)), "n_new_added": len(new_viol)}

    # =========================================================================
    # ROUND 2: Outer Cut Refresh + High-Margin Tight Zero-Tolerance Polish
    # =========================================================================
    active_c4_set.update(new_viol)
    specs2 = make_active_specs(active_c4_set, s3=10.0, s4=50.0)
    M_pol = min(34.35, max(33.90, best_raw_r1 + 0.35))
    print(f"\n=== ROUND 2: {clq3_mat.shape[1]} CLQ_3 + {len(active_c4_set)} CLQ_4 (M_pol={M_pol:.3f}) ===", flush=True)
    bp2, lp2, y_w2 = solve_lbfgs_cert(
        stab_pkg, specs2, M_target=M_pol, y_init=y_w,
        beta_sched=((250.0, 1200), (800.0, 2000), (2000.0, 2800), (4000.0, 3200)),
        maxcor=50, tag="R2_Pol1", y_S33=y_S33,
    )
    out["round2"][f"M{M_pol:.3f}"] = {"best_cert": strip_pkg(bp2), "last_beta": strip_pkg(lp2)}
    maybe_update(bp2, specs2)
    save_json()

    # Second tighter polish if still >= 34.0 or can tighten further
    best_raw_now = min(best_raw_r1, lp2["raw_ub"] if lp2 else 99.0)
    if (global_best is None or global_best["cert_ub"] >= 33.95) and (time.time() - t_all) < 420.0:
        M_pol2 = min(34.20, max(33.75, best_raw_now + 0.18))
        print(f"\n=== ROUND 2B: Tighter Polish (M_pol2={M_pol2:.3f}) ===", flush=True)
        bp2b, lp2b, _ = solve_lbfgs_cert(
            stab_pkg, specs2, M_target=M_pol2, y_init=y_w2,
            beta_sched=((400.0, 1500), (1200.0, 2500), (3000.0, 3200)),
            maxcor=50, tag="R2_Pol2", y_S33=y_S33,
        )
        out["round2"][f"M{M_pol2:.3f}"] = {"best_cert": strip_pkg(bp2b), "last_beta": strip_pkg(lp2b)}
        maybe_update(bp2b, specs2)
        save_json()

    out["global_best"] = strip_pkg(global_best)
    save_json()
    print(
        f"\n================================================================================\n"
        f"*** PHASE 4B-4 COMPLETE ({time.time()-t_all:.1f}s) ***\n"
        f"*** BEST raw_ub = {global_best['raw_ub']:.6f} | ZERO-TOL CERT_UB = {global_best['cert_ub']:.6f} ***\n"
        f"*** PROVES alpha(C_7^3) = 33 (< 34.0): {global_best['proves_alpha_eq_33']} ***\n"
        f"================================================================================",
        flush=True,
    )


if __name__ == "__main__":
    main()
