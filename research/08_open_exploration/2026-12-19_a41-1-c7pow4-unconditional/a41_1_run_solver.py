#!/usr/bin/env python3
"""
Stage 41 Move 1 — WP 1.3: First-Ever Full-1161-State 183-Block Certified Primal+Dual
Las_2^+(C_7^4) and Las_2^signed(C_7^4) (N = 2,401, ALL ~610,711 B_4-Orbits, ZERO Truncation!).

Zero-trust certification & honest reporting guardrails (`01_STAGE41_QUORUM_BLUEPRINT.md` §2):
  - Certified Las_2(C_7^4) <= U is strictly reported as finite alpha(C_7^4) <= floor(U) +
    trend l_4 / vartheta_7^4 + optimal anatomy — NEVER as an upper bound on Theta(C_7)!
  - Strict-PD primal LB reported ONLY if strictly > 108 (C1 floor alpha(C_7^4) >= 108!).
  - IEEE-754 Certified Cholesky on ALL 183 lossless Stab_{B_4}(+-k) Wedderburn blocks +
    BOTH `#17` PSD-first l1 bound AND `Opus §2.4` affine-first trace bound!
"""
import json
import sys
import time
from pathlib import Path
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine, THETA_C7

HERE = Path(__file__).resolve().parent
OUT_JSON = str(HERE / "a41_1_solver_results.json")
OUT_NPZ = str(HERE / "a41_1_moment_vectors.npz")


def main():
    t0 = time.time()
    print("=== [WP 1.3: First-Ever FULL-1161-State 183-Block Las_2(C_7^4) Dual + Primal] ===", flush=True)
    eng4 = C7FFTWedderburnEngine(4, ell_scale=112.0)
    aud4 = eng4.run_audit_0()
    print(f"  [Audit 0 C7^4] {aud4}", flush=True)

    out = {
        "N": eng4.N,
        "vartheta4": THETA_C7 ** 4,
        "las15_ref": 119.5367,
        "alpha_corridor": [108, 112],
        "alpha_lean_ub": 114,
        "scope_note": "Finite alpha(C_7^4) bound and trend data ONLY — NOT an upper bound on Theta(C_7)!",
        "n_vars": eng4.n_vars,
        "k_counts": {f"k{k}": int(np.sum(eng4.k_of_orb == k)) for k in (1, 2, 3, 4)},
        "n_reps": eng4.n_reps,
        "n_subblocks": eng4.n_subblocks,
        "max_subblock_dim": eng4.max_subblock_dim,
        "audit0": aud4,
    }

    def save_progress():
        out["elapsed_sec"] = time.time() - t0
        with open(OUT_JSON, "w") as f:
            json.dump(out, f, indent=2)

    # Step 1: FULL 183-Block Las_2^+(C_7^4) Three-Stage Certified Dual + Primal
    print("\n--- [WP 1.3A: FULL 183-Block Las_2^+(C_7^4) Three-Stage Certified Dual + Primal] ---", flush=True)
    sol_pos = eng4.solve_admm(signed=False, max_iters=1200, rho_init=5.0, alpha=1.0, aa_mem=15, tol=1e-8, log_every=50)
    sol_pos_d = eng4.polish_dual_al_lbfgs(sol_pos, maxiter=350)
    y_pos_rep, rep_pos_info = eng4.repair_primal_strict_pd(
        sol_pos["y"], signed=False, delta=1e-5, maxiter=250, target_obj=0.985 * sol_pos_d["d_obj_raw"], pin_y1=True
    )
    sol_pos_d["y"] = y_pos_rep
    cert_pos = eng4.certify_solution(sol_pos_d)
    pc_pos = cert_pos["primal_cert"]
    pc_pos.update(rep_pos_info)
    lb_pos = pc_pos["lb_strict_pd_cert"]
    ub_pos = cert_pos["best_certified_ub"]
    print(
        f"  [C7^4 pos CERTIFIED] LB_strict={lb_pos:.5f} (C1>108: {lb_pos > 108.0}, ok={pc_pos['strict_pd_verified']}) | "
        f"UB_l1={cert_pos['dual_psd_l1']['ub_psd_l1_cert']:.5f} (l1_rat={cert_pos['dual_psd_l1']['slack_l1_ratio']:.2e}) | "
        f"UB_trace={cert_pos['dual_affine_trace']['ub_affine_trace_cert']:.5f} (eps={cert_pos['dual_affine_trace']['eps_max_scaled']:.2e}) | "
        f"alpha(C_7^4) <= {int(ub_pos)}",
        flush=True,
    )

    out["C7_4_pos_full183"] = {
        "iters": sol_pos["iters"],
        "elapsed_sec": sol_pos["elapsed_sec"],
        "dual_polish_sec": sol_pos_d["dual_polish_sec"],
        "p_obj_raw": sol_pos["p_obj_raw"],
        "d_obj_raw": sol_pos_d["d_obj_raw"],
        "r_p": sol_pos["r_p"],
        "r_d": sol_pos["r_d"],
        "dual_psd_l1": cert_pos["dual_psd_l1"],
        "dual_affine_trace": cert_pos["dual_affine_trace"],
        "best_certified_ub": ub_pos,
        "certified_alpha_ub": int(ub_pos) if ub_pos < 1e9 else None,
        "ub_ratio_over_theta4": ub_pos / (THETA_C7 ** 4),
        "primal_cert_repaired": {k: v for k, v in pc_pos.items() if k != "y_strict"},
        "primal_passes_C1_gt_108": bool(lb_pos > 108.0),
        "c3_trace_shares": cert_pos["c3_trace_shares"],
        "top_dual_k_traces": cert_pos["top_dual_k_traces"],
    }
    save_progress()

    # Step 2: FULL 183-Block Las_2^signed(C_7^4) (warm-started from pos!)
    print("\n--- [WP 1.3B: FULL 183-Block Las_2^signed(C_7^4) Three-Stage Certified Dual + Primal] ---", flush=True)
    sol_sgn = eng4.solve_admm(
        signed=True, max_iters=800, rho_init=sol_pos["rho_end"], alpha=1.0, aa_mem=15, tol=1e-8,
        v_init=sol_pos["v_end"], log_every=50,
    )
    sol_sgn_d = eng4.polish_dual_al_lbfgs(sol_sgn, maxiter=350)
    y_sgn_rep, rep_sgn_info = eng4.repair_primal_strict_pd(
        sol_sgn["y"], signed=True, delta=1e-5, maxiter=250, target_obj=0.985 * sol_sgn_d["d_obj_raw"], pin_y1=True
    )
    sol_sgn_d["y"] = y_sgn_rep
    cert_sgn = eng4.certify_solution(sol_sgn_d)
    pc_sgn = cert_sgn["primal_cert"]
    pc_sgn.update(rep_sgn_info)
    lb_sgn = pc_sgn["lb_strict_pd_cert"]
    ub_sgn = cert_sgn["best_certified_ub"]
    print(
        f"  [C7^4 sgn CERTIFIED] LB_strict={lb_sgn:.5f} (C1>108: {lb_sgn > 108.0}, ok={pc_sgn['strict_pd_verified']}) | "
        f"UB_l1={cert_sgn['dual_psd_l1']['ub_psd_l1_cert']:.5f} (l1_rat={cert_sgn['dual_psd_l1']['slack_l1_ratio']:.2e}) | "
        f"UB_trace={cert_sgn['dual_affine_trace']['ub_affine_trace_cert']:.5f} (eps={cert_sgn['dual_affine_trace']['eps_max_scaled']:.2e})",
        flush=True,
    )

    out["repaired_primal_vectors"] = {
        "y_pos_repaired_obj": float(eng4.N * y_pos_rep[0]),
        "y_sgn_repaired_obj": float(eng4.N * y_sgn_rep[0]),
        "y_pos_strict_obj": float(lb_pos),
        "y_sgn_strict_obj": float(lb_sgn),
        "y_pos_strict_root": float(lb_pos ** 0.25),
        "y_sgn_strict_root": float(lb_sgn ** 0.25),
        "saved_npz": OUT_NPZ,
    }
    out["C7_4_sgn_full183"] = {
        "iters": sol_sgn["iters"],
        "elapsed_sec": sol_sgn["elapsed_sec"],
        "dual_polish_sec": sol_sgn_d["dual_polish_sec"],
        "p_obj_raw": sol_sgn["p_obj_raw"],
        "d_obj_raw": sol_sgn_d["d_obj_raw"],
        "r_p": sol_sgn["r_p"],
        "r_d": sol_sgn["r_d"],
        "dual_psd_l1": cert_sgn["dual_psd_l1"],
        "dual_affine_trace": cert_sgn["dual_affine_trace"],
        "best_certified_ub": ub_sgn,
        "certified_alpha_ub": int(ub_sgn) if ub_sgn < 1e9 else None,
        "ub_ratio_over_theta4": ub_sgn / (THETA_C7 ** 4),
        "primal_cert_repaired": {k: v for k, v in pc_sgn.items() if k != "y_strict"},
        "primal_passes_C1_gt_108": bool(lb_sgn > 108.0),
        "c3_trace_shares": cert_sgn["c3_trace_shares"],
        "top_dual_k_traces": cert_sgn["top_dual_k_traces"],
    }
    save_progress()

    # Save optimal y_pos, y_sgn in scratch/ for WP 1.4!
    save_dict = {
        "y_pos_raw": sol_pos["y"],
        "y_pos_repaired": y_pos_rep,
        "y_pos_strict": pc_pos["y_strict"],
        "y_sgn_raw": sol_sgn["y"],
        "y_sgn_repaired": y_sgn_rep,
        "y_sgn_strict": pc_sgn["y_strict"],
        "k_of_orb": eng4.k_of_orb,
        "lb_pos_strict_pd_cert": np.array(lb_pos, dtype=float),
        "lb_sgn_strict_pd_cert": np.array(lb_sgn, dtype=float),
        "lb_pos_root": np.array(lb_pos ** (1.0/4.0), dtype=float),
        "lb_sgn_root": np.array(lb_sgn ** (1.0/4.0), dtype=float),
        "theta_pos_anchor_mix": np.array(pc_pos["theta_anchor_mix"], dtype=float),
        "theta_sgn_anchor_mix": np.array(pc_sgn["theta_anchor_mix"], dtype=float),
        "strict_certified_min_eig_pos": np.array(pc_pos["strict_certified_min_eig_lb"], dtype=float),
        "strict_certified_min_eig_sgn": np.array(pc_sgn["strict_certified_min_eig_lb"], dtype=float),
    }
    np.savez_compressed(OUT_NPZ, **save_dict)
    print(f"\nSaved {OUT_JSON} & {OUT_NPZ} in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
