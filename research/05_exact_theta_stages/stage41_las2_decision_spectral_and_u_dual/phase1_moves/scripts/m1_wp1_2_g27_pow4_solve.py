#!/usr/bin/env python3
"""
Stage 41 Move 1 — WP 1.2: Exact Full-658-Block Certified Primal+Dual Las_2^+(G_{27}^4)
and Las_2^signed(G_{27}^4) (N = 531,441), plus Shell_{1,6,20}^4 (15 blocks) Dual Anatomy!

Zero-trust certification guardrails enforced (`01_STAGE41_QUORUM_BLUEPRINT.md` §2):
  - IEEE-754 Certified Cholesky on EVERY exact Stab_{S_4}(c) Wedderburn subblock (never eigen-clipping alone!).
  - Reports BOTH `#17` PSD-first l1 bound (checking l1_rat < 1e-4) AND `Opus §2.4` affine-first trace bound.
  - Strict-PD primal LB via delta_pd polish + exact uniform-I_{<=2} anchor X_0 (Certified Cholesky min_eig > 0).
  - Benchmarks primal LB strictly against C1 floor >= 1,296 (alpha >= 6^4, NEVER '='), > 2,137.43 (M1-5),
    and > 2,401 (7^4 Haemers-blindness), reporting q_4 = (l_4/l_3)/9 as [HEURISTIC] prioritiser only!
"""
import json
import math
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
from m1_g27_tucker_engine import G27TuckerEngine

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m1_wp1_2_g27_pow4_results.json"
OUT_NPZ = "/home/callard/shannon/scratch/m1_wp1_2_g27_pow4_anatomy.npz"


def extract_dual_spectrum_summary(eng: G27TuckerEngine, Z_list: list[np.ndarray]) -> list[dict]:
    """Extract top dual block traces, numerical ranks, and top-5 eigenvalues for WP 1.4 dual extraction."""
    recs = []
    for sb, Zb in zip(eng.subblocks, Z_list):
        Zsub = Zb[1:, 1:] if sb["is_apex"] else Zb
        tr = float(np.trace(Zsub))
        if tr < 1e-9:
            continue
        ev = np.linalg.eigvalsh(0.5 * (Zsub + Zsub.T))[::-1]
        max_ev = float(ev[0])
        rk_1e2 = int(np.sum(ev > 1e-2 * max_ev))
        rk_1e4 = int(np.sum(ev > 1e-4 * max_ev))
        recs.append({
            "irrep_dims": list(sb["irrep_dims"]),
            "stab_name": sb["stab_name"],
            "stab_deg": sb["stab_deg"],
            "dim": sb["sub_dim"],
            "in_shell": sb["in_shell"],
            "in_zn": sb["in_zn"],
            "trace": tr,
            "top5_eigs": [float(x) for x in ev[:5]],
            "rk_1pct": rk_1e2,
            "rk_1e4": rk_1e4,
        })
    recs.sort(key=lambda r: -r["trace"])
    return recs


def main():
    t0 = time.time()
    print("=== [WP 1.2: Exact Full-658-Block G_{27}^4 (N = 531,441) Primal + Dual] ===", flush=True)
    eng4 = G27TuckerEngine(4, ell_scale=3000.0)
    aud4 = eng4.run_audit_0()
    print(f"  [Audit 0 G27^4] {aud4}", flush=True)

    out = {
        "N": eng4.N,
        "vartheta4": eng4.vartheta,
        "haemers4": 2401.0,
        "c1_alpha_lb": 1296.0,
        "stage40_m15_floor": 2137.4268,
        "n_vars": eng4.n_vars,
        "k_counts": {f"k{k}": int(np.sum(eng4.k_of_orb == k)) for k in (1, 2, 3, 4)},
        "n_blocks": len(eng4.blocks),
        "n_subblocks": eng4.n_subblocks,
        "max_subblock_dim": eng4.max_subblock_dim,
        "audit0": aud4,
    }

    def save_progress():
        out["elapsed_sec"] = time.time() - t0
        with open(OUT_JSON, "w") as f:
            json.dump(out, f, indent=2)

    # Step 1: Shell_{1,6,20}^4 (15 blocks -> certifies a fast rigorous UB on FULL Las_2(G_27^4)!)
    print("\n--- [WP 1.2A: Shell_{1,6,20}^4 (15 blocks) -> Rigorous Dual UB on FULL Las_2^+(G_27^4)] ---", flush=True)
    sol_sh_pos = eng4.solve_admm(
        signed=False, block_mode="shell", max_iters=600, rho_init=5.0, alpha=1.0,
        tol=1e-8, aa_mem=15, log_every=50,
    )
    sol_sh_pos_p = eng4.polish_dual_al_lbfgs(sol_sh_pos, maxiter=180)
    cert_sh_pos = eng4.certify_solution(sol_sh_pos_p)
    print(
        f"  [Shell_{{1,6,20}}^4 pos] P_shell={sol_sh_pos['p_obj_raw']:.4f} D_shell={sol_sh_pos_p['d_obj_raw']:.4f} | "
        f"FULL_UB_l1={cert_sh_pos['dual_psd_l1']['ub_psd_l1_cert']:.4f} (l1_rat={cert_sh_pos['dual_psd_l1']['slack_l1_ratio']:.2e}) | "
        f"FULL_UB_trace={cert_sh_pos['dual_affine_trace']['ub_affine_trace_cert']:.4f} (eps={cert_sh_pos['dual_affine_trace']['eps_max_scaled']:.2e})",
        flush=True,
    )
    out["shell_1620_pos"] = {
        "note": "Shell-supported dual certifies a rigorous UB on FULL Las_2^+(G_27^4) only.",
        "iters": sol_sh_pos["iters"],
        "elapsed_sec": sol_sh_pos["elapsed_sec"],
        "dual_polish_sec": sol_sh_pos_p["dual_polish_sec"],
        "p_obj_raw": sol_sh_pos["p_obj_raw"],
        "d_obj_raw": sol_sh_pos_p["d_obj_raw"],
        "r_p": sol_sh_pos["r_p"],
        "r_d": sol_sh_pos["r_d"],
        "dual_psd_l1": cert_sh_pos["dual_psd_l1"],
        "dual_affine_trace": cert_sh_pos["dual_affine_trace"],
        "best_certified_ub_full_las2": cert_sh_pos["best_certified_ub"],
        "top_dual_spectra": extract_dual_spectrum_summary(eng4, sol_sh_pos_p["Z"])[:20],
        "pair_profile": cert_sh_pos["pair_profile"],
    }
    save_progress()

    # Step 2: FULL 658-Block Las_2^+(G_27^4) (warm-started from Shell solution!)
    print("\n--- [WP 1.2B: FULL 658-Block Las_2^+(G_27^4) Three-Stage Certified Primal + Dual] ---", flush=True)
    sol_full_pos = eng4.solve_admm(
        signed=False, block_mode="full", max_iters=1400, rho_init=sol_sh_pos["rho_end"], alpha=1.0,
        tol=1e-8, v_init=sol_sh_pos["v_end"], aa_mem=15, log_every=50,
    )
    sol_full_pos_d = eng4.polish_dual_al_lbfgs(sol_full_pos, maxiter=220)
    y_pos_rep, rep_pos_info = eng4.repair_primal_strict_pd(sol_full_pos["y"], signed=False, delta=2e-6, maxiter=180)
    sol_full_pos_d["y"] = y_pos_rep
    cert_full_pos = eng4.certify_solution(sol_full_pos_d)
    pc_pos = cert_full_pos["primal_cert"]
    pc_pos.update(rep_pos_info)
    print(
        f"  [FULL 658 pos CERTIFIED] LB_strict={pc_pos['lb_strict_pd_cert']:.5f} "
        f"(root4={pc_pos['lb_root']:.5f}, theta={pc_pos['theta_anchor_mix']:.2e}, "
        f"cert_min_eig_lb={pc_pos['strict_certified_min_eig_lb']:.2e}, ok={pc_pos['strict_pd_verified']}) | "
        f"UB_l1={cert_full_pos['dual_psd_l1']['ub_psd_l1_cert']:.4f} (l1_rat={cert_full_pos['dual_psd_l1']['slack_l1_ratio']:.2e}) | "
        f"UB_trace={cert_full_pos['dual_affine_trace']['ub_affine_trace_cert']:.4f} (eps={cert_full_pos['dual_affine_trace']['eps_max_scaled']:.2e})",
        flush=True,
    )

    l3_ref = 360.87
    lb4_pos = pc_pos["lb_strict_pd_cert"]
    ub4_pos = cert_full_pos["best_certified_ub"]
    out["full_658_pos"] = {
        "iters": sol_full_pos["iters"],
        "elapsed_sec": sol_full_pos["elapsed_sec"],
        "dual_polish_sec": sol_full_pos_d["dual_polish_sec"],
        "p_obj_raw": sol_full_pos["p_obj_raw"],
        "d_obj_raw": sol_full_pos_d["d_obj_raw"],
        "r_p": sol_full_pos["r_p"],
        "r_d": sol_full_pos["r_d"],
        "dual_psd_l1": cert_full_pos["dual_psd_l1"],
        "dual_affine_trace": cert_full_pos["dual_affine_trace"],
        "best_certified_ub": ub4_pos,
        "ub_root4": ub4_pos ** 0.25 if ub4_pos < 1e20 else None,
        "primal_cert_repaired": {k: v for k, v in pc_pos.items() if k != "y_strict"},
        "certified_bracket": [lb4_pos, ub4_pos],
        "certified_L_inf_floor": lb4_pos ** 0.25,
        "beats_c1_1296": bool(lb4_pos > 1296.0),
        "beats_cs41_inertia_1513": bool(lb4_pos > 1513.0),
        "beats_m15_2137": bool(lb4_pos > 2137.4268),
        "beats_haemers_2401": bool(lb4_pos > 2401.0),
        "heuristic_step_ratio_vs_360_87": [lb4_pos / l3_ref, ub4_pos / l3_ref],
        "heuristic_q4_vs_9": [(lb4_pos / l3_ref) / 9.0, (ub4_pos / l3_ref) / 9.0],
        "top_dual_spectra": extract_dual_spectrum_summary(eng4, sol_full_pos_d["Z"])[:30],
        "pair_profile": cert_full_pos["pair_profile"],
    }
    save_progress()

    # Step 3: FULL 658-Block Las_2^signed(G_27^4) (warm-started from full pos!)
    print("\n--- [WP 1.2C: FULL 658-Block Las_2^signed(G_27^4) Three-Stage Certified Primal + Dual] ---", flush=True)
    sol_full_sgn = eng4.solve_admm(
        signed=True, block_mode="full", max_iters=1000, rho_init=sol_full_pos["rho_end"], alpha=1.0,
        tol=1e-8, v_init=sol_full_pos["v_end"], aa_mem=15, log_every=50,
    )
    sol_full_sgn_d = eng4.polish_dual_al_lbfgs(sol_full_sgn, maxiter=220)
    y_sgn_rep, rep_sgn_info = eng4.repair_primal_strict_pd(sol_full_sgn["y"], signed=True, delta=2e-6, maxiter=180)
    sol_full_sgn_d["y"] = y_sgn_rep
    cert_full_sgn = eng4.certify_solution(sol_full_sgn_d)
    pc_sgn = cert_full_sgn["primal_cert"]
    pc_sgn.update(rep_sgn_info)
    lb4_sgn = pc_sgn["lb_strict_pd_cert"]
    ub4_sgn = cert_full_sgn["best_certified_ub"]
    print(
        f"  [FULL 658 sgn CERTIFIED] LB_strict={lb4_sgn:.5f} ({lb4_sgn**0.25:.5f}^4, ok={pc_sgn['strict_pd_verified']}) | "
        f"UB_l1={cert_full_sgn['dual_psd_l1']['ub_psd_l1_cert']:.4f} (l1_rat={cert_full_sgn['dual_psd_l1']['slack_l1_ratio']:.2e}) | "
        f"UB_trace={cert_full_sgn['dual_affine_trace']['ub_affine_trace_cert']:.4f} (eps={cert_full_sgn['dual_affine_trace']['eps_max_scaled']:.2e})",
        flush=True,
    )
    out["full_658_sgn"] = {
        "iters": sol_full_sgn["iters"],
        "elapsed_sec": sol_full_sgn["elapsed_sec"],
        "dual_polish_sec": sol_full_sgn_d["dual_polish_sec"],
        "p_obj_raw": sol_full_sgn["p_obj_raw"],
        "d_obj_raw": sol_full_sgn_d["d_obj_raw"],
        "r_p": sol_full_sgn["r_p"],
        "r_d": sol_full_sgn["r_d"],
        "dual_psd_l1": cert_full_sgn["dual_psd_l1"],
        "dual_affine_trace": cert_full_sgn["dual_affine_trace"],
        "best_certified_ub": ub4_sgn,
        "ub_root4": ub4_sgn ** 0.25 if ub4_sgn < 1e20 else None,
        "primal_cert_repaired": {k: v for k, v in pc_sgn.items() if k != "y_strict"},
        "certified_bracket": [lb4_sgn, ub4_sgn],
        "certified_L_inf_floor": lb4_sgn ** 0.25,
        "top_dual_spectra": extract_dual_spectrum_summary(eng4, sol_full_sgn_d["Z"])[:30],
        "pair_profile": cert_full_sgn["pair_profile"],
    }
    save_progress()

    # Save optimal y_pos, y_sgn, and top dual shell eigenvectors in scratch/ for WP 1.4!
    save_dict = {
        "y_pos": sol_full_pos["y"],
        "y_pos_strict": pc_pos["y_strict"],
        "y_sgn": sol_full_sgn["y"],
        "y_sgn_strict": pc_sgn["y_strict"],
        "k_of_orb": eng4.k_of_orb,
    }
    for sb in eng4.subblocks:
        if sb["in_shell"]:
            Zb = sol_full_pos_d["Z"][sb["sb_id"]]
            Zsub = Zb[1:, 1:] if sb["is_apex"] else Zb
            ev, vecs = np.linalg.eigh(0.5 * (Zsub + Zsub.T))
            save_dict[f"Zshell_ev_{sb['sb_id']}"] = ev[::-1][:10]
            save_dict[f"Zshell_vec_{sb['sb_id']}"] = vecs[:, ::-1][:, :3]
    np.savez_compressed(OUT_NPZ, **save_dict)
    print(f"\nSaved {OUT_JSON} & {OUT_NPZ} in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
