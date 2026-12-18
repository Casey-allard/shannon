#!/usr/bin/env python3
"""
Stage 41 Move 1 — WP 1.1: Exact Calibration of C_7 B_n-Orbit Midpoint-FFT + Lossless
Stab_{B_n}(+-k) Wedderburn Diagonal-AA* ADMM Engine on C_7^2, C_7^3, and C_7^4 Audit 0!
"""
import json
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m1_wp1_1_c7_results.json"
OUT_NPZ = "/home/callard/shannon/scratch/m1_wp1_1_c7_n2_n3_sols.npz"


def polish_c7_solution(eng: C7FFTWedderburnEngine, sol: dict, dual_maxiter: int = 180, primal_delta: float = 2e-6) -> tuple[dict, dict]:
    sol_d = eng.polish_dual_al_lbfgs(sol, maxiter=dual_maxiter)
    y_rep, rep_info = eng.repair_primal_strict_pd(sol["y"], signed=sol["signed"], delta=primal_delta, maxiter=150)
    sol_d["y"] = y_rep
    cert = eng.certify_solution(sol_d)
    cert["primal_cert"].update(rep_info)
    return sol_d, cert


def summarize_c7(name: str, sol: dict, cert: dict, ref: float | None = None) -> dict:
    d_l1 = cert["dual_psd_l1"]
    d_tr = cert["dual_affine_trace"]
    pc = cert["primal_cert"]
    print(
        f"  [{name}] it={sol['iters']} ({sol['elapsed_sec']:.1f}s + cert {cert['cert_sec']:.1f}s) | "
        f"P={sol['p_obj_raw']:.6f} D={sol['d_obj_raw']:.6f} | "
        f"LB_strict={pc['lb_strict_pd_cert']:.6f} (theta={pc['theta_anchor_mix']:.2e}, me={pc['strict_certified_min_eig_lb']:.2e}) | "
        f"UB_l1={d_l1['ub_psd_l1_cert']:.6f} (l1_rat={d_l1['slack_l1_ratio']:.2e}) | "
        f"UB_trace={d_tr['ub_affine_trace_cert']:.6f} (eps={d_tr['eps_max_scaled']:.2e})",
        flush=True,
    )
    res = {
        "iters": sol["iters"],
        "elapsed_sec": sol["elapsed_sec"],
        "cert_sec": cert["cert_sec"],
        "p_obj_raw": sol["p_obj_raw"],
        "d_obj_raw": sol["d_obj_raw"],
        "r_p": sol["r_p"],
        "r_d": sol["r_d"],
        "dual_psd_l1": d_l1,
        "dual_affine_trace": d_tr,
        "best_certified_ub": cert["best_certified_ub"],
        "primal_cert": {k: v for k, v in pc.items() if k != "y_strict"},
        "c3_trace_shares": cert["c3_trace_shares"],
        "top_dual_k_traces": cert["top_dual_k_traces"][:10],
    }
    if ref is not None:
        res["ref"] = ref
    return res


def main():
    t0 = time.time()
    out = {}

    save_arrays = {}
    # 1. C_7^2 Exact Calibration vs CLARABEL (Las_2^+ = 10.0085966, Las_2^sgn = 10.0127612)
    print("\n=== [WP 1.1D: C_7^2 Exact Calibration vs CLARABEL] ===", flush=True)
    eng2 = C7FFTWedderburnEngine(2)
    aud2 = eng2.run_audit_0()
    print(f"  [Audit 0 C7^2] {aud2}", flush=True)
    out["C7_pow2"] = {"audit0": aud2, "n_vars": eng2.n_vars, "n_reps": eng2.n_reps, "n_subblocks": eng2.n_subblocks}

    s2_pos = eng2.solve_admm(signed=False, max_iters=1500, rho_init=5.0, tol=1e-9, log_every=500)
    s2_pos_p, c2_pos = polish_c7_solution(eng2, s2_pos, dual_maxiter=180, primal_delta=1e-6)
    out["C7_pow2"]["C7_2_pos"] = summarize_c7("C7_2_pos", s2_pos_p, c2_pos, ref=10.0085966)
    save_arrays["C7_2_pos_y"] = s2_pos["y"]

    s2_sgn = eng2.solve_admm(
        signed=True, max_iters=1500, rho_init=s2_pos["rho_end"], tol=1e-9,
        v_init=s2_pos["v_end"], log_every=500
    )
    s2_sgn_p, c2_sgn = polish_c7_solution(eng2, s2_sgn, dual_maxiter=180, primal_delta=1e-6)
    out["C7_pow2"]["C7_2_sgn"] = summarize_c7("C7_2_sgn", s2_sgn_p, c2_sgn, ref=10.0127612)
    save_arrays["C7_2_sgn_y"] = s2_sgn["y"]

    # 2. C_7^3 Exact Calibration vs Stage 23 / Gen 20 ([34.05, 34.3753])
    print("\n=== [WP 1.1E: C_7^3 Exact Calibration (60 Wedderburn blocks, 22,671 orbits)] ===", flush=True)
    eng3 = C7FFTWedderburnEngine(3)
    aud3 = eng3.run_audit_0()
    print(f"  [Audit 0 C7^3] {aud3}", flush=True)
    out["C7_pow3"] = {"audit0": aud3, "n_vars": eng3.n_vars, "n_reps": eng3.n_reps, "n_subblocks": eng3.n_subblocks}

    s3_pos = eng3.solve_admm(signed=False, max_iters=1200, rho_init=5.0, tol=1e-8, log_every=300)
    s3_pos_p, c3_pos = polish_c7_solution(eng3, s3_pos, dual_maxiter=200, primal_delta=2e-6)
    out["C7_pow3"]["C7_3_pos"] = summarize_c7("C7_3_pos", s3_pos_p, c3_pos, ref=34.05)
    save_arrays["C7_3_pos_y"] = s3_pos["y"]

    s3_sgn = eng3.solve_admm(
        signed=True, max_iters=1200, rho_init=s3_pos["rho_end"], tol=1e-8,
        v_init=s3_pos["v_end"], log_every=300
    )
    s3_sgn_p, c3_sgn = polish_c7_solution(eng3, s3_sgn, dual_maxiter=200, primal_delta=2e-6)
    out["C7_pow3"]["C7_3_sgn"] = summarize_c7("C7_3_sgn", s3_sgn_p, c3_sgn)
    save_arrays["C7_3_sgn_y"] = s3_sgn["y"]
    np.savez_compressed(OUT_NPZ, **save_arrays)

    # 3. C_7^4 Init + Audit 0 + 5-iter Timing Benchmark (183 lossless Wedderburn blocks, ~610k orbits!)
    print("\n=== [WP 1.1F: C_7^4 Init, Audit 0, & Speed Benchmark (183 lossless blocks, max_dim=661)] ===", flush=True)
    eng4 = C7FFTWedderburnEngine(4)
    aud4 = eng4.run_audit_0()
    print(f"  [Audit 0 C7^4] {aud4}", flush=True)
    t_f0 = time.time()
    W_t = eng4.forward_Astar(eng4.y_anchor, add_E00=True)
    t_fwd = time.time() - t_f0
    t_a0 = time.time()
    _ = eng4.adjoint_A(W_t)
    t_adj = time.time() - t_a0
    s4_bench = eng4.solve_admm(signed=False, max_iters=5, rho_init=5.0, tol=1e-9, log_every=5)
    print(f"  [C7^4 Timing] fwd={t_fwd:.3f}s, adj={t_adj:.3f}s, full-183 iter={s4_bench['elapsed_sec']/5.0:.3f}s/iter", flush=True)
    out["C7_pow4_wp1_1"] = {
        "audit0": aud4,
        "n_vars": eng4.n_vars,
        "k_counts": {f"k{k}": int(np.sum(eng4.k_of_orb == k)) for k in (1, 2, 3, 4)},
        "n_reps": eng4.n_reps,
        "n_subblocks": eng4.n_subblocks,
        "max_subblock_dim": eng4.max_subblock_dim,
        "init_sec": eng4.init_sec,
        "t_fwd_sec": t_fwd,
        "t_adj_sec": t_adj,
        "sec_per_iter_full": s4_bench["elapsed_sec"] / 5.0,
    }

    out["total_elapsed_sec"] = time.time() - t0
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['total_elapsed_sec']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
