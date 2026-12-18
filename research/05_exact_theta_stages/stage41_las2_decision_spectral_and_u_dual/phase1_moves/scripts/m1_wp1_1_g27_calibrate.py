#!/usr/bin/env python3
"""
Stage 41 Move 1 — WP 1.1: Exact Calibration of G_{27} Orthogonal-Tucker Diagonal-AA* Engine
on G_{27}^2 (vs CLARABEL), G_{27}^3 (vs Stage 34 W1/360.78), and G_{27}^4 (Audit 0 + S41-2 Z_4 <= 6,561)!
"""
import json
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts")
from m1_g27_tucker_engine import G27TuckerEngine

OUT_JSON = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m1_wp1_1_g27_results.json"
OUT_NPZ = "/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m1_wp1_1_g27_n2_n3_sols.npz"


def polish_primal_if_needed(eng: G27TuckerEngine, sol: dict, cert: dict, polish_iters: int = 300) -> tuple[dict, dict]:
    """Warm-started strict-PD polish from (v_end, rho_end) when primal slack > 0 weakens LB_strict."""
    pc = cert.get("primal_cert")
    if pc is None or pc["theta_anchor_mix"] < 1e-4:
        return sol, cert
    delta = max(3.0 * pc["eps_primal_cert"], 2e-6)
    delta = min(delta, 5e-4)
    print(f"    -> Strict-PD primal polish (delta_pd={delta:.2e}, max_iters={polish_iters})...", flush=True)
    sol_p = eng.solve_admm(
        signed=sol["signed"],
        block_mode="full",
        max_iters=polish_iters,
        rho_init=sol["rho_end"],
        tol=1e-8,
        v_init=sol["v_end"],
        delta_pd=delta,
        adapt_rho=False,
        log_every=max(polish_iters // 3, 50),
    )
    cert_p = eng.certify_solution(sol_p)
    if cert_p["primal_cert"]["lb_strict_pd_cert"] > pc["lb_strict_pd_cert"]:
        # Keep the strictly tighter dual UB from the unshifted solve alongside the polished strict-PD primal LB!
        cert["primal_cert"] = cert_p["primal_cert"]
        cert["primal_cert"]["polished_delta_pd"] = delta
        cert["primal_cert"]["polished_iters"] = sol_p["iters"]
    return sol, cert


def summarize_cert(name: str, sol: dict, cert: dict, extra: dict | None = None) -> dict:
    d_l1 = cert["dual_psd_l1"]
    d_tr = cert["dual_affine_trace"]
    pc = cert["primal_cert"]
    lb_str = f"{pc['lb_strict_pd_cert']:.6f} (me={pc['strict_certified_min_eig_lb']:.2e})" if pc else "N/A (shell)"
    print(
        f"  [{name}] it={sol['iters']} ({sol['elapsed_sec']:.1f}s + cert {cert['cert_sec']:.1f}s) | "
        f"LB_strict={lb_str} | UB_l1={d_l1['ub_psd_l1_cert']:.6f} (l1_rat={d_l1['slack_l1_ratio']:.2e}) | "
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
        "primal_cert": ({k: v for k, v in pc.items() if k != "y_strict"} if pc else None),
        "top_dual_block_traces": cert["top_dual_block_traces"][:10],
        "pair_profile": cert["pair_profile"],
    }
    if extra:
        res.update(extra)
    return res


def main():
    t0 = time.time()
    out = {}

    # 1. Exact G_27^2 Calibration vs CLARABEL (B40-2 ground truth!)
    print("\n=== [WP 1.1A: G_27^2 Calibration vs CLARABEL (101 orbits)] ===", flush=True)
    eng2 = G27TuckerEngine(2)
    aud2 = eng2.run_audit_0()
    print(f"  [Audit 0 G27^2] {aud2}", flush=True)
    out["G27_pow2"] = {"audit0": aud2, "n_vars": eng2.n_vars, "n_blocks": len(eng2.blocks), "n_subblocks": eng2.n_subblocks}

    refs2 = {
        ("pos", "full"): 42.621128,
        ("sgn", "full"): 42.621153,
        ("pos", "shell"): 44.044810,
        ("sgn", "shell"): 44.397647,
        ("pos", "zn"): 47.544927,
        ("sgn", "zn"): 54.65,
    }
    save_arrays = {}
    for signed, mode, iters in [
        (False, "full", 2500),
        (True, "full", 2500),
        (False, "shell", 2500),
        (True, "shell", 2500),
        (False, "zn", 2500),
        (True, "zn", 3500),
    ]:
        tag = f"G27_2_{'sgn' if signed else 'pos'}_{mode}"
        sol = eng2.solve_admm(signed=signed, block_mode=mode, max_iters=iters, tol=1e-9, log_every=500)
        cert = eng2.certify_solution(sol)
        sol, cert = polish_primal_if_needed(eng2, sol, cert, polish_iters=250)
        ref = refs2[("sgn" if signed else "pos", mode)]
        out["G27_pow2"][tag] = summarize_cert(tag, sol, cert, {"clarabel_ref": ref, "diff_vs_ref": sol["p_obj_raw"] - ref})
        if mode == "full":
            save_arrays[f"{tag}_y"] = sol["y"]
            save_arrays[f"{tag}_y_strict"] = cert["primal_cert"]["y_strict"]

    # 2. Exact G_27^3 Calibration vs Stage 34 W1 = 356.2378 .. [360.78, 367.61]
    print("\n=== [WP 1.1B: G_27^3 Calibration vs Stage 34 (5,195 orbits)] ===", flush=True)
    eng3 = G27TuckerEngine(3)
    aud3 = eng3.run_audit_0()
    print(f"  [Audit 0 G27^3] {aud3}", flush=True)
    out["G27_pow3"] = {
        "audit0": aud3,
        "n_vars": eng3.n_vars,
        "n_blocks": len(eng3.blocks),
        "n_subblocks": eng3.n_subblocks,
        "val_anchor": eng3.val_anchor,
    }

    sol3_pos = eng3.solve_admm(signed=False, block_mode="full", max_iters=2500, tol=1e-8, log_every=250)
    cert3_pos = eng3.certify_solution(sol3_pos)
    sol3_pos, cert3_pos = polish_primal_if_needed(eng3, sol3_pos, cert3_pos, polish_iters=300)
    out["G27_pow3"]["G27_3_pos_full"] = summarize_cert("G27_3_pos_full", sol3_pos, cert3_pos)
    save_arrays["G27_3_pos_full_y"] = sol3_pos["y"]
    save_arrays["G27_3_pos_full_y_strict"] = cert3_pos["primal_cert"]["y_strict"]

    sol3_sgn = eng3.solve_admm(
        signed=True, block_mode="full", max_iters=2500, tol=1e-8,
        v_init=sol3_pos["v_end"], rho_init=sol3_pos["rho_end"], log_every=250
    )
    cert3_sgn = eng3.certify_solution(sol3_sgn)
    sol3_sgn, cert3_sgn = polish_primal_if_needed(eng3, sol3_sgn, cert3_sgn, polish_iters=300)
    out["G27_pow3"]["G27_3_sgn_full"] = summarize_cert("G27_3_sgn_full", sol3_sgn, cert3_sgn)
    save_arrays["G27_3_sgn_full_y"] = sol3_sgn["y"]
    save_arrays["G27_3_sgn_full_y_strict"] = cert3_sgn["primal_cert"]["y_strict"]

    sol3_sh = eng3.solve_admm(signed=False, block_mode="shell", max_iters=1500, tol=1e-8, y_init=sol3_pos["y"], log_every=250)
    cert3_sh = eng3.certify_solution(sol3_sh)
    out["G27_pow3"]["G27_3_pos_shell"] = summarize_cert("G27_3_pos_shell", sol3_sh, cert3_sh)

    sol3_sh_sgn = eng3.solve_admm(signed=True, block_mode="shell", max_iters=1500, tol=1e-8, v_init=sol3_sh["v_end"], rho_init=sol3_sh["rho_end"], log_every=250)
    cert3_sh_sgn = eng3.certify_solution(sol3_sh_sgn)
    out["G27_pow3"]["G27_3_sgn_shell"] = summarize_cert("G27_3_sgn_shell", sol3_sh_sgn, cert3_sh_sgn)

    sol3_zn = eng3.solve_admm(signed=True, block_mode="zn", max_iters=1500, tol=1e-8, log_every=500)
    cert3_zn = eng3.certify_solution(sol3_zn)
    assert sol3_zn["p_obj_raw"] <= 729.0 + 1e-3, f"S41-2 VIOLATION on G27^3 Z_3: {sol3_zn['p_obj_raw']}"
    out["G27_pow3"]["G27_3_sgn_zn"] = summarize_cert("G27_3_sgn_zn", sol3_zn, cert3_zn, {"S41_2_limit": 729.0})
    np.savez_compressed(OUT_NPZ, **save_arrays)

    # 3. G_27^4 Engine Init + Audit 0 + S41-2 Z_4 <= 6,561 Hard Bug Detector + Full-658 5-iter Benchmark!
    print("\n=== [WP 1.1C: G_27^4 Init, Audit 0, Timing & S41-2 Z_4 <= 6,561 Bug Detector] ===", flush=True)
    eng4 = G27TuckerEngine(4)
    aud4 = eng4.run_audit_0()
    print(f"  [Audit 0 G27^4] val_anchor={eng4.val_anchor:.2f} | {aud4}", flush=True)
    # Time 1 forward + 1 adjoint + 5 full-block ADMM iters!
    t_b0 = time.time()
    W_t = eng4.forward_Astar(eng4.y_anchor, add_E00=True)
    t_fwd = time.time() - t_b0
    t_b1 = time.time()
    _ = eng4.adjoint_A(W_t)
    t_adj = time.time() - t_b1
    sol4_bench = eng4.solve_admm(signed=False, block_mode="full", max_iters=5, tol=1e-9, log_every=5)
    sec_per_iter_full = sol4_bench["elapsed_sec"] / 5.0
    print(f"  [G27^4 Timing] fwd={t_fwd:.3f}s, adj={t_adj:.3f}s, full-658 iter={sec_per_iter_full:.3f}s/iter", flush=True)

    out["G27_pow4_wp1_1"] = {
        "audit0": aud4,
        "n_vars": eng4.n_vars,
        "k_counts": {f"k{k}": int(np.sum(eng4.k_of_orb == k)) for k in (1, 2, 3, 4)},
        "n_blocks": len(eng4.blocks),
        "n_subblocks": eng4.n_subblocks,
        "max_subblock_dim": eng4.max_subblock_dim,
        "val_anchor": eng4.val_anchor,
        "init_sec": eng4.init_sec,
        "t_fwd_sec": t_fwd,
        "t_adj_sec": t_adj,
        "sec_per_iter_full": sec_per_iter_full,
    }
    # Run Z_4 signed (S41-2 bug detector <= 6,561) for 250 iters to test speed & sanity!
    sol4_zn = eng4.solve_admm(signed=True, block_mode="zn", max_iters=250, tol=1e-7, log_every=50)
    cert4_zn = eng4.certify_solution(sol4_zn)
    assert sol4_zn["p_obj_raw"] <= 6561.0 + 1e-2, f"S41-2 VIOLATION on G27^4 Z_4: {sol4_zn['p_obj_raw']}"
    out["G27_pow4_wp1_1"]["G27_4_sgn_zn_S41_2"] = summarize_cert("G27_4_sgn_zn", sol4_zn, cert4_zn, {"S41_2_limit": 6561.0})

    out["total_elapsed_sec"] = time.time() - t0
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['total_elapsed_sec']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
