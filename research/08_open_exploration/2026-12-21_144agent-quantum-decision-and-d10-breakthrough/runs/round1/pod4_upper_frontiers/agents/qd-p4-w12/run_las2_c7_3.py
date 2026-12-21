#!/usr/bin/env python3
"""
qd-p4-w12 : reproduce the nonnegative Lasserre-level-2 (Schrijver-style
entrywise-nonnegative "theta' at Lasserre level 2") relaxation on C_7^{boxtimes n}
for n = 2 and n = 3 (N = 49 and 343), using the read-only Stage-41
C7FFTWedderburnEngine copied verbatim into prior_engine/ (SHA256SUMS.txt).

This script ONLY re-runs the prior engine on positive/nonnegative ('+') mode and
polishes + certifies the primal/dual witnesses.  It is NOT a new solver: its role
in this seat is to obtain independent captured outputs for the strongest
Lasserre-level-2 nonnegative bound on C_7^3 and to feed the finite-d comparison.

Run (from this directory):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_las2_c7_3.py
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "prior_engine"))
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine, THETA_C7  # noqa: E402

OUT_JSON = os.path.join(HERE, "out", "las2_results.json")
OUT_NPZ = os.path.join(HERE, "out", "las2_y_vectors.npz")


def summarize(name, sol, cert, ref=None):
    d_l1 = cert["dual_psd_l1"]
    d_tr = cert["dual_affine_trace"]
    pc = cert["primal_cert"]
    res = {
        "iters": int(sol["iters"]),
        "elapsed_sec": float(sol["elapsed_sec"]),
        "cert_sec": float(cert["cert_sec"]),
        "p_obj_raw": float(sol["p_obj_raw"]),
        "d_obj_raw": float(sol["d_obj_raw"]),
        "r_p": float(sol["r_p"]),
        "r_d": float(sol["r_d"]),
        "dual_psd_l1": d_l1,
        "dual_affine_trace": d_tr,
        "best_certified_ub": float(cert["best_certified_ub"]),
        "primal_cert": {k: v for k, v in pc.items() if k != "y_strict"},
        "c3_trace_shares": cert["c3_trace_shares"],
        "top_dual_k_traces": cert["top_dual_k_traces"][:10],
    }
    if ref is not None:
        res["prior_reference"] = {"value": ref, "source": "Stage41 m1_wp1_1_c7_results.json"}
    print(
        "[%s] it=%d (%.1fs) P=%.9f D=%.9f | LB_strict=%.9f UB=%.9f | UB_l1=%.9f | min_eig_lb=%.3e"
        % (
            name, sol["iters"], sol["elapsed_sec"], sol["p_obj_raw"], sol["d_obj_raw"],
            pc["lb_strict_pd_cert"], cert["best_certified_ub"],
            d_l1["ub_psd_l1_cert"], pc["strict_certified_min_eig_lb"],
        ),
        flush=True,
    )
    return res


def polish(eng, sol, dual_maxiter=200, primal_delta=2e-6):
    sol_d = eng.polish_dual_al_lbfgs(sol, maxiter=dual_maxiter)
    y_rep, rep_info = eng.repair_primal_strict_pd(
        sol["y"], signed=sol["signed"], delta=primal_delta, maxiter=150
    )
    sol_d["y"] = y_rep
    cert = eng.certify_solution(sol_d)
    cert["primal_cert"].update(rep_info)
    return sol_d, cert


def main():
    t0 = time.time()
    out = {"theta_C7": THETA_C7, "theta_C7_cubed": THETA_C7 ** 3}
    save = {}

    print("=== qd-p4-w12 Las_2 positive (nonnegative) C7^n reproduction ===", flush=True)

    # n = 2 (49 vertices) calibration
    eng2 = C7FFTWedderburnEngine(2)
    aud2 = eng2.run_audit_0()
    out["C7_pow2"] = {"audit0": aud2, "n_vars": int(eng2.n_vars), "n_reps": int(eng2.n_reps),
                      "n_subblocks": int(eng2.n_subblocks)}
    s2 = eng2.solve_admm(signed=False, max_iters=1500, rho_init=5.0, tol=1e-9, log_every=250)
    s2p, c2 = polish(eng2, s2, dual_maxiter=180, primal_delta=1e-6)
    out["C7_pow2"]["C7_2_pos"] = summarize("C7_2_pos", s2p, c2, ref=10.01097889751517)
    save["C7_2_pos_y"] = s2p["y"]

    # n = 3 (343 vertices): 60 lossless Wedderburn blocks, 22,671 orbit vars
    eng3 = C7FFTWedderburnEngine(3)
    aud3 = eng3.run_audit_0()
    out["C7_pow3"] = {"audit0": aud3, "n_vars": int(eng3.n_vars), "n_reps": int(eng3.n_reps),
                      "n_subblocks": int(eng3.n_subblocks),
                      "max_subblock_dim": int(eng3.max_subblock_dim)}
    s3 = eng3.solve_admm(signed=False, max_iters=900, rho_init=5.0, tol=1e-8, log_every=100)
    s3p, c3 = polish(eng3, s3, dual_maxiter=220, primal_delta=2e-6)
    out["C7_pow3"]["C7_3_pos"] = summarize("C7_3_pos", s3p, c3, ref=34.02902673386468)
    save["C7_3_pos_y"] = s3p["y"]
    # dense full-block residual diagnostics at n=3 (lossless blocks max 159)
    out["C7_pow3"]["block_shapes"] = [
        int(np.shape(b)[0]) for b in eng3.W_anchor_blocks
    ] if hasattr(eng3, "W_anchor_blocks") else None

    np.savez_compressed(OUT_NPZ, **save)
    out["total_elapsed_sec"] = time.time() - t0
    os.makedirs(os.path.dirname(OUT_JSON), exist_ok=True)
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print("saved", OUT_JSON, "elapsed", out["total_elapsed_sec"], flush=True)


if __name__ == "__main__":
    main()
