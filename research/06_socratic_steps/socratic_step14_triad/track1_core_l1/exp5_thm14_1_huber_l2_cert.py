r"""Step 14 Track 1 — Exp 5: Exact Primal-Dual Verification & Scaling Benchmark of
THEOREM 14.1 (Exact One-Sided Huber-L2 Duality & Pure-L2 Cauchy-Schwarz Schrijver Bound):

  V_{L2}^+(S) := min_{y >= 0, 1 + sum y(xi) chi_xi(z) <= 0 on Z(S)} sum_{Core} y(xi)^2 / w(xi)
               = (F_0^r - 1) - min_{g >= 0, g(0)=1, supp(g) subset {0} U Z(S)} sum_{Core} w(xi) phi(hat_g(xi)),

where phi(u) = u^2 for u <= 1, and phi(u) = 2u - 1 for u > 1 (C^1 convex one-sided Huber!),
and unconditionally:
  vartheta'(G_S) <= vartheta'_Core(G_S) <= 1 + sqrt((F_0^r - 1) * V_{L2}^+(S))!

Also verifies exact dual feasibility (max_{z in Z} W(z) <= 1e-11) of the reconstructed
nonnegative Core dual y*(xi) = w(xi) * max(0, 1 - hat_g*(xi)) >= 0, AND directly measures
both the exact Huber-L2 Schrijver bound (1 + sum y*) AND the Cauchy-Schwarz bound
1 + sqrt((F_0^r - 1) * V_{L2}^+) across r = 2, 4, 6!
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")

import sys
sys.path.insert(0, str(OUT_DIR))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref


def solve_thm14_1(label: str, M: np.ndarray) -> dict:
    t0 = time.perf_counter()
    data = build_soft_tile_and_core(M)
    r = data["r"]
    N = data["N"]
    F0r = F0**r
    coords = data["coords"]
    pows = data["pows"]
    Z_mask = data["Z_mask"]
    core_idx = data["core_idx"]
    core_w = data["core_w"]

    neg_idx = ((-coords) % Q) @ pows
    pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
    pos_cm = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in core_idx], dtype=bool)
    pos_ci = core_idx[pos_cm]
    pos_cw = core_w[pos_cm]
    n_z = len(pos_z)

    cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)
    C_cz = 2.0 * cos_tab[(coords[pos_ci] @ coords[pos_z].T) % Q]  # (n_c, n_z)
    w2 = 2.0 * pos_cw

    # Minimize sum_{Core} w(xi) phi(hat_g(xi)) over g_pos >= 0
    # where phi(u) = u^2 (u <= 1), 2u - 1 (u > 1), phi'(u) = 2u (u <= 1), 2 (u > 1)!
    def huber_obj_grad(g: np.ndarray) -> tuple[float, np.ndarray]:
        u = 1.0 + C_cz @ g
        phi = np.where(u <= 1.0, u * u, 2.0 * u - 1.0)
        dphi = np.where(u <= 1.0, 2.0 * u, 2.0)
        val = float(np.sum(w2 * phi))
        grad = C_cz.T @ (w2 * dphi)
        return val, grad

    g0 = np.full(n_z, F0r / float(N))
    opt = minimize(
        huber_obj_grad,
        g0,
        jac=True,
        method="L-BFGS-B",
        bounds=[(0.0, None)] * n_z,
        options={"maxiter": 1200, "ftol": 1e-15, "gtol": 1e-12},
    )
    g_opt = opt.x
    u_opt = 1.0 + C_cz @ g_opt
    phi_min = float(opt.fun)
    V_primal = (F0r - 1.0) - phi_min

    # Reconstruct exact KKT dual y*(xi) = w(xi) * max(0, 1 - hat_g*(xi)) >= 0!
    y_pos = pos_cw * np.maximum(0.0, 1.0 - u_opt)
    V_dual_raw = float(np.sum(2.0 * (y_pos * y_pos) / pos_cw))
    # Verify Schrijver feasibility: W(z) = 1 + (C_cz^T y_pos)_z <= 0 on ALL z in Z(S)!
    W_on_Z = 1.0 + (C_cz.T @ y_pos)
    max_W_Z = float(np.max(W_on_Z))
    # Zero-trust certified feasible dual y_cert = y_pos / (1 - max(0, max_W_Z))?
    # Wait: if max_W_Z > 0 (tiny numerical residual eps), scaling y_cert = y_pos / (1 - eps) shifts 1 + C^T y_cert = (1 - eps + C^T y)/(1-eps) <= 0!
    # Wait: check! If 1 + C^T y <= eps < 1, then C^T y <= -(1 - eps), so C^T (y / (1 - eps)) <= -1 => 1 + C^T y_cert <= 0! EXACT!
    eps_z = max(0.0, max_W_Z)
    assert eps_z < 1e-4, f"Dual residual too large on {label}: eps_z={eps_z}"
    y_cert = y_pos / (1.0 - eps_z)
    W_cert_max = float(np.max(1.0 + (C_cz.T @ y_cert)))
    assert W_cert_max <= 1e-10
    V_dual_cert = float(np.sum(2.0 * (y_cert * y_cert) / pos_cw))
    duality_gap = abs(V_dual_cert - V_primal)

    # TWO rigorous certified Schrijver upper bounds from y_cert >= 0:
    # (1) Direct L1 sum of the Huber-L2 dual y_cert: 1 + sum_{Core} y_cert(xi) >= vartheta'(G_S)
    ub_direct_y = 1.0 + float(np.sum(2.0 * y_cert))
    # (2) Pure Cauchy-Schwarz bound of Theorem 14.1: 1 + sqrt((F_0^r - 1) * V_dual_cert) >= ub_direct_y >= vartheta'(G_S)!
    ub_cs_thm14_1 = 1.0 + math.sqrt((F0r - 1.0) * V_dual_cert)
    assert ub_cs_thm14_1 >= ub_direct_y - 1e-10

    print(
        f"  {label:20s} (r={r}, {time.perf_counter()-t0:.1f}s): gap={duality_gap:.2e}, maxW_Z={max_W_Z:.2e} | "
        f"phi_min/F0r={phi_min/F0r:.5f}, V_L2+/F0r={V_dual_cert/F0r:.5f} | "
        f"Thm14.1 CS F_ub={ub_cs_thm14_1/F0r:.5f} (rt={(ub_cs_thm14_1/F0r)**(1/r):.5f}) | "
        f"Direct y* F_ub={ub_direct_y/F0r:.5f} (rt={(ub_direct_y/F0r)**(1/r):.5f}), max(y*/w)={float(np.max(y_cert/pos_cw)):.3f}",
        flush=True,
    )
    return {
        "r": r,
        "F0r": F0r,
        "phi_min": phi_min,
        "phi_min_over_F0r": phi_min / F0r,
        "V_primal": V_primal,
        "V_dual_cert": V_dual_cert,
        "duality_gap": duality_gap,
        "max_W_on_Z_raw": max_W_Z,
        "ub_cs_thm14_1": ub_cs_thm14_1,
        "F_cs_thm14_1": ub_cs_thm14_1 / F0r,
        "rt_cs_thm14_1": (ub_cs_thm14_1 / F0r) ** (1.0 / r),
        "ub_direct_y": ub_direct_y,
        "F_direct_y": ub_direct_y / F0r,
        "rt_direct_y": (ub_direct_y / F0r) ** (1.0 / r),
        "max_y_over_w": float(np.max(y_cert / pos_cw)),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== THEOREM 14.1 EXACT HUBER-L2 DUALITY & SCHRIJVER BOUND BENCHMARK ===", flush=True)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M_H5_2 = np.kron(np.eye(2, dtype=np.int64), M_H5)

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41_fmax6_census_out.json") as f:
        j41 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp43_3block_fusion_out.json") as f:
        j43 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41d_th219_climb_out.json") as f:
        j41d = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41b_fmax6_ascent_out.json") as f:
        j41b = json.load(f)
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp5_fast_adversarial_r4_r6_and_bridges_out.json") as f:
        j_exp5 = json.load(f)
    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}

    def cut_M(H: np.ndarray, I3: list[int]) -> np.ndarray:
        n = H.shape[1]
        S = [c for c in range(n) if c not in set(I3)]
        rk, pivs, rref = gf7_rank_and_rref(H[:, S])
        assert rk == H.shape[0]
        other = [j for j in range(len(S)) if j not in set(pivs)]
        return rref[:, other] % Q

    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64)
    H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, np.array(b3_map["S41_11_Opus_r4"], dtype=np.int64).T]) % Q
    M_opus_26 = cut_M(H_opus, [2, 6])
    H_exp5_r4 = np.array(j_exp5["r4_minimax_champ"]["H"], dtype=np.int64)
    M_exp5_r4 = cut_M(H_exp5_r4, j_exp5["r4_minimax_champ"]["info"]["best_I3"])
    row6 = [3, -1, -1, 0, -1, 0]
    Y6_neg = np.array([[((1 if j >= i else -1) * row6[(j - i) % 6]) % Q for j in range(6)] for i in range(6)], dtype=np.int64)
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    H_219 = np.hstack([np.eye(6, dtype=np.int64), np.array(c219["M"], dtype=np.int64), np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T]) % Q
    M_219_0310 = cut_M(H_219, [0, 3, 10])
    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    H_c2 = np.hstack([np.eye(6, dtype=np.int64), np.array(bmap["trkC2_187"]["M"], dtype=np.int64), np.array(b3_map["WP41B_trkC2_187_r6"], dtype=np.int64).T]) % Q
    M_c2_3713 = cut_M(H_c2, [3, 7, 13])

    out = {}
    for lab, M in [
        ("M_H5_r2", M_H5),
        ("M_H5_oplus2_r4", M_H5_2),
        ("S41_11_ORIG_r4", M_opus),
        ("S41_11_Edm26_r4", M_opus_26),
        ("exp5_r4_minimax", M_exp5_r4),
        ("Y6_neg_r6", Y6_neg),
        ("trkC2_187_Edm_r6", M_c2_3713),
        ("th_219_Edm0310_r6", M_219_0310),
    ]:
        out[lab] = solve_thm14_1(lab, M)

    out_path = OUT_DIR / "exp5_thm14_1_huber_l2_cert_out.json"
    with out_path.open("w") as f:
        json.dump({"elapsed_s": time.perf_counter() - t0, "results": out}, f, indent=2)
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
