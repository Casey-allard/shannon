r"""Step 15 — X-Ray 1: Scale-Free Negative-Part Identity (Theorem 15.1),
Nested Quadratic Energies (E_neg vs E_full+ vs E_signed vs E_unif),
Decomposition of E_p[(X_-) ^ 2], and Dual Anatomy of y*(xi) & psi*(z).
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)

TRACK1_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof")
OUT_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(TRACK1_DIR))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref


def xray_instance(label: str, M: np.ndarray) -> dict:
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
    f0 = data["f0"]

    neg_idx = ((-coords) % Q) @ pows
    pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
    pos_cm = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in core_idx], dtype=bool)
    pos_ci = core_idx[pos_cm]
    pos_cw = core_w[pos_cm]
    n_z = len(pos_z)
    n_c = len(pos_ci)
    nZ = int(np.sum(Z_mask))
    nCore = len(core_idx)

    cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)
    # C_cz[i, j] = 2 cos(2pi/7 <xi_i, z_j>) so for symmetric g_pos (each entry is g(z)=g(-z)),
    # hat_g(xi) = 1 + C_cz @ g_pos; for symmetric prob mu on Z (2 * sum(mu_pos) = 1),
    # hat_mu(xi) = C_cz @ mu_pos!
    C_cz = 2.0 * cos_tab[(coords[pos_ci] @ coords[pos_z].T) % Q]
    w2 = 2.0 * pos_cw  # sum(w2) = F0r - 1

    # Check exact hole identity: w2^T C_cz = -2 (since 2 * sum_{pos_c} w(xi) * 2 cos(...) = -2? Wait:
    # sum_{all Core} w(xi) cos(2pi/7 <xi, z>) = -1 => sum_{pos_c} 2 w(xi) cos(...) = -1 => w2^T (C_cz/2) = -1 => w2^T C_cz = -2!)
    hole_err = float(np.max(np.abs((w2 @ C_cz) + 2.0)))
    assert hole_err < 1e-11, f"Hole identity error: {hole_err}"

    # ------------------------------------------------------------------
    # 1. Exact Theorem 14.1 (Huber-L2) via L-BFGS-B on g_pos >= 0
    # ------------------------------------------------------------------
    def huber_obj_grad(g: np.ndarray) -> tuple[float, np.ndarray]:
        u = 1.0 + C_cz @ g
        phi = np.where(u <= 1.0, u * u, 2.0 * u - 1.0)
        dphi = np.where(u <= 1.0, 2.0 * u, 2.0)
        return float(np.sum(w2 * phi)), C_cz.T @ (w2 * dphi)

    g0 = np.full(n_z, F0r / float(N))
    opt_h = minimize(
        huber_obj_grad,
        g0,
        jac=True,
        method="L-BFGS-B",
        bounds=[(0.0, None)] * n_z,
        options={"maxiter": 2000, "ftol": 1e-15, "gtol": 1e-13},
    )
    g_opt = opt_h.x
    u_opt = 1.0 + C_cz @ g_opt
    V_huber = (F0r - 1.0) - float(opt_h.fun)
    y_pos = pos_cw * np.maximum(0.0, 1.0 - u_opt)
    M_mass = float(2.0 * np.sum(g_opt))
    mu_opt = g_opt / M_mass  # 2 * sum(mu_opt) = 1
    hat_mu = C_cz @ mu_opt
    A_neg_opt = float(np.sum(w2 * (np.maximum(0.0, -hat_mu) ** 2)))
    A_pos_opt = float(np.sum(w2 * (np.maximum(0.0, hat_mu) ** 2)))
    A_full_at_muopt = A_neg_opt + A_pos_opt

    # Verify Theorem 15.1 exact identity: V_huber == 1 / A_neg_opt!
    thm15_1_err = abs(V_huber - 1.0 / A_neg_opt) / V_huber
    assert thm15_1_err < 1e-7, f"Thm 15.1 mismatch on {label}: {V_huber} vs {1/A_neg_opt}"

    E_neg = (F0r - 1.0) * A_neg_opt

    # Decompose E_neg = E_p[(X_-) ^ 2] where X = (F0r - 1) * hat_mu, p = w2 / (F0r - 1)
    p_w = w2 / (F0r - 1.0)
    X_opt = (F0r - 1.0) * hat_mu
    neg_mask = X_opt < -1e-12
    pos_mask = X_opt > 1e-12
    zero_mask = ~(neg_mask | pos_mask)
    Pr_neg = float(np.sum(p_w[neg_mask]))
    Pr_pos = float(np.sum(p_w[pos_mask]))
    E_Xpos = float(np.sum(p_w * np.maximum(0.0, X_opt)))
    E_Xneg = float(np.sum(p_w * np.maximum(0.0, -X_opt)))
    assert abs((E_Xneg - E_Xpos) - 1.0) < 1e-10
    CS_neg_lb = (E_Xneg * E_Xneg) / Pr_neg
    Var_factor_neg = E_neg / CS_neg_lb
    E_Xpos2 = float(np.sum(p_w * (np.maximum(0.0, X_opt) ** 2)))

    # ------------------------------------------------------------------
    # 2. Full-L2 nonnegative mu: min_{mu in P(Z)} A(mu) via L-BFGS-B on g_pos >= 0
    #    max_{g_Z >= 0} (2 M - sum w * hat_gZ^2) = 1 / min_{mu in P(Z)} A(mu)!
    # ------------------------------------------------------------------
    def full_l2_obj_grad(g: np.ndarray) -> tuple[float, np.ndarray]:
        t = C_cz @ g
        # Minimize sum w2 * t^2 - 4 * sum(g) (since M = 2 * sum(g), so 2M = 4 * sum(g))
        val = float(np.sum(w2 * (t * t)) - 4.0 * np.sum(g))
        grad = 2.0 * (C_cz.T @ (w2 * t)) - 4.0
        return val, grad

    opt_f = minimize(
        full_l2_obj_grad,
        g_opt.copy(),
        jac=True,
        method="L-BFGS-B",
        bounds=[(0.0, None)] * n_z,
        options={"maxiter": 2000, "ftol": 1e-15, "gtol": 1e-13},
    )
    gf_opt = opt_f.x
    Mf = float(2.0 * np.sum(gf_opt))
    muf = gf_opt / Mf
    hat_muf = C_cz @ muf
    A_full_min = float(np.sum(w2 * (hat_muf * hat_muf)))
    V_full_pos = 1.0 / A_full_min
    E_full_pos = (F0r - 1.0) * A_full_min
    # Reconstruct signed dual y_full = w * (-M_f * hat_muf) (feasible: 1 + C^T y_full <= 0 on Z!)
    y_full_pos = pos_cw * (-Mf * hat_muf)
    min_yfull_over_w = float(np.min(y_full_pos / pos_cw))
    neg_yfull_wfrac = float(np.sum(p_w[y_full_pos < -1e-12]))

    # ------------------------------------------------------------------
    # 3. Signed mu (pure linear algebra!): min_{1^T mu = 1} A(mu)
    #    Equivalently: minimize (y^T D^{-1} y) s.t. 1 + C^T y = 0 on Z!
    #    Dual normal equations: (C^T W C) g_lin = 2 * 1  (with g_lin unconstrained in R^{n_z})!
    # ------------------------------------------------------------------
    # Wait: M_gram = C_cz^T diag(w2) C_cz (size n_z x n_z).
    # For n_z <= 2500, solve directly via lstsq / SVD (or CG if larger)!
    if n_z <= 2200:
        B_mat = np.sqrt(w2)[:, None] * C_cz  # (n_c, n_z)
        # Minimize ||B g||^2 - 4 * 1^T g <=> B^T B g = 2 * 1
        G_gram = B_mat.T @ B_mat
        rhs = np.full(n_z, 2.0)
        # Use pseudoinverse / regularized SVD to handle nullspace cleanly
        eigvals, eigvecs = np.linalg.eigh(G_gram)
        tol = max(1e-12 * float(eigvals[-1]), 1e-13)
        inv_ev = np.where(eigvals > tol, 1.0 / eigvals, 0.0)
        g_lin = eigvecs @ (inv_ev * (eigvecs.T @ rhs))
        # Check whether rhs is in range(G_gram)!
        res_lin = float(np.linalg.norm(G_gram @ g_lin - rhs) / np.linalg.norm(rhs))
        if res_lin < 1e-7:
            M_lin = float(2.0 * np.sum(g_lin))
            # V_signed = 2*M_lin - ||B g_lin||^2 = M_lin (since g^T G g = 2*1^T g = M_lin!)
            A_signed_min = 1.0 / M_lin
            E_signed = (F0r - 1.0) * A_signed_min
            hat_glin = C_cz @ g_lin
            y_lin_over_w = -hat_glin
            min_ylin_over_w = float(np.min(y_lin_over_w))
            neg_ylin_wfrac = float(np.sum(p_w[y_lin_over_w < -1e-12]))
            lin_rank = int(np.sum(eigvals > tol))
        else:
            # rhs not in range => 1 + C^T y = 0 on Z is INFEASIBLE (even signed)!
            E_signed = float("nan")
            min_ylin_over_w = float("nan")
            neg_ylin_wfrac = float("nan")
            lin_rank = int(np.sum(eigvals > tol))
    else:
        E_signed = float("nan")
        min_ylin_over_w = float("nan")
        neg_ylin_wfrac = float("nan")
        lin_rank = -1
        res_lin = float("nan")

    # ------------------------------------------------------------------
    # 4. Uniform mu on Z(S)
    # ------------------------------------------------------------------
    mu_unif = np.full(n_z, 1.0 / float(nZ))
    hat_unif = C_cz @ mu_unif
    E_unif_full = (F0r - 1.0) * float(np.sum(w2 * (hat_unif * hat_unif)))
    E_unif_neg = (F0r - 1.0) * float(np.sum(w2 * (np.maximum(0.0, -hat_unif) ** 2)))

    # ------------------------------------------------------------------
    # 5. Dual anatomy: psi*(z) on Z(S) and on tile Sigma = F_7^r \ Z(S)
    # ------------------------------------------------------------------
    # Full Fourier array of y*: y*(0)=1, y*(xi)=y*(-xi)=y_pos on Core
    y_full_fft = np.zeros(N, dtype=np.float64)
    y_full_fft[0] = 1.0
    y_full_fft[pos_ci] = y_pos
    y_full_fft[neg_idx[pos_ci]] = y_pos
    psi_star = np.fft.ifftn(y_full_fft.reshape((Q,) * r)).real.ravel()  # (1/7^r)(1 + sum y chi)
    psi_on_Z = psi_star[Z_mask]
    psi_on_T = psi_star[~Z_mask]
    frac_Z_zero = float(np.mean(np.abs(psi_on_Z) < 1e-8 / N))
    frac_Z_strict_neg = float(np.mean(psi_on_Z < -1e-8 / N))
    frac_T_neg = float(np.mean(psi_on_T < -1e-12))
    min_psi_T_ratio = float(np.min(psi_on_T) / psi_star[0])
    supp_mu_frac = float(np.mean(mu_opt > 1e-10 / n_z))

    # Check correlation of y*/w with w(xi) and with Hamming weight of xi in F_7^{2r}
    # Build full 2r-vector of pos_ci: (xi, xi @ M)
    xi_a = coords[pos_ci]
    xi_b = (xi_a @ M) % Q
    xi_2r = np.hstack([xi_a, xi_b])
    hwt = np.sum(xi_2r != 0, axis=1)
    y_over_w = y_pos / pos_cw
    corr_y_w = float(np.corrcoef(y_over_w, pos_cw)[0, 1]) if n_c > 2 else 0.0
    corr_y_hwt = float(np.corrcoef(y_over_w, hwt)[0, 1]) if n_c > 2 else 0.0

    rt_neg = E_neg ** (1.0 / r)
    rt_full = E_full_pos ** (1.0 / r)
    rt_signed = (E_signed ** (1.0 / r)) if (not math.isnan(E_signed) and E_signed > 0) else float("nan")
    rt_unif_neg = E_unif_neg ** (1.0 / r)

    print(
        f"  {label:20s} r={r} |Z|={nZ:5d} |C|={nCore:4d} (rk={lin_rank:4d}) | "
        f"E_neg={E_neg:6.3f} (rt={rt_neg:.4f}) E_full+={E_full_pos:6.3f} ({rt_full:.4f}) "
        f"E_sgn={E_signed:6.3f} ({rt_signed:.4f}) E_unif-={E_unif_neg:6.3f} ({rt_unif_neg:.4f}) | "
        f"Pr-={Pr_neg:.3f} E[X+]={E_Xpos:.3f} CS_lb={CS_neg_lb:.3f} VarF={Var_factor_neg:.3f} | "
        f"Z0%={100*frac_Z_zero:4.1f} supp={100*supp_mu_frac:4.1f}% T-={100*frac_T_neg:4.1f}% "
        f"min(y_lin/w)={min_ylin_over_w:+.2f}",
        flush=True,
    )
    return {
        "label": label,
        "r": r,
        "F0r": F0r,
        "nZ": nZ,
        "nCore": nCore,
        "lin_rank": lin_rank,
        "res_lin": res_lin,
        "thm15_1_err": thm15_1_err,
        "E_neg": E_neg,
        "rt_neg": rt_neg,
        "E_full_pos": E_full_pos,
        "rt_full_pos": rt_full,
        "E_signed": E_signed,
        "rt_signed": rt_signed,
        "E_unif_full": E_unif_full,
        "E_unif_neg": E_unif_neg,
        "rt_unif_neg": rt_unif_neg,
        "Pr_neg": Pr_neg,
        "Pr_pos": Pr_pos,
        "E_Xpos": E_Xpos,
        "E_Xneg": E_Xneg,
        "CS_neg_lb": CS_neg_lb,
        "Var_factor_neg": Var_factor_neg,
        "E_Xpos2_over_Xneg2": E_Xpos2 / E_neg,
        "min_yfull_over_w": min_yfull_over_w,
        "neg_yfull_wfrac": neg_yfull_wfrac,
        "min_ylin_over_w": min_ylin_over_w,
        "neg_ylin_wfrac": neg_ylin_wfrac,
        "frac_Z_zero": frac_Z_zero,
        "frac_Z_strict_neg": frac_Z_strict_neg,
        "supp_mu_frac": supp_mu_frac,
        "frac_T_neg": frac_T_neg,
        "min_psi_T_ratio": min_psi_T_ratio,
        "corr_y_w": corr_y_w,
        "corr_y_hwt": corr_y_hwt,
        "elapsed_s": time.perf_counter() - t0,
    }


def main() -> None:
    print("=== STEP 15 X-RAY 1: SCALE-FREE THM 15.1 & NESTED QUADRATIC ENERGIES ===", flush=True)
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
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track2_z4_decider/r6_all_candidates.json") as f:
        j_r6 = json.load(f)
    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}

    def cut_M(H: np.ndarray, I3: list[int]) -> np.ndarray:
        n = H.shape[1]
        S = [c for c in range(n) if c not in set(I3)]
        rk, pivs, rref = gf7_rank_and_rref(H[:, S])
        assert rk == H.shape[0]
        other = [j for j in range(len(S)) if j not in set(pivs)]
        return (rref[:, other]) % Q

    def negacyc(row: list[int]) -> np.ndarray:
        r = len(row)
        M = np.zeros((r, r), dtype=np.int64)
        cur = np.array(row, dtype=np.int64) % Q
        for i in range(r):
            M[i] = cur
            nxt = np.empty(r, dtype=np.int64)
            nxt[0] = (-cur[-1]) % Q
            nxt[1:] = cur[:-1]
            cur = nxt
        return M

    M_s41 = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64) % Q
    H_s41 = np.hstack([np.eye(4, dtype=np.int64), M_s41, np.array(b3_map["S41_11_Opus_r4"], dtype=np.int64).T]) % Q
    M_s41_edm = cut_M(H_s41, [2, 6])
    H_exp5_r4 = np.array(j_exp5["r4_minimax_champ"]["H"], dtype=np.int64) % Q
    M_exp5_r4 = cut_M(H_exp5_r4, j_exp5["r4_minimax_champ"]["info"]["best_I3"])

    M_y5 = negacyc([3, 6, 6, 0, 6])
    M_y6 = negacyc([3, 6, 6, 0, 6, 0])

    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    H_th219 = np.hstack([np.eye(6, dtype=np.int64), np.array(c219["M"], dtype=np.int64), np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T]) % Q
    M_th219_edm = cut_M(H_th219, [0, 3, 10])

    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    H_trkc = np.hstack([np.eye(6, dtype=np.int64), np.array(bmap["trkC2_187"]["M"], dtype=np.int64), np.array(b3_map["WP41B_trkC2_187_r6"], dtype=np.int64).T]) % Q
    M_trkc_edm = cut_M(H_trkc, [3, 7, 13])

    H_exp5_r6 = np.array(j_exp5["r6_minimax_champ"]["best_H"], dtype=np.int64) % Q
    M_exp5_r6 = cut_M(H_exp5_r6, j_exp5["r6_minimax_champ"]["certs"][0]["I3"])

    r6_by_name = {c["name"]: np.array(c["M"], dtype=np.int64) % Q for c in j_r6}

    cases = [
        ("M_H5_r2", M_H5),
        ("M_H5_oplus2_r4", M_H5_2),
        ("S41_11_ORIG_r4", M_s41),
        ("S41_11_Edm26_r4", M_s41_edm),
        ("exp5_r4_minimax", M_exp5_r4),
        ("Y5_neg_r5", M_y5),
        ("Y6_neg_r6", M_y6),
        ("trkC2_187_Edm_r6", M_trkc_edm),
        ("th_219_Edm0310_r6", M_th219_edm),
        ("exp5_r6_minimax", M_exp5_r6),
        ("F3_neg_r6", r6_by_name["F3_neg(3,-1,0,-1,0,0)"]),
        ("SA_Y5twin_bal_r6", r6_by_name["SA_Y5twin_balanced"]),
        ("SA_Y5twin_maxR2_r6", r6_by_name["SA_Y5twin_det1150_maxR2"]),
    ]

    results = {}
    for label, M in cases:
        results[label] = xray_instance(label, M)

    out_path = OUT_DIR / "xray1_scale_free_and_anatomy_out.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
