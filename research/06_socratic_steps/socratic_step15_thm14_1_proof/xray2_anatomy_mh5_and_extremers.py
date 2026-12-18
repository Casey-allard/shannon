r"""Step 15 — X-Ray 2: Exact Closed-Form Anatomy of M_H5's Nonnegative Zero-on-Z Dual psi*(z)
and Structural Dissection of Optimal Primal mu*(z) & Dual y*(xi) on r=2,4,5,6 Extremizers.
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
sys.path.insert(0, str(TRACK1_DIR))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref


def solve_huber_full(M: np.ndarray):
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
    cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)
    C_cz = 2.0 * cos_tab[(coords[pos_ci] @ coords[pos_z].T) % Q]
    w2 = 2.0 * pos_cw

    def huber_obj_grad(g: np.ndarray):
        u = 1.0 + C_cz @ g
        phi = np.where(u <= 1.0, u * u, 2.0 * u - 1.0)
        dphi = np.where(u <= 1.0, 2.0 * u, 2.0)
        return float(np.sum(w2 * phi)), C_cz.T @ (w2 * dphi)

    g0 = np.full(len(pos_z), F0r / float(N))
    opt = minimize(
        huber_obj_grad,
        g0,
        jac=True,
        method="L-BFGS-B",
        bounds=[(0.0, None)] * len(pos_z),
        options={"maxiter": 3000, "ftol": 1e-16, "gtol": 1e-14},
    )
    g_opt = opt.x
    u_opt = 1.0 + C_cz @ g_opt
    y_pos = pos_cw * np.maximum(0.0, 1.0 - u_opt)
    M_mass = float(2.0 * np.sum(g_opt))
    mu_pos = g_opt / M_mass
    hat_mu = C_cz @ mu_pos

    y_full = np.zeros(N, dtype=np.float64)
    y_full[0] = 1.0
    y_full[pos_ci] = y_pos
    y_full[neg_idx[pos_ci]] = y_pos
    psi_star = np.fft.ifftn(y_full.reshape((Q,) * r)).real.ravel()
    return data, pos_z, pos_ci, pos_cw, y_pos, mu_pos, hat_mu, psi_star, (F0r - 1.0) - float(opt.fun)


def inspect_mh5():
    print("=== 1. EXACT ANATOMY OF M_H5 (r=2) ===")
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    data, pos_z, pos_ci, pos_cw, y_pos, mu_pos, hat_mu, psi_star, V = solve_huber_full(M_H5)
    coords = data["coords"]
    f0 = data["f0"]
    Z_mask = data["Z_mask"]
    F0r = F0**2

    print(f"F0^2 = {F0r:.10f}, V_L2+ = {V:.10f}, 1+sum(y*) = {1 + 2*np.sum(y_pos):.10f}")
    print("\nCore modes (5 antipodal pairs):")
    print("  xi_2r = (a0,a1 | b0,b1)      (w1,w2)    w(xi)       y*(xi)      y*/w        hat_mu*")
    for i in range(len(pos_ci)):
        xa = coords[pos_ci[i]]
        xb = (xa @ M_H5) % Q
        v2r = np.concatenate([xa, xb])
        w1 = int(np.sum((v2r == 1) | (v2r == 6)))
        w2 = int(np.sum((v2r == 2) | (v2r == 5)))
        print(
            f"  ({xa[0]},{xa[1]} | {xb[0]},{xb[1]})              ({w1},{w2})   "
            f"{pos_cw[i]:.8f}  {y_pos[i]:.8f}  {y_pos[i]/pos_cw[i]:+.8f}  {hat_mu[i]:+.8f}"
        )

    print("\nHoles Z(M_H5) (4 antipodal pairs):")
    for j in range(len(pos_z)):
        z = coords[pos_z[j]]
        print(f"  z=({z[0]},{z[1]}): mu*(z)={mu_pos[j]:.8f}, 49*psi*(z)={49*psi_star[pos_z[j]]:+.3e}")

    # Group all 49 points of F_7^2 by (49*f0(z), 49*psi*(z))!
    print("\nTile Sigma(M_H5) values: 49*f0(z) vs 49*psi*(z) vs ratio psi*/f0 (grouped):")
    rows = []
    for idx in range(49):
        z = coords[idx]
        rows.append((int(Z_mask[idx]), round(49 * f0[idx], 7), round(49 * psi_star[idx], 7), tuple(int(x) for x in z)))
    by_val = {}
    for is_z, fv, pv, zt in rows:
        key = (is_z, fv, pv)
        by_val.setdefault(key, []).append(zt)
    for (is_z, fv, pv), pts in sorted(by_val.items(), key=lambda kv: (-kv[0][1], -kv[0][2])):
        ratio = pv / fv if fv > 1e-12 else 0.0
        print(f"  Z={is_z} count={len(pts):2d} | 49*f0={fv:10.7f}  49*psi*={pv:10.7f}  psi*/f0={ratio:8.5f}  sample={pts[:3]}")

    # Check if psi* is a pushforward of a NONNEGATIVE distribution on {-1,0,1}^4!
    # Wait: how many preimages in {-1,0,1}^4 does each z in Sigma have?
    from itertools import product
    H5 = np.hstack([np.eye(2, dtype=np.int64), M_H5])
    preim = {}
    for a in product([-1, 0, 1], repeat=4):
        z = tuple(int(x) for x in (H5 @ np.array(a)) % Q)
        preim.setdefault(z, []).append(a)
    print("\nPreimage multiplicity in {-1,0,1}^4 vs 49*psi*(z) on M_H5:")
    for (is_z, fv, pv), pts in sorted(by_val.items(), key=lambda kv: (-kv[0][1], -kv[0][2])):
        if is_z:
            continue
        sample = pts[0]
        p_list = preim.get(sample, [])
        wts = sorted(int(sum(abs(x) for x in a)) for a in p_list)
        print(f"  z={sample}: #preim={len(p_list)}, L1_wts={wts}, 49*f0={fv:.7f}, 49*psi*={pv:.7f}, diff={pv-fv:+.7f}")

    # Check EXACT linear algebra: what is the subspace of ALL zero-+-3, zero-on-Z functions on M_H5?
    # There are 5 pairs of Core + constant (dim 6), and 4 pairs of holes (4 eqs) => dim = 2 (1-parameter affine family!).
    # Wait: let's check the EXACT nullspace of C_cz on M_H5!
    cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)
    C_cz = 2.0 * cos_tab[(coords[pos_ci] @ coords[pos_z].T) % Q]
    U, S, Vt = np.linalg.svd(C_cz.T)
    print("\nSingular values of C_cz^T (4 holes x 5 Core pairs) on M_H5:", np.round(S, 8))
    # Nullspace of C_cz^T (dim 5 - 3 = 2!!): vectors d in R^5 with C_cz^T d = 0 (vanish identically on all 8 holes!)
    null_vecs = Vt[S.shape[0] - 1 :] if S[-1] < 1e-10 else Vt[len(S) :]
    # More reliably, take all rows of Vt with S < 1e-10 (plus remaining rows)
    rk = int(np.sum(S > 1e-10))
    null_vecs = Vt[rk:]
    print(f"Rank of C_cz^T = {rk}, nullity = {null_vecs.shape[0]} (exact zero-on-Z, zero-+-3, zero-mean waves!):")
    for k in range(null_vecs.shape[0]):
        d = null_vecs[k]
        # Make sum(d) >= 0
        if np.sum(d) < 0:
            d = -d
        print(f"  null_vec[{k}] (sum={2*np.sum(d):+.6f}): {np.round(d, 6)}")
        print(f"    d / w: {np.round(d / pos_cw, 6)}")
        # Look at its inverse FFT in primal space F_7^2!
        df = np.zeros(49)
        df[pos_ci] = d
        df[((-coords[pos_ci]) % Q) @ data["pows"]] = d
        wave = np.fft.ifftn(df.reshape(7, 7)).real.ravel()
        print(f"    max|wave on Z| = {np.max(np.abs(wave[Z_mask])):.2e}, wave(0)*49 = {49*wave[0]:+.6f}, min_T*49 = {49*np.min(wave[~Z_mask]):+.6f}")


def inspect_extremizers():
    print("\n=== 2. STRUCTURAL ANATOMY OF OPTIMAL mu* AND y* ON r=4,5,6 ===")
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41_fmax6_census_out.json") as f:
        j41 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp43_3block_fusion_out.json") as f:
        j43 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41d_th219_climb_out.json") as f:
        j41d = json.load(f)
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp5_fast_adversarial_r4_r6_and_bridges_out.json") as f:
        j_exp5 = json.load(f)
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
    M_th219_orig = np.array(c219["M"], dtype=np.int64) % Q
    H_th219 = np.hstack([np.eye(6, dtype=np.int64), M_th219_orig, np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T]) % Q
    M_th219_edm = cut_M(H_th219, [0, 3, 10])

    for label, M in [
        ("S41_11_ORIG_r4", M_s41),
        ("S41_11_Edm26_r4", M_s41_edm),
        ("exp5_r4_minimax", M_exp5_r4),
        ("Y5_neg_r5", M_y5),
        ("Y6_neg_r6", M_y6),
        ("th_219_Edm0310_r6", M_th219_edm),
    ]:
        data, pos_z, pos_ci, pos_cw, y_pos, mu_pos, hat_mu, psi_star, V = solve_huber_full(M)
        r = data["r"]
        coords = data["coords"]
        F0r = F0**r
        E_neg = (F0r - 1.0) / V

        # Support of mu*
        supp_mask = mu_pos > 1e-7 / len(pos_z)
        supp_pts = coords[pos_z[supp_mask]]
        rk_supp, _, _ = gf7_rank_and_rref(supp_pts.T) if len(supp_pts) > 0 else (0, [], None)

        # Entropy / effective support size of mu* (exp(H(mu*))) vs |Z|
        p_full = np.concatenate([mu_pos, mu_pos])
        p_nz = p_full[p_full > 1e-15]
        eff_supp = math.exp(-float(np.sum(p_nz * np.log(p_nz))))
        l2_inv_supp = 1.0 / float(np.sum(p_full * p_full))

        # Check how y*/w depends on (w1, w2) of xi in F_7^{2r}
        xi_a = coords[pos_ci]
        xi_b = (xi_a @ M) % Q
        v2r = np.hstack([xi_a, xi_b])
        w1 = np.sum((v2r == 1) | (v2r == 6), axis=1)
        w2 = np.sum((v2r == 2) | (v2r == 5), axis=1)
        y_over_w = y_pos / pos_cw

        # Weighted mean of y*/w conditioned on (w1, w2) and overall weighted R^2 of (w1, w2) predictor!
        w2_wt = 2.0 * pos_cw
        ybar = float(np.sum(w2_wt * y_over_w) / np.sum(w2_wt))
        tot_ss = float(np.sum(w2_wt * ((y_over_w - ybar) ** 2)))
        # Group by (w1, w2)
        pred_w12 = np.zeros_like(y_over_w)
        for pair in set(zip(w1.tolist(), w2.tolist())):
            m = (w1 == pair[0]) & (w2 == pair[1])
            pred_w12[m] = float(np.sum(w2_wt[m] * y_over_w[m]) / np.sum(w2_wt[m]))
        r2_w12 = 1.0 - float(np.sum(w2_wt * ((y_over_w - pred_w12) ** 2))) / max(tot_ss, 1e-15)

        # Also check weighted mean of y*/w for low vs high Hamming weight!
        hwt = w1 + w2
        med_h = float(np.median(hwt))
        low_h_y = float(np.sum(w2_wt[hwt <= med_h] * y_over_w[hwt <= med_h]) / np.sum(w2_wt[hwt <= med_h]))
        high_h_y = float(np.sum(w2_wt[hwt > med_h] * y_over_w[hwt > med_h]) / np.sum(w2_wt[hwt > med_h]))

        # Check weighted mean of hat_mu* on low vs high Hamming weight!
        low_h_mu = float(np.sum(w2_wt[hwt <= med_h] * hat_mu[hwt <= med_h]) / np.sum(w2_wt[hwt <= med_h]))
        high_h_mu = float(np.sum(w2_wt[hwt > med_h] * hat_mu[hwt > med_h]) / np.sum(w2_wt[hwt > med_h]))

        # Check if y*/w == 0 occurs preferentially at low or high w(xi)
        zero_y = y_over_w < 1e-6
        w_zero_frac = float(np.sum(w2_wt[zero_y]) / np.sum(w2_wt))
        mean_h_zero = float(np.mean(hwt[zero_y])) if np.any(zero_y) else float("nan")
        mean_h_pos = float(np.mean(hwt[~zero_y]))

        print(
            f"  {label:18s} r={r} E_neg={E_neg:.4f} | supp={2*int(np.sum(supp_mask)):4d}/{2*len(pos_z):4d} "
            f"(rk={rk_supp}/{r}, eff={eff_supp:6.1f}, 1/L2={l2_inv_supp:6.1f}) | "
            f"y*/w[lowH/hiH]=[{low_h_y:.3f}/{high_h_y:.3f}] R2(w1,w2)={r2_w12:.3f} | "
            f"y*=0 wfrac={w_zero_frac:.3f} (h0={mean_h_zero:.2f} vs h+={mean_h_pos:.2f})"
        )


if __name__ == "__main__":
    inspect_mh5()
    inspect_extremizers()
