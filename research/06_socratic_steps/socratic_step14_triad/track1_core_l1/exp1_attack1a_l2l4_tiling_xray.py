r"""Step 14 Track 1 — Exp 1 (Attack 1A):
  1. EXACT LP for Theorem 13.4 two-sided soft-tile tiling error:
       Delta_inf(S) = min_{g >= 0, g(0)=1, supp(g) subset {0} U Z(S)} max_z |(tilde_f0 * g)(z) - hat_g(0)/F_0^r|
     (and ALSO with Fourier-positivity hat_g >= 0 enforced!) across r = 2, 4, 6
     (M_H5, M_H5^2, M_H5^3, S41-11 ORIG & [2,6], exp5 r=4 minimax, Y6_neg, th_219 [0,3,10], trkC2_187 [3,7,13]).
     Tests directly whether 1 - Delta_inf(S) decays exponentially like gamma^r or saturates at O(1)!
  2. EXACT Anti-Mirage Test on L_2(g)^{3/2} / L_4(g)^{1/2} vs Theorem 13.2 (K=2 Core-L1):
     - Evaluates flat-g and adversarial L-BFGS minimization of L_2(g)^{3/2}/L_4(g)^{1/2} over g >= 0, g(0)=1!
     - Tests whether high-weight truncation (dropping wt <= k) or Bonami-Beckner noise T_rho rescues L2^{3/2}/L4^{1/2}!
     - Also tests exact K=2 Core-L1 optimum g* and X-rays the exact K=2 dual y*(xi)/w(xi) in [0, 2]!
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.optimize import linprog, minimize

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)
H7_1D = np.array([1.0, BETA0, 0.0, 0.0, 0.0, 0.0, BETA0], dtype=float)
MU_1D = H7_1D / VBAR7
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
CORE_W_1D = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=float)

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def gf7_rank_and_rref(A: np.ndarray) -> tuple[int, list[int], np.ndarray]:
    M = (A.copy() % Q).astype(np.int64)
    rows, cols = M.shape
    pivots = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        piv = -1
        for i in range(r, rows):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), -1, Q)
        M[r] = (M[r] * inv) % Q
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % Q
        pivots.append(c)
        r += 1
    return r, pivots, M


def pows_vec(r: int) -> np.ndarray:
    return np.array([Q ** (r - 1 - j) for j in range(r)], dtype=np.int64)


def build_soft_tile_and_core(M: np.ndarray) -> dict:
    """Exact soft tile f0 (sum=1, f0(0)=F0^r/7^r), tilde_f0 = (7^r/F0^r)*f0 (tilde_f0(0)=1),
    exact boolean hole set Z, and exact Core(V_S) frequencies + weights."""
    r = M.shape[0]
    shape = (Q,) * r
    N = Q**r
    pows = pows_vec(r)
    T = np.array(list(product((-1, 0, 1), repeat=r)), dtype=np.int64)
    wts = np.prod(MU_1D[T % Q], axis=1)

    a_dist = np.zeros(N, dtype=float)
    np.add.at(a_dist, (T % Q) @ pows, wts)
    b_dist = np.zeros(N, dtype=float)
    np.add.at(b_dist, ((T @ M.T) % Q) @ pows, wts)

    f0_hat = (fftn(a_dist.reshape(shape), workers=6) * fftn(b_dist.reshape(shape), workers=6)).real
    f0 = np.maximum(0.0, ifftn(f0_hat, workers=6).real).ravel()
    tilde_f0 = f0 * (float(N) / (F0**r))
    assert abs(tilde_f0[0] - 1.0) < 1e-11, f"tilde_f0[0]={tilde_f0[0]}"

    # Exact integer boolean mask S_mask
    MT = (T @ M.T) % Q
    _, uq = np.unique(MT @ pows, return_index=True)
    S_mask = np.zeros(N, dtype=bool)
    for i in uq:
        S_mask[((T + MT[i][None, :]) % Q) @ pows] = True
    Z_mask = ~S_mask

    # Core(V_S) coordinates and exact weights
    coords = np.array(list(product(range(Q), repeat=r)), dtype=np.int64)
    MT_xi = (coords @ M) % Q  # since row xi * M = (M^T xi)^T
    dual_words = np.hstack([coords, MT_xi])
    in_core = np.all((dual_words != 3) & (dual_words != 4), axis=1)
    in_core[0] = False
    core_idx = np.where(in_core)[0]
    core_coords = coords[core_idx]
    core_dual = dual_words[core_idx]
    core_w = np.prod(CORE_W_1D[core_dual], axis=1)
    core_ham_wt = np.sum(core_dual != 0, axis=1)
    # Cross-check exact Core-Sum identity & f0_hat match!
    assert abs(float(np.sum(core_w)) - (F0**r - 1.0)) < 1e-10
    assert float(np.max(np.abs(f0_hat.ravel()[core_idx] - core_w))) < 1e-11

    return {
        "r": r,
        "N": N,
        "pows": pows,
        "coords": coords,
        "f0": f0,
        "tilde_f0": tilde_f0,
        "Z_mask": Z_mask,
        "core_idx": core_idx,
        "core_coords": core_coords,
        "core_dual": core_dual,
        "core_w": core_w,
        "core_ham_wt": core_ham_wt,
    }


def solve_exact_k2_and_tiling_lp(data: dict, solve_tiling_lp: bool = True) -> dict:
    """Exact HiGHS LPs for:
      1. K=2 Core-L1 (Theorem 13.2) -> returns exact K2 value, primal g*, AND exact dual y*(xi)/w(xi)!
      2. Theorem 13.4 two-sided soft-tile tiling error Delta_inf(S) (both unconstrained g>=0 AND hat_g>=0!).
      3. Exact flat-g tiling error & L2/L4 ratio!
    Uses antipodal symmetry x <-> -x (halves variables & constraints cleanly!)."""
    r = data["r"]
    N = data["N"]
    pows = data["pows"]
    coords = data["coords"]
    Z_mask = data["Z_mask"]
    tilde_f0 = data["tilde_f0"]
    core_idx = data["core_idx"]
    core_w = data["core_w"]
    core_ham_wt = data["core_ham_wt"]
    F0r = F0**r

    neg_idx = ((-coords) % Q) @ pows
    pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
    pos_core_mask = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in core_idx], dtype=bool)
    pos_core_idx = core_idx[pos_core_mask]
    pos_core_w = core_w[pos_core_mask]
    pos_core_hwt = core_ham_wt[pos_core_mask]

    n_z = len(pos_z)
    n_c = len(pos_core_idx)
    cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)

    # C_cz[c, z] = 2 * cos(2pi <xi_c, z>/7), so hat_g(xi_c) = 1 + (C_cz @ g_pos)[c]
    C_cz = 2.0 * cos_tab[(coords[pos_core_idx] @ coords[pos_z].T) % Q]  # (n_c, n_z)

    # --- 1. Exact K=2 Core-L1 LP (Theorem 13.2) ---
    # min sum_{c in pos_core} 2 * w_c * t_c  s.t.  -t_c <= 1 + (C_cz g)_c <= t_c, g >= 0, t >= 0!
    # Wait: if n_z <= 1500 and n_c <= 1500, HiGHS solves directly in < 1s!
    k2_res = {}
    g_star_pos = None
    if n_z <= 2000 and n_c <= 1600:
        from scipy.sparse import bmat, csc_matrix, diags, eye

        C_sp = csc_matrix(C_cz)
        I_c = eye(n_c, format="csc")
        # Variables: [g (n_z), t (n_c)]
        # Constraints:
        #   C_cz g - t <= -1
        #  -C_cz g - t <=  1
        A_ub = bmat([[C_sp, -I_c], [-C_sp, -I_c]], format="csc")
        b_ub = np.concatenate([-np.ones(n_c), np.ones(n_c)])
        c_obj = np.concatenate([np.zeros(n_z), 2.0 * pos_core_w])
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
        assert res.success, f"K2 LP failed: {res.message}"
        L1_opt = float(res.fun)
        thp_k2 = F0r - L1_opt
        g_star_pos = res.x[:n_z]
        ghat_star = 1.0 + C_cz @ g_star_pos
        L2_star = float(2.0 * np.sum(pos_core_w * (ghat_star**2)))
        L4_star = float(2.0 * np.sum(pos_core_w * (ghat_star**4)))
        holder_star = (L2_star**1.5) / (L4_star**0.5) if L4_star > 0 else 0.0

        # Extract EXACT K=2 dual y*(xi)/w(xi) in [0, 2] from LP dual marginals!
        # Let lam_p >= 0 (dual of C g - t <= -1 -> in scipy marginals are <= 0 for <= constraints when minimizing!)
        marg = res.ineqlin.marginals
        lam_p = -marg[:n_c]  # >= 0
        lam_m = -marg[n_c:]  # >= 0
        # Dual relation: lam_p + lam_m = 2 w_c, and s_c = (lam_p - lam_m) / (2 w_c) in [-1, 1] => y/w = 1 + s_c in [0, 2]!
        s_dual = (lam_p - lam_m) / (2.0 * pos_core_w)
        y_over_w = 1.0 + s_dual  # in [0, 2]!
        # Verify dual feasibility: sum_c 2*(lam_p - lam_m) cos(xi_c, z) <= 0 on all Z!
        # Actually dual of min 2 w^T t s.t. C g - t <= -1, -C g - t <= 1 is:
        # max sum (lam_p - lam_m) s.t. C^T (lam_m - lam_p) >= 0 (i.e. sum s_c * 2 w_c cos <= 0 on Z) and lam_p + lam_m <= 2 w!
        # Wait: objective is sum(lam_p - lam_m) = sum 2 w_c s_c!
        # And the Schrijver dual W_hat(xi) = y(xi) = w(xi) * (1 - s_c) has W(z) = f0(z) - sum w s cos <= 0 on Z!
        # Check exact sign!
        dual_obj_chk = float(np.sum(lam_p - lam_m))
        # Wait: for C g - t <= -1 -> b_1 = -1, for -C g - t <= 1 -> b_2 = +1.
        # Primal obj = min -> dual is max b^T (-lam) = max (sum lam_p - sum lam_m)!
        assert abs(dual_obj_chk - L1_opt) < 1e-6, f"dual_obj_chk={dual_obj_chk} vs L1={L1_opt}"
        y_over_w_cert = 1.0 - s_dual  # = 2 * lam_m / (2 w_c) in [0, 2]!
        # Verify W(z) = (1/N) * (1 + sum_{pos_core} 2 y_c cos(xi_c, z)) <= 0 on Z?
        # Wait: sum_{pos_core} 2 w_c (1 - s_c) cos = (tilde_f0(z) - 1)*F0r/N? No:
        # 1 + sum_{pos_core} 2 w_c cos(xi_c, z) = N * f0(z) = 0 on Z!
        # So 1 + sum_{pos_core} 2 y_c cos(xi_c, z) = - sum_{pos_core} 2 w_c s_c cos(xi_c, z) = -(C^T (lam_p - lam_m))_z <= 0!
        # Wait: from dual constraint of g >= 0: C^T (-lam_p) + (-C)^T (-lam_m) <= 0 <=> C^T(lam_m - lam_p) <= 0 <=> -C^T(lam_p - lam_m) <= 0!
        W_on_Z = -(C_cz.T @ (lam_p - lam_m))
        max_W_on_Z = float(np.max(W_on_Z))
        assert max_W_on_Z <= 1e-6, f"W_on_Z violation: {max_W_on_Z}"

        # X-ray y*/w distribution: fraction at 0, strictly in (0,2), and at 2!
        frac_at_0 = float(np.mean(y_over_w_cert < 1e-4))
        frac_at_2 = float(np.mean(y_over_w_cert > 2.0 - 1e-4))
        frac_mid = 1.0 - frac_at_0 - frac_at_2
        # Mean y*/w by Hamming weight!
        by_hwt = {}
        for hw in sorted(set(int(x) for x in pos_core_hwt)):
            m = pos_core_hwt == hw
            by_hwt[str(hw)] = {
                "count": int(np.sum(m)),
                "mean_y_over_w": float(np.mean(y_over_w_cert[m])),
                "w_weighted_mean": float(np.sum(pos_core_w[m] * y_over_w_cert[m]) / np.sum(pos_core_w[m])),
            }

        k2_res = {
            "L1_opt": L1_opt,
            "L1_over_F0r": L1_opt / F0r,
            "thp_K2": thp_k2,
            "F_K2": thp_k2 / F0r,
            "F_K2_root": (thp_k2 / F0r) ** (1.0 / r),
            "g_star_sum": float(1.0 + 2.0 * np.sum(g_star_pos)),
            "g_star_nnz": int(np.sum(g_star_pos > 1e-7)),
            "L2_at_gstar": L2_star,
            "L4_at_gstar": L4_star,
            "L4_over_L2_at_gstar": L4_star / L2_star if L2_star > 0 else 0.0,
            "holder_at_gstar": holder_star,
            "holder_capture_frac": holder_star / L1_opt if L1_opt > 0 else 0.0,
            "dual_frac_at_0": frac_at_0,
            "dual_frac_mid": frac_mid,
            "dual_frac_at_2": frac_at_2,
            "dual_by_ham_wt": by_hwt,
        }

    # --- 2. EXACT Flat-g Analysis (Testing Our Analytic Anti-Mirage Prediction!) ---
    # Flat g: g(0) = 1, g(z) = F0^r / N on ALL z in Z(S)!
    g_flat = np.zeros(N, dtype=float)
    g_flat[0] = 1.0
    g_flat[Z_mask] = F0r / float(N)
    ghat_flat = fftn(g_flat.reshape((Q,) * r), workers=6).real.ravel()
    ghat_flat_c = ghat_flat[core_idx]
    L1_flat = float(np.sum(core_w * np.abs(ghat_flat_c)))
    L2_flat = float(np.sum(core_w * (ghat_flat_c**2)))
    L4_flat = float(np.sum(core_w * (ghat_flat_c**4)))
    holder_flat = (L2_flat**1.5) / (L4_flat**0.5) if L4_flat > 0 else 0.0
    conv_flat = ifftn(fftn(tilde_f0.reshape((Q,) * r), workers=6) * fftn(g_flat.reshape((Q,) * r), workers=6), workers=6).real.ravel()
    tiling_err_flat = float(np.max(np.abs(conv_flat - float(ghat_flat[0]) / F0r)))

    flat_res = {
        "hat_g0_over_F0r": float(ghat_flat[0]) / F0r,
        "L1_over_F0r": L1_flat / F0r,
        "holder_over_F0r": holder_flat / F0r,
        "max_abs_ghat_core": float(np.max(np.abs(ghat_flat_c))),
        "tiling_err_inf": tiling_err_flat,
        "one_minus_tiling_err": 1.0 - tiling_err_flat,
    }

    # --- 3. Adversarial L-BFGS Minimization of L_2(g)^{3/2} / L_4(g)^{1/2} over g >= 0, g(0)=1! ---
    # Parameterize g_pos = x^2 >= 0 to guarantee g >= 0 cleanly!
    # Also test high-weight truncation (keeping only core_ham_wt >= r) and Bonami-Beckner noise T_rho (rho=0.7)!
    adv_holder = {}
    if n_z <= 2000 and n_c <= 2000:
        for tag, w_eff in [
            ("all_core", pos_core_w),
            ("high_wt_ge_r", np.where(pos_core_hwt >= r, pos_core_w, 0.0)),
            ("noise_rho07", pos_core_w * (0.7 ** pos_core_hwt)),
        ]:
            sum_w_eff = float(2.0 * np.sum(w_eff))
            if sum_w_eff < 1e-9:
                continue

            def obj_and_grad(x: np.ndarray) -> tuple[float, np.ndarray]:
                g = x * x
                gh = 1.0 + C_cz @ g
                gh2 = gh * gh
                L2 = float(2.0 * np.sum(w_eff * gh2))
                L4 = float(2.0 * np.sum(w_eff * gh2 * gh2))
                val = (L2**1.5) / (L4**0.5)
                # d(val)/d(gh) = 3 * sqrt(L2/L4) * (2 w_eff gh) - (L2^{3/2}/L4^{3/2}) * (4 w_eff gh^3)
                dgh = (6.0 * math.sqrt(L2 / L4)) * (w_eff * gh) - (4.0 * (L2**1.5) / (L4**1.5)) * (w_eff * gh * gh2)
                dg = C_cz.T @ dgh
                return val, 2.0 * x * dg

            best_val = 1e30
            best_x = None
            inits = [np.full(n_z, math.sqrt(F0r / float(N))), np.full(n_z, math.sqrt(1.0 / max(1, n_z)))]
            if g_star_pos is not None:
                inits.append(np.sqrt(np.maximum(0.0, g_star_pos)))
            rng = np.random.default_rng(1401 + r)
            for _ in range(3):
                inits.append(rng.uniform(0.0, math.sqrt(2.0 * F0r / float(N)), size=n_z))
            for x0 in inits:
                opt = minimize(obj_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": 250, "ftol": 1e-12})
                if opt.fun < best_val:
                    best_val = float(opt.fun)
                    best_x = opt.x
            g_adv = best_x * best_x
            gh_adv = 1.0 + C_cz @ g_adv
            L1_at_adv = float(2.0 * np.sum(pos_core_w * np.abs(gh_adv)))
            adv_holder[tag] = {
                "sum_w_eff_over_F0r": sum_w_eff / F0r,
                "min_holder": best_val,
                "min_holder_over_F0r": best_val / F0r,
                "implied_F_ub": 1.0 - best_val / F0r,
                "implied_root_r": max(0.0, 1.0 - best_val / F0r) ** (1.0 / r),
                "true_L1_over_F0r_at_adv_g": L1_at_adv / F0r,
                "hat_g0_over_F0r": float(1.0 + 2.0 * np.sum(g_adv)) / F0r,
                "max_abs_ghat": float(np.max(np.abs(gh_adv))),
            }

    # --- 4. EXACT LP for Theorem 13.4 Two-Sided Soft-Tile Tiling Error Delta_inf(S)! ---
    # min t  s.t.  -t <= (tilde_f0 * g)(x) - hat_g(0)/F0r <= t  for all x in F_7^r (using even sym: 0 + pos_all!),
    #              g >= 0, g(0) = 1, supp(g) subset {0} U Z(S)!
    # Notice: (tilde_f0 * g)(x) - hat_g(0)/F0r = (1/F0r) * sum_{c in pos_core} 2 w_c cos(xi_c, x) * (1 + (C_cz g)_c)!
    # Wait: even simpler in physical space for r <= 4 (N <= 2401 -> 1201 even points, exact HiGHS in < 0.3s!)
    tiling_lp_res = {}
    if solve_tiling_lp and N <= 2500:
        pos_all = np.array([i for i in range(1, N) if i < int(neg_idx[i])], dtype=np.int64)
        eval_pts = np.concatenate([[0], pos_all])  # all representatives of F_7^r / {+-1}
        n_e = len(eval_pts)
        # Build convolution matrix K[x, z] = tilde_f0(x - z) + tilde_f0(x + z) - 2 / F0r
        # And constant RHS term from g(0) = 1: c0[x] = tilde_f0(x) - 1 / F0r
        # Wait: (tilde_f0 * g)(x) - hat_g(0)/F0r = (tilde_f0(x) - 1/F0r) + sum_{z in pos_z} g_z * (tilde_f0(x-z) + tilde_f0(x+z) - 2/F0r)
        ex = coords[eval_pts]  # (n_e, r)
        ez = coords[pos_z]     # (n_z, r)
        # Compute differences (x - z) and (x + z) mod 7
        diff_m = ((ex[:, None, :] - ez[None, :, :]) % Q) @ pows  # (n_e, n_z)
        diff_p = ((ex[:, None, :] + ez[None, :, :]) % Q) @ pows
        K_mat = tilde_f0[diff_m] + tilde_f0[diff_p] - (2.0 / F0r)
        c0_vec = tilde_f0[eval_pts] - (1.0 / F0r)

        # (a) Unconstrained g >= 0, g(0) = 1:
        # Variables: [g (n_z), t (1)]
        #  K g - t <= -c0
        # -K g - t <=  c0
        ones_col = -np.ones((n_e, 1), dtype=float)
        A_ub_t = np.vstack([np.hstack([K_mat, ones_col]), np.hstack([-K_mat, ones_col])])
        b_ub_t = np.concatenate([-c0_vec, c0_vec])
        c_t = np.zeros(n_z + 1, dtype=float)
        c_t[-1] = 1.0
        res_t = linprog(c_t, A_ub=A_ub_t, b_ub=b_ub_t, bounds=(0.0, None), method="highs")
        assert res_t.success
        delta_inf_uncon = float(res_t.fun)
        g_t_uncon = res_t.x[:n_z]

        # (b) With hat_g >= 0 (Bochner-positive primal!) added:
        # -2 * cos(xi, z) @ g <= 1 for all xi in eval_pts!
        C_all = -2.0 * cos_tab[(coords[eval_pts] @ ez.T) % Q]
        A_ub_tb = np.vstack([A_ub_t, np.hstack([C_all, np.zeros((n_e, 1))])])
        b_ub_tb = np.concatenate([b_ub_t, np.ones(n_e)])
        res_tb = linprog(c_t, A_ub=A_ub_tb, b_ub=b_ub_tb, bounds=(0.0, None), method="highs")
        assert res_tb.success
        delta_inf_boch = float(res_tb.fun)

        tiling_lp_res = {
            "delta_inf_uncon": delta_inf_uncon,
            "one_minus_delta_uncon": 1.0 - delta_inf_uncon,
            "root_r_uncon": (1.0 - delta_inf_uncon) ** (1.0 / r),
            "hat_g0_over_F0r_uncon": float(1.0 + 2.0 * np.sum(g_t_uncon)) / F0r,
            "delta_inf_bochner": delta_inf_boch,
            "one_minus_delta_bochner": 1.0 - delta_inf_boch,
            "root_r_bochner": (1.0 - delta_inf_boch) ** (1.0 / r),
        }

    return {
        "r": r,
        "n_holes": int(Z_mask.sum()),
        "n_pos_core": n_c,
        "K2_exact": k2_res,
        "flat_g": flat_res,
        "adv_holder": adv_holder,
        "tiling_lp_exact": tiling_lp_res,
    }


def main() -> None:
    t0 = time.perf_counter()
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M_H5_2 = np.kron(np.eye(2, dtype=np.int64), M_H5)
    M_H5_3 = np.kron(np.eye(3, dtype=np.int64), M_H5)

    # Load exact Step 12 Track B benchmarks (S41-11, exp5 r=4 minimax, Y6_neg, th_219 [0,3,10], trkC2_187 [3,7,13])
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
    M_219 = np.array(c219["M"], dtype=np.int64)
    H_219 = np.hstack([np.eye(6, dtype=np.int64), M_219, np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T]) % Q
    M_219_0310 = cut_M(H_219, [0, 3, 10])

    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    M_c2 = np.array(bmap["trkC2_187"]["M"], dtype=np.int64)
    H_c2 = np.hstack([np.eye(6, dtype=np.int64), M_c2, np.array(b3_map["WP41B_trkC2_187_r6"], dtype=np.int64).T]) % Q
    M_c2_3713 = cut_M(H_c2, [3, 7, 13])

    benchmarks = [
        ("M_H5_r2", M_H5),
        ("M_H5_oplus2_r4", M_H5_2),
        ("S41_11_ORIG_r4", M_opus),
        ("S41_11_Edm26_r4", M_opus_26),
        ("exp5_r4_minimax", M_exp5_r4),
        ("M_H5_oplus3_r6", M_H5_3),
        ("Y6_neg_r6", Y6_neg),
        ("trkC2_187_Edm_r6", M_c2_3713),
        ("th_219_Edm0310_r6", M_219_0310),
    ]

    out = {}
    for lab, M in benchmarks:
        t1 = time.perf_counter()
        data = build_soft_tile_and_core(M)
        res = solve_exact_k2_and_tiling_lp(data, solve_tiling_lp=(M.shape[0] <= 4))
        out[lab] = res
        print(f"\n=== {lab} (r={res['r']}, |Z|={res['n_holes']}, pos_core={res['n_pos_core']}, {time.perf_counter()-t1:.1f}s) ===", flush=True)
        if res["K2_exact"]:
            k2 = res["K2_exact"]
            print(
                f"  K=2 EXACT: F_K2={k2['F_K2']:.5f} (rt={k2['F_K2_root']:.5f}), L1/F0r={k2['L1_over_F0r']:.5f}, "
                f"holder@g*={100*k2['holder_capture_frac']:.1f}% (L4/L2={k2['L4_over_L2_at_gstar']:.2f}), "
                f"dual y*/w: {100*k2['dual_frac_at_0']:.1f}%@0 / {100*k2['dual_frac_mid']:.1f}% mid / {100*k2['dual_frac_at_2']:.1f}%@2",
                flush=True,
            )
        fl = res["flat_g"]
        print(
            f"  FLAT g: hat_g0/F0r={fl['hat_g0_over_F0r']:.4f}, L1/F0r={fl['L1_over_F0r']:.4f}, "
            f"holder/F0r={fl['holder_over_F0r']:.4f} (max|ghat|={fl['max_abs_ghat_core']:.2f}), "
            f"tiling_err_inf={fl['tiling_err_inf']:.5f} (1-err={fl['one_minus_tiling_err']:.5f})",
            flush=True,
        )
        if res["tiling_lp_exact"]:
            tl = res["tiling_lp_exact"]
            print(
                f"  THM 13.4 TILING LP EXACT: uncon Delta_inf={tl['delta_inf_uncon']:.5f} (1-D={tl['one_minus_delta_uncon']:.5f}, rt={tl['root_r_uncon']:.5f}) | "
                f"Bochner(hat_g>=0) Delta_inf={tl['delta_inf_bochner']:.5f} (1-D={tl['one_minus_delta_bochner']:.5f}, rt={tl['root_r_bochner']:.5f})",
                flush=True,
            )
        if res["adv_holder"]:
            for tag, ah in res["adv_holder"].items():
                print(
                    f"  ADV-MIN L2^(3/2)/L4^(1/2) [{tag:12s}]: min/F0r={ah['min_holder_over_F0r']:.5f} "
                    f"(implied F_ub={ah['implied_F_ub']:.5f}, rt={ah['implied_root_r']:.5f}) vs true L1/F0r={ah['true_L1_over_F0r_at_adv_g']:.4f} "
                    f"(max|ghat|={ah['max_abs_ghat']:.2f})",
                    flush=True,
                )

    out_path = OUT_DIR / "exp1_attack1a_l2l4_tiling_xray_out.json"
    with out_path.open("w") as f:
        json.dump({"elapsed_s": time.perf_counter() - t0, "results": out}, f, indent=2)
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
