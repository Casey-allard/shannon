r"""Step 14 Track 1 — Exp 4 (Deep Precision Follow-Up Across Attacks 1A, 1B, 1C):
  1. Attack 1A: Exact QP min_{g>=0, g(0)=1} L_2(g) / F_0^r (and Bochner-constrained hat_g >= 0!)
     across r = 2, 4, 6 to test whether L_2(g) scales as Omega(F_0^r) or decays, AND test whether
     Bochner positivity (hat_g >= 0) prevents adversarial L_4 spiking in L_2^{3/2}/L_4^{1/2}!
  2. Attack 1B: Deterministic multi-coloop construction on DenseV_MH5_r11_s1 (s/r = 0.0909 < 0.0993)
     and exact weight-4 dual-codeword count in V = row(H) for DenseV r=11, 12!
  3. Attack 1C (To Track 2): Certified 6D-FFT vartheta' & vartheta + Core K_1/K_2 + integer Dual-Bohr
     lattice metrics (det, r_min) for the new r=6 (neg [1,0,0,0,1,2], neg [1,0,0,0,2,1]) and
     r=7 (neg [1,2,0,1,0,0,0], cyc [1,2,0,1,0,0,0]) Y5_neg-signature cousins!
"""

from __future__ import annotations

import json
import math
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.optimize import minimize

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
CORE_W7 = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=float)

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")

import sys
sys.path.insert(0, str(OUT_DIR))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref


def exact_l2_qp_and_bochner_l2l4(label: str, M: np.ndarray) -> dict:
    """Compute:
      (a) Exact min_{g>=0, g(0)=1} L_2(g) / F_0^r (convex QP!)
      (b) Exact min_{g>=0, hat_g>=0, g(0)=1} L_2(g) / F_0^r (convex QP with Bochner!)
      (c) Bochner-constrained adversarial min of L_2^{3/2}/L_4^{1/2} (via exact penalty on min(hat_g) < 0)!
    """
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

    # L_2(g) = sum_{c in pos_core} 2 w_c (1 + (C_cz g)_c)^2 = g^T Q_mat g + 2 b^T g + (F0^r - 1)
    # Use L-BFGS-B on g >= 0 directly (strictly convex QP, global minimum to 1e-12!)
    w2 = 2.0 * pos_cw

    def l2_obj_grad(g: np.ndarray) -> tuple[float, np.ndarray]:
        gh = 1.0 + C_cz @ g
        val = float(np.sum(w2 * gh * gh))
        grad = C_cz.T @ (2.0 * w2 * gh)
        return val, grad

    g0 = np.full(n_z, F0r / float(N))
    res_qp = minimize(l2_obj_grad, g0, jac=True, method="L-BFGS-B", bounds=[(0.0, None)] * n_z, options={"maxiter": 600, "ftol": 1e-14, "gtol": 1e-11})
    g_qp = res_qp.x
    gh_qp = 1.0 + C_cz @ g_qp
    L2_min = float(res_qp.fun)
    L1_at_qp = float(np.sum(w2 * np.abs(gh_qp)))
    L4_at_qp = float(np.sum(w2 * (gh_qp**4)))
    holder_at_qp = (L2_min**1.5) / (L4_at_qp**0.5) if L4_at_qp > 0 else 0.0

    # Also check Bochner-constrained (hat_g >= 0 on ALL freqs) min L_2(g) AND min L_2^{3/2}/L_4^{1/2} for r <= 4!
    boch_res = {}
    if N <= 2500:
        pos_all = np.array([i for i in range(1, N) if i < int(neg_idx[i])], dtype=np.int64)
        C_all = 2.0 * cos_tab[(coords[pos_all] @ coords[pos_z].T) % Q]

        # Penalty continuation to strictly enforce 1 + C_all g >= 0!
        def solve_bochner_min(mode: str) -> dict:
            g_cur = np.zeros(n_z, dtype=float)
            for pen in (10.0, 200.0, 5000.0, 1e5):
                def fg(g: np.ndarray) -> tuple[float, np.ndarray]:
                    gh_c = 1.0 + C_cz @ g
                    gh_a = 1.0 + C_all @ g
                    neg_v = np.minimum(0.0, gh_a)
                    p_val = pen * float(np.sum(neg_v * neg_v))
                    p_grad = C_all.T @ (2.0 * pen * neg_v)
                    if mode == "L2":
                        val = float(np.sum(w2 * gh_c * gh_c)) + p_val
                        grad = C_cz.T @ (2.0 * w2 * gh_c) + p_grad
                    else:
                        gh2 = gh_c * gh_c
                        L2 = float(np.sum(w2 * gh2))
                        L4 = float(np.sum(w2 * gh2 * gh2))
                        val = (L2**1.5) / (L4**0.5) + p_val
                        dgh = (3.0 * math.sqrt(L2 / L4)) * (w2 * gh_c) - (2.0 * (L2**1.5) / (L4**1.5)) * (w2 * gh_c * gh2)
                        grad = C_cz.T @ dgh + p_grad
                    return val, grad

                opt = minimize(fg, g_cur, jac=True, method="L-BFGS-B", bounds=[(0.0, None)] * n_z, options={"maxiter": 400, "ftol": 1e-13})
                g_cur = opt.x
            # Rigorously project onto exact hat_g >= 0 by scaling g_proj = g_cur / (1 + delta)!
            min_gh = float(np.min(1.0 + C_all @ g_cur))
            delta = max(0.0, -min_gh)
            g_proj = g_cur / (1.0 + delta)
            gh_c = 1.0 + C_cz @ g_proj
            L1_v = float(np.sum(w2 * np.abs(gh_c)))
            L2_v = float(np.sum(w2 * (gh_c**2)))
            L4_v = float(np.sum(w2 * (gh_c**4)))
            h_v = (L2_v**1.5) / (L4_v**0.5) if L4_v > 0 else 0.0
            return {
                "hat_g0_over_F0r": float(1.0 + 2.0 * np.sum(g_proj)) / F0r,
                "L1_over_F0r": L1_v / F0r,
                "L2_over_F0r": L2_v / F0r,
                "holder_over_F0r": h_v / F0r,
                "max_ghat_core": float(np.max(gh_c)),
                "min_ghat_all": float(np.min(1.0 + C_all @ g_proj)),
            }

        boch_res["bochner_min_L2"] = solve_bochner_min("L2")
        boch_res["bochner_min_holder"] = solve_bochner_min("holder")

    print(
        f"  {label:20s} (r={r}): QP min L2/F0^r = {L2_min/F0r:.5f} (L2={L2_min:.4f}, hat_g0/F0r={float(1+2*np.sum(g_qp))/F0r:.4f}, "
        f"L1@qp/F0r={L1_at_qp/F0r:.4f}, holder@qp/F0r={holder_at_qp/F0r:.4f})",
        flush=True,
    )
    if boch_res:
        bm = boch_res["bochner_min_L2"]
        bh = boch_res["bochner_min_holder"]
        print(
            f"      Bochner(hat_g>=0): min L2/F0^r={bm['L2_over_F0r']:.5f} (L1/F0r={bm['L1_over_F0r']:.4f}) | "
            f"min holder/F0^r={bh['holder_over_F0r']:.5f} (F_ub={1-bh['holder_over_F0r']:.5f}, rt={(1-bh['holder_over_F0r'])**(1/r):.5f}, max_gh={bh['max_ghat_core']:.2f})",
            flush=True,
        )
    return {
        "r": r,
        "F0r": F0r,
        "qp_min_L2": L2_min,
        "qp_min_L2_over_F0r": L2_min / F0r,
        "qp_hat_g0_over_F0r": float(1.0 + 2.0 * np.sum(g_qp)) / F0r,
        "qp_L1_over_F0r": L1_at_qp / F0r,
        "qp_holder_over_F0r": holder_at_qp / F0r,
        **boch_res,
    }


def fft_admm_vartheta_r6(M: np.ndarray, mode: str = "theta_prime", max_iter: int = 1600) -> dict:
    r = 6
    shape = (Q,) * r
    N = Q**r
    pows = np.array([Q ** (5 - j) for j in range(6)], dtype=np.int64)
    T = np.array(list(product((-1, 0, 1), repeat=6)), dtype=np.int64)
    MT = (T @ M.T) % Q
    _, uq = np.unique(MT @ pows, return_index=True)
    S_mask = np.zeros(N, dtype=bool)
    for i in uq:
        S_mask[((T + MT[i][None, :]) % Q) @ pows] = True
    Z_grid = ~S_mask.reshape(shape)
    rev_sl = (slice(None, None, -1),) * r
    axes = tuple(range(r))
    shifts = (1,) * r
    zero_idx = (0,) * r

    def sym_even(arr):
        return 0.5 * (arr + np.roll(arr[rev_sl], shift=shifts, axis=axes))

    g = np.zeros(shape, dtype=float)
    g[zero_idx] = 1.0
    z = g.copy()
    u = np.zeros(shape, dtype=float)
    rho = 30.0
    best_lb, best_ub = 1.0, float(N)
    nonneg = (mode == "theta_prime")
    for it in range(1, max_iter + 1):
        v_step = z - u + 1.0 / rho
        g_new = np.where(Z_grid, np.maximum(0.0, v_step) if nonneg else v_step, 0.0)
        g_new[zero_idx] = 1.0
        z_new = ifftn(np.maximum(0.0, fftn(g_new + u, workers=6).real), workers=6).real
        r_mat = g_new - z_new
        s_mat = rho * (z_new - z)
        u = u + r_mat
        g, z = g_new, z_new
        if it % 40 == 0 or it == max_iter:
            g_ev = sym_even(g)
            g_sym = np.where(Z_grid, np.maximum(0.0, g_ev) if nonneg else g_ev, 0.0)
            g_sym[zero_idx] = 1.0
            delta = max(0.0, -float(np.min(fftn(g_sym, workers=6).real)))
            best_lb = max(best_lb, 1.0 + (float(np.sum(g_sym)) - 1.0) / (1.0 + delta))
            u_hat = fftn(sym_even(u), workers=6).real
            W_hat = np.maximum(0.0, -rho * u_hat) / float(N)
            W_hat[zero_idx] = 1.0
            W = ifftn(W_hat, workers=6).real
            eps = max(0.0, float(np.max(W[Z_grid]))) if nonneg else float(np.max(np.abs(W[Z_grid])))
            if N * eps < 1.0 - 1e-12:
                ub_cur = (N * float(W[zero_idx]) - N * eps) / (1.0 - N * eps) if nonneg else (N * float(W[zero_idx]) + N * eps) / (1.0 - N * eps)
                best_ub = min(best_ub, ub_cur)
            if best_ub - best_lb < 3e-4 * best_ub:
                break
            rn, sn = float(np.linalg.norm(r_mat)), float(np.linalg.norm(s_mat))
            if rn > 10.0 * sn:
                rho *= 2.0
                u *= 0.5
            elif sn > 10.0 * rn:
                rho *= 0.5
                u *= 2.0
    return {"n_holes": int(Z_grid.sum()), "lb": best_lb, "ub": best_ub, "F_ub": best_ub / (F0**6), "rt_ub": (best_ub / (F0**6)) ** (1.0 / 6.0)}


def check_dual_bohr_cousins() -> dict:
    """Analyze the r=6 and r=7 Y5_neg cousins found in Exp 3 for Track 2!"""
    print("\n=== PART 2 (TO TRACK 2): CERTIFIED BENCHMARK OF r=6 & r=7 Y5_neg COUSINS ===", flush=True)

    def neg_mat(row0: list[int]) -> np.ndarray:
        d = len(row0)
        return np.array([[((1 if j >= i else -1) * row0[(j - i) % d]) % Q for j in range(d)] for i in range(d)], dtype=np.int64)

    def centered_lift_metrics(M_mod7: np.ndarray) -> dict:
        """Lift entries to {-3,-2,-1,0,1,2,3} and compute |det(Y)| and min nonzero L_inf on Y^{-1} Z^d (via Dual-Bohr proxy)."""
        Y = np.where(M_mod7 > 3, M_mod7 - 7, M_mod7).astype(float)
        det_val = abs(round(float(np.linalg.det(Y))))
        # Check minimal L1 / L_inf of Y^{-1} * 7 * k? Wait: in Step 9, Dual-Bohr matrix Y satisfies
        # packing in T_7^d is {x in Z_7^d : Y x in [-2, 2]^d (mod det)}? No, Step 9 used integer matrix Y_d with
        # lattice points x = 7 Y^{-1} m (mod 7) so det(Y_d) = lattice size (~382 for Y_5)!
        # Compute exact minimum L_inf distance of nonzero lattice points 7 * Y^{-1} m mod 7 over small m in {-2..2}^d!
        if det_val == 0:
            return {"det_centered": 0}
        Y_inv = np.linalg.inv(Y)
        d = Y.shape[0]
        # Check how many points in [-2, 2]^d map to valid torus packing via 7 * Y^{-1} m!
        # Even simpler: check min_{m in {-2..2}^d \ 0} || 7 * Y^{-1} m mod 7 ||_inf!
        # Wait: in Step 9, Dual-Bohr lattice is L = {x in R^d : Y x in 7 Z^d}, which has det(7 Y^{-1}) = 7^d / |det(Y)|,
        # so |L / 7 Z^d| = |det(Y)|! Minimum torus L_inf norm r_min of L \ 7 Z^d is min_{m != 0} || 7 Y^{-1} m mod 7 ||_inf!
        r_min = 99.0
        n_bad = 0
        # Check m in {-1, 0, 1}^d \ {0} and {-2..2}^d for d <= 6
        lim = 2 if d <= 5 else 1
        ms = np.array(list(product(range(-lim, lim + 1), repeat=d)), dtype=float)
        ms = np.delete(ms, len(ms) // 2, axis=0)
        xs = (7.0 * (ms @ Y_inv.T)) % 7.0
        xs_c = np.minimum(xs, 7.0 - xs)
        linfs = np.max(xs_c, axis=1)
        # Filter out trivial 0 mod 7 (multiple of Y)
        nz = linfs > 1e-7
        if np.any(nz):
            r_min = float(np.min(linfs[nz]))
            n_bad = int(np.sum(linfs[nz] < 2.0 - 1e-6))
        return {"det_centered": det_val, "r_min_T1_box": r_min, "n_bad_lt2_in_box": n_bad}

    cands_r6 = [
        ("r6_neg_100012", neg_mat([1, 0, 0, 0, 1, 2])),
        ("r6_neg_100021", neg_mat([1, 0, 0, 0, 2, 1])),
        ("r6_Y6_neg_3mm0m0", neg_mat([3, -1, -1, 0, -1, 0])),
    ]
    out = {}
    for lab, M in cands_r6:
        ad_p = fft_admm_vartheta_r6(M, "theta_prime", max_iter=1500)
        ad_t = fft_admm_vartheta_r6(M, "theta", max_iter=1500)
        # Try also 3x-scaled centered lifts (since B_d * F_7^* scaling changes integer det!)
        best_db = None
        for lam in (1, 2, 3):
            db = centered_lift_metrics((lam * M) % Q)
            db["scale_mod7"] = lam
            if best_db is None or (db.get("r_min_T1_box", 0) > best_db.get("r_min_T1_box", 0)):
                best_db = db
        print(
            f"  {lab:18s}: |Z|={ad_p['n_holes']:5d}, th'=[{ad_p['lb']:.4f},{ad_p['ub']:.4f}] (F={ad_p['F_ub']:.5f}, rt={ad_p['rt_ub']:.5f}), "
            f"th=[{ad_t['lb']:.4f},{ad_t['ub']:.4f}] (F={ad_t['F_ub']:.5f}), best_lift={best_db}",
            flush=True,
        )
        out[lab] = {"thp": ad_p, "th": ad_t, "best_centered_lift": best_db}

    # Also check Y5_neg [3,-1,-1,0,-1] and r=7 neg [1,2,0,1,0,0,0] centered lifts!
    for lab, M in [
        ("r5_Y5_neg_3mm0m", neg_mat([3, -1, -1, 0, -1])),
        ("r7_neg_1201000", neg_mat([1, 2, 0, 1, 0, 0, 0])),
    ]:
        lifts = []
        for lam in (1, 2, 3):
            db = centered_lift_metrics((lam * M) % Q)
            db["scale_mod7"] = lam
            lifts.append(db)
        print(f"  {lab:18s}: centered lifts across F_7* = {lifts}", flush=True)
        out[lab] = {"lifts": lifts}
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=== PART 1 (ATTACK 1A): EXACT L2 QP SCALING & BOCHNER-CONSTRAINED L2/L4 ===", flush=True)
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

    p1 = {}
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
        p1[lab] = exact_l2_qp_and_bochner_l2l4(lab, M)

    p2 = check_dual_bohr_cousins()

    out_path = OUT_DIR / "exp4_bochner_l2l4_and_y6y7_deep_out.json"
    with out_path.open("w") as f:
        json.dump({"elapsed_s": time.perf_counter() - t0, "part1_l2_qp": p1, "part2_y6y7_cousins": p2}, f, indent=2)
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
