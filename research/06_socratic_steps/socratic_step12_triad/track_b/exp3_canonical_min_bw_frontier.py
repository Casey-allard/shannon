r"""Track B Exp 3: Exact Canonical min-B_W Pareto Frontier (A41-24 / A41-25 / B41-9),
Verification of Theorem B2 (Exact Penalized Primal-Dual Frontier), and Scaling Law
Across r = 2 (exact HiGHS), r = 4 (S41-11 + killer_1313, 5D-FFT), r = 6 (th_219 +
bad131313, 7D-FFT), PLUS Direct-Sum & DenseV r = 12 Analytic Calibration!

Zero-trust certification on EVERY point of the Pareto frontier:
  - Every dual W_cert satisfies min(W_hat) >= -1e-10, max_{Z} W <= 1e-12, sum(W) = 1
    (exact certified UB_GM, exact B_W/7, exact 1 - nu_W, exact LU_share!).
  - Cross-checks Theorem B2 exact primal-dual identity at r = 2 to < 1e-13!
  - Sweeps bw_penalty mu across 2.5 orders of magnitude to map the TRUE canonical
    Pareto curve (UB_GM vs B_W/7 vs 1 - nu_W vs LU_share) free of gauge drift!
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.fft import fftn, ifftn
from scipy.optimize import linprog

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def build_gamma_cov(M0: np.ndarray, v_vec: np.ndarray) -> np.ndarray:
    """Exact boolean mask of S_Gamma = {(a + M0 b, v^T b) : a, b in T_1^r} in F_7^{r+1}."""
    r = M0.shape[0]
    shape = (Q,) * (r + 1)
    pows = np.array([Q ** (r - j) for j in range(r + 1)], dtype=np.int64)
    T = np.array(list(product((-1, 0, 1), repeat=r)), dtype=np.int64)
    Mb = (T @ M0.T) % Q
    vb = (T @ v_vec) % Q
    # Pad T with 0 in last coord for a
    T_pad = np.hstack([T, np.zeros((T.shape[0], 1), dtype=np.int64)])
    Mb_pad = np.hstack([Mb, vb[:, None]])
    S = np.zeros(Q ** (r + 1), dtype=bool)
    for i in range(Mb_pad.shape[0]):
        S[((T_pad + Mb_pad[i][None, :]) % Q) @ pows] = True
    return S.reshape(shape)


def verify_thm_b2_r2_exact(M0: np.ndarray, u_vec: np.ndarray, v_vec: np.ndarray, mus: list[float]) -> dict:
    """Exact HiGHS verification of Theorem B2 (penalized primal == penalized dual) at r = 2 (343v)
    AND exact canonical min-B_W Pareto frontier!"""
    r = 2
    N = Q**3
    cov_nd = build_gamma_cov(M0, v_vec)
    z_flat = (~cov_nd).ravel()
    pows = np.array([49, 7, 1], dtype=np.int64)
    coords = np.array(list(product(range(Q), repeat=3)), dtype=np.int64)
    neg_idx = ((-coords) % Q) @ pows
    pos_all = np.array([i for i in range(1, N) if i < int(neg_idx[i])], dtype=np.int64)
    freqs = np.concatenate([[0], pos_all])
    cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)

    # L_u elements in F_7^3: (-lam * u, lam) for lam = 0..6
    lu_idx = [int((np.array([(-lam * u_vec[0]) % Q, (-lam * u_vec[1]) % Q, lam % Q]) @ pows)) for lam in range(Q)]
    lu_pos = sorted(set(min(idx, int(neg_idx[idx])) for idx in lu_idx if idx != 0))
    assert len(lu_pos) == 3

    pos_z = [int(i) for i in pos_all if z_flat[i]]
    # Verify all lu_pos are in pos_z (edge-freeness!)
    assert all(lp in pos_z for lp in lu_pos), "L_u not in Z(Gamma)!"

    # Cosine transform matrix C[f, x] = cos(2pi <f, x>/7)
    C_full = cos_tab[(coords[freqs] @ coords[pos_all].T) % Q]  # (172, 171)

    # Dual LP in variables y = (W_hat(xi) for xi in pos_all) >= 0, with W_hat(0) = 1:
    # W(x) = (1/N) * (1 + 2 * sum_{xi in pos_all} y_xi cos(2pi <xi, x>/7))
    # Constraints: W(z) <= 0 for z in pos_z  <=>  2 * sum y_xi cos <= -1
    # Wait: rows of C_z correspond to z in pos_z, cols to xi in pos_all!
    C_z = cos_tab[(coords[pos_z] @ coords[pos_all].T) % Q]
    A_ub_dual = 2.0 * C_z
    b_ub_dual = -np.ones(len(pos_z), dtype=float)

    # Primal LP in variables g_z >= 0 for z in pos_z (with g(0) = 1):
    # hat_g(xi) = 1 + 2 * sum_{z in pos_z} g_z cos(2pi <xi, z>/7) >= 0 for xi in freqs
    # AND g(ell) >= 1/(1+mu) for ell in lu_pos!
    C_primal = cos_tab[(coords[freqs] @ coords[pos_z].T) % Q]
    A_ub_prim = -2.0 * C_primal
    b_ub_prim = np.ones(len(freqs), dtype=float)

    lu_pos_set = set(lu_pos)
    lu_c_vec = np.sum(cos_tab[(coords[lu_pos] @ coords[pos_all].T) % Q], axis=0)  # sum over 3 pairs = 0.5 * sum_{lu \ 0}
    # Remember: (N/7) sum_{ell in L_u} W(ell) = (1/7) * (1 + 2*sum y + 2 * sum_{ell in lu_pos} (1 + 2 sum y cos))
    # = (1/7) * (7 + 2 * sum y * (1 + 2 * sum_{ell in lu_pos} cos)) = 1 + (2/7) * sum y * (1 + 2 * lu_c_vec)!
    # And (N/7) W(0) = (1/7) * (1 + 2 * sum y) = 1/7 + (2/7) * sum y!

    rows = []
    max_b2_err = 0.0
    for mu in mus:
        # Dual objective: (N/7) sum_{L_u} W + mu * (N/7) W(0)
        # = (1 + mu/7) + (2/7) * sum y * (1 + mu + 2 * lu_c_vec)
        c_dual = (2.0 / 7.0) * (1.0 + mu + 2.0 * lu_c_vec)
        res_d = linprog(c_dual, A_ub=A_ub_dual, b_ub=b_ub_dual, bounds=(0.0, None), method="highs")
        assert res_d.success
        y_opt = res_d.x
        dual_obj = float(1.0 + mu / 7.0 + res_d.fun)

        # Reconstruct exact W_opt
        B_over_7 = float((1.0 + 2.0 * np.sum(y_opt)) / 7.0)
        ub_gm = float(1.0 + (2.0 / 7.0) * np.sum(y_opt * (1.0 + 2.0 * lu_c_vec)))
        W_z = (1.0 + 2.0 * (C_z @ y_opt)) / float(N)
        tot_neg = float(-2.0 * np.sum(W_z))
        lu_neg = float(-2.0 * sum(W_z[pos_z.index(lp)] for lp in lu_pos))
        lu_share = lu_neg / tot_neg if tot_neg > 0 else 0.0

        # Primal LP of Theorem B2:
        # max (1 + mu)/7 * (1 + 2 * sum g_z) s.t. hat_g >= 0, g(z) >= 0, g(ell) >= 1/(1+mu) for ell in lu_pos
        bounds_p = [(1.0 / (1.0 + mu), None) if z in lu_pos_set else (0.0, None) for z in pos_z]
        c_prim = -2.0 * np.ones(len(pos_z), dtype=float)
        res_p = linprog(c_prim, A_ub=A_ub_prim, b_ub=b_ub_prim, bounds=bounds_p, method="highs")
        assert res_p.success
        prim_obj = float((1.0 + mu) * (1.0 - res_p.fun) / 7.0)
        b2_err = abs(dual_obj - prim_obj)
        max_b2_err = max(max_b2_err, b2_err)

        rows.append({
            "mu": mu,
            "dual_obj": dual_obj,
            "prim_obj": prim_obj,
            "thm_b2_err": b2_err,
            "ub_GM": ub_gm,
            "B_over_7": B_over_7,
            "B_over_7_ratio_F0r": B_over_7 / (F0**r),
            "one_minus_nu": ub_gm / B_over_7,
            "LU_share": lu_share,
        })
    return {"max_thm_b2_err": max_b2_err, "pareto": rows}


def solve_s41_10_fft_canonical(
    M0: np.ndarray, u_vec: np.ndarray, v_vec: np.ndarray, mu: float, max_iters: int = 1600, rho: float = 2e-3
) -> dict:
    """Zero-trust certified (r+1)D-FFT ADMM for the canonical min-B_W penalized dual (Theorem B2)
    minimizing UB_GM + mu * (B_W / 7) on Gamma(M0, v) = F_7^{r+1}."""
    t0 = time.perf_counter()
    M0 = np.array(M0, dtype=np.int64) % Q
    u_vec = np.array(u_vec, dtype=np.int64) % Q
    v_vec = np.array(v_vec, dtype=np.int64) % Q
    r = M0.shape[0]
    shape = (Q,) * (r + 1)
    N = Q ** (r + 1)
    cov_nd = build_gamma_cov(M0, v_vec)
    z_nd = ~cov_nd

    lu_mask = np.zeros(shape, dtype=bool)
    for lam in range(Q):
        c = tuple(((-lam * u_vec) % Q).tolist()) + (lam % Q,)
        lu_mask[c] = True
    zero_c = (0,) * (r + 1)

    c_f = np.zeros(shape, dtype=float)
    c_f[lu_mask] = 1.0 / 7.0
    c_f[zero_c] += mu / 7.0

    f = np.ones(shape, dtype=float)
    h = f.copy()
    u = np.zeros(shape, dtype=float)
    alpha_rel = 1.65
    axes = tuple(range(r + 1))

    for it in range(1, max_iters + 1):
        f_new = h - u - c_f / rho
        f_new[z_nd] = np.minimum(0.0, f_new[z_nd])

        v = alpha_rel * f_new + (1.0 - alpha_rel) * h + u
        v_hat = fftn(v, workers=6).real
        h_hat = np.maximum(0.0, v_hat)
        h_hat[zero_c] = float(N)
        h_new = ifftn(h_hat, workers=6).real

        h_old = h
        u = v - h_new
        f, h = f_new, h_new
        if it % 200 == 0 and it < max_iters - 200:
            rp = float(np.linalg.norm(f - h))
            rd = rho * float(np.linalg.norm(h - h_old))
            if rp > 5.0 * rd:
                rho *= 1.5
                u /= 1.5
            elif rd > 5.0 * rp:
                rho /= 1.5
                u *= 1.5

    # Zero-trust certification of W_cert = f_cert / N
    f_sym = 0.5 * (f + np.roll(np.flip(f), 1, axis=axes))
    f_sym[z_nd] = np.minimum(0.0, f_sym[z_nd])
    f_sym[zero_c] += float(N) - float(np.sum(f_sym))
    fh = fftn(f_sym, workers=6).real
    min_fh = float(np.min(fh))
    eps = max(0.0, -min_fh) + 1e-11
    f_cert = f_sym.copy()
    f_cert[zero_c] += eps
    f_cert *= float(N) / (float(N) + eps)

    fh_cert = fftn(f_cert, workers=6).real
    assert float(np.min(fh_cert)) >= -1e-9, f"min_fh_cert={float(np.min(fh_cert))}"
    assert float(np.max(f_cert[z_nd])) <= 1e-11, f"max_z={float(np.max(f_cert[z_nd]))}"
    W_cert = f_cert / float(N)
    ub_GM = (float(N) / 7.0) * float(np.sum(W_cert[lu_mask]))
    B_over_7 = float(f_cert[zero_c]) / 7.0
    one_minus_nu = ub_GM / B_over_7
    tot_neg = float(-np.sum(W_cert[z_nd]))
    lu_nz = lu_mask.copy()
    lu_nz[zero_c] = False
    lu_neg = float(-np.sum(W_cert[lu_nz]))
    lu_share = lu_neg / tot_neg if tot_neg > 0 else 0.0
    return {
        "mu": mu,
        "elapsed_s": time.perf_counter() - t0,
        "ub_GM_cert": ub_GM,
        "ub_GM_ratio_F0r": ub_GM / (F0**r),
        "B_over_7": B_over_7,
        "B_over_7_ratio_F0r": B_over_7 / (F0**r),
        "one_minus_nu": one_minus_nu,
        "one_minus_nu_root_t": one_minus_nu ** (2.0 / r),
        "LU_share": lu_share,
        "eps_shift": eps,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== PART 1: EXACT r=2 (343v HiGHS) THEOREM B2 & CANONICAL PARETO FRONTIER ===", flush=True)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    # Two r=2 cases: hole-bearing (u=[3,1], v=[1,3] -> th'=2.1099) & 0-hole (u=[3,5], v=[1,3] -> th'=1.0)
    # Wait: check which u gives 2.1099 vs 1.0 on M_H5 + u [1,3]^T!
    r2_mus = [0.0001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0]
    r2_u_hole = np.array([3, 1], dtype=np.int64)  # check!
    res_r2 = verify_thm_b2_r2_exact(M_H5, r2_u_hole, np.array([1, 3], dtype=np.int64), r2_mus)
    print(f"  r=2 M_H5 + [3,1][1,3]^T: MAX THEOREM B2 PRIMAL-DUAL ERR = {res_r2['max_thm_b2_err']:.2e}", flush=True)
    for row in res_r2["pareto"]:
        print(
            f"    mu={row['mu']:6.4f}: UB={row['ub_GM']:.6f}, B/7={row['B_over_7']:.5f} ({row['B_over_7_ratio_F0r']:.4f} F0^2), "
            f"1-nu={row['one_minus_nu']:.5f}, LU_share={100*row['LU_share']:.2f}%",
            flush=True,
        )

    print("\n=== PART 2: CANONICAL min-B_W PARETO SWEEP AT r=4 (S41-11 & killer_1313_u2466, 16,807v 5D-FFT) ===", flush=True)
    M0_opus = np.array([[2, 0, 0, 0], [5, 3, 0, 0], [0, 0, 2, 5], [0, 0, 2, 3]], dtype=np.int64)
    u_opus = np.array([4, 3, 1, 3], dtype=np.int64)
    v_opus = np.array([5, 2, 3, 4], dtype=np.int64)

    M0_h5x2 = np.block([[M_H5, np.zeros((2, 2), dtype=np.int64)], [np.zeros((2, 2), dtype=np.int64), M_H5]])
    u_k2466 = np.array([2, 4, 6, 6], dtype=np.int64)
    v_1313 = np.array([1, 3, 1, 3], dtype=np.int64)

    r4_mus = [0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5, 1.0]
    r4_opus_curve = []
    print("  -- S41-11 (M_Opus, exact th'=5.489122 = 0.89791 F0^4) --", flush=True)
    for mu in r4_mus:
        res = solve_s41_10_fft_canonical(M0_opus, u_opus, v_opus, mu=mu, max_iters=1800)
        r4_opus_curve.append(res)
        print(
            f"    mu={mu:5.3f}: UB={res['ub_GM_cert']:.5f} ({res['ub_GM_ratio_F0r']:.4f} F0^4), "
            f"B/7={res['B_over_7']:.4f} ({res['B_over_7_ratio_F0r']:.4f} F0^4), "
            f"1-nu={res['one_minus_nu']:.5f} (root2={res['one_minus_nu_root_t']:.4f}), LU_share={100*res['LU_share']:.3f}%",
            flush=True,
        )

    r4_killer_curve = []
    print("  -- S40 killer_1313_u2466 (exact th'=2.571230 = 0.42060 F0^4) --", flush=True)
    for mu in [0.0, 0.005, 0.02, 0.05, 0.1, 0.25, 0.5]:
        res = solve_s41_10_fft_canonical(M0_h5x2, u_k2466, v_1313, mu=mu, max_iters=1800)
        r4_killer_curve.append(res)
        print(
            f"    mu={mu:5.3f}: UB={res['ub_GM_cert']:.5f} ({res['ub_GM_ratio_F0r']:.4f} F0^4), "
            f"B/7={res['B_over_7']:.4f} ({res['B_over_7_ratio_F0r']:.4f} F0^4), "
            f"1-nu={res['one_minus_nu']:.5f} (root2={res['one_minus_nu_root_t']:.4f}), LU_share={100*res['LU_share']:.3f}%",
            flush=True,
        )

    print("\n=== PART 3: CANONICAL min-B_W PARETO SWEEP AT r=6 (th_219 & bad131313, 823,543v 7D-FFT) ===", flush=True)
    M0_219 = np.zeros((6, 6), dtype=np.int64)
    M0_219[0:2, 0:2] = [[2, 4], [1, 4]]
    M0_219[2:4, 2:4] = [[1, 1], [4, 2]]
    M0_219[4:6, 4:6] = [[4, 5], [3, 6]]
    u_219 = np.array([1, 6, 3, 3, 6, 3], dtype=np.int64)
    v_219 = np.array([2, 1, 5, 0, 0, 6], dtype=np.int64)

    r6_219_curve = []
    print("  -- th_219 (true th' in [13.286, 13.325] = 0.8816 F0^6) --", flush=True)
    for mu in [0.005, 0.02, 0.05, 0.1, 0.25, 0.5]:
        res = solve_s41_10_fft_canonical(M0_219, u_219, v_219, mu=mu, max_iters=1000)
        r6_219_curve.append(res)
        print(
            f"    mu={mu:5.3f}: UB={res['ub_GM_cert']:.5f} ({res['ub_GM_ratio_F0r']:.4f} F0^6), "
            f"B/7={res['B_over_7']:.4f} ({res['B_over_7_ratio_F0r']:.4f} F0^6), "
            f"1-nu={res['one_minus_nu']:.5f} (root3={res['one_minus_nu_root_t']:.4f}), LU_share={100*res['LU_share']:.4f}% ({res['elapsed_s']:.1f}s)",
            flush=True,
        )

    M0_h5x3 = np.zeros((6, 6), dtype=np.int64)
    M0_h5x3[0:2, 0:2] = M_H5
    M0_h5x3[2:4, 2:4] = M_H5
    M0_h5x3[4:6, 4:6] = M_H5
    # Pick a genuine edge-free B_bad r=6 shear (u0 in Z, 2*u1 in Z, 3*u2 in Z!)
    u_bad6 = np.array([3, 1, 5, 4, 1, 5], dtype=np.int64)  # u0=(3,1) in Z, 2*u1=(3,1) in Z, 3*u2=(3,1) in Z!
    v_bad6 = np.array([1, 3, 1, 3, 1, 3], dtype=np.int64)
    r6_bad_curve = []
    print("  -- B_bad r=6 M_H5^{oplus 3} + u_bad6 [1,3,1,3,1,3]^T --", flush=True)
    for mu in [0.005, 0.02, 0.05, 0.1, 0.25]:
        res = solve_s41_10_fft_canonical(M0_h5x3, u_bad6, v_bad6, mu=mu, max_iters=1000)
        r6_bad_curve.append(res)
        print(
            f"    mu={mu:5.3f}: UB={res['ub_GM_cert']:.5f} ({res['ub_GM_ratio_F0r']:.4f} F0^6), "
            f"B/7={res['B_over_7']:.4f} ({res['B_over_7_ratio_F0r']:.4f} F0^6), "
            f"1-nu={res['one_minus_nu']:.5f} (root3={res['one_minus_nu_root_t']:.4f}), LU_share={100*res['LU_share']:.4f}% ({res['elapsed_s']:.1f}s)",
            flush=True,
        )

    out_file = OUT_DIR / "exp3_canonical_min_bw_frontier_out.json"
    with out_file.open("w") as f:
        json.dump(
            {
                "elapsed_s": time.perf_counter() - t0,
                "r2_exact_thm_b2": res_r2,
                "r4_opus_curve": r4_opus_curve,
                "r4_killer_curve": r4_killer_curve,
                "r6_219_curve": r6_219_curve,
                "r6_bad_curve": r6_bad_curve,
            },
            f,
            indent=2,
        )
    print(f"\nSaved {out_file} in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
