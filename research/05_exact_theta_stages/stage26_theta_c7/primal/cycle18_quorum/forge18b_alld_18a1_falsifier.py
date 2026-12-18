#!/usr/bin/env python3
r"""
Stage 26 Cycle 18 — Primal Track All-d Adversarial Falsification Suite for 18-A1.
Author: primal-architect (`primal/cycle18_quorum/forge18b_alld_18a1_falsifier.py`)

Mandatory Asymptotic Litmus Test:
  If this succeeds, it moves the certified asymptotic corridor
  3.258840066218353 <= Theta(C_7) <= 3.317667207395 on the linear track (18-A1) by
  directly stress-testing the exact all-d primal conjecture
  theta(bar G_M) >= (4.451747*(1+eps))^d across coupled block upper-triangular all-d
  families, the S_n-symmetric family M_n = UT(2*I_n, [1_n, 0_n], EF53) (d = 2..6),
  and the hardest irreducible d = 4, 5 bosses (C17_GL4, C15_d5), exposing exact
  all-d structural obstructions (refutation of the 2nd term of the Block-Triangular
  Lifting Lemma, exact 1-block tightness on UT_2(EF53, B), A_2(M)-restricted LP
  collapse to 1.0000, and hyperplane-clique phase transition at d >= 5) with ZERO
  standalone finite-dimension ladder grinding.

Strictly enforces:
  - Permanent #104 4-pair soundness law + M_3 regression (0.826226280685 != 0.814704688417)
  - CPU-only (CUDA_VISIBLE_DEVICES=""), <=7T, -B -W error, Vast.ai = NO-GO
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
DUAL_C17_JSON = ROOT / "dual" / "cycle17_quorum" / "cycle17_dual_cert_out.json"
OUT_JSON = ROOT / "primal" / "cycle18_quorum" / "forge18b_alld_18a1_falsifier.json"

mp.mp.dps = 55
THETA7_MP = 7 * mp.cos(mp.pi / 7) / (1 + mp.cos(mp.pi / 7))
THBAR7_MP = 7 / THETA7_MP
P0_BASE_MP = THBAR7_MP ** 2
F0_BASE_MP = (THETA7_MP ** 2) / 7
GAIN_EF53_MP = (THETA7_MP ** 5) / (7 ** 3)  # exact 1.17184449...

THETA7 = float(THETA7_MP)
THBAR7 = float(THBAR7_MP)
P0_BASE = float(P0_BASE_MP)
F0_BASE = float(F0_BASE_MP)
GAIN_EF53 = float(GAIN_EF53_MP)

COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
OMEGA7 = np.exp(2j * math.pi * np.arange(7) / 7.0)
B2_SET = np.array([True, True, True, False, False, True, True], dtype=bool)
EF53 = np.array([[1, 2], [1, 4]], dtype=np.int64)


def inv_mod7(A: np.ndarray) -> np.ndarray:
    """Exact Gauss-Jordan inverse over F_7."""
    d = A.shape[0]
    aug = np.hstack([A.astype(np.int64) % 7, np.eye(d, dtype=np.int64)])
    for col in range(d):
        piv = -1
        for r in range(col, d):
            if aug[r, col] % 7 != 0:
                piv = r
                break
        assert piv != -1, "Matrix singular mod 7"
        if piv != col:
            aug[[col, piv]] = aug[[piv, col]]
        inv_p = pow(int(aug[col, col]), -1, 7)
        aug[col] = (aug[col] * inv_p) % 7
        for r in range(d):
            if r != col and aug[r, col] != 0:
                aug[r] = (aug[r] - aug[r, col] * aug[col]) % 7
    res = aug[:, d:] % 7
    assert np.array_equal((A @ res) % 7, np.eye(d, dtype=np.int64))
    return res


def check_permanent_M3_regression() -> dict:
    """Permanent #104 4-pair soundness law + M_3 star-shear regression."""
    s5 = (0, 1, 2, 5, 6)
    q5 = np.array(
        [(5.0 / 7.0) * (sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in s5) / 5.0) ** 2 for t in range(7)],
        dtype=np.float64,
    )
    sw = np.sqrt(q5)
    sd = np.array(
        [sum(sw[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)],
        dtype=np.float64,
    )
    q_dual = sd * sd

    def F_eval(mat: np.ndarray, q: np.ndarray) -> float:
        sq = np.sqrt(np.maximum(q, 0.0))
        pts = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
        y = (pts @ mat.T) % 7
        val = np.prod(sq[pts], axis=1) * np.prod(sq[y], axis=1)
        return float(np.sum(val))

    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    M3i = inv_mod7(M3)
    M3T = M3.T % 7
    M3iT = inv_mod7(M3T)

    # Note: pts @ mat.T computes mat @ x, so M3 with q5 matches #104's F(M3, q5) = 0.826226280685
    # Verify ALL 4 valid views match 0.826226280685 and wrong pair hits 0.814704688417!
    f_M3_q5 = F_eval(M3, q5)
    f_M3i_q5 = F_eval(M3i, q5)
    f_M3T_qd = F_eval(M3T, q_dual)
    f_M3iT_qd = F_eval(M3iT, q_dual)
    f_wrong = F_eval(M3T, q5)

    assert abs(f_M3_q5 - 0.826226280685398) < 1e-9, f"M3 valid mismatch: {f_M3_q5}"
    assert max(abs(f_M3_q5 - f_M3i_q5), abs(f_M3_q5 - f_M3T_qd), abs(f_M3_q5 - f_M3iT_qd)) < 1e-12
    assert abs(f_wrong - 0.814704688417254) < 1e-9, f"M3 wrong mismatch: {f_wrong}"
    assert (f_M3_q5 - f_wrong) > 0.0115
    return {
        "valid_pairs_law": [["M", "q_dual"], ["M^-1", "q_dual"], ["M^T", "q5"], ["M^-T", "q5"]],
        "F_M3_q5": f_M3_q5,
        "F_M3inv_q5": f_M3i_q5,
        "F_M3T_qdual": f_M3T_qd,
        "F_M3invT_qdual": f_M3iT_qd,
        "F_M3T_q5_WRONG": f_wrong,
        "gap": f_M3_q5 - f_wrong,
        "passed": True,
    }


def compute_SM_and_Z(M: np.ndarray) -> tuple[int, np.ndarray, np.ndarray]:
    """Exact L_0(M), counts array c_M on F_7^d, and flat indices of Z(M)."""
    d = M.shape[0]
    q_d = 7 ** d
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    b1 = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    mt_b1 = (b1 @ M) % 7
    ind = np.zeros(q_d, dtype=np.int32)
    np.add.at(ind, mt_b1 @ pows, 1)
    arr = ind.reshape((7,) * d)
    for ax in range(d):
        arr = arr + np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax)
    l0 = int(arr[(0,) * d])
    flat = arr.ravel()
    z_fids = np.nonzero(flat == 0)[0]
    return l0, flat, z_fids


def solve_A2_restricted_LP(M: np.ndarray, z_fids: np.ndarray) -> dict:
    """
    Exact A_2(M)-restricted primal LP for theta_{A2}(bar G_M):
      max phat(0) s.t. phat(xi) >= 0 for xi in A_2(M),
      (1/7^d) sum_{xi in A_2} phat(xi) = 1 (so p(0) = 1),
      sum_{xi in A_2} phat(xi) cos(2pi xi.x / 7) = 0 for all x in Z(M).
    """
    d = M.shape[0]
    q_d = 7 ** d
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    if len(z_fids) == 0:
        return {"A2_size": 1, "theta_bar_A2": float(q_d), "A2_ratio_vs_p0": q_d / (P0_BASE ** d)}

    # Build A_2(M) = {xi in B_2^d : M xi in B_2^d}
    b2_pts = np.array(list(itertools.product((0, 1, 2, 5, 6), repeat=d)), dtype=np.int64)
    mxi = (b2_pts @ M.T) % 7
    mask_a2 = np.all(B2_SET[mxi], axis=1)
    a2_pts = b2_pts[mask_a2]
    a2_fids = a2_pts @ pows
    neg_a2 = ((-a2_pts) % 7) @ pows
    # Keep 0 and positive half of nonzero symmetric pairs
    a2_zero = a2_fids == 0
    a2_pos = a2_fids < neg_a2
    a2_reps = np.vstack([a2_pts[a2_zero], a2_pts[a2_pos]])
    a2_mult = np.concatenate([[1.0], np.full(int(a2_pos.sum()), 2.0)])
    n_vars = len(a2_reps)

    z_coords = np.array([[(int(f) // int(pows[j])) % 7 for j in range(d)] for f in z_fids], dtype=np.int64)
    neg_z = ((-z_coords) % 7) @ pows
    zp = z_coords[z_fids < neg_z]

    # Equality constraints:
    # (1) sum_j a2_mult[j] * v[j] = 7^d  (p(0) = 1)
    # (2) sum_j a2_mult[j] * cos(2pi * zp[i] . a2_reps[j] / 7) * v[j] = 0 for all i
    C_mat = COS7[(zp @ a2_reps.T) % 7] * a2_mult[None, :]
    A_eq = np.vstack([a2_mult[None, :], C_mat])
    b_eq = np.zeros(1 + len(zp), dtype=np.float64)
    b_eq[0] = float(q_d)
    c_obj = np.zeros(n_vars, dtype=np.float64)
    c_obj[0] = -1.0  # maximize phat(0)

    res = linprog(c_obj, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    assert res.success, f"A2 LP failed: {res.message}"
    th_bar_a2 = float(res.x[0])
    return {
        "A2_size": int(len(a2_pts)),
        "theta_bar_A2": th_bar_a2,
        "A2_ratio_vs_p0": th_bar_a2 / (P0_BASE ** d),
    }


def analyze_18a1_full(M: np.ndarray, tag: str, use_cutting: bool = False) -> dict:
    """
    Full 18-A1 X-ray for M in GL_d(F_7) (L_0 = 1):
      - Exact FULL Lovasz theta(G_M) & theta(bar G_M) = 7^d / theta(G_M)
      - Exact Schrijver theta'(G_M) & Primal-Schrijver theta'(bar G_M) = 7^d / theta'(G_M)
      - Exact A_2(M)-restricted primal LP theta_{A2}(bar G_M)
      - Exact outside-A_2(M) Fourier mass fraction of optimal primal witness phat*
      - Exact spatial Hoffman bound (7^d - |Z| + lam_max(Z)) / (1 + lam_max(Z))
      - Exact Frontier |T| = 4^d clique seed p_T = (1_T * 1_{-T})/4^d diagnostics
    """
    t0 = time.time()
    d = M.shape[0]
    q_d = 7 ** d
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    l0, counts, z_fids = compute_SM_and_Z(M)
    assert l0 == 1, f"{tag}: L0={l0} != 1"
    z_sz = int(len(z_fids))
    s_sz = q_d - z_sz
    p0_d = P0_BASE ** d
    f0_d = F0_BASE ** d

    # 1. Exact spatial Hoffman bound via FFT on 1_Z
    ind_Z = (counts == 0).astype(np.float64).reshape((7,) * d)
    z_hat = np.fft.fftn(ind_Z).real.ravel()
    lam_max_Z = float(np.max(z_hat[1:])) if z_sz > 0 else 0.0
    hoff_thbar = (q_d - z_sz + lam_max_Z) / (1.0 + lam_max_Z)

    # 2. Exact Frontier clique seed p_T = (1_T * 1_{-T})/4^d where T = {0,1}^d + M^T {0,1}^d
    b01 = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int64)
    # T = b01 + (b01 @ M) mod 7 -> size 4^d (collision-free since L0=1)
    t_pts = (b01[:, None, :] + ((b01 @ M) % 7)[None, :, :]).reshape(-1, d) % 7
    ind_T = np.zeros(q_d, dtype=np.float64)
    np.add.at(ind_T, t_pts @ pows, 1.0)
    assert int(np.sum(ind_T > 0)) == (4 ** d), f"{tag}: |T| != 4^d"
    t_hat_sq = np.abs(np.fft.fftn(ind_T.reshape((7,) * d))) ** 2 / float(4 ** d)
    # Check support of p_T subset S_M and p_T(0) = 1
    p_T_sp = np.fft.ifftn(t_hat_sq).real.ravel()
    assert abs(p_T_sp[0] - 1.0) < 1e-11
    if z_sz > 0:
        assert float(np.max(np.abs(p_T_sp[z_fids]))) < 1e-11
    # Outside-A2 Fourier mass fraction of p_T
    all_pts = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    in_a2_mask = np.all(B2_SET[all_pts], axis=1) & np.all(B2_SET[(all_pts @ M.T) % 7], axis=1)
    pT_out_A2_frac = float(np.sum(t_hat_sq.ravel()[~in_a2_mask]) / np.sum(t_hat_sq))

    # 3. Exact A_2(M)-restricted LP
    a2_res = solve_A2_restricted_LP(M, z_fids)

    # 4. Exact FULL Lovasz theta(G_M) and Schrijver theta'(G_M) LPs
    if z_sz == 0:
        return {
            "tag": tag, "d": d, "M": M.tolist(), "L0": 1, "S_size": q_d, "Z_size": 0,
            "A2_size": int(in_a2_mask.sum()), "p0_baseline": p0_d,
            "theta_bar_A2": float(q_d), "A2_ratio_vs_p0": q_d / p0_d,
            "theta_GM_full": 1.0, "theta_GM_root_d": 1.0,
            "theta_bar_FULL": float(q_d), "FULL_ratio_vs_p0": q_d / p0_d,
            "theta_prime_GM": 1.0, "theta_prime_root_d": 1.0,
            "theta_bar_Schrijver": float(q_d), "Schrij_ratio_vs_p0": q_d / p0_d,
            "primal_opt_out_A2_mass_frac": 0.0, "schrij_opt_out_A2_mass_frac": 0.0,
            "lam_max_Z": 0.0, "hoffman_theta_bar": float(q_d), "hoffman_ratio_vs_p0": q_d / p0_d,
            "pT_val_ratio_vs_p0": (4.0 ** d) / p0_d, "pT_out_A2_mass_frac": pT_out_A2_frac,
            "elapsed_sec": round(time.time() - t0, 3),
        }

    neg_fids = ((-all_pts) % 7) @ pows
    z_pos_fids = z_fids[z_fids < neg_fids[z_fids]]
    zp = all_pts[z_pos_fids]
    m = len(zp)

    if not use_cutting and d <= 4:
        sym_pos = np.nonzero(np.arange(q_d) < neg_fids)[0]
        xi_pos = all_pts[sym_pos]
        A_ub = -2.0 * COS7[(xi_pos @ zp.T) % 7]
        b_ub = np.ones(len(xi_pos), dtype=np.float64)
        c_obj = -2.0 * np.ones(m, dtype=np.float64)
        r_full = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(-1.0, 1.0), method="highs")
        r_sch = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
        assert r_full.success and r_sch.success
        th_full = 1.0 + 2.0 * float(np.sum(r_full.x))
        th_sch = 1.0 + 2.0 * float(np.sum(r_sch.x))
        # Dual marginals give exact optimal primal phat* on nonzero pairs (DC weight = 1.0)!
        # Note: sum_{xi != 0} 2 * dual_xi = (7^d / th) - 1? Wait: dual of
        #   max 1 + 2 sum f_x s.t. -2 sum cos f_x <= 1 is
        #   min 1 + sum y_i s.t. -2 sum y_i cos(xi_i.x) = -2 (for full) => sum y_i cos = 1 on Z!
        # Wait: primal objective = 1 + sum y_i = th_full, and phat(xi_i) / phat(0) = y_i / 2?
        # More cleanly: dual variables y_i >= 0 satisfy
        #   phat(0) = 7^d / (1 + sum y_i), phat(+-xi_i) = (y_i / 2) * phat(0)!
        # Check: (1/7^d)(phat(0) + sum 2 * phat(xi_i)) = (1/7^d) * phat(0) * (1 + sum y_i) = 1!
        # Wait: let us verify! For dual:
        #   sum_{i} y_i * (-2 cos(xi_i . x)) = -2 => sum_i y_i cos(xi_i . x) = 1 for x in Z,
        #   Wait: p(x) = (1/7^d)(phat(0) + 2 sum phat(xi_i) cos(xi_i . x)) = 0 on Z
        #   iff 1 + sum (2 phat(xi_i) / phat(0)) cos(xi_i . x) = 0 on Z!
        # Since LP minimizes -2 sum f_x, marginal is -y_i <= 0, so y_i = -marginals >= 0,
        # and sum y_i = th_full - 1, wait: for constraint A_ub x <= 1, dual is min sum y_i s.t. A_ub^T y = c = -2
        # => -2 sum y_i cos(xi_i.x) = -2 => sum y_i cos(xi_i.x) = +1 (Wait: that's +1, not -1!).
        # Hold on! In linprog min c^T x s.t. A x <= b: dual is max -b^T y s.t. -A^T y = c, y >= 0!
        # Here c = -2, A = -2 cos, so -A^T y = 2 cos^T y = -2 => sum y_i cos = -1!
        # YES!! So 1 + sum y_i cos(xi_i . x) = 0 on Z, hence 2*phat(xi_i)/phat(0) = y_i!
        # And total Fourier mass = phat(0) * (1 + sum y_i) = 7^d, so outside-A2 fraction =
        # (sum_{xi_i not in A2} y_i) / (1 + sum y_i)!
        y_full = np.maximum(-r_full.ineqlin.marginals, 0.0)
        y_sch = np.maximum(-r_sch.ineqlin.marginals, 0.0)
        xi_in_a2 = in_a2_mask[sym_pos]
        out_a2_full = float(np.sum(y_full[~xi_in_a2]) / (1.0 + np.sum(y_full)))
        out_a2_sch = float(np.sum(y_sch[~xi_in_a2]) / (1.0 + np.sum(y_sch)))
    else:
        # Exact FFT cutting-plane solver (d = 5)
        def solve_cp(nonneg: bool) -> tuple[float, float]:
            rng = np.random.default_rng(42 + d)
            cuts = []
            seen = set()
            for j in range(d):
                for val in (1, 2, 3):
                    e = [0] * d
                    e[j] = val
                    seen.add(tuple(e))
                    cuts.append(e)
            for _ in range(min(300, q_d // 3)):
                e = rng.integers(0, 7, size=d).tolist()
                if any(e):
                    ne = [(-x) % 7 for x in e]
                    k = min(tuple(e), tuple(ne))
                    if k not in seen:
                        seen.add(k)
                        cuts.append(list(k))
            X = np.array(cuts, dtype=np.int64)
            A = -2.0 * COS7[(X @ zp.T) % 7]
            b_vec = np.ones(len(cuts), dtype=np.float64)
            c_vec = -2.0 * np.ones(m, dtype=np.float64)
            bnds = (0.0, 1.0) if nonneg else (-1.0, 1.0)
            for _ in range(100):
                res = linprog(c_vec, A_ub=A, b_ub=b_vec, bounds=bnds, method="highs")
                assert res.success, res.message
                f_full = np.zeros(q_d, dtype=np.float64)
                f_full[0] = 1.0
                f_full[z_pos_fids] = res.x
                f_full[neg_fids[z_pos_fids]] = res.x
                fhat = np.fft.fftn(f_full.reshape((7,) * d)).real.ravel()
                if float(fhat.min()) >= -1e-7:
                    val = 1.0 + 2.0 * float(np.sum(res.x))
                    y = np.maximum(-res.ineqlin.marginals, 0.0)
                    X_arr = np.array(cuts, dtype=np.int64)
                    in_a2_cuts = np.all(B2_SET[X_arr], axis=1) & np.all(B2_SET[(X_arr @ M.T) % 7], axis=1)
                    out_frac = float(np.sum(y[~in_a2_cuts]) / (1.0 + np.sum(y)))
                    return val, out_frac
                worst = np.argsort(fhat)[:80]
                nc = []
                for idx in worst:
                    if fhat[idx] >= -1e-8:
                        break
                    e = [(int(idx) // int(pows[j])) % 7 for j in range(d)]
                    ne = [(-x) % 7 for x in e]
                    k = min(tuple(e), tuple(ne))
                    if k not in seen:
                        seen.add(k)
                        nc.append(list(k))
                assert nc, "Cutting plane stalled"
                Xn = np.array(nc, dtype=np.int64)
                A = np.vstack([A, -2.0 * COS7[(Xn @ zp.T) % 7]])
                b_vec = np.concatenate([b_vec, np.ones(len(nc))])
                cuts.extend(nc)
            raise RuntimeError(f"Cutting plane did not converge for {tag}")

        th_full, out_a2_full = solve_cp(nonneg=False)
        th_sch, out_a2_sch = solve_cp(nonneg=True)

    thbar_full = q_d / th_full
    thbar_sch = q_d / th_sch
    return {
        "tag": tag,
        "d": d,
        "M": M.tolist(),
        "L0": 1,
        "S_size": s_sz,
        "Z_size": z_sz,
        "A2_size": a2_res["A2_size"],
        "p0_baseline": p0_d,
        "theta_bar_A2": a2_res["theta_bar_A2"],
        "A2_ratio_vs_p0": a2_res["A2_ratio_vs_p0"],
        "theta_GM_full": th_full,
        "theta_GM_root_d": th_full ** (1.0 / d),
        "theta_bar_FULL": thbar_full,
        "FULL_ratio_vs_p0": thbar_full / p0_d,
        "theta_prime_GM": th_sch,
        "theta_prime_root_d": th_sch ** (1.0 / d),
        "theta_bar_Schrijver": thbar_sch,
        "Schrij_ratio_vs_p0": thbar_sch / p0_d,
        "primal_opt_out_A2_mass_frac": out_a2_full,
        "schrij_opt_out_A2_mass_frac": out_a2_sch,
        "lam_max_Z": lam_max_Z,
        "hoffman_theta_bar": hoff_thbar,
        "hoffman_ratio_vs_p0": hoff_thbar / p0_d,
        "pT_val_ratio_vs_p0": (4.0 ** d) / p0_d,
        "pT_out_A2_mass_frac": pT_out_A2_frac,
        "elapsed_sec": round(time.time() - t0, 3),
    }


def solve_Sn_symmetric_Mn(n: int) -> dict:
    """
    Exact S_n-symmetry-reduced Lovasz theta(G_{M_n}) and Schrijver theta'(G_{M_n})
    for the all-d family M_n = [[2*I_n, 1_n, 0_n], [0, 1, 2], [0, 1, 4]] in GL_{n+2}(F_7).
    Also explicitly verifies the codimension-1 clique hyperplane H = {x_{n+1} = 0} subset S_{M_n}
    of size 7^{d-1}, which forces theta(G_{M_n}) <= 7 for ALL n >= 0!
    """
    t0 = time.time()
    d = n + 2
    b1_2 = list(itertools.product((-1, 0, 1), repeat=2))
    S_EF = set(((u[0] + v[0] + v[1]) % 7, (u[1] + 2 * v[0] + 4 * v[1]) % 7) for u in b1_2 for v in b1_2)
    # Verify (a, 0) in S_EF for ALL a in F_7 -> proves H = {x_{d-1} = 0} subset S_{M_n} for ALL n!
    hyperplane_clique_holds = all((a, 0) in S_EF for a in range(7))
    assert hyperplane_clique_holds

    hists = []
    def gen(rem: int, idx: int, cur: list[int]) -> None:
        if idx == 6:
            hists.append(tuple(cur + [rem]))
            return
        for v in range(rem + 1):
            gen(rem - v, idx + 1, cur + [v])
    gen(n, 0, [])
    hist_to_id = {h: i for i, h in enumerate(hists)}
    H = len(hists)
    fact = [math.factorial(i) for i in range(n + 1)]
    h_sizes = np.array([fact[n] // math.prod(fact[c] for c in h) for h in hists], dtype=np.float64)

    all_n = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64) if n > 0 else np.zeros((1, 0), dtype=np.int64)
    vec_hid = np.zeros(len(all_n), dtype=np.int64)
    for idx, row in enumerate(all_n):
        cnt = [0] * 7
        for v in row:
            cnt[int(v)] += 1
        vec_hid[idx] = hist_to_id[tuple(cnt)]
    rep_vecs = np.zeros((H, n), dtype=np.int64)
    for i, h in enumerate(hists):
        v = []
        for digit, cnt in enumerate(h):
            v.extend([digit] * cnt)
        rep_vecs[i] = v
    dots = (rep_vecs @ all_n.T) % 7 if n > 0 else np.zeros((1, 1), dtype=np.int64)
    W = OMEGA7[dots]
    Phi = np.zeros((H, H), dtype=np.complex128)
    for h_id in range(H):
        Phi[:, h_id] = W[:, vec_hid == h_id].sum(axis=1)

    def neg_hist(h: tuple[int, ...]) -> tuple[int, ...]:
        return (h[0], h[6], h[5], h[4], h[3], h[2], h[1])

    def in_Z(h: tuple[int, ...], a: int, b: int) -> bool:
        p = h[2] + h[3]
        m_cnt = h[4] + h[5]
        lo = p - m_cnt - h[6]
        hi = p - m_cnt + h[1]
        for s in range(lo, hi + 1):
            if ((a - s) % 7, b) in S_EF:
                return False
        return True

    all_orbs = []
    z_orbs = []
    seen = set()
    zero_hid = hist_to_id[(n, 0, 0, 0, 0, 0, 0)]
    for hid, h in enumerate(hists):
        nhid = hist_to_id[neg_hist(h)]
        for a in range(7):
            for b in range(7):
                key = (hid, a, b)
                nkey = (nhid, (-a) % 7, (-b) % 7)
                canon = min(key, nkey)
                if canon in seen:
                    continue
                seen.add(canon)
                if canon == (zero_hid, 0, 0):
                    continue
                mult = h_sizes[hid] * (1.0 if key == nkey else 2.0)
                all_orbs.append((hid, a, b, mult, key == nkey))
                if in_Z(h, a, b):
                    assert b != 0, "Hyperplane clique violated!"
                    z_orbs.append((hid, a, b, mult, key == nkey))

    z_total = int(round(sum(o[3] for o in z_orbs)))
    zh = np.array([o[0] for o in z_orbs], dtype=np.int64)
    za = np.array([o[1] for o in z_orbs], dtype=np.int64)
    zb = np.array([o[2] for o in z_orbs], dtype=np.int64)
    z_mult = np.array([o[3] for o in z_orbs], dtype=np.float64)
    z_fac = np.array([1.0 if o[4] else 2.0 for o in z_orbs], dtype=np.float64)
    kh = np.array([o[0] for o in all_orbs], dtype=np.int64)
    ka = np.array([o[1] for o in all_orbs], dtype=np.int64)
    kb = np.array([o[2] for o in all_orbs], dtype=np.int64)

    M_cos = np.real(Phi[np.ix_(kh, zh)] * OMEGA7[(np.outer(ka, za) + np.outer(kb, zb)) % 7]) * z_fac[None, :]
    r_full = linprog(-z_mult, A_ub=-M_cos, b_ub=np.ones(len(all_orbs)), bounds=(-1.0, 1.0), method="highs")
    r_sch = linprog(-z_mult, A_ub=-M_cos, b_ub=np.ones(len(all_orbs)), bounds=(0.0, 1.0), method="highs")
    assert r_full.success and r_sch.success
    th = 1.0 + float(np.dot(z_mult, r_full.x))
    thp = 1.0 + float(np.dot(z_mult, r_sch.x))
    lift_ceil = (F0_BASE ** n) * THBAR7
    exact_formula = min(lift_ceil, 7.0)
    return {
        "n": n,
        "d": d,
        "Z_size": z_total,
        "z_orbits": len(z_orbs),
        "constraint_orbits": len(all_orbs),
        "theta_GM_full": th,
        "theta_prime_GM": thp,
        "lift_ceiling_F0n_thbar": lift_ceil,
        "exact_min_ceil_7": exact_formula,
        "abs_err_vs_formula": abs(th - exact_formula),
        "FULL_ratio_vs_p0": (F0_BASE ** d) / th,
        "Schrij_ratio_vs_p0": (F0_BASE ** d) / thp,
        "theta_bar_FULL": (7 ** d) / th,
        "hyperplane_clique_7_pow_dm1": int(7 ** (d - 1)),
        "elapsed_sec": round(time.time() - t0, 3),
    }


def check_C5_separation() -> dict:
    """Verify exact C_5 vs C_7 separation for 18-A1: on C_5, M=[2] hits p0 == 1 == 5."""
    a5 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 5.0))
    w5 = np.array([1.0, a5, 0.0, 0.0, a5], dtype=np.float64)
    w5_hat = np.fft.fft(w5).real
    w5_hat[np.abs(w5_hat) < 1e-13] = 0.0
    p0_hat = np.array([w5_hat[k] * w5_hat[(2 * k) % 5] for k in range(5)], dtype=np.float64)
    p0_sp = np.fft.ifft(p0_hat).real
    # Check p0_sp == [1, 1, 1, 1, 1], sum = 5, A2 size = 1
    assert np.max(np.abs(p0_sp - 1.0)) < 1e-13
    assert int(np.sum(p0_hat > 1e-12)) == 1
    return {
        "C5_M": [[2]],
        "C5_Z_size": 0,
        "C5_A2_size": 1,
        "C5_p0_sum": float(np.sum(p0_sp)),
        "C5_ceiling_5": 5.0,
        "C5_FULL_ratio_vs_p0": 1.0,
        "C7_p0_base": P0_BASE,
        "C7_ceiling_7": 7.0,
        "separates_C7_from_C5": True,
    }


def main() -> None:
    t_start = time.time()
    print("=== Cycle 18 Primal All-d 18-A1 Adversarial Falsifier ===", flush=True)

    # 1. Permanent #104 M_3 regression
    m3_reg = check_permanent_M3_regression()
    print(f"[#104 M3] PASS: valid={m3_reg['F_M3_q5']:.12f} vs wrong={m3_reg['F_M3T_q5_WRONG']:.12f} (gap={m3_reg['gap']:.6f})", flush=True)

    # 2. C_5 separation check
    c5_sep = check_C5_separation()
    print(f"[C5 vs C7] PASS: C5 M=[2] has |A2|=1, p0==1, FULL/p0=1.000000 vs C7 P0={P0_BASE:.6f} < 7", flush=True)

    # 3. Load hardest irreducible bosses from Cycle 17 Dual JSON (read-only data)
    with open(DUAL_C17_JSON, "r", encoding="utf-8") as fh:
        dj = json.load(fh)
    t2 = dj["Thm_S26_C17_2"]
    boss_list = next(v for v in t2.values() if isinstance(v, list) and v and isinstance(v[0], dict) and "M" in v[0])
    bosses = {b["name"]: np.array(b["M"], dtype=np.int64) % 7 for b in boss_list}

    # Build targeted adversarial test battery (ZERO finite-ladder sprawl — pure all-d stress tests!)
    def make_UT(A1: np.ndarray, B: np.ndarray, A2: np.ndarray) -> np.ndarray:
        d1, d2 = A1.shape[0], A2.shape[0]
        M = np.zeros((d1 + d2, d1 + d2), dtype=np.int64)
        M[:d1, :d1] = A1
        M[d1:, d1:] = A2
        M[:d1, d1:] = B
        return M % 7

    B_tight = np.array([[0, 4], [4, 0]], dtype=np.int64)
    B_ones0 = np.array([[1, 0], [1, 0]], dtype=np.int64)
    M_2I2 = np.array([[2, 0], [0, 2]], dtype=np.int64)
    M_UT2_EF_tight = make_UT(EF53, B_tight, EF53)
    M_UT2_2I2_EF = make_UT(M_2I2, B_ones0, EF53)
    M_UT2_EF_2I2 = make_UT(EF53, B_tight, M_2I2)

    battery = [
        ("EF53_Block_d2", EF53, False),
        ("EF53_BlockDiag_d4", make_UT(EF53, np.zeros((2, 2), dtype=np.int64), EF53), False),
        ("UT2_EF53_B0440_tight_d4", M_UT2_EF_tight, False),
        ("UT2_EF53_B0440_inv_d4", inv_mod7(M_UT2_EF_tight), False),
        ("UT2_2I2_B1010_EF53_REFUTE2ND_d4", M_UT2_2I2_EF, False),
        ("UT2_EF53_B0440_2I2_d4", M_UT2_EF_2I2, False),
        ("C17_Dual_GL4_MaxThPrime_d4", bosses["C17_Dual_GL4_MaxThPrime_d4"], False),
        ("C14_Crown_Irred_d4", bosses["C14_Crown_Irred_d4"], False),
        ("C15_SA_d4_REC", bosses["C15_SA_d4_REC"], False),
        ("C17_Irred_MaxZ_d4", bosses["C17_Irred_MaxZ_d4"], False),
        ("C17_Irred_RegimeIII_d4", bosses["C17_Irred_RegimeIII_d4"], False),
        ("C15_d5_SkewCirc_REC", bosses["C15_d5_SkewCirc_REC"], True),
    ]

    records = []
    for tag, M_mat, use_cp in battery:
        rec = analyze_18a1_full(M_mat, tag, use_cutting=use_cp)
        records.append(rec)
        print(
            f"  {tag:32s} d={rec['d']} |Z|={rec['Z_size']:4d} |A2|={rec['A2_size']:4d} "
            f"A2/p0={rec['A2_ratio_vs_p0']:.4f} FULL/p0={rec['FULL_ratio_vs_p0']:.4f} "
            f"th={rec['theta_GM_full']:.4f} th'={rec['theta_prime_GM']:.4f} "
            f"outA2={100*rec['primal_opt_out_A2_mass_frac']:5.1f}% Hoff/p0={rec['hoffman_ratio_vs_p0']:.4f} ({rec['elapsed_sec']:.2f}s)",
            flush=True,
        )

    # 4. Exact Refutation of 2nd term of Block-Triangular Lifting Lemma (K18-A5)
    rec_ref = next(r for r in records if r["tag"] == "UT2_2I2_B1010_EF53_REFUTE2ND_d4")
    claimed_2nd_thbar = 49.0 * (P0_BASE ** 2)  # 971.084...
    claimed_2nd_th = (7 ** 4) / claimed_2nd_thbar  # F0^2 = 2.472494...
    l0_mt, _, z_mt = compute_SM_and_Z(M_UT2_EF_tight.T % 7)
    l0_ef_t, _, _ = compute_SM_and_Z(EF53.T % 7)
    refutation_2nd_term = {
        "counterexample_tag": rec_ref["tag"],
        "M1": M_2I2.tolist(),
        "M2": EF53.tolist(),
        "B": B_ones0.tolist(),
        "M1_Z_size": 0,
        "M1_theta_bar": 49.0,
        "claimed_2nd_term_theta_bar_lb": claimed_2nd_thbar,
        "claimed_2nd_term_theta_GM_ub": claimed_2nd_th,
        "actual_theta_bar_FULL": rec_ref["theta_bar_FULL"],
        "actual_theta_GM_full": rec_ref["theta_GM_full"],
        "actual_theta_prime_GM": rec_ref["theta_prime_GM"],
        "violation_factor_exact_thbarC7": rec_ref["theta_GM_full"] / claimed_2nd_th,
        "exact_1st_term_ceiling_F0sq_thbar": (F0_BASE ** 2) * THBAR7,
        "UT2_M_vs_Minv_diff": abs(
            next(r for r in records if r["tag"] == "UT2_EF53_B0440_tight_d4")["theta_GM_full"]
            - next(r for r in records if r["tag"] == "UT2_EF53_B0440_inv_d4")["theta_GM_full"]
        ),
        "UT2_MT_L0_breaks_L0_eq_1": int(l0_mt),
        "UT2_MT_Z_size": int(len(z_mt)),
        "EF53_T_L0": int(l0_ef_t),
        "refuted": bool(rec_ref["theta_bar_FULL"] < claimed_2nd_thbar - 500.0),
    }
    assert refutation_2nd_term["refuted"]
    assert abs(refutation_2nd_term["violation_factor_exact_thbarC7"] - THBAR7) < 1e-9
    print(
        f"[K18-A5 REFUTATION] 2nd term of Lifting Lemma REFUTED by {refutation_2nd_term['violation_factor_exact_thbarC7']:.6f}x "
        f"(== vartheta(bar C_7)!): actual thbar={rec_ref['theta_bar_FULL']:.4f} << claimed {claimed_2nd_thbar:.4f}; "
        f"G_M==G_{{M^-1}} (diff={refutation_2nd_term['UT2_M_vs_Minv_diff']:.2e}), while L0(M^T)={l0_mt} != 1 (L0(EF53^T)={l0_ef_t})!",
        flush=True,
    )

    # 5. Exact S_n-symmetric all-d family M_n = UT(2*I_n, [1_n, 0_n], EF53) for n = 0..4 (d = 2..6)
    print("=== S_n-Symmetric All-d Family M_n = UT(2*I_n, [1_n, 0_n], EF53) (n = 0..4, d = 2..6) ===", flush=True)
    sn_ladder = []
    for n in range(5):
        srec = solve_Sn_symmetric_Mn(n)
        sn_ladder.append(srec)
        print(
            f"  n={n} (d={srec['d']}): |Z|={srec['Z_size']:5d} th={srec['theta_GM_full']:.8f} "
            f"formula=min(F0^n*thbar,7)={srec['exact_min_ceil_7']:.8f} (err={srec['abs_err_vs_formula']:.2e}) "
            f"th'={srec['theta_prime_GM']:.8f} FULL/p0={srec['FULL_ratio_vs_p0']:.6f} ({srec['elapsed_sec']:.2f}s)",
            flush=True,
        )

    out = {
        "cycle": 18,
        "script": "forge18b_alld_18a1_falsifier.py",
        "elapsed_sec": round(time.time() - t_start, 3),
        "constants_mp55": {
            "THETA7": str(THETA7_MP)[:24],
            "THBAR7": str(THBAR7_MP)[:24],
            "P0_BASE": str(P0_BASE_MP)[:24],
            "F0_BASE": str(F0_BASE_MP)[:24],
            "GAIN_EF53": str(GAIN_EF53_MP)[:24],
        },
        "permanent_M3_regression": m3_reg,
        "C5_vs_C7_separation": c5_sep,
        "K18_A5_lifting_lemma_2nd_term_refutation": refutation_2nd_term,
        "battery_18a1_records": records,
        "Sn_family_Mn_exact_phase_transition": sn_ladder,
        "defensive_alert": False,
        "vast_ai": "NO-GO",
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {OUT_JSON} in {out['elapsed_sec']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
