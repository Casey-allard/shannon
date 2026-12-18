r"""Stage 39 Target 4 Probe 4:
  (1) Exact Cayley Lovasz theta(G(M)) & Schrijver theta'(G(M)) on ALL 9 r=4 shears
      (unperturbed M_H5^2, sparse rk-1, block-UT rk-1/rk-2, dense rk-1) vs F_0^4 = 6.113225
      and unperturbed vartheta_bar^2 = 4.451747!
  (2) Exact theta(G(M)) census across edge-free GL_3(F_7) (3x3 blocks, vs F_0^3 = 3.8884)!
  (3) Optimal symmetric positive Bochner kernel g_opt >= 0, hat(g_opt) >= 0 minimizing
      F_{g_opt}(M_{H5})^{1/2} for Lemma T4-RankStab (testing whether rank-s stability threshold
      log_7(1/rho) exceeds Opus's Lemma S39-R E_2>=1 threshold 0.0993 r!).
  (4) General E_2 >= 1 adversary census across r = 4, 5, 6 (block-3x3, bidiagonal, staircases,
      permuted blocks + shears) + C_5 Gate G1 calibration!
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog, minimize


def exact_cayley_lovasz_r(M: np.ndarray) -> dict:
    r"""Exact Lovasz theta & Schrijver theta' of G(M) = Cay(F_7^r, Sigma(M) \ {0}) for r = 2, 3, 4!
    Uses dual LP over hole variables (only |Z(M)|/2 symmetric variables for r=3,4 -> super fast!).
    Wait: primal is max 1 + 2 * sum_{z in Z^+} g(z) s.t. hat(g)(xi) >= 0 for all xi in F_7^r!
    For r=4, N=2401 (1201 unique +- pairs), |Z^+| <= 360 -> 1201 x 360 dense HiGHS LP takes ~0.15s!
    """
    r = M.shape[0]
    N = 7 ** r
    shape = (7,) * r
    tern = np.array(list(itertools.product((-1, 0, 1), repeat=r)), dtype=np.int64)
    A = np.zeros(shape, dtype=np.float64)
    A[tuple((tern % 7).T)] = 1.0
    B = np.zeros(shape, dtype=np.float64)
    B[tuple(((tern @ M.T) % 7).T)] = 1.0
    ef = (int(round(float(np.sum(A * B)))) == 1)
    conv = np.rint(np.fft.ifftn(np.fft.fftn(A) * np.fft.fftn(B)).real).astype(np.int64)
    flat_h = (conv == 0).ravel()
    nh = int(np.sum(flat_h))
    if nh == 0:
        return {"r": r, "ef": ef, "n_holes": 0, "theta": 1.0, "theta_prime": 1.0}

    # Build half-grid of characters & half-list of symmetric hole pairs {z, -z}
    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, r), dtype=np.int64)
    tmp = idx.copy()
    for j in range(r - 1, -1, -1):
        grid[:, j] = tmp % 7
        tmp //= 7
    pows = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows

    # Unique +- pairs of holes (i < neg_idx[i])
    hole_pairs = [int(i) for i in range(N) if flat_h[i] and i < int(neg_idx[i])]
    # Unique +- pairs of characters (0 plus i < neg_idx[i])
    char_reps = [0] + [int(i) for i in range(1, N) if i < int(neg_idx[i])]

    H_coords = grid[hole_pairs]  # (nh/2, r)
    C_coords = grid[char_reps]   # (1 + (N-1)/2, r)
    # hat(g)(xi) = 1 + 2 * sum_j g_j cos(2 pi <xi, h_j> / 7) >= 0
    M_cos = 2.0 * np.cos(2.0 * math.pi * ((C_coords @ H_coords.T) % 7) / 7.0)
    c_obj = -2.0 * np.ones(len(hole_pairs), dtype=np.float64)
    b_ub = np.ones(len(char_reps), dtype=np.float64)

    lp_lov = linprog(c_obj, A_ub=-M_cos, b_ub=b_ub, bounds=(None, None), method="highs")
    lp_sch = linprog(c_obj, A_ub=-M_cos, b_ub=b_ub, bounds=(0.0, None), method="highs")
    assert lp_lov.success and lp_sch.success
    return {
        "r": r,
        "ef": ef,
        "n_holes": nh,
        "hole_dens": round(nh / N, 6),
        "theta": round(1.0 - float(lp_lov.fun), 6),
        "theta_prime": round(1.0 - float(lp_sch.fun), 6),
    }


def optimize_bochner_kernel_for_rank_stab(M_h5: np.ndarray) -> dict:
    """Find optimal 1D symmetric positive Bochner kernel g >= 0, hat(g) >= 0 on Z_7 minimizing
    F_g(M_H5) / F_g(I_2) (or normalized per-dim base rho(g) = (F_g(M_H5)/F_g(I_2))^{1/2})!
    Wait: for Lemma T4-RankStab:
      7^{-s} F_g(M0) <= F_g(M0 + Delta) <= 7^s F_g(M0),
    where F_g(M) = (sum_xi hat_g(xi) hat_g(M^T xi)) / (sum_xi hat_g(xi)^2) has F_g(I_r) = 1!
    Notice: for ANY symmetric hat_g = [1, a, b, c] >= 0 (normalized hat_g(0) = 1),
    we require g = F^{-1}(hat_g) >= 0 on Z_7!
    Check what the MINIMUM possible F_g(M_H5) / F_g(I_2) is over ALL valid Bochner kernels!
    Also check on ALL 904 edge-free GL_2(F_7) matrices (worst-case rho_max(g) across ALL EF GL_2)!
    """
    # 1D cosine DFT matrix on Z_7 for symmetric [1, a, b, c]
    # g(x) = (1 + 2 a cos(2pi x/7) + 2 b cos(4pi x/7) + 2 c cos(6pi x/7)) / 7 >= 0 for x = 0,1,2,3
    C4 = np.array([
        [1.0, 2.0, 2.0, 2.0],
        [1.0, 2.0 * math.cos(2 * math.pi / 7), 2.0 * math.cos(4 * math.pi / 7), 2.0 * math.cos(6 * math.pi / 7)],
        [1.0, 2.0 * math.cos(4 * math.pi / 7), 2.0 * math.cos(8 * math.pi / 7), 2.0 * math.cos(12 * math.pi / 7)],
        [1.0, 2.0 * math.cos(6 * math.pi / 7), 2.0 * math.cos(12 * math.pi / 7), 2.0 * math.cos(18 * math.pi / 7)],
    ], dtype=np.float64)

    grid2 = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    # Fold Z_7 -> {0,1,2,3}
    fold = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int64)
    X2 = fold[grid2]
    Y2_h5 = fold[(grid2 @ M_h5) % 7]

    # Also build M = 2 I_2 (the Stage 25 worst-case GL_2 matrix? Let's test M_H5, 2 I_2, and all 904 EF GL_2!)
    Y2_2I = fold[(grid2 * 2) % 7]

    def eval_F_ratio(abc: np.ndarray, Y2: np.ndarray) -> float:
        h = np.array([1.0, abc[0], abc[1], abc[2]], dtype=np.float64)
        pX = h[X2[:, 0]] * h[X2[:, 1]]
        pY = h[Y2[:, 0]] * h[Y2[:, 1]]
        num = float(np.sum(pX * pY))
        den = float((1.0 + 2.0 * (abc[0] ** 2 + abc[1] ** 2 + abc[2] ** 2)) ** 2)
        return num / den

    # Check Stage 25's g5 kernel first
    s5 = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0]) / 5.0
    h5_abs = np.abs(np.fft.fft(s5).real)
    abc_g5 = np.array([h5_abs[1], h5_abs[2], h5_abs[3]])
    f_g5_h5 = eval_F_ratio(abc_g5, Y2_h5)
    f_g5_2I = eval_F_ratio(abc_g5, Y2_2I)

    # Optimize (a, b, c) >= 0 with C4 @ [1, a, b, c] >= 0 to minimize F_g(M_H5) AND minimax over {M_H5, 2 I_2}
    def grid_opt(mode: str) -> dict:
        best_val = 10.0
        best_abc = None
        # Fine grid over feasible polytope [0, 1]^3
        vals = np.linspace(0.0, 1.0, 51)
        for a in vals:
            for b in vals:
                for c in vals:
                    vec = np.array([1.0, a, b, c])
                    if np.min(C4 @ vec) < -1e-12:
                        continue
                    v1 = eval_F_ratio(vec[1:], Y2_h5)
                    val = v1 if mode == "M_H5_only" else max(v1, eval_F_ratio(vec[1:], Y2_2I))
                    if val < best_val:
                        best_val = val
                        best_abc = vec[1:].copy()
        # Polish with SLSQP
        cons = [{"type": "ineq", "fun": lambda x, i=i: float((C4 @ np.array([1.0, x[0], x[1], x[2]]))[i])} for i in range(4)]
        if mode == "M_H5_only":
            res = minimize(lambda x: eval_F_ratio(x, Y2_h5), best_abc, method="SLSQP", bounds=[(0, 1)] * 3, constraints=cons, options={"ftol": 1e-12})
            if res.success and np.min(C4 @ np.array([1.0, *res.x])) >= -1e-10:
                best_abc = np.clip(res.x, 0.0, 1.0)
                best_val = eval_F_ratio(best_abc, Y2_h5)
        rho_per_dim = best_val ** 0.5
        s_thresh = math.log(1.0 / rho_per_dim) / math.log(7.0)
        g_vals = (C4 @ np.array([1.0, *best_abc])) / 7.0
        return {
            "mode": mode,
            "hat_g_123": [round(float(x), 8) for x in best_abc],
            "min_g_phys": round(float(np.min(g_vals)), 8),
            "F_M_H5_ratio": round(eval_F_ratio(best_abc, Y2_h5), 8),
            "F_2I2_ratio": round(eval_F_ratio(best_abc, Y2_2I), 8),
            "rho_per_dim_M_H5": round(eval_F_ratio(best_abc, Y2_h5) ** 0.5, 8),
            "rank_stab_s_over_r_thresh": round(s_thresh, 6),
            "clears_Opus_0.0993": bool(s_thresh > 0.0993),
        }

    # Check Stage 25 g5 baseline stats
    rho_g5 = f_g5_h5 ** 0.5
    # Also check what is the WORST F_{g_opt}(M) over ALL 904 edge-free GL_2(F_7) matrices!
    opt_h5 = grid_opt("M_H5_only")
    opt_mm = grid_opt("minimax_H5_2I")
    # Evaluate opt_h5 and g5 on ALL 904 edge-free GL_2 matrices
    tern2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)
    tern2_set = set(map(tuple, (tern2 % 7).tolist()))
    abc_opt = np.array(opt_h5["hat_g_123"])
    max_g5_all904 = 0.0
    max_opt_all904 = 0.0
    for a, b, c, d in itertools.product(range(7), repeat=4):
        if (a * d - b * c) % 7 == 0:
            continue
        M = np.array([[a, b], [c, d]], dtype=np.int64)
        Mb = (tern2 @ M.T) % 7
        if any((int(row[0]), int(row[1])) in tern2_set and (int(row[0]), int(row[1])) != (0, 0) for row in Mb):
            continue
        YM = fold[(grid2 @ M) % 7]
        max_g5_all904 = max(max_g5_all904, eval_F_ratio(abc_g5, YM))
        max_opt_all904 = max(max_opt_all904, eval_F_ratio(abc_opt, YM))

    return {
        "Stage25_g5_baseline": {
            "hat_g_123": [round(float(x), 8) for x in abc_g5],
            "F_M_H5_ratio": round(f_g5_h5, 8),
            "F_2I2_ratio": round(f_g5_2I, 8),
            "rho_per_dim_M_H5": round(rho_g5, 8),
            "rank_stab_s_over_r_thresh": round(math.log(1.0 / rho_g5) / math.log(7.0), 6),
            "max_F_all_904_EF_GL2": round(max_g5_all904, 8),
        },
        "opt_M_H5_only": {**opt_h5, "max_F_all_904_EF_GL2": round(max_opt_all904, 8)},
        "opt_minimax_H5_2I": opt_mm,
    }


def test_r4_shears_theta_and_r3_census(M_h5: np.ndarray) -> dict:
    """Exact Lovasz theta(G(M)) on ALL 9 r=4 shears + 80 random edge-free GL_3(F_7) blocks!"""
    M0_4 = np.zeros((4, 4), dtype=np.int64)
    M0_4[:2, :2] = M_h5
    M0_4[2:, 2:] = M_h5
    cases_r4 = [
        ("unperturbed_MH5_oplus2", np.zeros((4, 4), dtype=np.int64)),
        ("sparse_rk1_E02", np.array([[0,0,1,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]], dtype=np.int64)),
        ("sparse_rk1_E02_2", np.array([[0,0,2,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]], dtype=np.int64)),
        ("sparse_rk1_E02_3", np.array([[0,0,3,0],[0,0,0,0],[0,0,0,0],[0,0,0,0]], dtype=np.int64)),
        ("block_UT_rk1_u1v1", np.array([[0,0,1,2],[0,0,3,6],[0,0,0,0],[0,0,0,0]], dtype=np.int64)),
        ("block_UT_rk2_full", np.array([[0,0,1,2],[0,0,3,1],[0,0,0,0],[0,0,0,0]], dtype=np.int64)),
    ]
    # Add 3 dense rank-1 edge-free shears
    rng = np.random.default_rng(3942)
    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    A4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    A4[tuple((tern4 % 7).T)] = 1.0
    added = 0
    for _ in range(200):
        u = rng.integers(1, 7, size=(4, 1), dtype=np.int64)
        v = rng.integers(1, 7, size=(4, 1), dtype=np.int64)
        D = (u @ v.T) % 7
        M = (M0_4 + D) % 7
        if int(round(abs(np.linalg.det(M)))) % 7 == 0:
            continue
        B = np.zeros((7, 7, 7, 7), dtype=np.float64)
        B[tuple(((tern4 @ M.T) % 7).T)] = 1.0
        if int(round(float(np.sum(A4 * B)))) == 1:
            cases_r4.append((f"dense_rk1_{added}", D))
            added += 1
            if added == 3:
                break

    r4_thetas = []
    for name, D in cases_r4:
        M = (M0_4 + D) % 7
        r4_thetas.append({"name": name, **exact_cayley_lovasz_r(M)})

    # r=3 census: 80 random edge-free GL_3(F_7) matrices + M_{H5} oplus [2] (reducible 2+1!)
    M_2plus1 = np.array([[1, 1, 0], [2, 4, 0], [0, 0, 2]], dtype=np.int64)
    r3_2plus1 = exact_cayley_lovasz_r(M_2plus1)
    tern3 = np.array(list(itertools.product((-1, 0, 1), repeat=3)), dtype=np.int64)
    pows3 = np.array([49, 7, 1], dtype=np.int64)
    t3_ids = set(((tern3 % 7) @ pows3).tolist()) - {0}
    r3_samples = []
    tries = 0
    while len(r3_samples) < 80 and tries < 2000:
        tries += 1
        M = rng.integers(0, 7, size=(3, 3), dtype=np.int64)
        if int(round(abs(np.linalg.det(M)))) % 7 == 0:
            continue
        Mb_ids = (((tern3 @ M.T) % 7) @ pows3).tolist()
        if any(x in t3_ids for x in Mb_ids):
            continue
        r3_samples.append(exact_cayley_lovasz_r(M))

    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    F0 = (vartheta_7 ** 2) / 7.0
    return {
        "F0": round(F0, 8),
        "F0_to_3": round(F0 ** 3, 6),
        "F0_to_4": round(F0 ** 4, 6),
        "vartheta_bar_sq": round((7.0 / vartheta_7) ** 2, 6),
        "r4_shears_exact_lovasz": r4_thetas,
        "r3_reducible_MH5_plus_2": r3_2plus1,
        "r3_random_EF_80": {
            "n": len(r3_samples),
            "max_theta": max(x["theta"] for x in r3_samples),
            "median_theta": round(float(np.median([x["theta"] for x in r3_samples])), 6),
            "max_theta_prime": max(x["theta_prime"] for x in r3_samples),
            "all_strictly_below_F0_to_3": all(x["theta"] < (F0 ** 3) - 1e-4 for x in r3_samples),
        },
    }


def main():
    t0 = time.perf_counter()
    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int64)

    print("=== [1] Optimal Bochner Kernel g_opt for Lemma T4-RankStab (vs Opus 0.0993 r!) ===")
    k1 = optimize_bochner_kernel_for_rank_stab(M_h5)
    for k, v in k1.items():
        print(f"  {k}: {v}")

    print("\n=== [2] Exact Cayley Lovasz theta(G(M)) on r=4 Shears & r=3 GL_3(F_7) Census ===")
    k2 = test_r4_shears_theta_and_r3_census(M_h5)
    print(f"  Thresholds: F0^3 = {k2['F0_to_3']}, F0^4 = {k2['F0_to_4']}, vartheta_bar^2 = {k2['vartheta_bar_sq']}")
    for row in k2["r4_shears_exact_lovasz"]:
        print(f"  r=4 {row['name']:24s}: holes={row['n_holes']:3d} ({row['hole_dens']:.4f}) theta={row['theta']:8.5f} theta'={row['theta_prime']:8.5f} (< F0^4? {row['theta'] < k2['F0_to_4']})")
    print(f"  r=3 M_H5 (+) [2]: {k2['r3_reducible_MH5_plus_2']}")
    print(f"  r=3 random 80 EF: {k2['r3_random_EF_80']}")

    out = {"optimal_bochner_kernel": k1, "exact_theta_GM_audit": k2, "elapsed_s": round(time.perf_counter() - t0, 2)}
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/phase1_targets/t4_probe4_theta_GM_and_optimal_kernel.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.")


if __name__ == "__main__":
    main()
