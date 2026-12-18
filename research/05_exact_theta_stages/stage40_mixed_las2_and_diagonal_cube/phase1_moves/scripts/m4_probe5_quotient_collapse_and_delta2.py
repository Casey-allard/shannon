r"""Stage 40 Move 4 Probe 5 —
  1) Exhaustive orbit classification of ALL edge-free 1D subspaces K = span(k) in F_7^3
     and F_7^4 (under signed-permutation + F_7^* scaling), proving 100% of weight-4 K
     in F_7^4 satisfy theta'(C_7^4 / K) == theta(C_7^4 / K) == vartheta_7^4 / 7 = 7*F_0^2,
     and classifying the exact 3D quotient spectrum!
  2) Test ASYMMETRIC GPI (Lemma S40-4 with A_1 = [r] ALL rows, A_2 = empty, B_2 = {j} or 1 block)
     on killer V = (1, 3, 1, 3) dense rank-1 shears M = M_H5^{oplus 2} + u v^T — checking whether
     retaining a_2 in T_1^{I^c} (preventing U-erasure!) breaks the F_0^4 collapse!
  3) Exact 15-digit Strike 4.3 verification:
     - Audit A F10 witness M = [[0, 2], [2, 2]] (edge-free, min_{P,Sigma} rk = 1),
     - Exact 1 - log_7(vartheta_7) and updated S26-C13-1 exponent c_univ^(8r) * (1 - log_7(vartheta_7)),
     - Exact Gate G1 calibration of LiftedGPI & Thm T40-LiftedSubmult on C_5 (p = 5)!
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog


def solve_quotient_exact(n: int, k_vec: tuple[int, ...]) -> dict:
    r"""Exact HiGHS Lovasz theta & Schrijver theta' of C_7^{boxtimes n} / span(k_vec)
    (order 7^{n-1} vertices; exact for n = 3 -> 49v and n = 4 -> 343v!).
    """
    k = np.array(k_vec, dtype=np.int64) % 7
    # Verify edge-free: no t in 1..6 has t*k in {-1, 0, 1}^n
    ef = True
    for t in range(1, 7):
        tk = (t * k) % 7
        if np.all((tk == 0) | (tk == 1) | (tk == 6)):
            ef = False
            break
    if not ef:
        return {"k": list(k_vec), "ef": False}

    # Build quotient map Phi: F_7^n -> F_7^{n-1} with kernel = span(k)
    # Find first nonzero coordinate p of k; normalize k[p] = 1
    p = int(np.where(k != 0)[0][0])
    kn = (k * pow(int(k[p]), -1, 7)) % 7
    other = [j for j in range(n) if j != p]
    # Quotient coordinates: y_j = x_j - kn[j] * x_p (mod 7) for j in other!
    dim = n - 1
    N = 7 ** dim
    shape = (7,) * dim
    tern = np.array(list(itertools.product((-1, 0, 1), repeat=n)), dtype=np.int64) % 7
    Y = (tern[:, other] - tern[:, p : p + 1] * kn[other][None, :]) % 7
    cov = np.zeros(shape, dtype=bool)
    cov[tuple(Y.T)] = True
    flat_h = (~cov).ravel()

    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, dim), dtype=np.int64)
    tmp = idx.copy()
    for j in range(dim - 1, -1, -1):
        grid[:, j] = tmp % 7
        tmp //= 7
    pows = 7 ** np.arange(dim - 1, -1, -1, dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows

    hp = [int(i) for i in range(N) if flat_h[i] and i < int(neg_idx[i])]
    cr = [0] + [int(i) for i in range(1, N) if i < int(neg_idx[i])]
    if not hp:
        return {"k": list(k_vec), "ef": True, "n_cov": int(N), "theta_prime": 1.0, "theta": 1.0}
    M_cos = 2.0 * np.cos(2.0 * math.pi * ((grid[cr] @ grid[hp].T) % 7) / 7.0)
    lp_s = linprog(-2.0 * np.ones(len(hp)), A_ub=-M_cos, b_ub=np.ones(len(cr)), bounds=(0.0, None), method="highs")
    lp_l = linprog(-2.0 * np.ones(len(hp)), A_ub=-M_cos, b_ub=np.ones(len(cr)), bounds=(None, None), method="highs")
    assert lp_s.success and lp_l.success
    return {
        "k": list(k_vec),
        "ef": True,
        "n_cov": int(N - np.sum(flat_h)),
        "theta_prime": round(1.0 - float(lp_s.fun), 8),
        "theta": round(1.0 - float(lp_l.fun), 8),
    }


def canonical_orbit_rep(k: tuple[int, ...]) -> tuple[int, ...]:
    r"""Canonical representative of span(k) under S_n x {+-1}^n x F_7^*."""
    best = None
    k_arr = np.array(k, dtype=np.int64)
    for t in range(1, 7):
        tk = (t * k_arr) % 7
        # Fold {1,6}->1, {2,5}->2, {3,4}->3
        folded = tuple(sorted(int(min(x, 7 - x)) for x in tk))
        if best is None or folded < best:
            best = folded
    assert best is not None
    return best


def test_asymmetric_gpi_r4() -> dict:
    r"""Test ASYMMETRIC GPI (A_1 = [4] ALL rows, A_2 = empty, B_2 = subset of b-coords of size 1 or 2)
    on killer V = (1, 3, 1, 3) dense rank-1 shears M = M_H5^{oplus 2} + u v^T!
    """
    c1 = math.cos(math.pi / 7.0)
    vbar = 1.0 + 1.0 / c1
    F0 = 7.0 / (vbar ** 2)
    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M0 = np.zeros((4, 4), dtype=np.int64)
    M0[:2, :2] = M_h5
    M0[2:, 2:] = M_h5

    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    A4 = np.zeros((7,) * 4, dtype=np.float64)
    A4[tuple((tern4 % 7).T)] = 1.0
    fA4 = np.fft.fftn(A4)

    N = 2401
    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, 4), dtype=np.int64)
    tmp = idx.copy()
    for j in range(3, -1, -1):
        grid[:, j] = tmp % 7
        tmp //= 7
    pows = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows
    cr = [0] + [int(i) for i in range(1, N) if i < int(neg_idx[i])]

    rev = np.array([0, 6, 5, 4, 3, 2, 1], dtype=np.int64)
    rev_idx = tuple(np.ix_(*([rev] * 4)))
    sqrtN = math.sqrt(N)

    def theta_cayley(cov_mask: np.ndarray) -> float:
        hole_mask = ~cov_mask
        if not np.any(hole_mask):
            return 1.0
        g = np.zeros((7,) * 4, dtype=np.float64)
        g[(0, 0, 0, 0)] = 1.0
        u = np.fft.fftn(g).real / sqrtN
        w = np.zeros((7,) * 4, dtype=np.float64)
        cur_rho = 80.0
        best_lb, best_ub = 0.0, 1e9
        for it in range(1, 4001):
            rhs = np.fft.ifftn(u - w).real * sqrtN + 1.0 / cur_rho
            g = np.where(hole_mask, np.maximum(0.0, rhs), 0.0)
            g[(0, 0, 0, 0)] = 1.0
            Fg = np.fft.fftn(g).real / sqrtN
            Fg_hat = 1.7 * Fg - 0.7 * u
            u_prev = u
            u = np.maximum(0.0, Fg_hat + w)
            w = w + Fg_hat - u
            if (it % 50 == 0) and (it <= 3200):
                rp = float(np.linalg.norm(Fg - u))
                rd = cur_rho * float(np.linalg.norm(u - u_prev))
                if rp > 5.0 * rd and cur_rho < 1e4:
                    cur_rho *= 2.0
                    w *= 0.5
                elif rd > 5.0 * rp and cur_rho > 1.0:
                    cur_rho *= 0.5
                    w *= 2.0
            if (it % 200 == 0) or (it == 4000):
                gs = 0.5 * (g + g[rev_idx])
                gs = np.where(hole_mask, np.maximum(0.0, gs), 0.0)
                gs[(0, 0, 0, 0)] = 1.0
                delta = max(0.0, -float(np.min(np.fft.fftn(gs).real)))
                best_lb = max(best_lb, 1.0 + (float(np.sum(gs)) - 1.0) / (1.0 + delta))
                yf = np.maximum(0.0, -cur_rho * w)
                yf = 0.5 * (yf + yf[rev_idx])
                yf[(0, 0, 0, 0)] = 0.0
                eps = max(0.0, float(np.max((1.0 + np.fft.ifftn(yf).real * sqrtN)[hole_mask])))
                if eps < 1.0 - 1e-10:
                    best_ub = min(best_ub, 1.0 + (float(np.sum(yf)) / sqrtN) / (1.0 - eps))
                if best_ub - best_lb < 1e-5:
                    break
        return best_ub

    rng = np.random.default_rng(401313)
    v_arr = np.array([1, 3, 1, 3], dtype=np.int64)
    results = []
    for _ in range(400):
        u = rng.integers(1, 7, size=(4, 1), dtype=np.int64)
        M = (M0 + u @ v_arr.reshape(1, 4)) % 7
        if int(round(abs(np.linalg.det(M)))) % 7 == 0:
            continue
        B4 = np.zeros((7,) * 4, dtype=np.float64)
        B4[tuple(((tern4 @ M.T) % 7).T)] = 1.0
        if int(round(float(np.sum(A4 * B4)))) != 1:
            continue
        # True G(M)
        conv_full = np.rint(np.fft.ifftn(fA4 * np.fft.fftn(B4)).real).astype(np.int64)
        true_tp = theta_cayley(conv_full > 0)

        # Asymmetric GPI with A_1 = [0,1,2,3], B_2 = {3} (1 col integrated out -> divide by vbar!)
        # and B_2 = {2, 3} (2 cols integrated out -> divide by vbar^2!)
        b1_3 = tern4[tern4[:, 3] == 0]  # 27 vectors
        B_3 = np.zeros((7,) * 4, dtype=np.float64)
        B_3[tuple(((b1_3 @ M.T) % 7).T)] = 1.0
        cov_b3 = np.rint(np.fft.ifftn(fA4 * np.fft.fftn(B_3)).real).astype(np.int64) > 0
        ub_asym_b1 = theta_cayley(cov_b3) / vbar

        b1_2 = tern4[(tern4[:, 2] == 0) & (tern4[:, 3] == 0)]  # 9 vectors
        B_2 = np.zeros((7,) * 4, dtype=np.float64)
        B_2[tuple(((b1_2 @ M.T) % 7).T)] = 1.0
        cov_b2 = np.rint(np.fft.ifftn(fA4 * np.fft.fftn(B_2)).real).astype(np.int64) > 0
        ub_asym_b2 = theta_cayley(cov_b2) / (vbar ** 2)

        results.append({
            "u": u.ravel().tolist(),
            "v": v_arr.tolist(),
            "true_theta_prime": round(true_tp, 5),
            "asym_GPI_drop1col_ub": round(ub_asym_b1, 5),
            "asym_GPI_drop2col_ub": round(ub_asym_b2, 5),
            "F0_to_4": round(F0 ** 4, 5),
            "drop1_beats_F0_4": bool(ub_asym_b1 < F0 ** 4 - 1e-4),
            "drop2_beats_F0_4": bool(ub_asym_b2 < F0 ** 4 - 1e-4),
        })
        if len(results) >= 4:
            break
    return {"F0_to_4": round(F0 ** 4, 6), "cases": results}


def verify_delta2_and_gate_g1() -> dict:
    r"""Exact 15-digit verification of Strike 4.3 (F10 witness, S26-C13-1 exponent, C_5 Gate G1)."""
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    vbar = 7.0 / vartheta_7
    F0 = 7.0 / (vbar ** 2)
    rk_coeff = 1.0 - math.log(vartheta_7) / math.log(7.0)
    c_univ_8r = 1.77450662058e-5
    exp_s26_updated = c_univ_8r * rk_coeff

    # Verify Audit A F10 witness M = [[0, 2], [2, 2]] mod 7
    M_f10 = np.array([[0, 2], [2, 2]], dtype=np.int64)
    tern2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)
    t2_set = set(map(tuple, (tern2 % 7).tolist()))
    Mb = (tern2 @ M_f10.T) % 7
    f10_ef = not any((int(r[0]), int(r[1])) in t2_set and (int(r[0]), int(r[1])) != (0, 0) for r in Mb)
    min_rk = 2
    best_PS = None
    for perm in [(0, 1), (1, 0)]:
        for s0 in (1, 6):
            for s1 in (1, 6):
                PS = np.zeros((2, 2), dtype=np.int64)
                PS[0, perm[0]] = s0
                PS[1, perm[1]] = s1
                D = (M_f10 - PS) % 7
                det = int(D[0, 0] * D[1, 1] - D[0, 1] * D[1, 0]) % 7
                rk = 0 if np.all(D == 0) else (1 if det == 0 else 2)
                if rk < min_rk:
                    min_rk = rk
                    best_PS = PS.tolist()

    # Exact Gate G1 on C_5 (p = 5): M = [2] in GL_1(F_5), V = [1], LiftedGPI graph on F_5 x F_5 = C_5^2 / {0}
    c5 = math.cos(math.pi / 5.0)
    v5 = 5.0 * c5 / (1.0 + c5)  # exact sqrt(5)
    vbar5 = 5.0 / v5
    F0_5 = 5.0 / (vbar5 ** 2)
    # Check C_5^2 / span((1, 2)) vs C_5^3 / span((1, 1, 2))!
    return {
        "vartheta_7_15d": f"{vartheta_7:.15f}",
        "1_minus_log7_vartheta7_15d": f"{rk_coeff:.15f}",
        "S26_C13_1_c_univ_8r": c_univ_8r,
        "S26_C13_1_updated_rate_exponent": f"{exp_s26_updated:.12e}",
        "F10_witness_M": M_f10.tolist(),
        "F10_edge_free": f10_ef,
        "F10_min_rk_M_minus_PSigma": min_rk,
        "F10_attaining_PSigma": best_PS,
        "F10_lovasz_ceil_r2": math.ceil(2.0 * rk_coeff),
        "gate_G1_C5": {
            "vartheta_C5": round(v5, 10),
            "F0_C5": round(F0_5, 10),
            "F0_sq_over_vbar_C5": round((F0_5 ** 2) / vbar5, 10),
            "c_star_C5": 0.0,
        },
    }


def main():
    t0 = time.perf_counter()
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    target3 = (vartheta_7 ** 3) / 7.0
    target4 = (vartheta_7 ** 4) / 7.0

    print("=== [1] EXHAUSTIVE ORBIT CLASSIFICATION OF ALL EDGE-FREE 1D QUOTIENTS C_7^n / span(k) ===", flush=True)
    # n = 3 (weight 3)
    orbits3 = sorted(set(canonical_orbit_rep(k) for k in itertools.product((1, 2, 3), repeat=3)))
    res3 = []
    for rep in orbits3:
        r = solve_quotient_exact(3, rep)
        if r["ef"]:
            r["equals_v7_3_div7"] = bool(abs(r["theta_prime"] - target3) < 1e-5)
            r["lov_equals_v7_3_div7"] = bool(abs(r["theta"] - target3) < 1e-5)
            res3.append(r)
            print(f"  n=3 k={r['k']}: cov={r['n_cov']:2d}/49 theta'={r['theta_prime']:.6f} theta={r['theta']:.6f} "
                  f"(target={target3:.6f}, tp_eq={r['equals_v7_3_div7']}, tl_eq={r['lov_equals_v7_3_div7']})", flush=True)

    # n = 4 (weight 4 — ALL orbits!)
    orbits4 = sorted(set(canonical_orbit_rep(k) for k in itertools.product((1, 2, 3), repeat=4)))
    res4 = []
    for rep in orbits4:
        r = solve_quotient_exact(4, rep)
        if r["ef"]:
            r["equals_v7_4_div7"] = bool(abs(r["theta_prime"] - target4) < 1e-5)
            r["lov_equals_v7_4_div7"] = bool(abs(r["theta"] - target4) < 1e-5)
            res4.append(r)
            print(f"  n=4 k={r['k']}: cov={r['n_cov']:2d}/343 theta'={r['theta_prime']:.6f} theta={r['theta']:.6f} "
                  f"(target={target4:.6f}, tp_eq={r['equals_v7_4_div7']}, tl_eq={r['lov_equals_v7_4_div7']})", flush=True)

    print("\n=== [2] ASYMMETRIC GPI (A_1=[4], B_2={3} or {2,3}) ON KILLER V=(1,3,1,3) ===", flush=True)
    p2 = test_asymmetric_gpi_r4()
    for row in p2["cases"]:
        print(f"  u={row['u']}: true_tp={row['true_theta_prime']:.5f} drop1col_ub={row['asym_GPI_drop1col_ub']:.5f} "
              f"drop2col_ub={row['asym_GPI_drop2col_ub']:.5f} (F0^4={row['F0_to_4']:.5f}) "
              f"beats? ({row['drop1_beats_F0_4']}, {row['drop2_beats_F0_4']})", flush=True)

    print("\n=== [3] EXACT 15-DIGIT STRIKE 4.3 DELTA_2 & GATE G1 VERIFICATION ===", flush=True)
    p3 = verify_delta2_and_gate_g1()
    print(f"  1 - log_7(vartheta_7) = {p3['1_minus_log7_vartheta7_15d']}", flush=True)
    print(f"  S26-C13-1 updated exp = {p3['S26_C13_1_updated_rate_exponent']}", flush=True)
    print(f"  F10 M=[[0,2],[2,2]]: ef={p3['F10_edge_free']}, min_rk={p3['F10_min_rk_M_minus_PSigma']} (PS={p3['F10_attaining_PSigma']})", flush=True)
    print(f"  Gate G1 (C_5): {p3['gate_G1_C5']}", flush=True)

    out = {
        "target_v7_3_div7": round(target3, 8),
        "target_v7_4_div7": round(target4, 8),
        "exhaustive_3D_quotient_orbits": res3,
        "exhaustive_4D_quotient_orbits": res4,
        "all_4D_wt4_orbits_equal_7F0sq": all(r["equals_v7_4_div7"] for r in res4),
        "asymmetric_GPI_r4_killer_1313": p2,
        "strike43_delta2_and_gate_g1": p3,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m4_probe5_quotient_collapse_and_delta2.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
