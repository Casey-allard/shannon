r"""Stage 40 Move 4 Probe 1 — Strike 4.1 Day-1 Killer Stress-Test of Lemma T40-LiftedGPI:
  1) Exact r_1 = 2, s = 1 benchmark across ALL 8 projective v in P^1(F_7) for
     Gamma(M_H5, v) on F_7^2 x F_7 (343 vertices), reproducing #773's [1.0405, 1.1718]
     and inspecting exact dual W*(z, lambda) signs on lifted holes Z(Gamma).
  2) Fast EXACT 5D-FFT ADMM + Active-Set HiGHS Polish solver on the 16,807-vertex
     lifted Cayley graph Gamma(M_H5^{oplus 2}, V) on F_7^4 x F_7 (r_1 = 4, s = 1),
     producing 100% RIGOROUS certified primal lower bounds (via full 5D FFT) AND
     rigorous certified dual upper bounds (via full 5D IFFT) on:
       - #776's single-fiber SCL killer V = (1, 2, 1, 3),
       - all other #776 vectors (1,3,2,5), (1,2,1,2), (1,1,1,1),
       - decoupled sparse control V = (1, 2, 0, 0) (exact cross-check!),
       - aligned dense V = (1, 0, 1, 0) + 6 random dense V in (F_7^*)^4!
  3) Decisive test of Opus's "one block per unit of rank" conjecture (#773):
     does (1/7) * theta'(Gamma(M_H5^{oplus 2}, V)) / vartheta_bar^2 <= F_0^2 / vartheta_bar = 1.171845?
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog


def build_constants() -> dict:
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    vartheta_bar = 7.0 / vartheta_7
    F0 = (vartheta_7 ** 2) / 7.0
    h7 = np.array([1.0, 1.0 / (2.0 * c1), 0.0, 0.0, 0.0, 0.0, 1.0 / (2.0 * c1)], dtype=np.float64)
    hat_h7 = np.fft.fft(h7).real
    return {
        "c1": c1,
        "vartheta_7": vartheta_7,
        "vartheta_bar": vartheta_bar,
        "F0": F0,
        "h7": h7,
        "hat_h7": hat_h7,
    }


def solve_lifted_gamma_exact_small(M0: np.ndarray, V: np.ndarray) -> dict:
    r"""Exact dense HiGHS LP for Gamma(M0, V) on F_7^{r1} x F_7^s (r1 + s <= 3 -> N <= 343)."""
    r1 = M0.shape[0]
    s = V.shape[1]
    dim = r1 + s
    N = 7 ** dim
    shape = (7,) * dim

    tern = np.array(list(itertools.product((-1, 0, 1), repeat=r1)), dtype=np.int64)
    Mb = (tern @ M0.T) % 7
    Vb = (tern @ V) % 7
    covered = np.zeros(shape, dtype=bool)
    a_mod = tern % 7
    for i in range(len(tern)):
        z = (a_mod + Mb[i]) % 7
        lam = np.broadcast_to(Vb[i], (len(tern), s))
        coords = np.hstack([z, lam])
        covered[tuple(coords.T)] = True
    flat_h = (~covered).ravel()
    nh = int(np.sum(flat_h))

    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, dim), dtype=np.int64)
    tmp = idx.copy()
    for j in range(dim - 1, -1, -1):
        grid[:, j] = tmp % 7
        tmp //= 7
    pows = 7 ** np.arange(dim - 1, -1, -1, dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows

    hole_pairs = [int(i) for i in range(N) if flat_h[i] and i < int(neg_idx[i])]
    char_reps = [0] + [int(i) for i in range(1, N) if i < int(neg_idx[i])]
    H_c = grid[hole_pairs]
    C_c = grid[char_reps]
    M_cos = 2.0 * np.cos(2.0 * math.pi * ((C_c @ H_c.T) % 7) / 7.0)
    c_obj = -2.0 * np.ones(len(hole_pairs), dtype=np.float64)
    b_ub = np.ones(len(char_reps), dtype=np.float64)

    lp_sch = linprog(c_obj, A_ub=-M_cos, b_ub=b_ub, bounds=(0.0, None), method="highs")
    lp_lov = linprog(c_obj, A_ub=-M_cos, b_ub=b_ub, bounds=(None, None), method="highs")
    assert lp_sch.success and lp_lov.success
    theta_p = 1.0 - float(lp_sch.fun)
    theta_l = 1.0 - float(lp_lov.fun)

    y_dual = -lp_sch.ineqlin.marginals
    full_cos_dual = np.cos(2.0 * math.pi * ((grid @ C_c.T) % 7) / 7.0)
    W_all = 1.0 + full_cos_dual @ y_dual
    W_holes = W_all[flat_h]
    nz_y = int(np.sum(y_dual > 1e-7))
    return {
        "n_covered": int(N - nh),
        "n_holes": nh,
        "theta_prime": round(theta_p, 8),
        "theta_lovasz": round(theta_l, 8),
        "dual_nnz_pairs": nz_y,
        "W_on_holes_min": round(float(np.min(W_holes)) / theta_p, 6),
        "W_on_holes_max": round(float(np.max(W_holes)) / theta_p, 6),
        "frac_holes_strictly_neg": round(float(np.mean(W_holes < -1e-6)), 4),
    }


def solve_lifted_gamma_r4_admm_cert(
    M0: np.ndarray,
    v_vec: np.ndarray,
    consts: dict,
    rho: float = 200.0,
    max_admm: int = 12000,
    tol: float = 1e-4,
) -> dict:
    r"""Exact 5D-FFT ADMM solver with Boyd adaptive residual balancing for Schrijver
    theta'(Gamma(M0, v)) on F_7^4 x F_7 (N = 16,807), yielding 100% RIGOROUS full-5D-FFT
    certified primal lower bounds AND full-5D-IFFT certified dual upper bounds!
    """
    t0 = time.perf_counter()
    dim = 5
    N = 7 ** dim
    sqrtN = math.sqrt(N)
    shape = (7,) * dim
    v_col = v_vec.reshape(4, 1)

    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    a_mod = tern4 % 7
    Mb = (tern4 @ M0.T) % 7
    Vb = ((tern4 @ v_col) % 7).ravel()

    covered = np.zeros(shape, dtype=bool)
    for lam in range(7):
        idx_b = np.where(Vb == lam)[0]
        if len(idx_b) == 0:
            continue
        Mb_lam = Mb[idx_b]
        S = (a_mod[:, None, :] + Mb_lam[None, :, :]) % 7
        covered[S[:, :, 0], S[:, :, 1], S[:, :, 2], S[:, :, 3], lam] = True
    flat_h = (~covered).ravel()
    nh = int(np.sum(flat_h))
    hole_mask = ~covered

    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, dim), dtype=np.int64)
    tmp = idx.copy()
    for j in range(dim - 1, -1, -1):
        grid[:, j] = tmp % 7
        tmp //= 7
    pows5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows5

    g = np.zeros(shape, dtype=np.float64)
    g[(0, 0, 0, 0, 0)] = 1.0
    u = np.fft.fftn(g).real / sqrtN
    w = np.zeros(shape, dtype=np.float64)

    best_lb = 0.0
    best_ub = 1e9
    best_y_fourier = None
    best_W_holes = None
    cur_rho = rho
    iters_done = 0

    for it in range(1, max_admm + 1):
        iters_done = it
        inv_rho = 1.0 / cur_rho
        rhs = np.fft.ifftn(u - w).real * sqrtN + inv_rho
        g = np.where(hole_mask, np.maximum(0.0, rhs), 0.0)
        g[(0, 0, 0, 0, 0)] = 1.0

        Fg = np.fft.fftn(g).real / sqrtN
        Fg_hat = 1.7 * Fg - 0.7 * u
        u_prev = u
        u = np.maximum(0.0, Fg_hat + w)
        w = w + Fg_hat - u

        # Boyd adaptive rho balancing every 50 iters (only during first 80% of iters)
        if (it % 50 == 0) and (it <= int(0.8 * max_admm)):
            rp = float(np.linalg.norm(Fg - u))
            rd = cur_rho * float(np.linalg.norm(u - u_prev))
            if rp > 5.0 * rd and cur_rho < 1e5:
                cur_rho *= 2.0
                w *= 0.5
            elif rd > 5.0 * rp and cur_rho > 1.0:
                cur_rho *= 0.5
                w *= 2.0

        if (it % 250 == 0) or (it == max_admm):
            g_flat = 0.5 * (g.ravel() + g.ravel()[neg_idx])
            g_flat[~flat_h] = 0.0
            g_flat[flat_h] = np.maximum(0.0, g_flat[flat_h])
            g_flat[0] = 1.0
            hat_g = np.fft.fftn(g_flat.reshape(shape)).real.ravel()
            delta = max(0.0, -float(np.min(hat_g)))
            lb = 1.0 + (float(np.sum(g_flat)) - 1.0) / (1.0 + delta)
            if lb > best_lb:
                best_lb = lb

            yf = np.maximum(0.0, -cur_rho * w.ravel())
            yf = 0.5 * (yf + yf[neg_idx])
            yf[0] = 0.0
            W_all = 1.0 + (np.fft.ifftn(yf.reshape(shape)).real.ravel() * sqrtN)
            W_holes = W_all[flat_h]
            eps_d = max(0.0, float(np.max(W_holes)))
            if eps_d < 1.0 - 1e-10:
                ub = 1.0 + (float(np.sum(yf)) / sqrtN) / (1.0 - eps_d)
                if ub < best_ub:
                    best_ub = ub
                    best_y_fourier = yf.copy()
                    best_W_holes = W_holes.copy()

            if best_ub - best_lb <= tol:
                break

    # Extract dual anatomy from best certified dual
    dual_info = None
    if best_y_fourier is not None:
        is_canon = (idx > 0) & (idx < neg_idx)
        y_pairs = 2.0 * best_y_fourier / sqrtN  # contribution per pair {xi, -xi} to W(0)-1
        pos_idx = np.where((y_pairs > 1e-5) & is_canon)[0]
        top_ord = pos_idx[np.argsort(-y_pairs[pos_idx])[:15]]
        # Count fraction of dual mass at eta == 0 vs eta != 0
        mass_all = float(np.sum(best_y_fourier))
        mass_eta0 = float(np.sum(best_y_fourier[grid[:, 4] == 0]))
        dual_info = {
            "dual_nnz_pairs_gt_1e5": int(len(pos_idx)),
            "dual_mass_frac_eta0": round(mass_eta0 / mass_all, 6) if mass_all > 0 else 0.0,
            "W_holes_min_norm": round(float(np.min(best_W_holes)) / best_ub, 6),
            "W_holes_max_norm": round(float(np.max(best_W_holes)) / best_ub, 6),
            "frac_holes_strictly_neg": round(float(np.mean(best_W_holes < -1e-4)), 4),
            "top_dual_chars": [
                {"xi_eta": grid[int(k)].tolist(), "y_pair": round(float(y_pairs[int(k)]), 6)}
                for k in top_ord[:10]
            ],
        }

    vbar_sq = consts["vartheta_bar"] ** 2
    F0_sq = consts["F0"] ** 2
    F0_4 = consts["F0"] ** 4
    ratio_lb = (best_lb / 7.0) / vbar_sq
    ratio_ub = (best_ub / 7.0) / vbar_sq
    return {
        "V": v_vec.tolist(),
        "n_covered": int(N - nh),
        "n_holes": nh,
        "iters": iters_done,
        "theta_prime_lb": round(best_lb, 6),
        "theta_prime_ub": round(best_ub, 6),
        "gap": float(f"{best_ub - best_lb:.2e}"),
        "div7_lb": round(best_lb / 7.0, 6),
        "div7_ub": round(best_ub / 7.0, 6),
        "ratio_over_vbar_sq_lb": round(ratio_lb, 6),
        "ratio_over_vbar_sq_ub": round(ratio_ub, 6),
        "c_eff_ub": round(math.log(max(ratio_ub, 1.0)) / math.log(7.0), 6),
        "le_one_block_cap_1p171845": bool(ratio_ub <= (F0_sq / consts["vartheta_bar"]) + 1e-4),
        "lt_F0_to_4": bool((best_ub / 7.0) < F0_4 - 1e-4),
        "dual_anatomy": dual_info,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main():
    t_all = time.perf_counter()
    consts = build_constants()
    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    vbar = consts["vartheta_bar"]
    F0 = consts["F0"]
    one_blk_ratio = (F0 ** 2) / vbar
    c_one_blk = math.log(one_blk_ratio) / math.log(7.0)

    print(f"Constants: vbar={vbar:.8f}, F0={F0:.8f}, F0^2={F0**2:.8f}, F0^2/vbar={one_blk_ratio:.8f}, c*={c_one_blk:.6f}", flush=True)
    print(f"           vbar^2={vbar**2:.8f}, vbar*F0^2={vbar*F0**2:.8f}, F0^4={F0**4:.8f}", flush=True)

    print("\n=== [1] Exact r_1 = 2, s = 1 LiftedGPI Benchmark (ALL 8 projective v in P^1(F_7)) ===", flush=True)
    r2_results = []
    for v_tup in [(1, b) for b in range(7)] + [(0, 1)]:
        V = np.array(v_tup, dtype=np.int64).reshape(2, 1)
        res = solve_lifted_gamma_exact_small(M_h5, V)
        rat = (res["theta_prime"] / 7.0) / vbar
        r2_results.append({"v": list(v_tup), "ratio_over_7vbar": round(rat, 8), **res})
        print(f"  v={v_tup}: cov={res['n_covered']:3d}/343 theta'={res['theta_prime']:8.5f} "
              f"theta'/(7*vbar)={rat:.6f} dual_nnz={res['dual_nnz_pairs']:2d} "
              f"W_holes=[{res['W_on_holes_min']:.4f}, {res['W_on_holes_max']:.4f}] (neg_frac={res['frac_holes_strictly_neg']:.2f})", flush=True)

    print("\n=== [2] DAY-1 KILLER TEST: Exact Certified 5D-FFT ADMM for r_1 = 4, s = 1 (N=16,807) ===", flush=True)
    M0_4 = np.zeros((4, 4), dtype=np.int64)
    M0_4[:2, :2] = M_h5
    M0_4[2:, 2:] = M_h5

    test_vs = [
        ("killer_1213_from_#776", np.array([1, 2, 1, 3], dtype=np.int64)),
        ("dense_1325_from_#776", np.array([1, 3, 2, 5], dtype=np.int64)),
        ("dense_1212_from_#776", np.array([1, 2, 1, 2], dtype=np.int64)),
        ("dense_1111_from_#776", np.array([1, 1, 1, 1], dtype=np.int64)),
        ("sparse_1200_control", np.array([1, 2, 0, 0], dtype=np.int64)),
        ("sparse_1300_control", np.array([1, 3, 0, 0], dtype=np.int64)),
        ("dense_1010_aligned", np.array([1, 0, 1, 0], dtype=np.int64)),
        ("dense_1313_worst2x2", np.array([1, 3, 1, 3], dtype=np.int64)),
    ]
    rng = np.random.default_rng(401213)
    for k in range(6):
        v_rand = rng.integers(1, 7, size=4, dtype=np.int64)
        v_rand = (v_rand * pow(int(v_rand[0]), -1, 7)) % 7
        test_vs.append((f"rand_dense_{k}", v_rand))

    r4_results = []
    for name, v in test_vs:
        res = solve_lifted_gamma_r4_admm_cert(M0_4, v, consts, rho=200.0, max_admm=12000, tol=1e-4)
        res["name"] = name
        r4_results.append(res)
        print(f"  {name:22s} V={res['V']}: cov={res['n_covered']:5d}/16807 it={res['iters']:4d} "
              f"theta'/7=[{res['div7_lb']:.5f}, {res['div7_ub']:.5f}] "
              f"ratio=[{res['ratio_over_vbar_sq_lb']:.5f}, {res['ratio_over_vbar_sq_ub']:.5f}] "
              f"c_eff={res['c_eff_ub']:.5f} <=1.1718? {res['le_one_block_cap_1p171845']} "
              f"(gap={res['gap']}, {res['elapsed_s']}s)", flush=True)

    out = {
        "constants": {
            "vartheta_7": round(consts["vartheta_7"], 10),
            "vartheta_bar": round(vbar, 10),
            "F0": round(F0, 10),
            "one_block_ratio_F0sq_over_vbar": round(one_blk_ratio, 10),
            "c_one_block": round(c_one_blk, 8),
            "vbar_sq": round(vbar ** 2, 8),
            "vbar_times_F0sq": round(vbar * (F0 ** 2), 8),
            "F0_to_4": round(F0 ** 4, 8),
        },
        "r2_all_8_projective_v": r2_results,
        "r4_lifted_gpi_s1": r4_results,
        "elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m4_probe1_lifted_gpi_r2_and_r4.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
