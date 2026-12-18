r"""Stage 40 Move 4 Probe 2 — Exact Primal/Fourier Anatomy of LiftedGPI Collapse to F_0^r:
  1) Inspect the EXACT primal optimum g_1*(z, lambda) and its Fourier transform hat(g_1*)(xi, eta)
     for Gamma(M_H5, v) at r_1 = 2, s = 1 across ALL 8 projective v in P^1(F_7),
     specifically uncovering WHY v in {(1,3),(1,4),(1,5),(1,6)} hit EXACT 7 * F_0^2!
  2) Check whether g_1* is supported ONLY on {z in Z(M_H5)} union {specific (z, lambda)},
     AND test our exact convolution ansatz G(z_1, z_2, lambda) = (1/7) sum g_1(z_1, l1) g_2(z_2, l-l1)
     on Gamma(M_H5^{oplus 2}, (v_1, v_2))!
  3) Also check ALL 904 edge-free GL_2(F_7) blocks (not just M_H5!): for how many (M, v) pairs
     does theta'(Gamma(M, v)) == 7 * F_0^2?!
  4) Also test DIRECTLY on true dense rank-1 M = M_H5^{oplus 2} + u v^T (at r = 4, 6):
     remember LiftedGPI is an UPPER BOUND on theta'(G(M)) — compare true theta'(G(M)) vs LiftedGPI!
"""

from __future__ import annotations

import itertools
import json
import math
import time
import numpy as np
from scipy.optimize import linprog


def main():
    t0 = time.perf_counter()
    c1 = math.cos(math.pi / 7.0)
    vartheta_7 = 7.0 * c1 / (1.0 + c1)
    vbar = 7.0 / vartheta_7
    F0 = (vartheta_7 ** 2) / 7.0
    h7 = np.array([1.0, 1.0 / (2.0 * c1), 0.0, 0.0, 0.0, 0.0, 1.0 / (2.0 * c1)], dtype=np.float64)
    hat_h7 = np.fft.fft(h7).real

    M_h5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    tern2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)
    a_mod = tern2 % 7
    Mb = (tern2 @ M_h5.T) % 7

    # Also build Z(M_H5) mask on (7, 7)
    cov_M = np.zeros((7, 7), dtype=bool)
    for i in range(len(tern2)):
        z = (a_mod + Mb[i]) % 7
        cov_M[z[:, 0], z[:, 1]] = True
    Z_M = ~cov_M

    N = 343
    idx = np.arange(N, dtype=np.int64)
    grid = np.empty((N, 3), dtype=np.int64)
    tmp = idx.copy()
    for j in range(2, -1, -1):
        grid[:, j] = tmp % 7
        tmp //= 7
    pows = np.array([49, 7, 1], dtype=np.int64)
    neg_idx = ((-grid) % 7) @ pows
    char_reps = [0] + [int(i) for i in range(1, N) if i < int(neg_idx[i])]
    C_c = grid[char_reps]

    print("=== [1] EXACT PRIMAL & FOURIER ANATOMY OF Gamma(M_H5, v) AT r_1 = 2, s = 1 ===", flush=True)
    primal_by_v = {}
    summary_v = {}
    for v_tup in [(1, b) for b in range(7)] + [(0, 1)]:
        v = np.array(v_tup, dtype=np.int64)
        Vb = (tern2 @ v) % 7
        cov = np.zeros((7, 7, 7), dtype=bool)
        for i in range(len(tern2)):
            z = (a_mod + Mb[i]) % 7
            cov[z[:, 0], z[:, 1], Vb[i]] = True
        flat_h = (~cov).ravel()
        hole_pairs = [int(i) for i in range(N) if flat_h[i] and i < int(neg_idx[i])]
        H_c = grid[hole_pairs]
        M_cos = 2.0 * np.cos(2.0 * math.pi * ((C_c @ H_c.T) % 7) / 7.0)
        lp = linprog(-2.0 * np.ones(len(hole_pairs)), A_ub=-M_cos, b_ub=np.ones(len(char_reps)),
                     bounds=(0.0, None), method="highs")
        assert lp.success
        theta_p = 1.0 - float(lp.fun)

        g = np.zeros(N, dtype=np.float64)
        g[0] = 1.0
        for j, hi in enumerate(hole_pairs):
            g[hi] = lp.x[j]
            g[neg_idx[hi]] = lp.x[j]
        hat_g = np.fft.fftn(g.reshape((7, 7, 7))).real.ravel()

        # Check support of g: how much mass sits on z in Z(M_H5) vs z in Sigma(M_H5) (fake holes!)?
        g3 = g.reshape((7, 7, 7))
        mass_origin = float(g3[0, 0, 0])
        mass_origin_fiber = float(np.sum(g3[0, 0, 1:]))
        mass_true_holes = float(np.sum(g3[Z_M, :]))
        mass_fake_holes = float(np.sum(g3) - mass_origin - mass_origin_fiber - mass_true_holes)

        # Inspect support of hat_g (which characters (xi, eta) have hat_g > 1e-6!)
        nz_hat = np.where(hat_g > 1e-6)[0]
        # Check whether hat_g is supported on a SUBSPACE or a clean algebraic set!
        nz_hat_coords = [grid[int(k)].tolist() for k in nz_hat]
        nz_hat_vals = [round(float(hat_g[int(k)]), 6) for k in nz_hat]

        # Check projection of hat_g onto eta = 0 vs eta != 0!
        hat_g3 = hat_g.reshape((7, 7, 7))
        hat_eta0_nz = int(np.sum(hat_g3[:, :, 0] > 1e-6))
        hat_etanz_nz = int(np.sum(hat_g3[:, :, 1:] > 1e-6))

        # Check which xi have hat_f_tilde(xi, eta) == 0!
        xi2 = grid[:, :2]
        eta = grid[:, 2:3]
        arg2 = (xi2 @ M_h5 + eta * v[None, :]) % 7
        hat_f = np.prod(hat_h7[xi2], axis=1) * np.prod(hat_h7[arg2], axis=1)
        overlap_f = float(np.sum(hat_g[1:] * hat_f[1:]))

        primal_by_v[v_tup] = (g3, hat_g3, cov)
        info = {
            "v": list(v_tup),
            "theta_prime": round(theta_p, 8),
            "ratio_7vbar": round(theta_p / (7.0 * vbar), 6),
            "equals_7F0sq": bool(abs(theta_p - 7.0 * (F0 ** 2)) < 1e-5),
            "mass_origin": round(mass_origin, 4),
            "mass_z0_lam_nz": round(mass_origin_fiber, 4),
            "mass_true_holes_ZM": round(mass_true_holes, 4),
            "mass_fake_holes_SigM": round(mass_fake_holes, 4),
            "nnz_g": int(np.sum(g > 1e-7)),
            "nnz_hat_g": int(len(nz_hat)),
            "hat_eta0_nz": hat_eta0_nz,
            "hat_etanz_nz": hat_etanz_nz,
            "comp_slack_with_hat_f": float(f"{overlap_f:.2e}"),
        }
        summary_v[str(v_tup)] = info
        print(f"  v={v_tup}: th'={theta_p:8.5f} (7F0^2? {str(info['equals_7F0sq']):5s}) "
              f"mass[0={mass_origin:.2f}, z=0={mass_origin_fiber:.2f}, Z_M={mass_true_holes:.2f}, fake={mass_fake_holes:.2f}] "
              f"nnz(g)={info['nnz_g']:3d} nnz(hat_g)={info['nnz_hat_g']:3d} (eta0={hat_eta0_nz}, etanz={hat_etanz_nz}) "
              f"slack_f={info['comp_slack_with_hat_f']:.1e}", flush=True)

        if v_tup in [(1, 3), (1, 4), (1, 0)]:
            print(f"    -> Sample nz(hat_g) for v={v_tup}: {list(zip(nz_hat_coords, nz_hat_vals))[:14]}", flush=True)
            # Check if nz_hat_coords has a linear pattern or subgroup!
            nz_g_pts = [(int(grid[k,0]), int(grid[k,1]), int(grid[k,2]), round(float(g[k]), 5))
                        for k in np.where(g > 1e-6)[0]]
            print(f"    -> Sample nz(g) for v={v_tup} (total {len(nz_g_pts)}): {nz_g_pts[:12]}", flush=True)

    # 2) TEST DIRECT PRODUCT / CONVOLUTION CONSTRUCTION ON r_1 = 4 FOR (1,3)+(1,3) AND (1,2)+(1,3)!
    print("\n=== [2] TESTING EXACT ALGEBRAIC PRIMAL LIFT FROM r_1=2 TO r_1=4! ===", flush=True)
    # Wait: what is the FOURIER-DOMAIN product hat_G(xi_1, xi_2, eta) = hat_g1(xi_1, eta) * hat_g2(xi_2, eta) / hat_g(0,0)?
    # Check: if hat_G(xi_1, xi_2, eta) = hat_g1(xi_1, eta) * hat_g2(xi_2, eta) / 7,
    # then in physical space G(z_1, z_2, lam) = (1/7) sum_{l1+l2=lam} g1(z_1, l1) * g2(z_2, l2)!
    # Check if G actually vanishes on S_Gamma(M_H5^2, (v1, v2)) OR what max violation on S_Gamma is!
    M0_4 = np.zeros((4, 4), dtype=np.int64)
    M0_4[:2, :2] = M_h5
    M0_4[2:, 2:] = M_h5
    tern4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    a4 = tern4 % 7
    Mb4 = (tern4 @ M0_4.T) % 7

    conv_tests = []
    for v1_t, v2_t in [((1, 3), (1, 3)), ((1, 3), (1, 4)), ((1, 2), (1, 3)), ((1, 2), (1, 2)), ((1, 0), (1, 0))]:
        g1, hg1, _ = primal_by_v[v1_t]
        g2, hg2, _ = primal_by_v[v2_t]
        # Build G via Fourier product: hat_G(xi1, xi2, eta) = hg1(xi1, eta) * hg2(xi2, eta)
        # Wait: normalization so G(0,0,0) = 1!
        hat_G = hg1[:, :, None, None, :] * hg2[None, None, :, :, :]  # shape (7,7,7,7,7)
        G = np.fft.ifftn(hat_G).real
        G /= G[0, 0, 0, 0, 0]
        # Build exact S_Gamma for V = (v1, v2)
        V = np.array(list(v1_t) + list(v2_t), dtype=np.int64)
        Vb4 = (tern4 @ V) % 7
        cov4 = np.zeros((7,) * 5, dtype=bool)
        for lam in range(7):
            ib = np.where(Vb4 == lam)[0]
            if len(ib) == 0:
                continue
            S = (a4[:, None, :] + Mb4[ib][None, :, :]) % 7
            cov4[S[:, :, 0], S[:, :, 1], S[:, :, 2], S[:, :, 3], lam] = True
        cov4[0, 0, 0, 0, 0] = False  # exclude origin
        max_on_edges = float(np.max(G[cov4]))
        min_G = float(np.min(G))
        sum_G = float(np.sum(G))
        res_c = {
            "v1_v2": [list(v1_t), list(v2_t)],
            "G_sum_div7": round(sum_G / 7.0, 6),
            "prod_target": round((float(np.sum(g1)) / 7.0) * (float(np.sum(g2)) / 7.0), 6),
            "max_G_on_nonzero_edges": float(f"{max_on_edges:.3e}"),
            "min_G": float(f"{min_G:.3e}"),
            "EXACT_FEASIBLE_LIFT": bool(max_on_edges < 1e-10 and min_G > -1e-10),
        }
        conv_tests.append(res_c)
        print(f"  {v1_t}+{v2_t}: G_sum/7={res_c['G_sum_div7']:.6f} (target {res_c['prod_target']:.6f}) "
              f"max_on_edges={res_c['max_G_on_nonzero_edges']:.2e} EXACT_FEASIBLE? {res_c['EXACT_FEASIBLE_LIFT']}", flush=True)

    # 3) Check why hat_G had ZERO on edges (or didn't): inspect B_3 = M_H5 / linear code connection!
    # Wait: check ALL 448 hole-bearing GL_2(F_7) blocks for how many projective v hit 7*F_0^2!
    print("\n=== [3] CHECKING WHY v in {(1,3),(1,4),(1,5),(1,6)} HIT EXACT 7*F_0^2! ===", flush=True)
    # Check what M_H5^{-T} v or v^T b looks like on M_H5!
    # Remember for M_H5 = [[1,1],[2,4]], the 1D dual normal is xi_* = (1, 0), and M_H5^T (1,0) = (1, 1)!
    # Check inner product / collinearity of v with M_H5^T xi_* = (1, 1) and rows of M_H5!
    M_inv = np.array([[5, 4], [1, 3]], dtype=np.int64)  # check M_h5 @ M_inv mod 7
    print("  Check M_h5 @ M_inv mod 7:", ((M_h5 @ M_inv) % 7).tolist(), flush=True)
    for v_tup in [(1, b) for b in range(7)] + [(0, 1)]:
        v = np.array(v_tup, dtype=np.int64)
        # Count how many b in T_1^2 have v^T b = 0, and what values v^T b takes on T_1^2!
        vals = (tern2 @ v) % 7
        uniq = sorted(set(vals.tolist()))
        # Check if there exists a non-zero (xi, eta) with xi in {+-3, 0}^2? No, check the exact 7^3/vbar^4 witness!
        # Wait: check which (xi, eta) have hat_f(xi, eta) == 0!
        print(f"  v={v_tup}: |v^T(T_1^2)|={len(uniq)} uniq={uniq}  M_inv^T v = {((M_inv.T @ v) % 7).tolist()}  "
              f"equals_7F0sq={summary_v[str(v_tup)]['equals_7F0sq']}", flush=True)

    out = {
        "r2_primal_fourier_anatomy": summary_v,
        "r4_convolution_lift_tests": conv_tests,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/phase1_moves/scripts/m4_probe2_lifted_gpi_collapse_anatomy.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
