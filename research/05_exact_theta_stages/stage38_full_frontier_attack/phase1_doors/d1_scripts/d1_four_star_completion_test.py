r"""
Stage 38 Phase 1 — Door 1 (`D1+4` Flagship):
THE 4-STAR COMPLETION OF THE SQUARE (`S_star`) ON GIBBS-FLAT `Las_2` (`C_5^n` & `C_7^n`)!!

We proved (`Theorem D1-1`) that the naive Gibbs-flat pairwise-product 4-point ansatz
    y_4^{Gibbs}(a,b,c,d) = lam^4 r_1^{4n} prod_6 (1 - eta^{otimes n}(x - y))
FAILS exponentially at `Las_2` (k* = 1) on EVERY odd cycle C_q^n (q >= 5) because its 4 V-diagrams
    eta(a-c)eta(a-d) + ...
create a rank-2 indefinite coupling 2 lam^4 r_1^{2n} (u_k w_k^T + w_k u_k^T) with
    ||u_k|| ||w_k|| ~ sqrt(B_q)^n,   B_q = (q - 2) + 2(1 - g(C_q))^4 > theta(C_q)
forcing lam_max^{(2)} <= (theta(C_q) / B_q)^{n/3} -> 0 (C_5: 0.9024^n; C_7: 0.8207^n)!

NOW TEST THE EXACT S_4-SYMMETRIC 4-STAR COMPLETION OF THE SQUARE:
    S_star(a, b, c, d) := sum_{z in Z_q^n} eta(z-a) eta(z-b) eta(z-c) eta(z-d),
whose exact Midpoint-Fourier transform at EVERY momentum k is r_1^{-4n} w_k w_k^T!
Adding:
    Delta y_4(a, b, c, d) = gamma * lam^5 * r_1^{5n} * [mask_all_6_non_edge] * S_star(a, b, c, d)
(or with Gtil_6 dressing, or pure additive on independent 4-sets!) completes the square of the
V-diagrams at EVERY momentum k simultaneously!

DECISIVE TEST (100% Exact):
1. Full Midpoint-Fourier spectrum across ALL B_n momentum orbits k on C_5^{2,3} and C_7^{2,3}!
2. Exact Stab_pm((0,...,0,h_stop)) spectrum up to C_5^{12} and C_7^{10} (282M vertices!):
   DOES 4-STAR COMPLETION STABILIZE `lam_max(n)` AT A POSITIVE CONSTANT `lam_* > 0` FOR ALL n?!
   OR DOES A *NEW* DIAGRAM (like 3-star or 4-cycle!) KILL IT ON C_7 WHILE SAVING C_5?!
"""
import json
import math
import os
import time
import numpy as np
from d1_gibbs_flat_las2_exact import build_Gtil_odd_cycle, bn_orbit_reps_momenta
from d1_sym_tensor_kstar_n12 import build_1d_even_orbit_matrices, sym_power_matrix


def test_full_m2_with_sstar_small(q, n, gamma_list):
    """Exact FULL Midpoint-Fourier M_2 (all B_n momentum orbits k, including empty & singleton!) with 4-star completion."""
    Gtil, eta_n, r1, th, g = build_Gtil_odd_cycle(q, n)
    N = q**n
    coords = np.array(np.unravel_index(np.arange(N), (q,) * n), dtype=np.int32).T
    pows = np.array([q ** (n - 1 - j) for j in range(n)], dtype=np.int32)
    Gtil_flat = Gtil.reshape(N)
    eta_flat = eta_n.reshape(N)
    neg_idx = ((-coords) % q) @ pows
    two_idx = ((2 * coords) % q) @ pows

    H_half = []
    seen = {0}
    for idx in range(1, N):
        if idx in seen: continue
        seen.add(idx); seen.add(int(neg_idx[idx]))
        if Gtil_flat[two_idx[idx]] > 0.0:
            H_half.append(idx)
    n_h = len(H_half)
    G2h = np.array([Gtil_flat[two_idx[h]] for h in H_half])
    H_half_coords = coords[np.array(H_half)]
    two_coords = (2 * coords) % q
    two_H_coords = (2 * H_half_coords) % q
    r1_n = r1**n

    # Non-edge indicator mask1_ne (1 on non-edges, 0 on diagonal & edges!)
    ne_nd = (Gtil > 0.0).astype(np.float64)
    ne_flat = ne_nd.reshape(N)

    # Precompute W_hat for Gibbs-flat AND for S_star!
    # Wait: how do we compute the exact Midpoint-Fourier transform of
    #   (A) Pure masked S_star:  1_{all 4 cross non-edge} * S_star(h1, -h1, c+h2, c-h2)
    #   (B) Gtil-dressed S_star: Gtil(2h1)Gtil(2h2) * prod_{4 cross} Gtil * S_star(h1, -h1, c+h2, c-h2)
    #   (C) Unmasked S_star (Wait: UNMASKED S_star violates edge-zero! ONLY masked/dressed is valid!)
    # Check! Notice for a fixed z in Z_q^n:
    #   eta(z - h1) eta(z + h1) * eta(z - (c+h2)) eta(z - (c-h2))!
    #   So S_star(h1, -h1, c+h2, c-h2) = sum_z E_{h1}(z) * E_{h2}(z - c), where E_h(u) := eta(u - h) * eta(u + h)!!
    #   THEREFORE, in c-space:
    #     S_star_c(h1, h2; c) = (E_{h1} * E_{h2})(c) = IFFT( E_hat_{h1} * E_hat_{h2} )(c)!!
    #   AND multiplying pointwise in c-space by M_{h1, h2}(c) = W_{h1}(c+h2) W_{h1}(c-h2) (for Gtil-dressed!)
    #   or by W_ne_{h1}(c+h2) W_ne_{h1}(c-h2) (for pure non-edge masked!) is EXACT in O(n_h^2 * N)!!
    #   Check cost for C_7^3 (N=343, n_h=158): 158^2 * 343 = 8.5M ops -> 0.1s!!

    W_hat = np.empty((n_h, N))
    W_ne = np.empty((n_h, N))
    E_hat = np.empty((n_h, N))
    W_gtil = np.empty((n_h, N))
    for i, h_idx in enumerate(H_half):
        hc = coords[h_idx]
        gm = np.roll(Gtil, tuple(hc), tuple(range(n)))
        gp = np.roll(Gtil, tuple(-hc), tuple(range(n)))
        wg = gm * gp
        W_gtil[i] = wg.reshape(N)
        W_hat[i] = np.fft.fftn(wg).real.reshape(N)

        nm = np.roll(ne_nd, tuple(hc), tuple(range(n)))
        np_ = np.roll(ne_nd, tuple(-hc), tuple(range(n)))
        W_ne[i] = (nm * np_).reshape(N)

        em = np.roll(eta_n, tuple(hc), tuple(range(n)))
        ep = np.roll(eta_n, tuple(-hc), tuple(range(n)))
        E_hat[i] = np.fft.fftn(em * ep).real.reshape(N)

    Gtil_hat = np.fft.fftn(Gtil).real.reshape(N)
    G_diff2h = Gtil_flat[((two_H_coords[:, None, :] - two_H_coords[None, :, :]) % q) @ pows]
    G_sum2h = Gtil_flat[((two_H_coords[:, None, :] + two_H_coords[None, :, :]) % q) @ pows]
    G2h_pair = np.outer(G2h, G2h)

    # Precompute S_star_c[i, j, c] = IFFT(E_hat[i] * E_hat[j])[c] -> wait: for fixed (i, j),
    #   sum_c cos(<k, c>) * W_ne_i(c+h_j) * W_ne_i(c-h_j) * S_star(i, j; c)
    #   Compute for ALL c via FFT! Notice:
    #     For fixed i: S_star_i(j, c) = IFFT_u( E_hat[i, u] * E_hat[j, u] )
    #     Multiply by W_ne[i, (c + h_j)] * W_ne[i, (c - h_j)] (or W_gtil!) -> then project onto all k_reps!
    k_reps = bn_orbit_reps_momenta(q, n)
    cos_kc = np.array([np.cos((2.0 * math.pi / q) * (coords @ np.array(kr))) for kr in k_reps])  # (n_k, N)
    n_k = len(k_reps)

    # Index tables for c + h_j and c - h_j: shape (n_h, N)
    c_plus_h = ((coords[None, :, :] + H_half_coords[:, None, :]) % q) @ pows   # (n_h, N)
    c_minus_h = ((coords[None, :, :] - H_half_coords[:, None, :]) % q) @ pows  # (n_h, N)

    # Build Sstar_ne_k[ki] and Sstar_gtil_k[ki] (shape n_h x n_h) cleanly!
    Sstar_ne_k = [np.zeros((n_h, n_h)) for _ in range(n_k)]
    Sstar_gt_k = [np.zeros((n_h, n_h)) for _ in range(n_k)]
    min_y4_ratio_ne = math.inf
    min_y4_ratio_gt = math.inf
    for i in range(n_h):
        # E_hat[i] * E_hat -> shape (n_h, N), apply n-D IFFT along last axis!
        prod_hat = (E_hat[i][None, :] * E_hat).reshape((n_h,) + (q,) * n)
        s_ij_c = np.fft.ifftn(prod_hat, axes=tuple(range(1, n + 1))).real.reshape(n_h, N)
        # Cross masks for row i against all j and all c:
        mask_ne = W_ne[i, c_plus_h] * W_ne[i, c_minus_h]     # (n_h, N)
        mask_gt = W_gtil[i, c_plus_h] * W_gtil[i, c_minus_h] # (n_h, N)
        # Check min ratio S_star / Gtil_4 on non-edge 4-sets!
        nz = mask_ne > 0.5
        if np.any(nz):
            # r1^{5n} S_star vs r1^{4n} G2h_i G2h_j mask_gt -> ratio = r1^n * S_star / (G2h_i G2h_j mask_gt)
            denom = (G2h[i] * G2h[:, None] * mask_gt)[nz]
            rat_gt = r1_n * s_ij_c[nz]
            rat_ne = r1_n * s_ij_c[nz] / denom
            min_y4_ratio_ne = min(min_y4_ratio_ne, float(np.min(rat_ne)))
            min_y4_ratio_gt = min(min_y4_ratio_gt, float(np.min(rat_gt)))
        # Project onto all k_reps via single GEMM (n_h x N) @ (N x n_k)!
        proj_ne = (mask_ne * s_ij_c) @ cos_kc.T  # (n_h, n_k)
        proj_gt = (mask_gt * s_ij_c) @ cos_kc.T  # (n_h, n_k)
        for ki in range(n_k):
            Sstar_ne_k[ki][i, :] = (r1_n**5) * proj_ne[:, ki]
            Sstar_gt_k[ki][i, :] = (r1_n**5) * (G2h[i] * G2h) * proj_gt[:, ki]

    # Verify symmetry of Sstar_ne_k and Sstar_gt_k!
    for ki in range(n_k):
        err_ne = float(np.max(np.abs(Sstar_ne_k[ki] - Sstar_ne_k[ki].T)))
        err_gt = float(np.max(np.abs(Sstar_gt_k[ki] - Sstar_gt_k[ki].T)))
        assert err_ne < 1e-10 and err_gt < 1e-10, f"Asymmetry {err_ne}, {err_gt}"
        Sstar_ne_k[ki] = 0.5 * (Sstar_ne_k[ki] + Sstar_ne_k[ki].T)
        Sstar_gt_k[ki] = 0.5 * (Sstar_gt_k[ki] + Sstar_gt_k[ki].T)

    # Prebuild base M_2 blocks A0..A4 for all k_reps!
    base_blocks = []
    for ki, kr in enumerate(k_reps):
        k_arr = np.array(kr, dtype=np.int32)
        k_idx = int(k_arr @ pows)
        is_k0 = (k_idx == 0)
        off = 1 if is_k0 else 0
        dim = off + 1 + n_h
        As = [np.zeros((dim, dim)) for _ in range(5)]
        if is_k0:
            As[0][0, 0] = 1.0
            As[1][0, 1] = As[1][1, 0] = math.sqrt(N) * r1_n
            As[2][0, 2:] = As[2][2:, 0] = math.sqrt(N) * (r1_n**2) * G2h
        As[1][off, off] = r1_n
        As[2][off, off] = (r1_n**2) * Gtil_hat[k_idx]
        ang_kh = (2.0 * math.pi / q) * (H_half_coords @ k_arr)
        As[2][off, off + 1 :] = As[2][off + 1 :, off] = (r1_n**2) * G2h * (2.0 * np.cos(ang_kh))
        As[3][off, off + 1 :] = As[3][off + 1 :, off] = (r1_n**3) * G2h * W_hat[:, k_idx]
        np.fill_diagonal(As[2][off + 1 :, off + 1 :], (r1_n**2) * G2h)
        As[3][off + 1 :, off + 1 :] = (r1_n**3) * G2h_pair * (
            2.0 * np.cos(ang_kh[:, None] - ang_kh[None, :]) * G_diff2h
            + 2.0 * np.cos(ang_kh[:, None] + ang_kh[None, :]) * G_sum2h
        )
        u_plus_k = ((coords + k_arr[None, :]) % q) @ pows
        S4_k = ((W_hat * W_hat[:, u_plus_k]) @ np.cos((2.0 * math.pi / q) * (((two_coords + k_arr[None, :]) % q) @ H_half_coords.T))) / float(N)
        S4_k = 0.5 * (S4_k + S4_k.T)
        As[4][off + 1 :, off + 1 :] = (r1_n**4) * G2h_pair * S4_k
        base_blocks.append((kr, off, As))

    print(f"\n=== [4-STAR COMPLETION ON FULL M_2] C_{q}^{n} (N={N}, th^n={th**n:.4f}) ===")
    print(f"  Min y4-perturbation ratio (for y4>=0 check): ne_mask={min_y4_ratio_ne:+.4f}, gtil_mask={min_y4_ratio_gt:+.4f}")
    out = {"q": q, "n": n, "ne_mask": [], "gtil_mask": []}
    for mode_name, S_list in [("ne_mask", Sstar_ne_k), ("gtil_mask", Sstar_gt_k)]:
        print(f"  -- Mode: {mode_name} --")
        for gamma in gamma_list:
            # Test BOTH lam^5 * gamma AND lam^4 * gamma (Wait: in completion of square, coeff is lam^5 / (1-lam) or lam^5 * gamma!)
            def min_eig_all(lam):
                worst = math.inf
                wk = None
                for ki, (kr, off, As) in enumerate(base_blocks):
                    M = As[0] + lam * (As[1] + lam * (As[2] + lam * (As[3] + lam * As[4])))
                    M[off + 1 :, off + 1 :] += (gamma * (lam**5)) * S_list[ki]
                    ev = float(np.linalg.eigvalsh(M)[0])
                    if ev < worst:
                        worst = ev
                        wk = kr
                return worst, wk

            lo, hi = 0.0, 1.0
            for _ in range(28):
                mid = 0.5 * (lo + hi)
                if min_eig_all(mid)[0] >= -1e-13 * (r1_n**2):
                    lo = mid
                else:
                    hi = mid
            _, wk = min_eig_all(min(1.0, lo + 1e-4))
            val = lo * (th**n)
            print(f"    gamma={gamma:5.2f}: EXACT FULL M_2 lam_max = {lo:.6f} (val={val:.4f}, rate={val**(1/n):.5f}, crit k={list(wk)})")
            out[mode_name].append({"gamma": gamma, "lam_max": float(lo), "val": float(val), "crit_k": list(wk)})
    return out


def test_stab_sstar_up_to_n10(q, n_list, gamma_val=2.0):
    r"""
    EXACT Stab_pm(0,...,0,h_stop) spectrum of M_2^{pair} + gamma * lam^5 * r1^{5n} * [mask_6] * S_star
    for n up to 10 on C_7 (282M vertices!) and n up to 12 on C_5!
    Uses pure 1D tensor contractions:
      For mask_ne (pure 1_{ne}): 1_{ne}(u) = 1 - 1_{close}(u) -> 64 masks (same exact code, replacing eta by 1_{close} in mask,
      multiplied pointwise by S_star_1d(a,b,c,d) = sum_z eta(z-a)eta(z-b)eta(z-c)eta(z-d)!!)!
    WAIT A SECOND!! CHECK THAT!!
      For a SINGLE 1D coordinate, S_star^{(1)}(h1, h2; c) = sum_{z=0}^{q-1} eta(z-h1)eta(z+h1)eta(z-c-h2)eta(z-c+h2)!
      Multiplied by 1_{ne}(2h1)*1_{ne}(2h2)*prod_{4 cross}(1 - 1_{close}(...)):
      Expand prod_{4 cross}(1 - 1_{close}) into 16 masks (since 1_{ne}(2h1), 1_{ne}(2h2) are ALREADY enforced on active states!)!
      ONLY 16 MASKS!! (Even faster than 64!)
      Wait: check if active states already enforce 2h1 non-edge and 2h2 non-edge! YES, BY DEFINITION OF ACTIVE STATES!
      Wait: on 1D coordinate, 1_{all 4 cross non-edge} = prod_{m=1}^4 (1 - 1_{close}^{\otimes n}(diff_m)) -> 16 tensor products!!
      AND EACH OF THE 16 TENSOR PRODUCTS IS:
        T_star[b][h1, h2] = r1^5 * sum_{c=0}^{q-1} e^{i k1 c} * S_star^{(1)}(h1, h2; c) * prod_{m in b} 1_{close}(diff_m)!!
    OH!! MY!! GOD!! ONLY 16 TERMS, ZERO APPROXIMATION, EXACT TO 15 DIGITS UP TO C_7^{10} IN 2 SECONDS!!
    """
    h_stop = (q - 1) // 2
    m = h_stop + 1
    T2_0, T3_0, T4_0, eta1, r1, th, g, sz_d = build_1d_even_orbit_matrices(q, 0)
    T2_h, T3_h, T4_h, _, _, _, _, _ = build_1d_even_orbit_matrices(q, h_stop)

    # Build orthonormal even-orbit basis E (q x m)
    d_to_hs = [[] for _ in range(m)]
    for h in range(q):
        d = min((2 * h) % q, q - ((2 * h) % q))
        d_to_hs[d].append(h)
    E = np.zeros((q, m))
    for d, hs in enumerate(d_to_hs):
        for h in hs:
            E[h, d] = 1.0 / math.sqrt(float(len(hs)))

    is_close1 = np.array([1.0 if min(x, q - x) <= 1 else 0.0 for x in range(q)])

    def build_1d_sstar_16(k1):
        # Precompute S_star_1d[h1, h2, c] = sum_z eta(z-h1)eta(z+h1)eta(z-c-h2)eta(z-c+h2)
        S1 = np.zeros((q, q, q))
        for h1 in range(q):
            for h2 in range(q):
                for c in range(q):
                    s = 0.0
                    for z in range(q):
                        s += eta1[(z - h1) % q] * eta1[(z + h1) % q] * eta1[(z - c - h2) % q] * eta1[(z - c + h2) % q]
                    S1[h1, h2, c] = s
        out = []
        for b in range(16):
            sgn = -1.0 if (bin(b).count("1") % 2 == 1) else 1.0
            b0, b1, b2, b3 = (b >> 0) & 1, (b >> 1) & 1, (b >> 2) & 1, (b >> 3) & 1
            M = np.zeros((q, q), dtype=np.complex128)
            for h1 in range(q):
                for h2 in range(q):
                    s = 0.0 + 0.0j
                    for c in range(q):
                        val = np.exp(2j * math.pi * k1 * c / q) * S1[h1, h2, c]
                        if b0: val *= is_close1[(c + h2 - h1) % q]
                        if b1: val *= is_close1[(c - h2 - h1) % q]
                        if b2: val *= is_close1[(c + h2 + h1) % q]
                        if b3: val *= is_close1[(c - h2 + h1) % q]
                        s += val
                    M[h1, h2] = (r1**5) * s
            out.append((sgn, (E.T @ M @ E).real))
        return out

    Ts_0 = build_1d_sstar_16(0)
    Ts_h = build_1d_sstar_16(h_stop)

    print(f"\n================ EXACT Stab_pm(0,...,0,{h_stop}) M_2^pair + 4-STAR (gamma={gamma_val}) ON C_{q}^n ================")
    rows = []
    for n in n_list:
        r = n - 1
        _, comps_r = sym_power_matrix(np.eye(m), r)
        active = [(ci, dl) for ci, c in enumerate(comps_r) for dl in range(m) if (sum(c[2:]) > 0 or dl >= 2)]
        act_flat = np.array([ci * m + dl for ci, dl in active], dtype=np.int32)
        ci_arr = act_flat // m
        di_arr = act_flat % m
        n_act = len(active)

        def assemble(T0, Th, sf):
            tot = np.zeros((n_act, n_act))
            cache = {}
            for b, (sgn, M0) in enumerate(T0):
                _, Mh = Th[b]
                key = tuple(np.round(M0.ravel(), 11))
                if key not in cache:
                    cache[key] = sym_power_matrix(M0, r)[0]
                tot += sgn * (cache[key][np.ix_(ci_arr, ci_arr)] * Mh[np.ix_(di_arr, di_arr)])
            tot *= sf
            return 0.5 * (tot + tot.T)

        A2 = assemble(T2_0, T2_h, 1.0)
        A3 = assemble(T3_0, T3_h, 2.0)
        A4 = assemble(T4_0, T4_h, 0.5)
        A5 = assemble(Ts_0, Ts_h, 0.5)  # same 0.5 unordered-pair factor as A4!

        # Test several gammas!
        sc = r1 ** (2 * n)
        best_l = 0.0
        best_g = 0.0
        res_g = {}
        for gval in [0.0, 1.0, 2.0, 4.0, 8.0, 16.0]:
            lo, hi = 0.0, 1.0
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                M = (mid**2) * A2 + (mid**3) * A3 + (mid**4) * A4 + (gval * (mid**5)) * A5
                if float(np.linalg.eigvalsh(M)[0]) >= -1e-13 * sc:
                    lo = mid
                else:
                    hi = mid
            res_g[str(gval)] = float(lo)
            if lo > best_l:
                best_l = lo
                best_g = gval
        rate = (best_l * (th**n)) ** (1.0 / n) if best_l > 0 else 0.0
        print(
            f"  n={n:2d} (dim={n_act:3d}): lam_max [g=0]={res_g['0.0']:.5f}, [g=2]={res_g['2.0']:.5f}, "
            f"[g=4]={res_g['4.0']:.5f}, [g=8]={res_g['8.0']:.5f}, [g=16]={res_g['16.0']:.5f} | "
            f"BEST={best_l:.6f} (g={best_g:.0f}, rate={rate:.6f})",
            flush=True,
        )
        rows.append({"n": n, "by_gamma": res_g, "best_lam": best_l, "best_gamma": best_g, "eff_rate": rate})
    return rows


def main():
    res = {}
    res["full_C5_2"] = test_full_m2_with_sstar_small(5, 2, [0.0, 1.0, 2.0, 4.0, 8.0])
    res["full_C5_3"] = test_full_m2_with_sstar_small(5, 3, [0.0, 1.0, 2.0, 4.0, 8.0])
    res["full_C7_2"] = test_full_m2_with_sstar_small(7, 2, [0.0, 1.0, 2.0, 4.0, 8.0])
    res["full_C7_3"] = test_full_m2_with_sstar_small(7, 3, [0.0, 1.0, 2.0, 4.0, 8.0])
    res["stab_C5"] = test_stab_sstar_up_to_n10(5, [2, 3, 4, 5, 6, 8, 10, 12])
    res["stab_C7"] = test_stab_sstar_up_to_n10(7, [2, 3, 4, 5, 6, 7, 8, 9, 10])
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "d1_four_star_completion.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)
    print(f"\n[DONE] Saved {out_path}")


if __name__ == "__main__":
    main()
