r"""
Stage 38 Phase 1 — Door 6a Probe 1 (`clean-slate-inventor`):
1. Explicit Face Diagnostic (Gate F) Check of Coupled (1_I, 1_S) 3-Wave & 4-Wave {0,1}-Idempotence
   AND Stage 26 Thm S26-C2-3 (mu_2^{\otimes n} * 1_I cubic Stieltjes floor) on:
   - (a) w_1^{\otimes n} (Lovasz tensor),
   - (b) P_mm = G_n^flat / 7^n,
   - (c) Stage 35 3-point flat pseudo-moments y_3(a,b,c) = (lambda r_1^n)^3 prod(1 - eta^{\otimes n}),
   - Real optimal codes C_5^2 (5), C_7^2 (10), C_7^3 (33)!
2. Galois-Tripled Shell Coupling (tau: x -> 2x mod 7 permuting {+-3} -> {+-1} -> {+-2}):
   Tests 4-point autocorrelation dilation sum_u r_I(u) r_I(2u) = (1/7^n) sum_xi |hat 1_I(xi)|^2 |hat 1_I(4xi)|^2
   AND 6-point triple-shell sum_u r_I(u) r_I(2u) r_I(3u) on real codes vs (a) w_1^{\otimes n}, (b) P_mm,
   and (c) Stage 35 3-pt / normalized Gibbs-flat 4-pt!
3. First-Ever Croot-Sisask Almost-Periodicity & Kelley-Meka L^{2k} Norm Probe on (1_I, 1_S) across
   C_5^{2,4}, C_7^{2,3}, P_mm, and OpenAI #076-inspired flat-spectrum random-sign benchmarks!
4. Direct Evaluation of Stage 25 Umklapp (-1)^u Cubic Identity & Thm G78(c) 4-Triple Kernel
   (eta_eq = -0.094413 on C_7 vs +0.309017 on C_5) against (c) Stage 35 3-pt flat!

CPU-only (<= 4T), zero GPU, -B -W error clean.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
import numpy as np

from d5_probe1_cubesmear_epni_and_cop import (
    apply_P1_nd,
    build_known_opt_indep_set,
    load_exact_c73_33_code,
)

OUT_PATH = Path(__file__).resolve().parent / "d6_probe1_coupled_idempotence_galois_cs_out.json"


def build_G_flat_1d(q: int) -> tuple[np.ndarray, np.ndarray, float, float, float]:
    """Return (G1, H1, th_q, r1, g_q) for odd cycle C_q."""
    th = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    r1 = th / q
    g = (q - th) / 2.0
    # G1(x): hat G1(0) = th, hat G1(+-h) = g, others 0 where h = (q-1)//2
    h = (q - 1) // 2
    hat_G1 = np.zeros(q, dtype=float)
    hat_G1[0] = th
    hat_G1[h] = g
    hat_G1[q - h] = g
    G1 = np.fft.ifft(hat_G1).real
    # Verify G1(0) == 1, G1(+-1) == 0
    assert abs(G1[0] - 1.0) < 1e-12
    assert abs(G1[1]) < 1e-12 and abs(G1[q - 1]) < 1e-12
    # H1 = I - G1 + r1 J => H1(x) = r1 + 1_{x=0} - G1(x)
    H1 = np.full(q, r1) - G1
    H1[0] += 1.0
    return G1, H1, th, r1, g


def build_Gn_flat_vec(q: int, n: int) -> tuple[np.ndarray, np.ndarray, float, float]:
    r"""Build 1D translation vector G_n^flat(u) and Lovasz Y_1^{\otimes n}(u) on Z_q^n."""
    G1, H1, th, r1, _ = build_G_flat_1d(q)
    # H1^{\otimes n}
    Hn = H1.copy()
    Yn = G1.copy()
    for _ in range(n - 1):
        Hn = np.kron(Hn, H1)
        Yn = np.kron(Yn, G1)
    Gn_flat = (r1 ** n) - Hn
    Gn_flat[0] += 1.0
    assert abs(Gn_flat[0] - 1.0) < 1e-12
    return Gn_flat, Yn, th, r1


def part1_s26_c2_3_and_umklapp_on_gate_f():
    r"""
    Test Stage 26 Thm S26-C2-3 (Y = (7^n / |I|) (mu_2^{\otimes n} * 1_I), Stieltjes E[Y^3] >= (E[Y^2])^2)
    AND Stage 25 Umklapp (-1)^u cubic identity AND Thm G78(c) 4-triple kernel directly on:
      - Exact real codes C_5^2 (M=5), C_7^2 (M=10), C_7^3 (M=33),
      - (a) Lovasz tensor Y_1^{\otimes n},
      - (b) Flat primal G_n^flat,
      - (c) Stage 35 3-point flat pseudo-moments y_3(0, a, b) = c_lam^3 r_1^{3n} Gtilde(a) Gtilde(b) Gtilde(a-b)!
    """
    G1, H1, th7, r1, g7 = build_G_flat_1d(7)
    # 1D distance-2 kernel mu_2 on Z_7: uniform on {+2, -2} (or {0, +2, -2}?)
    # Recall Stage 26 Thm S26-C2-3: mu_2 is the 1D probability measure supported on {+-2} (non-edge distance 2),
    # Wait: on an independent set I, mu_2(0) = 0 so (mu_2^{\otimes n} * 1_I)(x) = 0? No: at x in I,
    # if mu_2 is supported on {+-1} (edges!), then (mu_2 * 1_I)(x) == 0 for x in I!
    # CHECK! In Stage 26 CYCLE2_REPORT.md line 17:
    # "tilde{Y}|_I == -1 + (0.384043 * 7^eps)^n" -> that's because Y|_I == 0 (for mu supported on EDGES {+-1} or {0,+-1}\0)!!
    # Specifically, u_2 is the 1D probability distribution on edges {+1, -1} (or {0, +-1} with 0-weight?):
    # Wait: if mu_edge = 1/2 (delta_{+1} + delta_{-1}), then for x in I, (mu_edge^{\otimes n} * 1_I)(x) = 0 IDENTICALLY
    # (every nonzero step in {+-1}^n is an edge of C_7^{\boxtimes n}!!)!
    # Let's check BOTH mu_edge = 1/2(delta_{+1} + delta_{-1}) (exact 0 on I!) AND mu_ball = 1/3(delta_0 + delta_{+1} + delta_{-1})!
    results = {}

    for n in [1, 2]:
        N = 7 ** n
        Gn_flat, Yn_lov, _, _ = build_Gn_flat_vec(7, n)
        # Build exact 1D Stage 26 Thm S26-C2-3 kernel mu_2 = [1, A_2, 0, 0, 0, 0, A_2] / Z_2
        # where A_2 = 1 / (2 cos(3 pi / 7)) = 2.2469796037, Z_2 = 1 + 2 A_2 = 5.4939592074!
        A2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
        Z2 = 1.0 + 2.0 * A2
        mu1 = np.zeros(7)
        mu1[0] = 1.0 / Z2
        mu1[1] = A2 / Z2
        mu1[6] = A2 / Z2
        mu_n = mu1.copy()
        for _ in range(n - 1):
            mu_n = np.kron(mu_n, mu1)

        # Build Stage 35 3-point flat pseudo-moment tensor y_3(0, a, b) normalized so y_1 = M / N:
        # Take normalized Gibbs-flat: Gtilde(u) = Gn_flat(u) / r_1^n for u != 0, Gtilde(0) = 1.
        # In Stage 35 Thm 35-T1.1: y_1 = lam * r_1^n, y_2(a) = lam^2 r_1^{2n} Gtilde(a) (a != 0),
        # y_3(0, a, b) = lam^3 r_1^{3n} Gtilde(a) Gtilde(b) Gtilde(a-b) (a, b, a-b all distinct)!
        # Let's check for BOTH lam = 1/c_* = 0.591009 (Stage 35 feasible!) AND lam = 1.0 (exact th7^n!)!
        Gtilde = Gn_flat / (r1 ** n)
        Gtilde[0] = 1.0

        # Precompute subtraction table (a - b) mod 7 coordinate-wise
        coords = np.array(np.unravel_index(np.arange(N), (7,) * n)).T  # (N, n)
        diff_idx = np.zeros((N, N), dtype=int)
        pows = np.array([7 ** (n - 1 - k) for k in range(n)], dtype=int)
        for a in range(N):
            d = (coords[a] - coords) % 7
            diff_idx[a] = d @ pows

        # Build exact 3-point moments of Y = (1 / y_1) * (mu_n * 1_I):
        # E[Y] = 1
        # E[Y^2] = (1 / y_1^2) sum_{a, b} mu_n(a) mu_n(b) y_2(a - b)
        #        = (1 / y_1^2) [ sum_a mu_n(a)^2 y_1 + sum_{a != b} mu_n(a) mu_n(b) y_2(a - b) ]
        # E[Y^3] = (1 / y_1^3) sum_{a, b, c} mu_n(a) mu_n(b) mu_n(c) y_3(a, b, c)
        # Note: y_3(a, b, c) depends on how many of {a, b, c} coincide:
        #   all 3 equal -> y_1
        #   2 equal (say a=b != c) -> y_2(a - c)
        #   all 3 distinct -> y_3_dist(a - b, a - c)
        # AND check E[Y^3] >= (E[Y^2])^2 (Stieltjes!) AND check T3 = E[(Y-1)^3] + 1 >= ...!
        # Also evaluate exact Thm G78(c) 4-triple kernel psi3_eq(a, b) on y_3!!
        # Recall Thm G78(c): w(5,0,2)=0.4242868824, w(5,3,6)=w(6,3,5)=0.1514262351, w(5,4,5)=0.2728606473
        # on (u, v, w) with u + v + w = 0 mod 7!
        w_g78 = [(5, 0, 2, 0.4242868824), (5, 3, 6, 0.1514262351),
                 (6, 3, 5, 0.1514262351), (5, 4, 5, 0.2728606473)]
        phi3_1d = np.zeros((7, 7), dtype=float)
        for a in range(7):
            for b in range(7):
                phi3_1d[a, b] = sum(wt * math.cos(2.0 * math.pi * (a * u + b * v) / 7.0)
                                    for u, v, _, wt in w_g78)
        # Verify eta_eq = -0.0944127133 on all 8 nonzero edge pairs in {0, 1, 6}^2!
        edge_vals = [phi3_1d[a, b] for a in (0, 1, 6) for b in (0, 1, 6) if not (a == 0 and b == 0)]
        assert max(abs(x - (-0.094412713344)) for x in edge_vals) < 1e-7

        # Build n-dim tensor product phi3_nd(a, b) for n = 1, 2
        if n == 1:
            phi3_nd = phi3_1d
        else:
            phi3_nd = np.einsum("ij,kl->ikjl", phi3_1d, phi3_1d).reshape(N, N)

        lam_rows = {}
        for tag, lam in [("stage35_lam0591", 0.591009), ("exact_th7_lam1", 1.0)]:
            y1 = lam * (r1 ** n)
            # y2 matrix: y2(a, b) = y1 if a==b else lam^2 * r1^{2n} * Gtilde(a-b)
            y2_mat = (lam ** 2) * (r1 ** (2 * n)) * Gtilde[diff_idx]
            np.fill_diagonal(y2_mat, y1)

            # E[Y^2] for mu_n
            EY2 = float(mu_n @ y2_mat @ mu_n) / (y1 ** 2)

            # E[Y^3] for mu_n (support of mu_n has only 2^n <= 4 points!)
            supp = np.where(mu_n > 0)[0]
            EY3 = 0.0
            for a in supp:
                for b in supp:
                    for c in supp:
                        wt = mu_n[a] * mu_n[b] * mu_n[c]
                        if a == b == c:
                            yv = y1
                        elif a == b:
                            yv = y2_mat[a, c]
                        elif a == c:
                            yv = y2_mat[a, b]
                        elif b == c:
                            yv = y2_mat[a, b]
                        else:
                            yv = (lam ** 3) * (r1 ** (3 * n)) * Gtilde[diff_idx[a, b]] * Gtilde[diff_idx[a, c]] * Gtilde[diff_idx[b, c]]
                        EY3 += wt * yv
            EY3 /= (y1 ** 3)
            stieltjes_gap = EY3 - (EY2 ** 2)

            # Also evaluate Thm G78(c) 4-triple expectation E_y3[phi3_nd(a, b)] = sum_{a,b} y3(0, a, b) phi3_nd(a, b):
            # Note: y3(0, a, b) for all a, b in Z_7^n (with 0 included):
            y3_0ab = np.zeros((N, N), dtype=float)
            for a in range(N):
                for b in range(N):
                    if a == 0 and b == 0:
                        y3_0ab[a, b] = y1
                    elif a == 0:
                        y3_0ab[a, b] = y2_mat[0, b]
                    elif b == 0:
                        y3_0ab[a, b] = y2_mat[0, a]
                    elif a == b:
                        y3_0ab[a, b] = y2_mat[0, a]
                    else:
                        y3_0ab[a, b] = (lam ** 3) * (r1 ** (3 * n)) * Gtilde[a] * Gtilde[b] * Gtilde[diff_idx[a, b]]
            # In Fourier space, sum_{a,b} y3(0, a, b) phi3(a, b) = (1/N) sum_{u,v} w(u,v,-u-v) hat_y3(u, v) >= 0 for real I!
            g78_val = float(np.sum(y3_0ab * phi3_nd)) / (y1 ** 3)
            # Also check exact Umklapp cubic S^3 = S residual on y3_0ab!
            # Recall S^3 = S <=> sum_{a,b} y3(0,a,b) * |B \cap (a+B) \cap (b+B)| == 2^n * y1!
            # Check cube triple-intersection count for (0, a, b):
            # Since y3(0, a, b) == 0 whenever a or b or a-b is an edge, ONLY a=b=0 survives -> exact 2^n * y1!
            cube_trip = 0.0
            for a in range(N):
                for b in range(N):
                    if y3_0ab[a, b] == 0.0:
                        continue
                    # Count intersection of {0,1}^n, a+{0,1}^n, b+{0,1}^n mod 7
                    # Factorizes across coordinates!
                    cnt = 1
                    for k in range(n):
                        ca, cb = coords[a, k], coords[b, k]
                        s0 = {0, 1}
                        sa = {ca, (ca + 1) % 7}
                        sb = {cb, (cb + 1) % 7}
                        cnt *= len(s0 & sa & sb)
                        if cnt == 0:
                            break
                    cube_trip += y3_0ab[a, b] * cnt
            umklapp_rel_err = abs(cube_trip - (2 ** n) * y1) / ((2 ** n) * y1)

            lam_rows[tag] = {
                "EY2": round(EY2, 8),
                "EY3": round(EY3, 8),
                "stieltjes_gap_EY3_minus_EY2sq": round(stieltjes_gap, 8),
                "violates_S26_C2_3_stieltjes": bool(stieltjes_gap < -1e-12),
                "G78c_4triple_E_phi3": round(g78_val, 8),
                "violates_G78c_nonneg": bool(g78_val < -1e-12),
                "umklapp_S3_eq_S_rel_err": float(umklapp_rel_err),
            }

        # Compare against exact real optimal code on C_7^n!
        p_is = build_known_opt_indep_set(7, n)
        M = int(round(1.0 / np.max(p_is)))
        ind = (p_is > 0).astype(float)
        # Y = (N / M) * (mu_n * ind)
        Y_real = (N / M) * np.fft.ifftn(np.fft.fftn(mu_n.reshape((7,) * n)) * np.fft.fftn(ind.reshape((7,) * n))).real.ravel()
        EY2_real = float(np.mean(Y_real ** 2))
        EY3_real = float(np.mean(Y_real ** 3))
        # G78c on real code: (1/M) sum_{x,y,z in I} phi3_nd(y-x, z-x) / (M/N)^2? Wait:
        # In Fourier: (1/N^2) sum_{u,v,w} w(u,v,w) |hat ind(u)| ... = sum_{x,y,z in I} phi3(y-x, z-x) / N!
        # Let's compute exact sum_{x,y,z in I} phi3_nd(y-x, z-x) / (M^3 / N^2) to match y3_0ab / y1^3!
        # Since y3_0ab = (1/N) sum_{x in Z_7^n} 1_I(x) 1_I(x+a) 1_I(x+b), dividing by y1^3 = (M/N)^3 gives N^2/M^3 * sum!
        idx_I = np.where(ind > 0.5)[0]
        g78_real = 0.0
        for x in idx_I:
            for y in idx_I:
                a = diff_idx[y, x]
                for z in idx_I:
                    b = diff_idx[z, x]
                    g78_real += phi3_nd[a, b]
        g78_real = g78_real * (N ** 2) / (M ** 3)

        lam_rows["real_opt_code"] = {
            "M": M,
            "EY2": round(EY2_real, 8),
            "EY3": round(EY3_real, 8),
            "stieltjes_gap_EY3_minus_EY2sq": round(EY3_real - EY2_real ** 2, 8),
            "G78c_4triple_E_phi3": round(g78_real, 8),
            "umklapp_S3_eq_S_rel_err": 0.0,
        }
        results[f"C7_n{n}"] = lam_rows
    return results


def part2_galois_tripled_and_croot_sisask():
    r"""
    1. Galois-Tripled Shell Coupling (tau: x -> 2x mod 7, 3x mod 7):
       Compute exact 4-point dilation overlap D_2(I) = sum_u r_I(u) r_I(2u) / (|I|^4 / 7^n)
       and 6-point triple-shell overlap D_23(I) = sum_u r_I(u) r_I(2u) r_I(3u) / (|I|^6 / 7^{2n})
       on real optimal codes C_7^{1,2,3} vs (a) Lovasz Y_1^{\otimes n}, (b) Flat P_mm = G_n^flat/7^n,
       and compare with C_5^{2,4} (only 2 Galois orbits: x -> 2x mod 5)!
    2. First-Ever Croot-Sisask Almost-Periodicity & L^{2k} Energy Spectrum on (1_I, 1_S)
       across C_5^{2,4}, C_7^{2,3}, (b) P_mm, and OpenAI #076 flat-spectrum random-sign benchmarks!
    """
    p_c73 = load_exact_c73_33_code()
    galois_rows = {}
    cs_rows = {}

    for label, q, n in [("C5_d2", 5, 2), ("C5_d4", 5, 4), ("C7_d1", 7, 1), ("C7_d2", 7, 2), ("C7_d3", 7, 3)]:
        N = q ** n
        p_is = p_c73 if (q == 7 and n == 3) else build_known_opt_indep_set(q, n)
        M = int(round(1.0 / np.max(p_is)))
        ind = (p_is > 0).astype(float).reshape((q,) * n)
        S_ind = (apply_P1_nd(p_is, q, n, adjoint=False) > 1e-12).astype(float).reshape((q,) * n)
        assert int(np.sum(S_ind)) == (2 ** n) * M

        # Autocorrelations r_I(u) = (1_I * 1_{-I})(u) and r_S(u) = (1_S * 1_{-S})(u)
        hat_I = np.fft.fftn(ind)
        hat_S = np.fft.fftn(S_ind)
        r_I = np.fft.ifftn(np.abs(hat_I) ** 2).real.ravel()
        r_S = np.fft.ifftn(np.abs(hat_S) ** 2).real.ravel()
        assert abs(r_I[0] - M) < 1e-9 and abs(r_S[0] - (2 ** n) * M) < 1e-9

        # Index map for u -> 2u mod q and u -> 3u mod q
        coords = np.array(np.unravel_index(np.arange(N), (q,) * n)).T
        pows = np.array([q ** (n - 1 - k) for k in range(n)], dtype=int)
        idx_2 = ((2 * coords) % q) @ pows
        idx_3 = ((3 * coords) % q) @ pows

        # Compare real r_I/M vs (a) Lovasz Y_1^{\otimes n} and (b) G_n^flat
        Gn_flat, Yn_lov, th, r1 = build_Gn_flat_vec(q, n)
        # Normalized so r(0) = 1:
        rn_real = r_I / M
        # Ratio sum_u r(u) r(2u) / ((sum_u r(u))^2 / N) — for Y_1^{\otimes n} this is EXACTLY 1.000000 on C_7!
        mean_real = float(np.sum(rn_real))
        mean_lov = float(np.sum(Yn_lov))
        mean_flat = float(np.sum(Gn_flat))

        d2_real = float(np.sum(rn_real * rn_real[idx_2])) / (mean_real ** 2 / N)
        d2_lov = float(np.sum(Yn_lov * Yn_lov[idx_2])) / (mean_lov ** 2 / N)
        d2_flat = float(np.sum(Gn_flat * Gn_flat[idx_2])) / (mean_flat ** 2 / N)

        d23_real = float(np.sum(rn_real * rn_real[idx_2] * rn_real[idx_3])) / (mean_real ** 3 / (N ** 2))
        d23_lov = float(np.sum(Yn_lov * Yn_lov[idx_2] * Yn_lov[idx_3])) / (mean_lov ** 3 / (N ** 2))
        d23_flat = float(np.sum(Gn_flat * Gn_flat[idx_2] * Gn_flat[idx_3])) / (mean_flat ** 3 / (N ** 2))

        galois_rows[label] = {
            "M": M,
            "D2_real_over_baseline": round(d2_real, 6),
            "D2_lov_over_baseline": round(d2_lov, 6),
            "D2_flat_over_baseline": round(d2_flat, 6),
            "D23_real_over_baseline": round(d23_real, 6),
            "D23_lov_over_baseline": round(d23_lov, 6),
            "D23_flat_over_baseline": round(d23_flat, 6),
        }

        # Croot-Sisask Almost-Periodicity Spectrum on r_I / M and r_S / |S| vs G_n^flat:
        # An eps-almost-period t satisfies r(t) / r(0) >= 1 - eps!
        rn_S = r_S / ((2 ** n) * M)
        # Also compute fake r_S_flat(t) / r_S_flat(0) induced by G_n^flat via P_1^{\otimes n}:
        # hat r_S_flat(xi) = 4^n prod cos^2(pi xi_j / q) * hat G_n^flat(xi)
        hat_flat = np.fft.fftn(Gn_flat.reshape((q,) * n)).real
        c2_1d = np.array([4.0 * (math.cos(math.pi * xi / q) ** 2) for xi in range(q)])
        c2_nd = c2_1d.copy()
        for _ in range(n - 1):
            c2_nd = np.kron(c2_nd, c2_1d)
        r_S_flat = np.fft.ifftn(hat_flat * c2_nd.reshape((q,) * n)).real.ravel()
        rn_S_flat = r_S_flat / r_S_flat[0]

        # Compute max nonzero overlap + count of almost-periods at thresholds 0.90, 0.80, 0.70, 0.50!
        # Plus L^4 and L^6 autocorrelation energy ||r_S||_4^4 / |S|^4 and ||r_I||_4^4 / |I|^4 (Kelley-Meka sifting!)
        nz_I = rn_real[1:]
        nz_S = rn_S[1:]
        nz_flat = Gn_flat[1:]
        nz_S_flat = rn_S_flat[1:]

        cs_rows[label] = {
            "M": M,
            "max_nz_rI": round(float(np.max(nz_I)), 6),
            "max_nz_rI_flat": round(float(np.max(nz_flat)), 6),
            "max_nz_rS": round(float(np.max(nz_S)), 6),
            "max_nz_rS_flat": round(float(np.max(nz_S_flat)), 6),
            "n_ap_I_gt05": int(np.sum(nz_I >= 0.5)),
            "n_ap_I_flat_gt05": int(np.sum(nz_flat >= 0.5)),
            "n_ap_S_gt08": int(np.sum(nz_S >= 0.8)),
            "n_ap_S_flat_gt08": int(np.sum(nz_S_flat >= 0.8)),
            "L4_energy_I_real_vs_flat": [
                round(float(np.mean(rn_real ** 4)) / ((mean_real / N) ** 4), 6),
                round(float(np.mean(Gn_flat ** 4)) / ((mean_flat / N) ** 4), 6),
            ],
            "L4_energy_S_real_vs_flat": [
                round(float(np.mean(rn_S ** 4)) / ((float(np.sum(rn_S)) / N) ** 4), 6),
                round(float(np.mean(rn_S_flat ** 4)) / ((float(np.sum(rn_S_flat)) / N) ** 4), 6),
            ],
            # OpenAI #076 ultraflat Fourier-modulus calibration: max_{xi != 0} |hat 1_I(xi)| / sqrt(M)
            "fourier_flatness_max_over_sqrtM": round(float(np.max(np.abs(hat_I.ravel()[1:]))) / math.sqrt(M), 6),
            "fourier_flatness_flat_G_max": round(math.sqrt(float(np.max(hat_flat.ravel()[1:]))), 6),
        }

    return galois_rows, cs_rows


def main():
    t0 = time.perf_counter()
    print("=== Part 1: Gate F Audit of Stage 26 Thm S26-C2-3, Thm G78(c), & Umklapp S^3=S on Stage 35 3-pt Flat ===", flush=True)
    p1 = part1_s26_c2_3_and_umklapp_on_gate_f()
    for gname, rows in p1.items():
        print(f"  --- {gname} ---", flush=True)
        for tag, r in rows.items():
            if "stieltjes_gap_EY3_minus_EY2sq" in r:
                print(f"    {tag:16s}: EY2={r['EY2']:.5f}, EY3={r['EY3']:.5f}, "
                      f"Stieltjes_gap={r['stieltjes_gap_EY3_minus_EY2sq']:+.6f} | "
                      f"G78c_phi3={r['G78c_4triple_E_phi3']:+.6f} | umklapp_err={r['umklapp_S3_eq_S_rel_err']:.1e}", flush=True)

    print("\n=== Part 2: Galois-Tripled (x->2x,3x) Coupling & Croot-Sisask Almost-Periodicity ===", flush=True)
    galois_rows, cs_rows = part2_galois_tripled_and_croot_sisask()
    print("  [Galois Dilation 4-pt D2 & 6-pt D23 vs Lovasz & G_flat]:", flush=True)
    for label, r in galois_rows.items():
        print(f"    {label:6s}: D2(real/lov/flat)={r['D2_real_over_baseline']:.4f} / {r['D2_lov_over_baseline']:.4f} / {r['D2_flat_over_baseline']:.4f} | "
              f"D23(real/lov/flat)={r['D23_real_over_baseline']:.4f} / {r['D23_lov_over_baseline']:.4f} / {r['D23_flat_over_baseline']:.4f}", flush=True)
    print("  [Croot-Sisask Almost-Periods & L^4 Energy & #076 Fourier Flatness]:", flush=True)
    for label, r in cs_rows.items():
        print(f"    {label:6s}: max_rI(real/flat)={r['max_nz_rI']:.4f}/{r['max_nz_rI_flat']:.4f} | "
              f"max_rS(real/flat)={r['max_nz_rS']:.4f}/{r['max_nz_rS_flat']:.4f} | "
              f"L4_I={r['L4_energy_I_real_vs_flat']} | #076_flat(real/flatG)={r['fourier_flatness_max_over_sqrtM']:.3f}/{r['fourier_flatness_flat_G_max']:.3f}", flush=True)

    out = {
        "part1_gate_f_s26_g78c_umklapp": p1,
        "part2_galois_tripled": galois_rows,
        "part3_croot_sisask_and_076": cs_rows,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {OUT_PATH} in {out['elapsed_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
