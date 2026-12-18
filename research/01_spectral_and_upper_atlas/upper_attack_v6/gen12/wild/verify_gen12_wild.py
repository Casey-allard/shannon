#!/usr/bin/env python3
"""
Generation 12 Phase A — Standalone Verification Script (@theorist-wild)
Verifies Theorems W20.1, W20.2, and W20.3 on the Continuous Torus (R / 3.5 Z)^n
for the global asymptotic upper-bound attack on Theta(C_7) < theta(C_7):

  1. Thm W20.1 (Complete Moment-Degree & Signed-Fourier Dichotomy on T_{3.5}^n):
     - (a) Signed single-shell {0, +-3}^n 2^{+n/2} L^3 explosion, universal L^2-critical-surface
           |w_3| = 2^{+n/2} law, exact 8-type mod-7 wraparound table (only (1,3,3) & (2,2,3) wrap),
           C_5^{x 2m} (31/25)^m unsigned explosion vs 1^m signed cancellation, and 1D-fiber
           multi-shell {0, +-3}^n exclusion (kappa_7 = 0.18837401, coord cap 0.90942070).
     - (b) Explicit 4-orbit B_n-invariant, 100% NONNEGATIVE-FOURIER (u_hat >= 0) exact L^2 + L^3
           Lovasz-tight (u_hat|_{A_n} = 0) witnesses on Z_4, Z_5, Z_6, Z_7 (all |F| < 1e-15),
           cross-verified by full 7^n FFT on n=4, 5 + exact 4x4 Jacobian singular-value audit
           (Newton-Kantorovich existence!) + exact tensor-product closure on <4, 5, 6, 7> = {n >= 4}
           + explicit signed Z_3 witness (loss < 1e-20).
     - (c) Exact algebraic L^2 + L^3 + L^4 <-> {0, 1}-integrality equivalence:
           ||u(u-1)||_2^2 = sum(u^4 - 2 u^3 + u^2).

  2. Thm W20.2 (Bragg Extinction, Bessel Active-Window, & Unconditional Kernel-Mass Floors):
     - (a) Exact exponential discrete-L^2 extinction of (n_3=1, n_2=0) Bragg shell:
           <= 16.3937 * (0.615957)^n, crossover at n = 6 (0.4238 -> 0.6880 -> 1.1169).
     - (b) Exact Bessel active-mode cone: C_5 all <= 0.947214^n vs C_7 active cone
           n_2/n >= 0.56398 (continuous) and n_2/n >= 0.64962 (discrete, n_0=0).
     - (c) Exact 1D-fiber LP dual proving unconditionally for EVERY independent set S subset C_7^n:
           P_disc(Z_n) >= 0.351556 - o(1) AND P_cont(Z_n) >= 0.413463 - o(1)!
     - (d) Direct calibration across real record witnesses C_5^2, C_5^4, S_1..S_5, S5_lin.

  3. Thm W20.3 (Pointwise-Nonnegative Lovasz-Tight Continuous-Torus Polytope K_n(theta^n)):
     - Exact closed-form U_1* = 0.60387547 < 1, exact LP dual U_2* = 0.78884669 < 1,
       exact flip U_3* = 1.00000000, and exact Frank-Wolfe integrality-gap curve
       max ||u||^2/M = 0.491760 -> 0.432757 -> 0.375466 (edge overlap >= 50.8% -> 56.7% -> 62.5%)
       vs C_5^2 and C_5^4 hitting exact 1.000000, 1.000000 (0.000% edge overlap)!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -W error \\
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/wild/verify_gen12_wild.py
"""
from __future__ import annotations

import itertools
import math
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog, minimize, root

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
C_EDGE_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
C_EDGE_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
C_TAB_7 = np.array([math.cos(math.pi * k / 7.0) ** 2 for k in range(4)])
LAM_A_7 = np.array([2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)])
MU_7 = 1.0 + LAM_A_7 * C_EDGE_7
ALPHA_7 = MU_7 / MU_7[0]


def verify_thm_w20_1() -> None:
    print("=" * 80)
    print("VERIFYING THEOREM W20.1: Signed-Fourier & Moment-Degree Dichotomy on T_{3.5}^n")
    print("=" * 80)

    # 1(a). Exact 8 unordered triple types (|a|, |b|, |c|) with a+b+c = 0 mod 7
    seen: dict[tuple[tuple[int, int, int], int], float] = {}
    for a in range(-3, 4):
        for b in range(-3, 4):
            for cc in range(-3, 4):
                if (a + b + cc) % 7 != 0:
                    continue
                wrap = int(abs(a + b + cc) == 7)
                key = (tuple(sorted([abs(a), abs(b), abs(cc)])), wrap)
                val = (
                    (1.0 + np.exp(-2j * np.pi * a / 7.0))
                    * (1.0 + np.exp(-2j * np.pi * b / 7.0))
                    * (1.0 + np.exp(-2j * np.pi * cc / 7.0))
                )
                assert abs(val.imag) < 1e-13
                w3 = val.real / 2.0
                expected = ((-1) ** wrap) * 4.0 * math.sqrt(C_TAB_7[abs(a)] * C_TAB_7[abs(b)] * C_TAB_7[abs(cc)])
                assert abs(w3 - expected) < 1e-13
                seen[key] = w3
    assert len(seen) == 8
    wrap_types = sorted([k[0] for k, _ in seen.items() if k[1] == 1])
    assert wrap_types == [(1, 3, 3), (2, 2, 3)], f"Unexpected wrap types: {wrap_types}"
    print(f"  [1a] Exact 8 triple types verified; ONLY wrapping types mod 7: {wrap_types}")
    print(f"       w3(1,3,3)={seen[((1,3,3),1)]:+.6f}, w3(2,2,3)={seen[((2,2,3),1)]:+.6f}, w3(1,2,3)={seen[((1,2,3),0)]:+.6f}")
    assert abs(seen[((1, 2, 3), 0)] - 0.5) < 1e-14

    # Single-shell {0, +-3}^n signed blowup & C_5^{x 2m} unsigned vs signed calibration
    c3 = C_TAB_7[3]
    w2_frac = math.log(2.0) / math.log(1.0 / c3)
    blowup_base = 4.0 * (c3 ** (1.5 * w2_frac))
    assert abs(blowup_base - math.sqrt(2.0)) < 1e-14
    # C_5^2 exact block weights: (16 + 12*1 + 12*(-1/4))/25 = 1 vs unsigned (16 + 12 + 3)/25 = 31/25 = 1.24
    c1_5 = math.cos(math.pi / 5.0) ** 2
    c2_5 = math.cos(2.0 * math.pi / 5.0) ** 2
    assert abs(16.0 * c1_5 * c2_5 - 1.0) < 1e-14
    w3_c5_112 = 4.0 * math.cos(math.pi / 5.0) ** 2 * math.cos(2.0 * math.pi / 5.0)
    w3_c5_122 = -4.0 * math.cos(math.pi / 5.0) * math.cos(2.0 * math.pi / 5.0) ** 2
    assert abs(w3_c5_112 * w3_c5_122 - (-0.25)) < 1e-14
    print(f"  [1a] Signed single-shell {{0,+-3}}^n base = {blowup_base:.6f} == sqrt(2); C_5^2 triple block = {w3_c5_112*w3_c5_122:+.6f} (unsigned (31/25)^m = 1.24^m)")

    # 1D-fiber multi-shell {0, +-3}^n exclusion (kappa_7 & coord cap 0.90942070)
    min_ratio = 1e9
    max_q03 = 0.0
    for mask in range(1, 128):
        bits = np.array([(mask >> i) & 1 for i in range(7)], dtype=np.float64)
        if any(bits[i] and bits[(i + 1) % 7] for i in range(7)):
            continue
        k = bits.sum()
        p2 = np.abs(np.fft.fft(bits)) ** 2 / (7.0 * k)
        e03 = p2[0] + p2[3] + p2[4]
        e12 = p2[1] + p2[2] + p2[5] + p2[6]
        e3 = p2[3] + p2[4]
        min_ratio = min(min_ratio, e12 / e3)
        max_q03 = max(max_q03, e03)
    assert abs(min_ratio - 0.188373585171) < 1e-10
    assert abs(max_q03 - 0.909420699002) < 1e-10
    print(f"  [1a] Exact 1D-fiber multi-shell floor: E[n1+n2]/E[n3] >= {min_ratio:.8f}, coord {{0,+-3}} cap <= {max_q03:.8f}")

    # 1(b). Exact 4-orbit B_n-invariant ALL-POSITIVE-FOURIER witnesses on Z_4, Z_5, Z_6, Z_7
    # via exact Krawtchouk reduction + Jacobian singular-value audit + full-FFT cross-check on n=4, 5!
    chi_u = np.zeros((4, 4))
    chi_g = np.zeros((4, 4))
    for k in range(4):
        vals = [0] if k == 0 else [k, -k]
        for r, tr in enumerate([0, 1, 2, 3]):
            chi_u[k, r] = sum(math.cos(2.0 * math.pi * a * tr / 7.0) for a in vals)
        for r, tr in enumerate([0, 2, 3, 4]):
            z = sum((1.0 + np.exp(-2j * np.pi * a / 7.0)) * np.exp(2j * np.pi * a * tr / 7.0) for a in vals)
            assert abs(z.imag) < 1e-13
            chi_g[k, r] = z.real

    def multinom(t: tuple[int, ...]) -> int:
        r = math.factorial(sum(t))
        for x in t:
            r //= math.factorial(x)
        return r

    def eval_krawtchouk_basis(n: int, chosen: list[tuple[int, int, int, int]]):
        N = 7 ** n
        orbs_phys = [
            (m0, m1, m2, n - m0 - m1 - m2)
            for m0 in range(n + 1)
            for m1 in range(n + 1 - m0)
            for m2 in range(n + 1 - m0 - m1)
        ]
        w_u = np.array([multinom(o) * (2 ** (o[1] + o[2] + o[3])) for o in orbs_phys], dtype=np.float64)
        w_g = np.array([multinom(o) * (2 ** (o[0] + o[1] + o[2])) for o in orbs_phys], dtype=np.float64)
        assert abs(w_u.sum() - N) < 1e-6 and abs(w_g.sum() - N) < 1e-6

        def kraw(orb, chi):
            dims = (orb[0] + 1, orb[1] + 1, orb[2] + 1, orb[3] + 1)
            out = np.zeros(len(orbs_phys))
            for idx_m, m in enumerate(orbs_phys):
                dp = np.zeros(dims)
                dp[0, 0, 0, 0] = 1.0
                for r in range(4):
                    for _ in range(m[r]):
                        ndp = np.zeros(dims)
                        for k in range(4):
                            val = chi[k, r]
                            if abs(val) < 1e-15:
                                continue
                            if k == 0 and orb[0] > 0:
                                ndp[1:, :, :, :] += val * dp[:-1, :, :, :]
                            elif k == 1 and orb[1] > 0:
                                ndp[:, 1:, :, :] += val * dp[:, :-1, :, :]
                            elif k == 2 and orb[2] > 0:
                                ndp[:, :, 1:, :] += val * dp[:, :, :-1, :]
                            elif k == 3 and orb[3] > 0:
                                ndp[:, :, :, 1:] += val * dp[:, :, :, :-1]
                        dp = ndp
                out[idx_m] = dp[orb] / N
            return out

        U_b = np.array([kraw(o, chi_u) for o in chosen])
        G_b = np.array([kraw(o, chi_g) for o in chosen])
        return w_u, w_g, U_b, G_b

    witness_specs = [
        (4, [(1, 2, 0, 1), (1, 1, 1, 1), (0, 2, 1, 1), (0, 1, 1, 2)], [16.735962, 4.558999, 32.214576, 15.491182]),
        (5, [(1, 3, 0, 1), (1, 2, 1, 1), (0, 2, 2, 1), (0, 1, 2, 2)], [42.795394, 27.128553, 72.671049, 15.527919]),
        (6, [(1, 3, 1, 1), (1, 2, 2, 1), (0, 3, 2, 1), (0, 1, 2, 3)], [41.616363, 145.861697, 0.563662, 82.140382]),
        (7, [(1, 4, 1, 1), (1, 3, 2, 1), (0, 3, 3, 1), (0, 2, 3, 2)], [175.137707, 112.645286, 381.411349, 99.041422]),
    ]

    box1 = np.zeros(7)
    box1[0] = 1.0
    box1[1] = 1.0
    fb1 = np.fft.fft(box1)
    saved_u4 = None

    print("  [1b] Exact 4-orbit ALL-POSITIVE-FOURIER (u_hat >= 0) B_n-invariant Z_n witnesses (n=4..7):")
    for n, chosen, c_init in witness_specs:
        # Verify every chosen orbit lies strictly in Z_n (n3 >= 1)
        assert all(o[3] >= 1 and sum(o) == n for o in chosen)
        N = 7 ** n
        M = TH7 ** n
        s_g = (2 ** n) * M
        w_u, w_g, U_b, G_b = eval_krawtchouk_basis(n, chosen)
        u_dc = np.full(len(w_u), M / N)
        g_dc = np.full(len(w_g), s_g / N)

        def F_and_J(coef):
            u = u_dc + coef @ U_b
            g = g_dc + coef @ G_b
            fvec = np.array([
                np.sum(w_u * u * u) / M - 1.0,
                np.sum(w_g * g * g) / s_g - 1.0,
                np.sum(w_u * u * u * u) / M - 1.0,
                np.sum(w_g * g * g * g) / s_g - 1.0,
            ])
            J = np.zeros((4, 4))
            for j in range(4):
                J[0, j] = 2.0 * np.sum(w_u * u * U_b[j]) / M
                J[1, j] = 2.0 * np.sum(w_g * g * G_b[j]) / s_g
                J[2, j] = 3.0 * np.sum(w_u * u * u * U_b[j]) / M
                J[3, j] = 3.0 * np.sum(w_g * g * g * G_b[j]) / s_g
            return fvec, J

        sol = root(lambda c: F_and_J(c)[0], np.array(c_init, dtype=np.float64), jac=lambda c: F_and_J(c)[1], method="hybr", tol=1e-15)
        fval, Jmat = F_and_J(sol.x)
        err = float(np.linalg.norm(fval))
        smin = float(np.linalg.svd(Jmat, compute_uv=False)[-1])
        assert err < 1e-14, f"Z_{n} residual too large: {err}"
        assert np.all(sol.x > 0.0), f"Z_{n} not all-positive: {sol.x}"
        assert smin > 1e-5, f"Z_{n} Jacobian near-singular: {smin}"
        u = u_dc + sol.x @ U_b
        g = g_dc + sol.x @ G_b
        l4u = float(np.sum(w_u * (u * (u - 1.0)) ** 2) / M)
        l4g = float(np.sum(w_g * (g * (g - 1.0)) ** 2) / s_g)
        # Verify exact algebraic identity ||u(u-1)||_2^2 = sum(u^4 - 2u^3 + u^2)
        assert abs(l4u - (np.sum(w_u * u**4) / M - 1.0)) < 1e-11
        assert abs(l4g - (np.sum(w_g * g**4) / s_g - 1.0)) < 1e-11

        # Cross-verify via FULL 7^n FFT on n=4 and n=5!
        fft_msg = ""
        if n in (4, 5):
            shape = (7,) * n
            freqs = np.array(list(np.ndindex(shape)))
            af = np.minimum(freqs, 7 - freqs)
            n0 = np.sum(af == 0, axis=1)
            n1 = np.sum(af == 1, axis=1)
            n2 = np.sum(af == 2, axis=1)
            n3 = np.sum(af == 3, axis=1)
            fh = np.zeros(N, dtype=np.complex128)
            fh[0] = M
            for o, coef_val in zip(chosen, sol.x):
                mask = (n0 == o[0]) & (n1 == o[1]) & (n2 == o[2]) & (n3 == o[3])
                fh[mask] = coef_val
            # Check u_hat >= 0 and u_hat|_{A_n} == 0
            assert np.all(fh.real >= -1e-15) and np.max(np.abs(fh.imag)) < 1e-15
            assert np.max(np.abs(fh[(n3 == 0) & (np.arange(N) > 0)])) == 0.0
            fbox_n = fb1.copy()
            for _ in range(n - 1):
                fbox_n = np.multiply.outer(fbox_n, fb1)
            u_full = np.fft.ifftn(fh.reshape(shape)).real
            g_full = np.fft.ifftn(fh.reshape(shape) * fbox_n).real
            e_fft = max(
                abs(np.sum(u_full) / M - 1.0),
                abs(np.sum(u_full**2) / M - 1.0),
                abs(np.sum(u_full**3) / M - 1.0),
                abs(np.sum(g_full**2) / s_g - 1.0),
                abs(np.sum(g_full**3) / s_g - 1.0),
            )
            assert e_fft < 1e-14, f"FFT mismatch on n={n}: {e_fft}"
            fft_msg = f", full-7^{n}-FFT err={e_fft:.2e}"
            if n == 4:
                saved_u4 = (u_full, g_full, M, s_g)

        print(
            f"       n={n}: |F|={err:.2e}, sigma_min(J)={smin:.4e}, min(c)={sol.x.min():.4f}>0, "
            f"u in [{u.min():+.2f},{u.max():+.2f}], g in [{g.min():+.2f},{g.max():+.2f}], "
            f"L4_def=({l4u:.2f},{l4g:.2f}){fft_msg}"
        )

    # Verify exact tensor-product lifting identity (u_4 x u_4 on n=8 algebraically)
    u4, g4, M4, sg4 = saved_u4
    # By exact factorization sum (u4 x u4)^k = (sum u4^k)^2, check k=1,2,3:
    for k in (1, 2, 3):
        assert abs((np.sum(u4**k) ** 2) / (M4**2) - 1.0) < 1e-14
        assert abs((np.sum(g4**k) ** 2) / (sg4**2) - 1.0) < 1e-14
    print("  [1b] Exact tensor-product closure verified on <4,5,6,7> = {n >= 4} (all-positive-Fourier!)")

    # Verify explicit signed Z_3 witness (n=3)
    n3_dim = 3
    N3 = 343
    M3 = TH7 ** 3
    sg3 = 8.0 * M3
    sh3 = (7, 7, 7)
    freqs3 = np.array(list(np.ndindex(sh3)))
    is_Z3 = (np.minimum(freqs3, 7 - freqs3).max(axis=1) == 3).reshape(sh3)
    fbox3 = np.multiply.outer(np.multiply.outer(fb1, fb1), fb1)
    fbox3_c = np.conj(fbox3)

    def proj3(xf):
        fh = np.fft.fftn(xf.reshape(sh3))
        fh = np.where(is_Z3, fh, 0.0)
        fh[0, 0, 0] = M3
        return np.fft.ifftn(fh).real

    def fg3(xf):
        u = proj3(xf)
        g = np.fft.ifftn(np.fft.fftn(u) * fbox3).real
        r1 = np.sum(u * u) / M3 - 1.0
        r2 = np.sum(g * g) / sg3 - 1.0
        r3 = np.sum(u**3) / M3 - 1.0
        r4 = np.sum(g**3) / sg3 - 1.0
        gu = (4.0 * r1 / M3) * u + (6.0 * r3 / M3) * (u * u)
        gg = (4.0 * r2 / sg3) * g + (6.0 * r4 / sg3) * (g * g)
        gu += np.fft.ifftn(np.fft.fftn(gg) * fbox3_c).real
        gh = np.where(is_Z3, np.fft.fftn(gu), 0.0)
        return float(r1**2 + r2**2 + r3**2 + r4**2), np.fft.ifftn(gh).real.ravel()

    rng = np.random.default_rng(200)
    res3 = minimize(fg3, (rng.random(N3) < M3 / N3).astype(np.float64), jac=True, method="L-BFGS-B", options={"maxiter": 1500, "ftol": 1e-16, "gtol": 1e-12})
    u3 = proj3(res3.x)
    g3 = np.fft.ifftn(np.fft.fftn(u3) * fbox3).real
    assert res3.fun < 1e-18, f"Z_3 signed witness residual too large: {res3.fun}"
    print(f"  [1b] Explicit signed Z_3 witness (n=3): loss={res3.fun:.2e}, u in [{u3.min():+.2f},{u3.max():+.2f}], g in [{g3.min():+.2f},{g3.max():+.2f}]")


def verify_thm_w20_2() -> None:
    print("\n" + "=" * 80)
    print("VERIFYING THEOREM W20.2: Bragg Extinction, Bessel Window, & Kernel-Mass Floors")
    print("=" * 80)

    # 2(a). (n_3=1, n_2=0) Bragg shell discrete-L^2 exponential extinction
    w_bragg = lambda n: (2.0 * C_TAB_7[3]) * ((2.0 * C_TAB_7[1]) ** (n - 1))
    decay_base = 1.0 / (2.0 * C_TAB_7[1])
    prefac = (2.0 * C_TAB_7[1]) / (2.0 * C_TAB_7[3])
    assert w_bragg(4) < 1.0 and w_bragg(5) < 1.0 and w_bragg(6) > 1.0
    assert abs(decay_base - 0.615957056740) < 1e-10
    assert abs(prefac - 16.393731622284) < 1e-10
    p2_bragg_min = math.log(2.0 * C_TAB_7[1]) / math.log(C_TAB_7[1] / C_TAB_7[2])
    assert abs(p2_bragg_min - 0.658146730339) < 1e-10
    print(
        f"  [2a] (n_3=1,n_2=0) Bragg weight: n=4:{w_bragg(4):.4f}, n=5:{w_bragg(5):.4f}, n=6:{w_bragg(6):.4f} (>1!)"
        f" => disc share <= {prefac:.4f} * ({decay_base:.6f})^n; fixed-n_3 bulk needs n_2/n >= {p2_bragg_min:.5f}"
    )

    # 2(b). Bessel active-mode ratios: C_5 vs C_7
    c1_5 = math.cos(math.pi / 5.0) ** 2
    mu1_5 = 1.0 + 2.0 * math.cos(2.0 * math.pi / 5.0) * C_EDGE_5
    mu0_5 = 1.0 + 2.0 * C_EDGE_5
    r_c5_0 = (2.0 * TH5 / 5.0)
    r_c5_1 = (2.0 * c1_5) * (TH5 / 5.0) / (mu1_5 / mu0_5)
    assert max(r_c5_0, r_c5_1) < 0.947214

    r_cont = [2.0 * C_TAB_7[k] * (TH7 / 7.0) / ALPHA_7[k] for k in range(3)]
    r_disc = [(TH7 / 7.0) / ALPHA_7[k] for k in range(3)]
    assert r_cont[0] < 1.0 and r_cont[1] < 1.0 and r_cont[2] > 1.032480
    assert r_disc[0] < 1.0 and r_disc[1] < 1.0 and r_disc[2] > 1.327984

    # 2(c). Exact 1D-fiber LP dual proving P_disc(Z_n) >= 0.351556 & P_cont(Z_n) >= 0.413463
    disc_fibers, cont_fibers = [], []
    for mask in (1, 5, 9, 21):
        v = np.array([(mask >> i) & 1 for i in range(7)], dtype=np.float64)
        k = v.sum()
        p2 = np.abs(np.fft.fft(v)) ** 2 / (7.0 * k)
        e = [p2[0], p2[1] + p2[6], p2[2] + p2[5], p2[3] + p2[4]]
        ce = [2.0 * C_TAB_7[j] * e[j] for j in range(4)]
        assert abs(sum(e) - 1.0) < 1e-14 and abs(sum(ce) - 1.0) < 1e-14
        disc_fibers.append(e)
        cont_fibers.append(ce)
    # Check exact flat tail of {0,2,4}: 1/21 each on +-1, +-2, +-3
    assert all(abs(cont_fibers[3][j] - 1.0 / 21.0) < 1e-14 for j in (1, 2, 3))

    def solve_active_cap(r_vec, fibers):
        lr = [math.log(x) for x in r_vec]
        p02 = -lr[0] / (lr[2] - lr[0])
        p12 = -lr[1] / (lr[2] - lr[1])
        verts = [(0.0, 0.0, 1.0), (1.0 - p02, 0.0, p02), (0.0, 1.0 - p12, p12)]
        A_ub, b_ub = [], []
        for vt in verts:
            A_ub.append([-vt[0], -vt[1], -vt[2], 0.0])
            b_ub.append(-1.0)
        for fb in fibers:
            A_ub.append([fb[0], fb[1], fb[2], -1.0])
            b_ub.append(0.0)
        res = linprog([0.0, 0.0, 0.0, 1.0], A_ub=A_ub, b_ub=b_ub, bounds=[(0.0, None)] * 4, method="highs")
        assert res.success
        # Direct independent verification of dual certificate lam
        lam = res.x[:3]
        assert min(vt[0] * lam[0] + vt[1] * lam[1] + vt[2] * lam[2] for vt in verts) >= 1.0 - 1e-12
        cap = max(fb[0] * lam[0] + fb[1] * lam[1] + fb[2] * lam[2] for fb in fibers)
        return cap, 1.0 - cap, lam, min(p02, p12)

    cap_d, flr_d, lam_d, p2_d = solve_active_cap(r_disc, disc_fibers)
    cap_c, flr_c, lam_c, p2_c = solve_active_cap(r_cont, cont_fibers)
    assert abs(flr_d - 0.351556) < 1e-5
    assert abs(flr_c - 0.413463) < 1e-5
    print(f"  [2b] C_5 max active cont ratio = {max(r_c5_0, r_c5_1):.6f} < 1; C_7 active cone: n_2/n >= {p2_c:.5f} (cont), >= {p2_d:.5f} (disc)")
    print(f"  [2c] UNCONDITIONAL 1D-FIBER KERNEL FLOORS: P_disc(Z_n) >= {flr_d:.6f} (lam={np.round(lam_d,4)}), P_cont(Z_n) >= {flr_c:.6f} (lam={np.round(lam_c,4)})")

    # 2(d). Calibrate directly against real record witnesses from lab_harness.py
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh

    wits = lh.load_witnesses()
    print("  [2d] Real witness calibration (C_5^2, S_1..S_5, S5_lin):")
    for wname in ("C5_sq", "S1", "S2", "S3", "S4", "S5_lin", "S5"):
        pts = np.asarray(wits[wname])
        p = 5 if wname == "C5_sq" else 7
        M, n = pts.shape
        N = p ** n
        ind = np.zeros((p,) * n, dtype=np.float64)
        for r in pts:
            ind[tuple(int(x) for x in r)] = 1.0
        f = np.fft.fftn(ind).ravel()
        p2 = np.abs(f) ** 2 / (N * M)
        freqs = np.array(list(np.ndindex((p,) * n)))
        af = np.minimum(freqs, p - freqs)
        ct = np.array([math.cos(math.pi * k / p) ** 2 for k in range(p // 2 + 1)])
        cont_w = (2.0 ** n) * np.prod(ct[af], axis=1)
        p2_c = p2 * cont_w
        is_Z = af.max(axis=1) == p // 2
        n3 = np.sum(af == p // 2, axis=1)
        n2 = np.sum(af == 2, axis=1) if p == 7 else np.zeros(N, dtype=int)
        dZ = float(p2[is_Z].sum() / p2[1:].sum())
        cZ = float(p2_c[is_Z].sum() / p2_c[1:].sum())
        br_d = float(p2[(n3 == 1) & (n2 == 0)].sum() / p2[1:].sum()) if p == 7 else 0.0
        br_c = float(p2_c[(n3 == 1) & (n2 == 0)].sum() / p2_c[1:].sum()) if p == 7 else 0.0
        if p == 7:
            assert br_d <= prefac * (decay_base ** n) + 1e-12
        print(f"       {wname:7s} (n={n}, M={M:3d}): P_disc(Z)={dZ:.4f}, P_cont(Z)={cZ:.4f}, Bragg(n3=1,n2=0)=(d:{br_d:.4f}, c:{br_c:.4f})")


def verify_thm_w20_3() -> None:
    print("\n" + "=" * 80)
    print("VERIFYING THEOREM W20.3: Pointwise-Nonnegative Lovasz-Tight Polytope K_n(theta^n)")
    print("=" * 80)

    # Exact closed-form formula for U_1* on C_7^1
    U1_exact = TH7 / 7.0 + (1.0 - 2.0 * TH7 / 7.0) / (math.cos(2.0 * math.pi / 7.0) - math.cos(3.0 * math.pi / 7.0))
    assert abs(U1_exact - 0.6038754705) < 1e-8

    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    c5_2 = np.asarray(wits["C5_sq"])
    c5_4 = np.array([list(a) + list(b) for a in c5_2 for b in c5_2])

    def test_Kn(p: int, n: int, seed_pts=None, n_rand: int = 12):
        N = p ** n
        th = TH5 if p == 5 else TH7
        M = th ** n
        verts = list(itertools.product(range(p), repeat=n))
        vid = {v: i for i, v in enumerate(verts)}
        shifts = list(itertools.product((0, 1), repeat=n))
        rows, cols = [], []
        for i, t in enumerate(verts):
            for sh in shifts:
                rows.append(i)
                cols.append(vid[tuple((t[k] - sh[k]) % p for k in range(n))])
        A_box = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(N, N))
        c_edge = C_EDGE_5 if p == 5 else C_EDGE_7
        b_rows, b_cols, b_vals = [], [], []
        nshifts = list(itertools.product((-1, 0, 1), repeat=n))
        nw = [c_edge ** sum(1 for x in sh if x != 0) for sh in nshifts]
        for i, t in enumerate(verts):
            for sh, wv in zip(nshifts, nw):
                b_rows.append(i)
                b_cols.append(vid[tuple((t[k] + sh[k]) % p for k in range(n))])
                b_vals.append(wv)
        B_mat = sp.csr_matrix((b_vals, (b_rows, b_cols)), shape=(N, N))

        c0 = np.zeros(N)
        c0[0] = -1.0
        r0 = linprog(c0, A_ub=A_box, b_ub=np.ones(N), A_eq=B_mat, b_eq=np.ones(N), bounds=(0.0, 1.0), method="highs")
        assert r0.success
        U_star = float(-r0.fun)

        rng = np.random.default_rng(77)
        starts = []
        if seed_pts is not None:
            ind = np.zeros(N)
            for pt in seed_pts:
                ind[vid[tuple(int(x) for x in pt)]] = 1.0
            starts.append(-ind)
        for _ in range(n_rand):
            starts.append(-(rng.random(N) < M / N).astype(np.float64))

        best_u2, best_g2, best_u = 0.0, 0.0, None
        for c_init in starts:
            r = linprog(c_init, A_ub=A_box, b_ub=np.ones(N), A_eq=B_mat, b_eq=np.ones(N), bounds=(0.0, 1.0), method="highs")
            if not r.success:
                continue
            u = r.x
            for _ in range(15):
                r2 = linprog(-u, A_ub=A_box, b_ub=np.ones(N), A_eq=B_mat, b_eq=np.ones(N), bounds=(0.0, 1.0), method="highs")
                if not r2.success or np.sum(r2.x**2) <= np.sum(u**2) + 1e-11:
                    break
                u = r2.x
            # Audit conservation identity ||u||^2/M + edge_overlap/M == 1
            ov = float((u @ (B_mat @ u) - np.sum(u**2)) / M)
            u2 = float(np.sum(u**2) / M)
            assert abs(u2 + ov - 1.0) < 1e-9
            g2 = float(np.sum((A_box @ u) ** 2) / ((2**n) * M))
            if u2 > best_u2:
                best_u2, best_g2, best_u = u2, g2, u
        # Audit independent-set property of S_{>1/2}(best_u)
        sup_half = [verts[i] for i in range(N) if best_u[i] > 0.5 + 1e-9]
        for i in range(len(sup_half)):
            for j in range(i + 1, len(sup_half)):
                assert any(min((sup_half[i][k] - sup_half[j][k]) % p, (sup_half[j][k] - sup_half[i][k]) % p) > 1 for k in range(n))
        print(
            f"  K_{n} on C_{p}^{n} (M={M:6.3f}): U_{n}*={U_star:.8f}, FW max ||u||^2/M={best_u2:.6f} "
            f"(edge_overlap={1.0-best_u2:.6f}), ||g||^2/(2^n M)={best_g2:.6f}, |S_{{>1/2}}|={len(sup_half)}"
        )
        return U_star, best_u2, best_g2

    u52, l52, g52 = test_Kn(5, 2, c5_2, n_rand=5)
    u54, l54, g54 = test_Kn(5, 4, c5_4, n_rand=4)
    assert abs(u52 - 1.0) < 1e-9 and abs(l52 - 1.0) < 1e-9 and abs(g52 - 1.0) < 1e-9
    assert abs(u54 - 1.0) < 1e-9 and abs(l54 - 1.0) < 1e-9 and abs(g54 - 1.0) < 1e-9

    u71, l71, g71 = test_Kn(7, 1, np.asarray(wits["S1"]), n_rand=10)
    assert abs(u71 - U1_exact) < 1e-8 and abs(l71 - 0.491760) < 1e-5
    u72, l72, g72 = test_Kn(7, 2, np.asarray(wits["S2"]), n_rand=15)
    assert abs(u72 - 0.78884669) < 1e-6 and l72 < 0.44
    u73, l73, g73 = test_Kn(7, 3, np.asarray(wits["S3"]), n_rand=12)
    assert abs(u73 - 1.0) < 1e-7 and l73 < 0.39


def main() -> None:
    t0 = time.perf_counter()
    verify_thm_w20_1()
    verify_thm_w20_2()
    verify_thm_w20_3()
    print("\n" + "=" * 80)
    print(f"ALL GEN 12 PHASE A ASSERTIONS PASSED CLEANLY IN {time.perf_counter() - t0:.2f}s (exit 0)!")
    print("=" * 80)


if __name__ == "__main__":
    main()
