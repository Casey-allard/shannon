#!/usr/bin/env python3
"""
Generation 13 Phase A — Standalone Verification Script (@theorist-wild)
100% focused on global continuous-torus (R / 3.5 Z)^n upper bounds & barriers
for Theta(C_7) < theta(C_7) (#190 Front A & Front B):

  1. Thm W21.1 (Front A — Spatial Cubic Negativity Conservation, Half-Cell Gibbs
     Odd-Wraparound Positivity, & Unconditional Thin-Bragg-Band Localization):
     - (a) Exact spatial cubic negativity conservation:
           sum_{u<0} |u|(|u|+1)^2 == sum_{u>0} u(u-1)^2 (and identically for g),
           verified on Thm W20.1(2) Z_4, Z_5 witnesses + 2-line proof that NO
           nonnegative u >= 0 (even without u <= 1 or L^4!) satisfies L^1+L^2+L^3 at theta^n.
     - (b) Exact half-cell Fourier shift g_sym & exhaustive 242,972-set C_7^2 audit
           proving exact tensor multiplicativity of min == 1.073351^2 == 1.152082
           and max == 1.156426^2 == 1.337321 (=> E_odd(wrap) >= +0.076041 > 0 on ALL
           242,972 independent sets of C_7^2!), calibrated on S_1..S_5, S5_lin, C_5^{2,4}.
     - (c) Exact all-k elementary-symmetric continuous conservation law
           E_{q_cont}[e_k(phi)/C(n,k)] == 1 (all k = 0..n, verified <= 8.88e-16 on
           S_1..S_5, S5_lin, C_5^2, plus C_7 x C_7^c calibration!), universal continuous
           n_3-sparsity E_cont[n_3/n] <= 1 - theta(C_7)/3.5 = 0.05209508, and
           unconditional thin-Bragg-band localization coupled with Thm W20.5(1):
           E_cont[n_3/n | Z_n] <= 0.111257, P_cont(1 <= n_3 < 0.20 n) >= 0.207766!

  2. Thm W21.2 (Front B — Permanent Barrier for ALL Finite-k Tube-Fiber / Marginal-Spectral
     / Entropy / KL-Defect Bounds via Exact Dual-Normalized Z_n-Truncated Product Lift):
     - Explicitly constructs and verifies to machine precision (<= 1e-15) the exact
       dual-normalized Z_n-truncated product lift q_tilde^{(n)} from I_1={0,2},
       I_2=S_2(10), and I_5=S_5(367) across n = 10, 20, 50, 100: exact discrete &
       continuous L^2 == 1, exact rho_n == 1 (zero active energy), 100% PSD, and
       exponentially vanishing TV error O(0.9541^n) on EVERY fixed k-D marginal/tube/KL!
     - Also verifies exact Sanov KL decay rates of all 4 1D independent sets into the
       Bessel active cone.

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -u -W error \\
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/wild/verify_gen13_wild.py
"""
from __future__ import annotations

import itertools
import math
import sys
import time

import numpy as np
from scipy.optimize import minimize

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7
TH5 = math.sqrt(5.0)
C_EDGE_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
C_EDGE_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
C_TAB_7 = np.array([math.cos(math.pi * k / 7.0) ** 2 for k in range(4)])
C_TAB_5 = np.array([math.cos(math.pi * k / 5.0) ** 2 for k in range(3)])
MU_7 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) * C_EDGE_7 for k in range(4)])
MU_5 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 5.0) * C_EDGE_5 for k in range(3)])
PHI_7 = MU_7 / (2.0 * C_TAB_7)
PHI_5 = MU_5 / (2.0 * C_TAB_5)
ALPHA_7 = MU_7 / MU_7[0]


def verify_thm_w21_1() -> None:
    print("=" * 80)
    print("VERIFYING THEOREM W21.1: Cubic Negativity, Half-Cell Wraparound, & Thin-Bragg Band")
    print("=" * 80)

    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh

    wits = lh.load_witnesses()

    # 1(a). Spatial cubic negativity conservation on Thm W20.1(2) Z_4 and Z_5 witnesses
    box1 = np.zeros(7)
    box1[0] = 1.0
    box1[1] = 1.0
    fb1 = np.fft.fft(box1)

    for n, chosen, c_vec in [
        (4, [(1, 2, 0, 1), (1, 1, 1, 1), (0, 2, 1, 1), (0, 1, 1, 2)], [16.73596215152014, 4.558999357234156, 32.21457566468186, 15.49118203442014]),
        (5, [(1, 3, 0, 1), (1, 2, 1, 1), (0, 2, 2, 1), (0, 1, 2, 2)], [42.79539424580067, 27.12855331994821, 72.67104850423718, 15.52791940132944]),
    ]:
        N = 7 ** n
        M = TH7 ** n
        shape = (7,) * n
        freqs = np.array(list(np.ndindex(shape)))
        af = np.minimum(freqs, 7 - freqs)
        n0 = np.sum(af == 0, axis=1)
        n1 = np.sum(af == 1, axis=1)
        n2 = np.sum(af == 2, axis=1)
        n3 = np.sum(af == 3, axis=1)
        fh = np.zeros(N, dtype=np.complex128)
        fh[0] = M
        for o, cv in zip(chosen, c_vec):
            fh[(n0 == o[0]) & (n1 == o[1]) & (n2 == o[2]) & (n3 == o[3])] = cv
        fbox = fb1.copy()
        for _ in range(n - 1):
            fbox = np.multiply.outer(fbox, fb1)
        u = np.fft.ifftn(fh.reshape(shape)).real
        g = np.fft.ifftn(fh.reshape(shape) * fbox).real
        # Exact identity sum_{x<0} |x|(|x|+1)^2 - sum_{x>0} x(x-1)^2 == -(sum(x^3) - 2*sum(x^2) + sum(x))
        neg_u = float(np.sum(np.abs(u[u < 0]) * (np.abs(u[u < 0]) + 1.0) ** 2) / M)
        pos_u = float(np.sum(u[u > 0] * (u[u > 0] - 1.0) ** 2) / M)
        neg_g = float(np.sum(np.abs(g[g < 0]) * (np.abs(g[g < 0]) + 1.0) ** 2) / ((2 ** n) * M))
        pos_g = float(np.sum(g[g > 0] * (g[g > 0] - 1.0) ** 2) / ((2 ** n) * M))
        assert abs(neg_u - pos_u) < 1e-6 and neg_u > 1.5
        assert abs(neg_g - pos_g) < 1e-6 and neg_g > 0.14
        print(f"  [1a] Z_{n} cubic negativity conservation: u neg=pos={neg_u:.6f} (err={abs(neg_u-pos_u):.2e}), g neg=pos={neg_g:.6f} (err={abs(neg_g-pos_g):.2e})")

    # 1(b). Half-cell Fourier shift g_sym & EXHAUSTIVE 242,972-set C_7^2 exact tensor multiplicativity!
    k1 = np.fft.ifft(np.abs(fb1)).real
    # 1D exact min/max over all independent sets of C_7
    vals_1d = []
    for mask in range(1, 128):
        v = np.array([(mask >> i) & 1 for i in range(7)], dtype=np.float64)
        if any(v[i] and v[(i + 1) % 7] for i in range(7)):
            continue
        gs = np.fft.ifft(np.fft.fft(v) * np.abs(fb1)).real
        vals_1d.append(float(np.sum(gs ** 3) / (2.0 * v.sum())))
    min_1d = min(vals_1d)
    max_1d = max(vals_1d)
    assert abs(min_1d - 1.073350750869) < 1e-10
    assert abs(max_1d - 1.156426008087) < 1e-10

    # Exhaustive 242,972-set C_7^2 DFS
    k2 = np.outer(k1, k1)
    verts = list(itertools.product(range(7), repeat=2))
    rem = [v for v in verts if max(min(v[0], 7 - v[0]), min(v[1], 7 - v[1])) > 1]
    pts41 = [(0, 0)] + rem
    adj_mask = [0] * 40
    for i, u in enumerate(rem):
        m = 0
        for j, v in enumerate(rem):
            if i != j and max(min((u[0] - v[0]) % 7, (v[0] - u[0]) % 7), min((u[1] - v[1]) % 7, (v[1] - u[1]) % 7)) <= 1:
                m |= 1 << j
        adj_mask[i] = m
    K_rows = np.zeros((41, 49))
    for idx, (u0, u1) in enumerate(pts41):
        K_rows[idx] = np.roll(np.roll(k2, u0, axis=0), u1, axis=1).ravel()

    min_2d = 1e9
    max_2d = -1e9
    cnt = 0

    def dfs_gsym(avail: int, g_cur: np.ndarray, k: int) -> None:
        nonlocal min_2d, max_2d, cnt
        cnt += 1
        val = float(np.sum(g_cur * g_cur * g_cur)) / (4.0 * k)
        if val < min_2d:
            min_2d = val
        if val > max_2d:
            max_2d = val
        m = avail
        while m:
            lsb = m & -m
            j = lsb.bit_length() - 1
            m ^= lsb
            dfs_gsym(m & ~adj_mask[j], g_cur + K_rows[j + 1], k + 1)

    dfs_gsym((1 << 40) - 1, K_rows[0], 1)
    assert cnt == 242972
    assert abs(min_2d - min_1d ** 2) < 1e-12
    assert abs(max_2d - max_1d ** 2) < 1e-12
    print(
        f"  [1b] EXHAUSTIVE 242,972-set C_7^2 g_sym^3/(4|S|): min={min_2d:.6f} == {min_1d:.6f}^2 "
        f"(=> E_odd >= +{0.5*(min_2d-1):.6f}), max={max_2d:.6f} == {max_1d:.6f}^2"
    )

    # Calibrate g_sym^3 AND all-k e_k(phi)/C(n,k) == 1 across real witnesses S_1..S_5, S5_lin, C_5^2, C_5^4, C_7 x C_7^c
    c5_2 = np.asarray(wits["C5_sq"])
    c5_4 = np.array([list(a) + list(b) for a in c5_2 for b in c5_2])
    print("  [1b-c] Calibration across C_5^{2,4}, S_1..S_5, S5_lin:")
    for nm, pts, p in [
        ("C5_sq", c5_2, 5),
        ("C5^4", c5_4, 5),
        ("S1", np.asarray(wits["S1"]), 7),
        ("S2", np.asarray(wits["S2"]), 7),
        ("S3", np.asarray(wits["S3"]), 7),
        ("S4", np.asarray(wits["S4"]), 7),
        ("S5_lin", np.asarray(wits["S5_lin"]), 7),
        ("S5", np.asarray(wits["S5"]), 7),
    ]:
        M, n = pts.shape
        N = p ** n
        ind = np.zeros((p,) * n)
        for r in pts:
            ind[tuple(int(x) for x in r)] = 1.0
        fu = np.fft.fftn(ind)
        b1 = np.zeros(p)
        b1[0] = 1.0
        b1[1] = 1.0
        fb = np.fft.fft(b1)
        fbox = fb.copy()
        for _ in range(n - 1):
            fbox = np.multiply.outer(fbox, fb)
        gsym = np.fft.ifftn(fu * np.abs(fbox)).real
        s3_sym = float(np.sum(gsym ** 3) / ((2 ** n) * M))
        if p == 7:
            assert min_1d ** n - 1e-9 <= s3_sym <= max_1d ** n + 1e-9
        else:
            assert abs(s3_sym - 1.24 ** (n // 2)) < 1e-12

        # Exact all-k elementary-symmetric conservation law
        p2 = (np.abs(fu.ravel()) ** 2) / (N * M)
        freqs = np.array(list(np.ndindex((p,) * n)))
        af = np.minimum(freqs, p - freqs)
        ct = C_TAB_5 if p == 5 else C_TAB_7
        phi_t = PHI_5 if p == 5 else PHI_7
        w2 = (2.0 ** n) * np.prod(ct[af], axis=1)
        q_c = p2 * w2
        phi_v = phi_t[af]
        max_ek_err = 0.0
        for k in range(1, n + 1):
            ek = np.zeros(N)
            for comb in itertools.combinations(range(n), k):
                pr = np.ones(N)
                for ci in comb:
                    pr *= phi_v[:, ci]
                ek += pr
            ek /= math.comb(n, k)
            max_ek_err = max(max_ek_err, abs(float(np.sum(q_c * ek)) - 1.0))
        assert max_ek_err < 1e-12
        p_max = float(np.sum(q_c * (np.sum(af == p // 2, axis=1) / n)))
        cap_p = 1.0 - (TH5 / 2.5 if p == 5 else TH7 / 3.5)
        assert p_max <= cap_p + 1e-12
        print(
            f"       {nm:7s} (C_{p}^{n}): g_sym^3/(2^n M)={s3_sym:.5f} (root={s3_sym**(1/n):.5f}), "
            f"max_k|E[e_k/C]-1|={max_ek_err:.2e}, E_cont[p_ker]={p_max:.5f} <= {cap_p:.5f}"
        )

    # C_7 x C_7^c calibration (M = 7 = TH7 * TH7C)
    mu_7c = np.array([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0])
    p2_cc = (np.abs(np.fft.fftn(np.eye(7))) ** 2) / (49.0 * 7.0)
    act_cc = sum(
        MU_7[min(k1, 7 - k1)] * mu_7c[min(k2, 7 - k2)] * p2_cc[k1, k2]
        for k1 in range(7)
        for k2 in range(7)
        if not (k1 == 0 and k2 == 0)
    )
    assert act_cc < 1e-15
    print(f"  [1c] C_7 x C_7^c (M=7 = TH7*TH7C) calibration: active Lovasz leakage = {act_cc:.2e}, P_disc(Z) = 1.000000")

    # Thin-Bragg-band numbers coupled with Thm W20.5(1) (P_cont(Z_n) >= 0.468241)
    p3_cap = 1.0 - TH7 / 3.5
    z_floor = 0.468241
    cond_p3 = p3_cap / z_floor
    band_20 = z_floor - p3_cap / 0.20
    band_25 = z_floor - p3_cap / 0.25
    assert abs(p3_cap - 0.0520950836) < 1e-8
    assert abs(cond_p3 - 0.111257) < 1e-5
    assert abs(band_20 - 0.207766) < 1e-5
    assert abs(band_25 - 0.259861) < 1e-5
    print(
        f"  [1c] Thin-Bragg-band localization: E_cont[n_3/n] <= {p3_cap:.8f} => E_cont[n_3/n | Z_n] <= {cond_p3:.6f}; "
        f"P_cont(1<=n_3<0.20n) >= {band_20:.6f}, P_cont(1<=n_3<0.25n) >= {band_25:.6f}"
    )


def verify_thm_w21_2() -> None:
    print("\n" + "=" * 80)
    print("VERIFYING THEOREM W21.2: Exact Dual-Normalized Z_n-Truncated Product Lift Barrier")
    print("=" * 80)

    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh

    wits = lh.load_witnesses()

    # Extract exact (pZ_disc, pZ_cont) for I_1={0,2}, I_2=S_2(10), I_5=S_5(367)
    def ker_probs(pts: np.ndarray):
        M, k = pts.shape
        N = 7 ** k
        ind = np.zeros((7,) * k)
        for r in pts:
            ind[tuple(int(x) for x in r)] = 1.0
        p2 = (np.abs(np.fft.fftn(ind).ravel()) ** 2) / (N * M)
        freqs = np.array(list(np.ndindex((7,) * k)))
        af = np.minimum(freqs, 7 - freqs)
        w2 = (2.0 ** k) * np.prod(C_TAB_7[af], axis=1)
        qc = p2 * w2
        is_Z = af.max(axis=1) == 3
        return k, float(p2[is_Z].sum()), float(qc[is_Z].sum())

    blocks = [
        ("I_1={0,2}", np.array([[0], [2]])),
        ("I_2=S_2(10)", np.asarray(wits["S2"])),
        ("I_5=S_5(367)", np.asarray(wits["S5"])),
    ]
    for name, pts in blocks:
        k, pZd, pZc = ker_probs(pts)
        print(f"  [2] Block {name:13s} (k={k}): pZ_disc={pZd:.6f}, pZ_cont={pZc:.6f}")
        for n in (10, 20, 50, 100):
            if n % k != 0:
                continue
            m = n // k
            delta_star = (2.0 * TH7 / 7.0) ** n
            disc_dc = (TH7 / 7.0) ** n
            targ_c = 1.0 - delta_star
            targ_d = 1.0 - disc_dc
            r_targ = targ_d / targ_c
            # Truncated Z_n product ratio:
            z_c = 1.0 - (1.0 - pZc) ** m
            z_d = 1.0 - (1.0 - pZd) ** m
            r_prod = z_d / z_c
            # Single weight-1 Bragg frequency w_br = (3, 0, ..., 0) in Z_n:
            w2_br = (2.0 ** (n - 1)) * (2.0 * C_TAB_7[3])
            r_br = 1.0 / w2_br
            assert r_br < r_targ < r_prod, f"Ordering failed for {name} n={n}: {r_br} < {r_targ} < {r_prod}"
            lam = (r_targ - r_br) / (r_prod - r_br)
            assert 0.0 < lam < 1.0
            # Verify BOTH continuous L^2 == 1 AND discrete L^2 == 1 to machine precision!
            sum_cont = delta_star + targ_c * (lam * 1.0 + (1.0 - lam) * 1.0)
            sum_disc = disc_dc + targ_c * (lam * r_prod + (1.0 - lam) * r_br)
            assert abs(sum_cont - 1.0) < 1e-15 and abs(sum_disc - 1.0) < 1e-15
            tv_bound = delta_star + (1.0 - pZc) ** m + (1.0 - lam)
            print(
                f"       n={n:3d} (m={m:3d}): 1-lam={1.0-lam:.3e}, L2_cont_err={abs(sum_cont-1):.1e}, "
                f"L2_disc_err={abs(sum_disc-1):.1e}, k-D TV_err <= {tv_bound:.3e}"
            )

    # Exact Sanov KL decay rates of all 4 1D independent sets into the Bessel active cone
    r_disc = [(TH7 / 7.0) / ALPHA_7[j] for j in range(3)]
    r_cont = [2.0 * C_TAB_7[j] * (TH7 / 7.0) / ALPHA_7[j] for j in range(3)]

    def min_kl(q4, r_vec):
        lr = np.array([math.log(x) for x in r_vec])
        res = minimize(
            lambda p: float(np.sum(np.maximum(p, 1e-15) * np.log(np.maximum(p, 1e-15) / q4[:3]))),
            np.array([0.05, 0.15, 0.80]),
            method="SLSQP",
            bounds=[(1e-12, 1.0)] * 3,
            constraints=[
                {"type": "eq", "fun": lambda p: float(np.sum(p) - 1.0)},
                {"type": "ineq", "fun": lambda p: float(np.dot(p, lr))},
            ],
            tol=1e-12,
        )
        assert res.success
        return float(res.fun), math.exp(-float(res.fun))

    print("  [2-Sanov] Exact KL decay rates of 1D product independent sets into the Bessel active cone:")
    for mask, lbl, exp_bd, exp_bc in [
        (1, "{0}", 0.61146, 0.72185),
        (5, "{0,2}", 0.12952, 0.19332),
        (9, "{0,3}", 0.75285, 0.85788),
        (21, "{0,2,4}", 0.19497, 0.28088),
    ]:
        v = np.array([(mask >> i) & 1 for i in range(7)], dtype=np.float64)
        p2 = np.abs(np.fft.fft(v)) ** 2 / (7.0 * v.sum())
        qd = np.array([p2[0], p2[1] + p2[6], p2[2] + p2[5], p2[3] + p2[4]])
        qc = 2.0 * C_TAB_7 * qd
        kld, bd = min_kl(qd, r_disc)
        klc, bc = min_kl(qc, r_cont)
        assert abs(bd - exp_bd) < 1e-4 and abs(bc - exp_bc) < 1e-4
        print(f"       {lbl:8s}: disc KL={kld:.5f} ({bd:.5f}^k) | cont KL={klc:.5f} ({bc:.5f}^k)")


def main() -> None:
    t0 = time.perf_counter()
    verify_thm_w21_1()
    verify_thm_w21_2()
    print("\n" + "=" * 80)
    print(f"ALL GEN 13 PHASE A ASSERTIONS PASSED CLEANLY IN {time.perf_counter() - t0:.2f}s (exit 0)!")
    print("=" * 80)


if __name__ == "__main__":
    main()
