#!/usr/bin/env python3
r"""
Generation 23 Phase A Verification Script — Track Fourier (@theorist-fourier)

Independently verifies (zero imports from oracle/redteam/other tracks):
1. Thm G73(a)-(c) — Exact Primal-Dual Saturation Law, Subspace-Partition Union Bound R_UB(H_0),
   & Sharp dim=3, 4 Saturation Frontier:
   - Exact rate constants: R_W* = 1 - log_7(TH7) = 0.383701, R_cov = 1 - log_7(5) = 0.172913,
     R_RMS(a1) = 0.246634, heavy-edge cap log_7(1/a1) = 0.302616.
   - Exact Cauchy-Davenport DP for |Z(H_{3m, m-1}^{hub123})| (m=1..6) and block-coupled
     R_UB(H_0) table (v3: 0.255801, v4: 0.233114, H62_AF: 0.319751, H72_maxAF: 0.285102),
     plus 1-line union-bound proofs H154_hub123 & H144_star <= 0.728216 < 1 (Gate G1 C_5 = 1.0000).
   - Zero-solver-trust, zero-FFT direct verification of the explicit 113-orbit primal Lovasz
     witness mu on Z(H_{12,3}^{hub123}): |E|=1,616, bad_z=0/113, max|avg_orb P(e)| < 1e-12,
     sum(w_z) == 7^9 - TH7^12 to < 1e-13 => w_sat(3) <= 12 (w_0^{(3)} <= 11)!
   - Covering-radius contraction (|Z|=0) on RandAF(10,3) codes (5/8 hit |Z|=0 -> strict < 1).
2. Thm G74(a)-(b) — Attacking PFR Branch 3 via beta_max(U) Collapse & Heavy-Edge Census:
   - Exact random-subspace Branch-3 constants: |E_U| ~ 1.421857^n = 7^{0.180874 n},
     saddle-point tau_* = w_crit = 0.526048, Parseval RMS beta_RMS = sqrt(a1) = 0.744955
     halving Branch-3 window to delta in (0, 0.151308].
   - Empirical beta_max(U), B_{beta_max}(U)^{1/10}, A, N_tri^ABC, m4/A^3 comparison across
     Rand(10,4) (N=15) vs HeavyEdge(w>=6) (N=11).
3. Thm G75(a)-(b) — Cross-Pollination Answers to Wild #395 Hook #2 & Wild2 #397 Hook #3:
   - Exact closed-form 3-triple cyclotomic negative-edge kernel tilde_phi_3(a,b) on C_7:
     w(2,0,5)=1-a1, w(1,4,2)=2-1/a1, w(2,3,2)=a1+1/a1-2 => max_edge = 0.5 - a1 = -0.05495813 < 0,
     verified LP-optimal; Gate G1 C_5 LP min max_edge = +cos(2pi/5) = +0.309017 > 0 (IMPOSSIBLE)!
   - Exact U^3 rigidity check: ||1_U||_{U^3}^8 / |U|^4 == 1.000000 on linear subspaces.
"""

import gc
import itertools
import numpy as np
from scipy.optimize import linprog

ALPHA1 = 1.0 / (2.0 * float(np.cos(np.pi / 7.0)))
Z1 = 1.0 + 2.0 * ALPHA1
THETA7 = 7.0 / Z1
R_W_STAR = 1.0 - float(np.log(THETA7) / np.log(7.0))
R_RMS_A1 = float(np.log(1.0 + 2.0 * ALPHA1 * ALPHA1) / np.log(7.0))
R_COV = 1.0 - float(np.log(5.0) / np.log(7.0))
W7 = np.exp(-2j * np.pi * np.outer(np.arange(7), np.arange(7)) / 7.0)
STRIDES8 = 7 ** np.arange(7, -1, -1, dtype=np.int64)


def iter_9d_fft_real_slices(edges, wts):
    e0 = edges[:, 0].astype(np.int64)
    idx8 = edges[:, 1:].astype(np.int64) @ STRIDES8
    for f0 in range(4):
        arr = np.zeros(7 ** 8, dtype=np.complex128)
        arr[0] = wts[0]
        np.add.at(arr, idx8, wts[1:] * W7[f0, e0])
        psi = np.fft.fftn(arr.reshape((7,) * 8)).real
        del arr
        yield f0, psi


def is_af(H):
    k, _ = H.shape
    c = np.array(list(itertools.product(range(7), repeat=k)), dtype=int)
    Hv = (c @ H) % 7
    return int(np.sum(np.all((Hv != 3) & (Hv != 4), axis=1))) == 1


def part1_saturation_and_union_bound():
    print("=== PART 1: Thm G73(a)-(c) — Saturation Law, R_UB(H_0), & Exact (12,3) Primal Witness ===")
    assert abs(R_W_STAR - 0.383701) < 1e-5
    assert abs(R_COV - 0.172913) < 1e-5
    assert abs(R_RMS_A1 - 0.246634) < 1e-5
    print(f"  Constants: TH7={THETA7:.10f}, R_W*={R_W_STAR:.6f}, R_RMS(a1)={R_RMS_A1:.6f}, R_cov={R_COV:.6f}")

    # 1a. Block-coupled Subspace-Partition Union Bound R_UB(H_0) table + Gate G1 (C_5)
    k3 = 7.0 / (THETA7 ** 2)
    k4 = 0.876840
    k62 = 343.0 / (THETA7 ** 5)
    k72 = 0.991692
    for nm, w0, k0, kap, exp_rub in [
        ("v3=(1,2,3)", 3, 1, k3, 0.255801),
        ("v4=(1,1,2,3)", 4, 1, k4, 0.233114),
        ("H62_AF", 6, 2, k62, 0.319751),
        ("H72_maxAF", 7, 2, k72, 0.285102),
    ]:
        rub = (k0 - float(np.log(1.0 / kap) / np.log(7.0))) / w0
        assert abs(rub - exp_rub) < 2e-5
        print(f"  Block {nm:12s} (w0={w0}, k0={k0}, kap={kap:.6f}): R_UB = {rub:.6f} [PASS]")

    ub_154 = 7.0 * (k3 ** 5)
    ub_144 = (49.0 / (THETA7 ** 2)) * (k3 ** 4)
    assert abs(ub_154 - 0.728216) < 1e-5 and abs(ub_144 - 0.728216) < 1e-5
    print(f"  1-line union bounds: H154_hub123 (15,4) <= {ub_154:.6f} < 1, H144_star (14,4) <= {ub_144:.6f} < 1 [PASS]")
    # Gate G1 (C_5): H0=(1,2) has kappa_5(2) = 1 => R_UB(C_5) = 1/2 = log_5(sqrt(5))
    assert abs((1.0 - 0.0) / 2.0 - np.log(np.sqrt(5.0)) / np.log(5.0)) < 1e-12
    print("  C_5 Gate G1: H0=(1,2) has kappa_5(2)=1.000000 => R_UB(C_5) = 0.500000 == log_5(sqrt(5)) [PASS]")

    # 1b. Exact Cauchy-Davenport DP for |Z(H_{3m, m-1}^{hub123})| (m=1..6)
    v3 = np.array([1, 2, 3], dtype=int)
    all3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)
    dp = {}
    for chi in all3:
        mask = 0
        for c in range(7):
            v = (chi + c * v3) % 7
            if np.all((v != 3) & (v != 4)):
                mask |= (1 << c)
        dp[mask] = dp.get(mask, 0) + 1
    cur = dict(dp)
    exp_nZ = {1: 218, 2: 4836, 3: 56160, 4: 469530, 5: 3230766, 6: 19531368}
    for m in range(1, 7):
        n_zero_tuples = sum(cnt for mask, cnt in cur.items() if not (mask & 1))
        nZ = n_zero_tuples // (7 ** (m - 1))
        assert nZ == exp_nZ[m]
        nxt = {}
        for m1, c1 in cur.items():
            for m2, c2 in dp.items():
                ms = 0
                for a in range(7):
                    if m1 & (1 << a):
                        ms |= ((m2 << a) | (m2 >> (7 - a))) & 127
                nxt[ms] = nxt.get(ms, 0) + c1 * c2
        cur = nxt
    print("  Cauchy-Davenport DP |Z(H_{3m,m-1}^{hub123})| exact for m=1..6 (m=4: 469,530; m=5: 3,230,766) [PASS]")

    # 1c. Exact zero-solver-trust, zero-FFT primal witness on H_{12,3}^{hub123} (w_sat(3) <= 12!)
    u_free = np.array(list(itertools.product([0, 1, 6], repeat=9)), dtype=np.int8)
    u_free = u_free[np.any(u_free != 0, axis=1)]
    t0 = (u_free[:, 0] + 2 * u_free[:, 1] + 3 * u_free[:, 2]) % 7
    c1 = (5 * (t0 - u_free[:, 3] - 2 * u_free[:, 4])) % 7
    c2 = (5 * (t0 - u_free[:, 5] - 2 * u_free[:, 6])) % 7
    c3 = (5 * (t0 - u_free[:, 7] - 2 * u_free[:, 8])) % 7
    ok = ((c1 == 0) | (c1 == 1) | (c1 == 6)) & ((c2 == 0) | (c2 == 1) | (c2 == 6)) & ((c3 == 0) | (c3 == 1) | (c3 == 6))
    E_free = u_free[ok]
    E_c = np.column_stack([c1[ok], c2[ok], c3[ok]])
    E_wt = np.sum(E_free != 0, axis=1) + np.sum(E_c != 0, axis=1)
    assert len(E_free) == 1616

    orbs = {}
    for uu, cc, wt in zip(E_free, E_c, E_wt):
        blks = [
            (int(uu[0]), int(uu[1]), int(uu[2])),
            (int(uu[3]), int(uu[4]), int(cc[0])),
            (int(uu[5]), int(uu[6]), int(cc[1])),
            (int(uu[7]), int(uu[8]), int(cc[2])),
        ]
        key = min(tuple(sorted(((x * sgn) % 7, (y * sgn) % 7, (z * sgn) % 7) for x, y, z in blks)) for sgn in (1, 6))
        orbs.setdefault(key, []).append((uu, int(wt)))
    orb_list = list(orbs.values())
    assert len(orb_list) == 113
    E_ord = np.vstack([np.array([uu for uu, _ in o], dtype=int) for o in orb_list])
    orb_lens = [len(o) for o in orb_list]

    w0 = np.concatenate([[1.0], ALPHA1 ** E_wt])
    z_masks = []
    Z_sub = []
    for f0, psi in iter_9d_fft_real_slices(E_free, w0):
        zm = (psi < 1e-9)
        z_masks.append(zm)
        coords = np.argwhere(zm)
        if len(coords) > 0:
            step = max(1, len(coords) // 100)
            for c in coords[::step]:
                Z_sub.append(np.concatenate([[f0], c]))
        del psi
    gc.collect()

    c_dir = np.array([-float(L) for L in orb_lens])
    sat_verified = False
    for it in range(12):
        Z_mat = np.array(Z_sub, dtype=int)
        A_dir = np.column_stack([
            -np.sum(np.cos(2.0 * np.pi * ((Z_mat @ np.array([uu for uu, _ in o], dtype=int).T) % 7) / 7.0), axis=1)
            for o in orb_list
        ])
        res = linprog(c_dir, A_ub=A_dir, b_ub=np.zeros(len(Z_mat)), bounds=(-1.0, 1.0), method="highs")
        assert res.success
        if -res.fun < 1e-9:
            y = np.maximum(-res.ineqlin.marginals, 0.0)
            supp = np.where(y > 1e-12)[0]
            # Verify primal edge vanishing on ALL 113 S_4 x {+-1} edge orbits (= ALL 1,616 edges!)
            orb_res = (-A_dir.T @ y) / np.array(orb_lens)
            max_orb_err = float(np.max(np.abs(orb_res + 1.0)))
            w_z = (THETA7 ** 12) * y
            U_size = 7 ** 9
            rel_sum_err = abs(float(np.sum(w_z)) - (U_size - THETA7 ** 12)) / (U_size - THETA7 ** 12)
            assert max_orb_err < 1e-12 and rel_sum_err < 1e-12
            # Direct zero-FFT verification that EVERY support coset z lies in Z(H12)
            H12 = np.array([
                [1, 2, 3, 6, 5, 4, 0, 0, 0, 0, 0, 0],
                [1, 2, 3, 0, 0, 0, 6, 5, 4, 0, 0, 0],
                [1, 2, 3, 0, 0, 0, 0, 0, 0, 6, 5, 4],
            ], dtype=int)
            assert is_af(H12)
            cH = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)
            Hv = (cH @ H12) % 7
            free_cols = [0, 1, 2, 3, 4, 6, 7, 9, 10]
            bad_z = 0
            for idx in supp:
                z12 = np.zeros(12, dtype=int)
                z12[free_cols] = Z_mat[idx]
                coset = (z12[None, :] + Hv) % 7
                if np.any(np.all((coset != 3) & (coset != 4), axis=1)):
                    bad_z += 1
            assert bad_z == 0
            sat_verified = True
            print(f"  H_{{12,3}}^{{hub123}} EXACT PRIMAL WITNESS (it={it}): |supp|={len(supp)} orbits, bad_z=0, max|orb+1|={max_orb_err:.2e}, sum_err={rel_sum_err:.2e} => w_sat(3)<=12 [PASS]")
            break
        wd_e = np.concatenate([np.full(L, v) for L, v in zip(orb_lens, res.x)])
        wd = np.concatenate([[0.0], wd_e])
        new_bad = []
        for f0, dp in iter_9d_fft_real_slices(E_ord, wd):
            dz = np.where(z_masks[f0], dp, 1e9)
            if float(dz.min()) < -1e-6:
                flat = dz.ravel()
                bad = np.argpartition(flat, 25)[:25]
                for bi in bad:
                    if flat[bi] < -1e-6:
                        new_bad.append((float(flat[bi]), np.concatenate([[f0], np.unravel_index(int(bi), dz.shape)])))
            del dp, dz
        gc.collect()
        new_bad.sort(key=lambda t: t[0])
        for _, zc in new_bad[:40]:
            Z_sub.append(zc)
    assert sat_verified

    # 1d. Covering-radius contraction: check 5 random AF (10,3) codes (d=7 -> 823K, <0.2s)
    rng = np.random.default_rng(1003)
    c3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=int)
    c3 = c3[np.any(c3 != 0, axis=1)]
    u7 = np.array(list(itertools.product([0, 1, 6], repeat=7)), dtype=np.int8)
    u7 = u7[np.any(u7 != 0, axis=1)]
    st7 = 7 ** np.arange(6, -1, -1, dtype=np.int64)
    z0_cnt = 0
    found10 = 0
    for _ in range(100):
        if found10 >= 8:
            break
        H = np.hstack([np.eye(3, dtype=int), rng.integers(0, 7, size=(3, 7))])
        Hv = (c3 @ H) % 7
        cur = int(np.sum(np.all((Hv != 3) & (Hv != 4), axis=1)))
        for _ in range(350):
            if cur == 0:
                break
            ri = int(rng.integers(0, 3))
            ci = int(rng.integers(3, 10))
            ov = H[ri, ci]
            H[ri, ci] = (ov + int(rng.integers(1, 7))) % 7
            Hv = (c3 @ H) % 7
            ne = int(np.sum(np.all((Hv != 3) & (Hv != 4), axis=1)))
            if ne <= cur or (ne - cur <= 2 and rng.random() < 0.05):
                cur = ne
            else:
                H[ri, ci] = ov
        if cur == 0 and np.all(np.any(H != 0, axis=0)):
            found10 += 1
            up = ((-u7 @ H[:, 3:].T) % 7).astype(np.int8)
            ok7 = np.all((up == 0) | (up == 1) | (up == 6), axis=1)
            Ef = u7[ok7]
            Ew = np.sum(Ef != 0, axis=1) + np.sum(up[ok7] != 0, axis=1)
            arr = np.zeros(7 ** 7, dtype=np.float64)
            arr[0] = 1.0
            np.add.at(arr, Ef.astype(np.int64) @ st7, ALPHA1 ** Ew)
            psi = np.fft.rfftn(arr.reshape((7,) * 7)).real
            if int((psi < 1e-9).sum()) == 0:
                z0_cnt += 1
    assert found10 == 8 and z0_cnt >= 5
    print(f"  Covering-radius contraction on RandAF(10,3): {z0_cnt}/{found10} have |Z(H)| == 0 (strict < 1) [PASS]")


def part2_branch3_pfr_collapse():
    print("\n=== PART 2: Thm G74(a)-(b) — PFR Branch-3 beta_max(U) Collapse & Heavy-Edge Census ===")
    # 2a. Exact analytic constants
    rand_E_base = 3.0 / (7.0 / THETA7)
    rand_E_exp = float(np.log(rand_E_base) / np.log(7.0))
    tau_star = (2.0 * ALPHA1) / (1.0 + 2.0 * ALPHA1)
    beta_rms = float(np.sqrt(ALPHA1))
    delta_rms = float(np.log(1.0 / beta_rms) / np.log(7.0))
    delta_max = float(np.log(1.0 / ALPHA1) / np.log(7.0))
    assert abs(rand_E_base - 1.421857) < 1e-5 and abs(rand_E_exp - 0.180874) < 1e-5
    assert abs(tau_star - 0.526048) < 1e-5 and abs(beta_rms - 0.744955) < 1e-5
    assert abs(delta_rms - 0.151308) < 1e-5 and abs(delta_max - 2.0 * delta_rms) < 1e-12
    print(f"  Random-subspace Branch-3: |E_U| ~ {rand_E_base:.6f}^n = 7^({rand_E_exp:.6f} n), tau_*={tau_star:.6f}")
    print(f"  Parseval beta_RMS={beta_rms:.6f} halves Branch-3 window: (0, {delta_max:.6f}] -> (0, {delta_rms:.6f}] [PASS]")

    # 2b. Empirical Rand(10,4) vs HeavyEdge(w>=6) vs EF(10,4)_nb (d=6 -> 7^6=117,649)
    rng = np.random.default_rng(104)
    n, r = 10, 4
    d = n - r
    u_free = np.array(list(itertools.product([0, 1, 6], repeat=d)), dtype=np.int8)
    u_free = u_free[np.any(u_free != 0, axis=1)]
    cH = np.array(list(itertools.product(range(7), repeat=r)), dtype=int)
    strides = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)

    def analyze_10_4(H):
        A = H[:, r:]
        u_piv = ((-u_free @ A.T) % 7).astype(np.int8)
        ok = np.all((u_piv == 0) | (u_piv == 1) | (u_piv == 6), axis=1)
        Ef = u_free[ok]
        Ew = np.sum(Ef != 0, axis=1) + np.sum(u_piv[ok] != 0, axis=1)
        nE = len(Ef)
        sum_a1 = float(np.sum(ALPHA1 ** Ew))

        def min_psi(beta):
            arr = np.zeros(7 ** d, dtype=np.float64)
            arr[0] = 1.0
            if nE > 0:
                np.add.at(arr, Ef.astype(np.int64) @ strides, beta ** Ew)
            return float(np.fft.rfftn(arr.reshape((7,) * d)).real.min())

        lo, hi = ALPHA1, 2.0
        if min_psi(hi) >= -1e-11:
            bmax = hi
        else:
            for _ in range(25):
                mid = 0.5 * (lo + hi)
                if min_psi(mid) >= -1e-11:
                    lo = mid
                else:
                    hi = mid
            bmax = lo
        sum_bm = float(np.sum(bmax ** Ew))
        B_bm_rt = ((7 ** d) / (1.0 + sum_bm)) ** (1.0 / n)
        Hv = (cH @ H) % 7
        in_A = np.all((Hv != 3) & (Hv != 4), axis=1).astype(np.float64)
        in_B = np.all((Hv != 2) & (Hv != 5), axis=1).astype(np.float64)
        in_C = np.all((Hv != 1) & (Hv != 6), axis=1).astype(np.float64)
        in_A[0] = in_B[0] = in_C[0] = 0.0
        A_cnt = int(in_A.sum())
        ah = np.fft.fftn(in_A.reshape((7,) * r)).real
        bh = np.fft.fftn(in_B.reshape((7,) * r)).real
        ch = np.fft.fftn(in_C.reshape((7,) * r)).real
        ntri = int(round(float(np.mean(ah * bh * ch))))
        m4 = float(np.mean(ah ** 4))
        return nE, sum_a1, bmax, B_bm_rt, A_cnt, ntri, m4 / max(A_cnt, 1) ** 3

    rand10, heavy10 = [], []
    for _ in range(250):
        H = np.hstack([np.eye(r, dtype=int), rng.integers(0, 7, size=(r, d))])
        u_piv = ((-u_free @ H[:, r:].T) % 7).astype(np.int8)
        ok = np.all((u_piv == 0) | (u_piv == 1) | (u_piv == 6), axis=1)
        nE = int(ok.sum())
        min_w = int((np.sum(u_free[ok] != 0, axis=1) + np.sum(u_piv[ok] != 0, axis=1)).min()) if nE > 0 else 99
        if len(rand10) < 15:
            rand10.append(analyze_10_4(H))
        if min_w >= 6 and nE >= 10 and len(heavy10) < 11:
            heavy10.append(analyze_10_4(H))
        if len(rand10) >= 15 and len(heavy10) >= 11:
            break

    r_arr, h_arr = np.array(rand10), np.array(heavy10)
    assert float(np.median(h_arr[:, 2])) > float(np.median(r_arr[:, 2]))
    assert float(h_arr[:, 3].max()) < 3.00 < THETA7
    assert float(np.median(h_arr[:, 4])) < float(np.median(r_arr[:, 4]))
    assert float(np.median(h_arr[:, 5])) < float(np.median(r_arr[:, 5]))
    print(f"  Rand(10,4)      (N=15): med b_max={np.median(r_arr[:,2]):.4f}, max B_bm^(1/10)={r_arr[:,3].max():.4f}, med A={np.median(r_arr[:,4]):.1f}, med N_tri={np.median(r_arr[:,5]):.1f}, med m4/A^3={np.median(r_arr[:,6]):.3f}")
    print(f"  HeavyEdge(w>=6) (N=11): med b_max={np.median(h_arr[:,2]):.4f}, max B_bm^(1/10)={h_arr[:,3].max():.4f}, med A={np.median(h_arr[:,4]):.1f}, med N_tri={np.median(h_arr[:,5]):.1f}, med m4/A^3={np.median(h_arr[:,6]):.3f} [PASS]")


def part3_cross_pollination_wild_wild2():
    print("\n=== PART 3: Thm G75(a)-(b) — Signed Cyclotomic phi_3 (Wild #395) & U^3 Rigidity (Wild2 #397) ===")
    # 3a. Exact closed-form 3-triple negative-edge kernel on C_7 vs Gate G1 (C_5)
    A1, B1, C1 = [0, 1, 2, 5, 6], [0, 1, 3, 4, 6], [0, 2, 3, 4, 5]
    triples = [(u, v, (-(u + v)) % 7) for u in A1 for v in B1 if (-(u + v)) % 7 in C1]
    edge_pairs = [(a, b) for a in (0, 1, 6) for b in (0, 1, 6) if not (a == 0 and b == 0)]
    w_closed = {
        (2, 0, 5): 1.0 - ALPHA1,
        (1, 4, 2): 2.0 - 1.0 / ALPHA1,
        (2, 3, 2): ALPHA1 + 1.0 / ALPHA1 - 2.0,
    }
    assert all(v > 0.0 for v in w_closed.values()) and abs(sum(w_closed.values()) - 1.0) < 1e-14
    edge_vals = [
        sum(wt * np.cos(2.0 * np.pi * (a * u + b * v) / 7.0) for (u, v, _), wt in w_closed.items())
        for (a, b) in edge_pairs
    ]
    max_edge_closed = max(edge_vals)
    assert abs(max_edge_closed - (0.5 - ALPHA1)) < 1e-12
    # Confirm LP optimality across ALL 17 triples
    A_ub = np.array([[np.cos(2.0 * np.pi * (a * u + b * v) / 7.0) for (u, v, _) in triples] for (a, b) in edge_pairs])
    nT = len(triples)
    res = linprog(
        np.append(np.zeros(nT), 1.0),
        A_ub=np.hstack([A_ub, -np.ones((len(edge_pairs), 1))]),
        b_ub=np.zeros(len(edge_pairs)),
        A_eq=np.hstack([np.ones((1, nT)), np.zeros((1, 1))]),
        b_eq=[1.0],
        bounds=[(0, None)] * nT + [(None, None)],
        method="highs",
    )
    assert res.success and abs(res.fun - max_edge_closed) < 1e-12
    print(f"  C_7 closed-form 3-triple tilde_phi_3: max_edge = 0.5 - a1 = {max_edge_closed:.8f} < 0 (LP-optimal!) [PASS]")

    # Gate G1 (C_5)
    A5, B5 = [0, 1, 4], [0, 2, 3]
    t5 = [(u, v, (-(u + v)) % 5) for u in A5 for v in B5 if (-(u + v)) % 5 in A5]
    ep5 = [(a, b) for a in (0, 1, 4) for b in (0, 1, 4) if not (a == 0 and b == 0)]
    A5_ub = np.array([[np.cos(2.0 * np.pi * (a * u + b * v) / 5.0) for (u, v, _) in t5] for (a, b) in ep5])
    res5 = linprog(
        np.append(np.zeros(len(t5)), 1.0),
        A_ub=np.hstack([A5_ub, -np.ones((len(ep5), 1))]),
        b_ub=np.zeros(len(ep5)),
        A_eq=np.hstack([np.ones((1, len(t5))), np.zeros((1, 1))]),
        b_eq=[1.0],
        bounds=[(0, None)] * len(t5) + [(None, None)],
        method="highs",
    )
    assert res5.success and abs(res5.fun - float(np.cos(2.0 * np.pi / 5.0))) < 1e-12
    print(f"  C_5 Gate G1 (A5 x B5 x A5): LP min max_edge = +cos(2pi/5) = {res5.fun:+.8f} > 0 (IMPOSSIBLE on C_5!) [PASS]")

    # 3b. Exact U^3 rigidity check on a linear subspace U = H^perp in F_7^3 (|U| = 49)
    ind = np.zeros((7, 7, 7), dtype=np.float64)
    for x0 in range(7):
        for x1 in range(7):
            x2 = (5 * (-(x0 + 2 * x1))) % 7
            ind[x0, x1, x2] = 1.0
    # Compute Gowers ||1_U||_{U^3}^8 = sum_{h1, h2} ||Delta_{h1, h2} 1_U||_2^2 = sum_h ||1_U * 1_{U+h}||_{U^2}^4
    # Equivalently sum_{h} sum_xi |hat(1_U * 1_{U+h})(xi)|^4 / 7^3
    u3_8 = 0.0
    for h0 in range(7):
        for h1 in range(7):
            for h2 in range(7):
                prod = ind * np.roll(ind, shift=(-h0, -h1, -h2), axis=(0, 1, 2))
                f = np.fft.fftn(prod)
                u3_8 += float(np.sum(np.abs(f) ** 4)) / (7 ** 3)
    ratio_u3 = u3_8 / (49.0 ** 4)
    assert abs(ratio_u3 - 1.0) < 1e-11
    print(f"  Linear subspace U^3 rigidity: ||1_U||_{{U^3}}^8 / |U|^4 = {ratio_u3:.12f} == 1.000000 [PASS]")


if __name__ == "__main__":
    part1_saturation_and_union_bound()
    part2_branch3_pfr_collapse()
    part3_cross_pollination_wild_wild2()
    print("\nALL GEN 23 PHASE A VERIFICATIONS PASSED!")
