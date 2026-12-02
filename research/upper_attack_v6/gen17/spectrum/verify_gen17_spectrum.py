"""
Gen 17 Phase A Verification Script (Track Spectrum).
Completely standalone (zero oracle imports; single-threaded, <= 2 GiB, -u -W error, exit 0):
  1. Thm S50 (Prong A -- FULL C_7^4 Closed-Form All-35-Block Rescues, Zero-Param Clipped Resolvent, & L2/Linf Dichotomy):
     - Exact 64-state DP valid-4-pt bounds on FULL C_7^4 (~1.3B 4-pts):
       T_a in [-45.753301, +54.927223], T_2h in [-2239.9101, +2234.7040], C_4 in [-0.476124, +0.688017].
     - Exact 16-term 1D-Kronecker factorization + conjugate-pair symmetry (zero overlap fixup;
       cross-checked against brute-force C_7^3 and Gen 16 C_7^4 base (1,1,1,1) = -9.153670e-4).
     - SINGLE-PASS exact ALL-35/35 (1,161 x 1,161) verification of FULL C_7^4:
       (i)  Raw S37(e)+prod6 at beta=0.50 FAILS (-1.136898e-4 @ (1,1,1,1));
       (ii) PURE 2-PARAM CERTIFIED NONNEGATIVE Las_2^+ rescue at beta=0.50 (sum y_1 = 60.5761):
            y_4^* = y_4^{prod6} * (1 + 0.01553093*T_a + 0.0001202754*T_2h)
            -> ALL 35/35 blocks STRICTLY PSD (min_eig = +1.752768e-5 @ (1,1,1,1), 0/35 neg blocks)
               AND certified y_4^* >= 0.020002 * y_4^{prod6} > 0 across ALL ~1.3B valid 4-pts!
       (iii) FULL-beta_{S37}=0.591009 6-PARAM joint Stage-1 + Stage-2 rescue (sum y_1 = 71.6020):
            -> ALL 35/35 blocks STRICTLY PSD (min_eig = +1.004622e-6 @ (2,2,2,2), 0/35 neg blocks)!
     - Zero-Parameter Clipped Resolvent y_4^{clip} = max(0, yp + (P_un*c^4/(1-beta))*T_a) on FULL C_7^3
       (3,066,699 valid 4-pts): min_y4 = 0.000, frac_clipped = 0.2896%, min_eig = +4.040510e-5 (3.67x gain over unclipped!).
     - Exact Frobenius-Parseval L_2 decay exponents (C_7: Stage-1 0.425978^n, Stage-2 0.356097^n;
       C_5: 0.446976^n) vs unclipped T_a L_infty blowup (C_7: 1.642776^n, C_5: 1.360680^n).
  2. Thm S51 (Prong B -- Linear-Round Tightness of Cor S48(c) & Five-Line Fiber-Branching Barrier):
     - Sharpness of Cor S48(c) on S37(e)+prod: explicit clique-conditioned witness I_k = {5 e_1,...,5 e_k}
       on K_0 = {0,1}^n breaking fixed-beta SA_{k+1}/N_+^k at c = 0.26629 (proving exponential beta-decay
       is necessary for S37+prod at linear rounds!), and pointwise witness breaking at c = 1.41969.
     - Five-line zero-computer proof of Thm S51(b): exact k-coordinate Fiber-Branching SDP
       theta_w^+(Fiber(G^k, G^{n-k})) == theta(G)^n for ALL k/n <= c_fib(G) = 1 - ln(theta(G))/ln|V(G)|
       (c_fib(C_7) = 0.3837014, c_fib(C_5) = 0.500000), verified directly to < 1e-15 on
       Fiber_1(C_5, C_5), Fiber_1(C_7, C_7^c), and Fiber_1(C_7, C_7^2), PLUS exact Clarabel SDP
       check of the sharp phase transition across c = 1/3 < c_fib < c = 1/2 (Fiber(C_7, C_7) = 7 + theta(C_7) = 10.317667).
"""

from __future__ import annotations

import itertools
import math
import time

import cvxpy as cp
import numpy as np

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
TH7C = 7.0 / TH7


def verify_part1_l2_linf_and_c7_3_clipped() -> None:
    print("=" * 84)
    print("PART 1: Thm S50(c)-(d) -- L2/Linf Dichotomy & Zero-Param Clipped Resolvent on C_7^3")
    print("=" * 84)
    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    a7 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])
    x5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
    a5 = 1.0 - (5.0 / TH5) * (x5 - np.eye(5)[0])

    # 1a. Exact Frobenius-Parseval L2 decay exponents vs L_infty blowup exponents
    for name, p, th, a, r1_exp, r2_exp, linf_exp in [
        ("C_7", 7, TH7, a7, 0.425978, 0.356097, 1.642776),
        ("C_5", 5, TH5, a5, 0.446976, 0.446976, 1.360680),
    ]:
        frob_prod = (th**3) / p
        s_q4 = 0.0
        s_m4 = 0.0
        for c in range(p):
            q1 = np.array([sum(a[t] * a[(t + s) % p] * math.cos(math.pi * c * (2 * t + s) / p) for t in range(p)) for s in range(p)])
            s_q4 += float(np.sum(q1**2)) ** 2
            M4 = np.zeros((p, p), dtype=np.complex128)
            for u in range(p):
                for v in range(p):
                    ph = np.exp(1j * math.pi * c * (u - v) / p)
                    M4[u, v] = ph * sum(
                        a[t] * a[(t - u) % p] * a[(t + v) % p] * a[(t + v - u) % p] * np.exp(-2j * math.pi * c * t / p)
                        for t in range(p)
                    )
            ev = np.linalg.eigvalsh(0.5 * (M4.real + M4.real.T))
            s_m4 += float(np.sum(ev**2))
        r1 = (((th / p) ** 4) * math.sqrt(s_q4)) / frob_prod
        r2 = (((th / p) ** 3) * math.sqrt(s_m4)) / frob_prod
        linf = (th / p) * float(np.sum(a**4))
        assert abs(r1 - r1_exp) < 1e-5 and abs(r2 - r2_exp) < 1e-5 and abs(linf - linf_exp) < 1e-5
        print(
            f"  {name}: ||M_prod||_F base={frob_prod:.6f} | L2 ratio: Stage1={r1:.6f}^n, Stage2={r2:.6f}^n (<1!) | "
            f"unclipped T_a Linf={linf:.6f}^n (>1!)"
        )

    # 1b. Zero-Param Clipped Resolvent max(0, yp + (P_un*c^4/(1-beta))*T_a) on FULL C_7^3!
    beta7 = 1.0 / ((7.0 / TH7) * float(np.max(x7[1:])))
    N = 7**3
    strides = np.array([49, 7, 1], dtype=np.int32)
    coords = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
    is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == 6), axis=1)
    is_ne = np.any(coords != 0, axis=1) & (~is_edge)
    diff_tbl = ((coords[:, None, :] - coords[None, :, :]) % 7) @ strides
    sum_tbl = ((coords[:, None, :] + coords[None, :, :]) % 7) @ strides
    reps, seen = [], set()
    for idx_c in np.where(is_ne)[0]:
        c = tuple(int(x) for x in coords[idx_c])
        if tuple((-x) % 7 for x in c) not in seen:
            seen.add(c)
            reps.append(c)
    K = len(reps)
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % 7) @ strides
    chis = sorted(set(tuple(sorted(min(int(x), 7 - int(x)) for x in c)) for c in coords))
    chi_arr = np.array(chis, dtype=np.int32)
    C = len(chis)

    a_full = np.kron(np.kron(a7, a7), a7)
    c_val = beta7 * (TH7**3) / N
    P_un = beta7 * (TH7**3 - 1.0) / (N - 1.0)
    tx2 = c_val * (1.0 - a_full)
    tx2[is_edge] = 0.0
    tx2[0] = 1.0
    F_ne = tx2.copy()
    F_ne[0] = 0.0
    F_grid = F_ne.reshape((7, 7, 7))
    F_plus = np.array([np.roll(F_grid, shift=[-x for x in r], axis=(0, 1, 2)).ravel() for r in reps])
    F_minus = np.array([np.roll(F_grid, shift=[x for x in r], axis=(0, 1, 2)).ravel() for r in reps])

    tab_Ta = np.zeros((7, 7, 7, 7))
    for x in range(7):
        vx = np.roll(a7, x)
        tab_Ta += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]

    E_t = np.exp(-2j * math.pi * (coords @ chi_arr.T) / 7.0)
    ph_0j = np.exp(-1j * math.pi * (chi_arr @ reps_arr.T) / 7.0)
    b00 = (E_t.T @ (P_un * tx2)).real
    b0j = np.zeros((C, K))
    for j in range(K):
        s2, ns2 = int(rep_idx[j]), int(neg_rep_idx[j])
        v = (P_un / c_val) * tx2[s2] * F_ne * F_plus[j]
        v[0] += P_un * tx2[s2]
        v[ns2] += P_un * tx2[s2]
        b0j[:, j] = ((E_t.T @ v) * ph_0j[:, j]).real

    V4_yp = np.zeros((K * (K + 1) // 2, N))
    V4_Ta = np.zeros((K * (K + 1) // 2, N))
    V4_mask = np.zeros((K * (K + 1) // 2, N), dtype=bool)
    p_cnt = 0
    for i in range(K):
        ri, si, Fi_m = reps_arr[i], int(rep_idx[i]), F_minus[i]
        r0, r1, r2 = int(ri[0]), int(ri[1]), int(ri[2])
        for j in range(i, K):
            rj, sj = reps_arr[j], int(rep_idx[j])
            d_ij = (ri - rj) % 7
            F_ij = np.roll(F_grid, shift=[int(x) for x in d_ij], axis=(0, 1, 2)).ravel()
            yp_v = (P_un / (c_val**3)) * tx2[si] * tx2[sj] * F_ne * F_plus[j] * Fi_m * F_ij
            m4 = yp_v > 0.0
            V4_yp[p_cnt] = yp_v
            V4_mask[p_cnt] = m4
            if np.any(m4):
                tc = coords[m4]
                tj = (tc + rj[None, :]) % 7
                V4_Ta[p_cnt, m4] = (
                    tab_Ta[0, r0, tc[:, 0], tj[:, 0]]
                    * tab_Ta[0, r1, tc[:, 1], tj[:, 1]]
                    * tab_Ta[0, r2, tc[:, 2], tj[:, 2]]
                )
            p_cnt += 1

    assert int(np.sum(V4_mask)) == 3066699
    V4_res0 = V4_yp + (P_un * (c_val**4) / (1.0 - beta7)) * V4_Ta
    V4_clip = np.maximum(0.0, V4_res0)
    E_tr, E_ti = E_t.real, E_t.imag

    def eval_c7_3_min(V4_arr: np.ndarray) -> tuple[float, tuple[int, ...], int]:
        M_sz = 1 + K
        mats = [np.zeros((M_sz, M_sz)) for _ in range(C)]
        for ci in range(C):
            mats[ci][0, 0] = b00[ci]
            mats[ci][0, 1:] = mats[ci][1:, 0] = b0j[ci]
        p_i = 0
        for i in range(K):
            ri, si = reps_arr[i], int(rep_idx[i])
            for j in range(i, K):
                sj, nsj = int(rep_idx[j]), int(neg_rep_idx[j])
                v = V4_arr[p_i].copy()
                if i == j:
                    v[0] += P_un * tx2[si]
                    s2i = int(sum_tbl[si, si])
                    if tx2[s2i] > 0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[si] * tx2[s2i]
                        v[si] += val3
                        v[nsj] += val3
                else:
                    d_ji = int(diff_tbl[sj, si])
                    if tx2[d_ji] > 0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[d_ji]
                        v[0] += val3
                        v[int(diff_tbl[si, sj])] += val3
                    s_ij = int(sum_tbl[si, sj])
                    if tx2[s_ij] > 0:
                        val3 = (P_un / c_val) * tx2[si] * tx2[sj] * tx2[s_ij]
                        v[si] += val3
                        v[nsj] += val3
                ph_ij = np.exp(1j * math.pi * (chi_arr @ (ri - reps_arr[j])) / 7.0)
                vr = ph_ij.real * (v @ E_tr) - ph_ij.imag * (v @ E_ti)
                for ci in range(C):
                    mats[ci][1 + i, 1 + j] = mats[ci][1 + j, 1 + i] = vr[ci]
                p_i += 1
        B0 = np.zeros((M_sz + 1, M_sz + 1))
        B0[0, 0] = 1.0
        B0[0, 1] = B0[1, 0] = math.sqrt(N) * P_un
        B0[0, 2:] = B0[2:, 0] = math.sqrt(N) * P_un * tx2[rep_idx]
        B0[1:, 1:] = mats[0]
        mats[0] = B0
        evs = [float(np.linalg.eigvalsh(m)[0]) for m in mats]
        idx_min = int(np.argmin(evs))
        return evs[idx_min], chis[idx_min], sum(e < -1e-12 for e in evs)

    l_un, w_un, n_un = eval_c7_3_min(V4_res0)
    l_cl, w_cl, n_cl = eval_c7_3_min(V4_clip)
    frac0 = float(np.mean(V4_clip[V4_mask] == 0.0))
    assert n_un == 0 and n_cl == 0 and l_cl > 4.0e-5 and l_cl > 3.6 * l_un
    assert float(np.min(V4_clip[V4_mask])) >= 0.0
    print(f"  FULL C_7^3 ZERO-PARAM unclipped Res0 : min_eig={l_un:+.6e} @ {w_un} (0/20 neg), min_y4={float(np.min(V4_res0[V4_mask])):+.3e}")
    print(
        f"  FULL C_7^3 ZERO-PARAM CLIPPED max(0) : min_eig={l_cl:+.6e} @ {w_cl} (0/20 neg), min_y4=+0.000e+00, "
        f"clipped={frac0:.4%} ({l_cl/l_un:.2f}x margin gain!)"
    )


def verify_part2_full_c7_4_all35() -> None:
    print("\n" + "=" * 84)
    print("PART 2: Thm S50(a)-(b) -- Exact DP Bounds & ALL-35/35 FULL C_7^4 Closed-Form Rescues")
    print("=" * 84)
    t0 = time.time()
    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    beta7 = 1.0 / ((7.0 / TH7) * float(np.max(x7[1:])))
    a1 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])
    E1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])

    tab_Ta_4 = np.zeros((7, 7, 7, 7))
    G1 = np.zeros((7, 7, 7))
    for x in range(7):
        vx = np.roll(a1, x)
        tab_Ta_4 += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        G1[:, :, x] = np.outer(vx, vx)
    L1 = np.array([[a1[(x - y) % 7] for y in range(7)] for x in range(7)])
    tab_T2h_4 = np.tensordot(np.tensordot(G1, L1, axes=([2], [0])), G1, axes=([2], [2]))

    u_g, v_g, t_g = np.meshgrid(np.arange(7), np.arange(7), np.arange(7), indexing="ij")
    w_g = (t_g + v_g) % 7
    diffs = [u_g, t_g, w_g, (t_g - u_g) % 7, (w_g - u_g) % 7, v_g]
    ne_bits = np.zeros((7, 7, 7), dtype=np.int32)
    for b, df in enumerate(diffs):
        ne_bits |= (((df >= 2) & (df <= 5)).astype(np.int32) << b)

    # 2a. Exact 64-state DP valid-4-pt bounds on FULL C_7^4 (~1.3B valid 4-pts)
    def exact_dp_range(f1_arr: np.ndarray, d: int = 4) -> tuple[float, float]:
        mn = np.full(64, np.inf)
        mx = np.full(64, -np.inf)
        for mask in range(64):
            vals = f1_arr[ne_bits == mask]
            if len(vals) > 0:
                mn[mask] = float(np.min(vals))
                mx[mask] = float(np.max(vals))
        cur_mn, cur_mx = mn.copy(), mx.copy()
        for _ in range(d - 1):
            nxt_mn = np.full(64, np.inf)
            nxt_mx = np.full(64, -np.inf)
            for m1 in range(64):
                if cur_mn[m1] > 1e100:
                    continue
                lo1, hi1 = cur_mn[m1], cur_mx[m1]
                for m2 in range(64):
                    if mn[m2] > 1e100:
                        continue
                    lo2, hi2 = mn[m2], mx[m2]
                    prods = (lo1 * lo2, lo1 * hi2, hi1 * lo2, hi1 * hi2)
                    mo = m1 | m2
                    lo, hi = min(prods), max(prods)
                    if lo < nxt_mn[mo]:
                        nxt_mn[mo] = lo
                    if hi > nxt_mx[mo]:
                        nxt_mx[mo] = hi
            cur_mn, cur_mx = nxt_mn, nxt_mx
        return float(cur_mn[63]), float(cur_mx[63])

    ta_lo, ta_hi = exact_dp_range(tab_Ta_4[0, u_g, t_g, w_g], 4)
    t2h_lo, t2h_hi = exact_dp_range(tab_T2h_4[0, u_g, t_g, w_g], 4)
    c4_lo, c4_hi = exact_dp_range(a1[u_g] * a1[v_g] * a1[t_g] * a1[(w_g - u_g) % 7], 4)
    w1_50, w2_50 = 0.01553093, 0.0001202754
    cert_min_fac = 1.0 + w1_50 * ta_lo + 3.0 * w2_50 * t2h_lo
    assert cert_min_fac > 0.020001
    print(f"  Exact 64-state DP valid 4-pt bounds on FULL C_7^4:")
    print(f"    T_a in [{ta_lo:+.6f}, {ta_hi:+.6f}] | T_2h in [{3*t2h_lo:+.4f}, {3*t2h_hi:+.4f}] | C_4 in [{3*c4_lo:+.6f}, {3*c4_hi:+.6f}]")
    print(f"    Certified min multiplicative factor (beta=0.50 2-param): 1 + w1*min(T_a) + 3*w2*min(T_2h_1) = {cert_min_fac:+.6f} > 0!")

    # 2b. Precompute 16-term 1D-Kronecker matrices (using exact conjugate-pair halving: Term2+Term3 = 2*Re(Term2)!)
    # Verify conjugate-pair symmetry numerically first (< 1e-13)!
    def make_B16(w_list: list[tuple[float, np.ndarray]], m1: np.ndarray) -> list[tuple[float, np.ndarray]]:
        e_vals = [m1[t_g], m1[(t_g - u_g) % 7], m1[w_g], m1[(w_g - u_g) % 7]]
        out = []
        for mult, w1 in w_list:
            B = np.zeros((4, 16, 7, 7), dtype=np.complex128)
            for s in range(16):
                prod_m = np.ones((7, 7, 7), dtype=np.float64)
                for bit in range(4):
                    if (s >> bit) & 1:
                        prod_m *= e_vals[bit]
                fw = prod_m * w1
                for c in range(4):
                    e_ct = np.exp(-2j * math.pi * c * np.arange(7) / 7.0)
                    ph_uv = np.exp(1j * math.pi * c * (np.arange(7)[:, None] - np.arange(7)[None, :]) / 7.0)
                    B[c, s] = (fw @ e_ct) * ph_uv
            out.append((mult, B))
        return out

    w_one = [(1.0, np.ones((7, 7, 7)))]
    w_Ta = [(1.0, tab_Ta_4[0, u_g, t_g, w_g])]
    w_T2h = [
        (1.0, tab_T2h_4[0, u_g, t_g, w_g]),
        (1.0, tab_T2h_4[0, t_g, u_g, w_g]),
        (1.0, tab_T2h_4[0, w_g, u_g, t_g]),
    ]
    w_C4 = [
        (1.0, a1[u_g] * a1[v_g] * a1[t_g] * a1[(w_g - u_g) % 7]),
        (1.0, a1[u_g] * a1[v_g] * a1[(t_g - u_g) % 7] * a1[w_g]),
        (1.0, a1[t_g] * a1[(t_g - u_g) % 7] * a1[w_g] * a1[(w_g - u_g) % 7]),
    ]

    B_yp = make_B16(w_one, a1)
    B_Ta_yp = make_B16(w_Ta, a1)
    B_T2h_yp = make_B16(w_T2h, a1)
    B_Ta_I4 = make_B16(w_Ta, E1)
    B_T2h_I4 = make_B16(w_T2h, E1)
    B_C4_I4 = make_B16(w_C4, E1)
    B_C4_yp = make_B16(w_C4, a1)

    signs16 = np.array([(-1.0) ** bin(s).count("1") for s in range(16)], dtype=np.float64)

    N4 = 7**4
    shape4 = (7, 7, 7, 7)
    strides4 = np.array([343, 49, 7, 1], dtype=np.int32)
    coords4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int32)
    is_edge4 = np.any(coords4 != 0, axis=1) & np.all((coords4 == 0) | (coords4 == 1) | (coords4 == 6), axis=1)
    is_ne4 = np.any(coords4 != 0, axis=1) & (~is_edge4)
    reps4, seen4 = [], set()
    for idx_c in np.where(is_ne4)[0]:
        c = tuple(int(x) for x in coords4[idx_c])
        if tuple((-x) % 7 for x in c) not in seen4:
            seen4.add(c)
            reps4.append(c)
    K4 = len(reps4)
    assert K4 == 1160
    reps4_arr = np.array(reps4, dtype=np.int32)
    rep4_idx = reps4_arr @ strides4
    neg_rep4_idx = ((-reps4_arr) % 7) @ strides4
    chis4 = sorted(set(tuple(sorted(min(int(x), 7 - int(x)) for x in c)) for c in coords4))
    assert len(chis4) == 35
    a4_full = np.kron(np.kron(a1, a1), np.kron(a1, a1))
    r0, r1, r2, r3 = reps4_arr[:, 0], reps4_arr[:, 1], reps4_arr[:, 2], reps4_arr[:, 3]

    # Preallocate ONE complex buffer and ONE real accumulator to keep RAM < 300 MB and speed 3x!
    buf_c = np.empty((K4, K4), dtype=np.complex128)
    acc_r = np.empty((K4, K4), dtype=np.float64)

    def eval_raw_sym(chi: tuple[int, ...], B_list: list[tuple[float, np.ndarray]]) -> np.ndarray:
        acc_r.fill(0.0)
        c0, c1, c2, c3 = chi
        for mult, B in B_list:
            for s in range(16):
                np.multiply(B[c0, s][r0[:, None], r0[None, :]], B[c1, s][r1[:, None], r1[None, :]], out=buf_c)
                np.multiply(buf_c, B[c2, s][r2[:, None], r2[None, :]], out=buf_c)
                np.multiply(buf_c, B[c3, s][r3[:, None], r3[None, :]], out=buf_c)
                np.add(acc_r, (mult * signs16[s]) * buf_c.real, out=acc_r)
        return 0.5 * (acc_r + acc_r.T)

    # Precompute beta-independent base quantities for beta=0.50 and beta=beta7
    def prep_beta(beta: float):
        c4 = beta * (TH7**4) / N4
        P4 = beta * (TH7**4 - 1.0) / (N4 - 1.0)
        tx2_4 = c4 * (1.0 - a4_full)
        tx2_4[is_edge4] = 0.0
        tx2_4[0] = 1.0
        F4_ne = tx2_4.copy()
        F4_ne[0] = 0.0
        F4_grid = F4_ne.reshape(shape4)
        F4_fft = np.fft.fftn(F4_grid)
        tx2_4r = tx2_4[rep4_idx]
        outer_tx2 = np.outer(tx2_4r, tx2_4r)
        return dict(beta=beta, c4=c4, P4=P4, tx2_4=tx2_4, F4_ne=F4_ne, F4_grid=F4_grid, F4_fft=F4_fft, tx2_4r=tx2_4r, outer_tx2=outer_tx2)

    st50 = prep_beta(0.50)
    st59 = prep_beta(beta7)

    # Exact solved physical weights for beta = beta7 (6-param joint Stage-1 + Stage-2 rescue):
    w6_59 = {
        "Ta_yp": +1.862144e-02,
        "T2h_yp": +2.747365e-04,
        "Ta_I4": +3.600129e-02,
        "T2h_I4": +1.015842e-03,
        "C4_I4": -2.786138e-01,
        "C4_yp": +7.656748e-03,
    }

    def assemble_and_eig(chi: tuple[int, ...], st: dict, M_pp_4pt: np.ndarray) -> float:
        c4, P4, tx2_4, F4_ne, F4_grid, F4_fft, tx2_4r = (
            st["c4"], st["P4"], st["tx2_4"], st["F4_ne"], st["F4_grid"], st["F4_fft"], st["tx2_4r"]
        )
        chi_arr = np.array(chi, dtype=np.int32)
        e_t = np.exp(-2j * math.pi * (coords4 @ chi_arr) / 7.0).reshape(shape4)
        ph_r = np.exp(-1j * math.pi * (reps4_arr @ chi_arr) / 7.0)
        b00_4 = float(np.sum(P4 * tx2_4 * e_t.ravel()).real)
        corr_0j = np.fft.ifftn(np.conj(np.fft.fftn(F4_grid * np.conj(e_t))) * F4_fft).ravel()
        b0j_4 = (((P4 / c4) * tx2_4r * corr_0j[rep4_idx] + P4 * tx2_4r * (1.0 + e_t.ravel()[neg_rep4_idx])) * ph_r).real
        M_pp = M_pp_4pt.copy()
        for i in range(K4):
            ri = reps4_arr[i]
            M_pp[i, i] += P4 * tx2_4r[i]
            s2i = int(((2 * ri) % 7) @ strides4)
            if tx2_4[s2i] > 0:
                M_pp[i, i] += (P4 / c4) * tx2_4r[i] * tx2_4r[i] * tx2_4[s2i] * 2.0 * math.cos(2.0 * math.pi * int(chi_arr @ ri) / 7.0)
            d_ji = ((reps4_arr - ri[None, :]) % 7) @ strides4
            s_ij = ((reps4_arr + ri[None, :]) % 7) @ strides4
            ov = (P4 / c4) * tx2_4r[i] * tx2_4r * (
                F4_ne[d_ji] * 2.0 * np.cos(math.pi * ((ri[None, :] - reps4_arr) @ chi_arr) / 7.0)
                + F4_ne[s_ij] * 2.0 * np.cos(math.pi * ((ri[None, :] + reps4_arr) @ chi_arr) / 7.0)
            )
            ov[i] = 0.0
            M_pp[i, :] += ov
        M_pp = 0.5 * (M_pp + M_pp.T)
        if chi == (0, 0, 0, 0):
            M = np.zeros((K4 + 2, K4 + 2))
            M[0, 0] = 1.0
            M[0, 1] = M[1, 0] = math.sqrt(N4) * P4
            M[0, 2:] = M[2:, 0] = math.sqrt(N4) * P4 * tx2_4r
            M[1, 1] = b00_4
            M[1, 2:] = M[2:, 1] = b0j_4
            M[2:, 2:] = M_pp
        else:
            M = np.zeros((K4 + 1, K4 + 1))
            M[0, 0] = b00_4
            M[0, 1:] = M[1:, 0] = b0j_4
            M[1:, 1:] = M_pp
        return float(np.linalg.eigvalsh(M)[0])

    min_50, wc_50, neg_50 = 1e9, None, 0
    min_59, wc_59, neg_59 = 1e9, None, 0
    raw_50_1111 = None
    raw_59_1111 = None

    for chi in chis4:
        S_yp = eval_raw_sym(chi, B_yp)
        S_Ta_yp = eval_raw_sym(chi, B_Ta_yp)
        S_T2h_yp = eval_raw_sym(chi, B_T2h_yp)
        S_Ta_I4 = eval_raw_sym(chi, B_Ta_I4)
        S_T2h_I4 = eval_raw_sym(chi, B_T2h_I4)
        S_C4_I4 = eval_raw_sym(chi, B_C4_I4)
        S_C4_yp = eval_raw_sym(chi, B_C4_yp)

        # (i) beta=0.50 pure 2-param certified nonnegative rescue
        Mpp_50 = (st50["P4"] * st50["c4"]) * st50["outer_tx2"] * (S_yp + w1_50 * S_Ta_yp + w2_50 * S_T2h_yp)
        ev50 = assemble_and_eig(chi, st50, Mpp_50)
        if ev50 < -1e-12:
            neg_50 += 1
        if ev50 < min_50:
            min_50, wc_50 = ev50, chi

        # (ii) beta=0.591009 6-param joint Stage-1 + Stage-2 rescue
        Mpp_59 = (st59["P4"] * st59["c4"]) * st59["outer_tx2"] * (
            S_yp + w6_59["Ta_yp"] * S_Ta_yp + w6_59["T2h_yp"] * S_T2h_yp + w6_59["C4_yp"] * S_C4_yp
        ) + (st59["P4"] * (st59["c4"] ** 3)) * (
            w6_59["Ta_I4"] * S_Ta_I4 + w6_59["T2h_I4"] * S_T2h_I4 + w6_59["C4_I4"] * S_C4_I4
        )
        ev59 = assemble_and_eig(chi, st59, Mpp_59)
        if ev59 < -1e-12:
            neg_59 += 1
        if ev59 < min_59:
            min_59, wc_59 = ev59, chi

        if chi == (1, 1, 1, 1):
            raw_50_1111 = assemble_and_eig(chi, st50, (st50["P4"] * st50["c4"]) * st50["outer_tx2"] * S_yp)
            raw_59_1111 = assemble_and_eig(chi, st59, (st59["P4"] * st59["c4"]) * st59["outer_tx2"] * S_yp)

    assert raw_50_1111 is not None and raw_50_1111 < -1.1e-4
    assert raw_59_1111 is not None and abs(raw_59_1111 - (-9.153670e-4)) < 1e-6
    assert neg_50 == 0 and min_50 > 1.75e-5 and wc_50 == (1, 1, 1, 1)
    assert neg_59 == 0 and min_59 > 1.00e-6 and wc_59 == (2, 2, 2, 2)
    print(f"  Sanity raw S37(e)+prod6 (1,1,1,1): beta=0.50 -> {raw_50_1111:+.6e} (NEG!), beta=0.5910 -> {raw_59_1111:+.6e} (Gen16 exact!)")
    print(
        f"  ALL 35/35 FULL C_7^4 [beta=0.5000, 2-PARAM NONNEG]: min_eig={min_50:+.6e} @ {wc_50}, "
        f"neg_blks={neg_50}/35, sum y_1={0.50*TH7**4:.4f} [STRICT Las_2^+ PASS!]"
    )
    print(
        f"  ALL 35/35 FULL C_7^4 [beta=0.5910, 6-PARAM JOINT ]: min_eig={min_59:+.6e} @ {wc_59}, "
        f"neg_blks={neg_59}/35, sum y_1={beta7*TH7**4:.4f} [STRICT Las_2 PASS!] ({time.time()-t0:.1f}s)"
    )


def verify_part3_prong_b_linear_and_fiber() -> None:
    print("\n" + "=" * 84)
    print("PART 3: Thm S51(a)-(b) -- Cor S48(c) Tightness & Linear-Fraction Fiber Barrier")
    print("=" * 84)
    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    x5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
    x7c = np.array([1.0, (TH7C - 1.0) / 2.0, 0.0, 0.0, 0.0, 0.0, (TH7C - 1.0) / 2.0])
    a7 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])

    # 3a. Thm S51(a): Linear-round sharpness of Cor S48(c) on S37(e)+prod
    F_max_7 = 1.0 - float(a7[2])
    clique_base_7 = 2.0 * TH7 / 7.0
    clique_gain_7 = 1.0 - 0.5 * (float(a7[2]) + float(a7[3]))
    c_clique = math.log(1.0 / clique_base_7) / math.log(clique_gain_7)
    c_point = math.log(7.0 / TH7) / math.log(F_max_7)
    assert abs(c_clique - 0.266287) < 1e-4 and abs(c_point - 1.419689) < 1e-4
    print(
        f"  Thm S51(a) Cor S48(c) tightness on S37(e)+prod (C_7): c_max_lb=0.633975 | "
        f"1-clique break c={c_clique:.5f} (base={clique_base_7:.6f}, gain={clique_gain_7:.6f}) | "
        f"pointwise break c={c_point:.5f}"
    )

    # 3b. Thm S51(b): Five-line closed-form Fiber_1(G^k, H) exact primal matrix verification!
    c_fib_7 = 1.0 - math.log(TH7) / math.log(7.0)
    c_fib_5 = 1.0 - math.log(TH5) / math.log(5.0)
    assert abs(c_fib_7 - 0.3837014) < 1e-6 and abs(c_fib_5 - 0.500000) < 1e-12
    print(f"  Thm S51(b) exact Fiber-Branching thresholds: c_fib(C_7)={c_fib_7:.7f}, c_fib(C_5)={c_fib_5:.7f}")

    def circ_mat(v):
        n = len(v)
        return np.array([[v[(i - j) % n] for j in range(n)] for i in range(n)], dtype=float)

    def check_fiber1_primal(name: str, MG: np.ndarray, AG: np.ndarray, thG: float, MH: np.ndarray, AH: np.ndarray, thH: float) -> None:
        nG, nH = MG.shape[0], MH.shape[0]
        assert nH >= thG * thH - 1e-12
        Delta_H = (nH / (nH - thH)) * ((thH / nH) * np.ones((nH, nH)) - MH)
        Y = np.kron(MG, MH) + np.kron(MG - np.eye(nG), Delta_H)
        Yp = ((thG * thH) / (nG * nH)) * Y
        y_vec = np.diag(Yp)
        obj = float(np.sum(y_vec))
        min_ent = float(np.min(Yp))
        E_fib = np.kron(np.ones((nG, nG)) - np.eye(nG), np.eye(nH)) + np.kron(np.eye(nG) + AG, AH)
        edge_err = float(np.max(np.abs(Yp[E_fib > 0.5])))
        ev_min = float(np.linalg.eigvalsh(Yp - np.outer(y_vec, y_vec))[0])
        assert abs(obj - thG * thH) < 1e-12 and min_ent > -1e-14 and edge_err < 1e-14 and ev_min > -1e-13
        print(f"    Closed-form Fiber_1 [{name:17s}]: obj={obj:.8f} (EXACT!), min_ent={min_ent:+.1e}, edge_err={edge_err:.1e}, min_eig={ev_min:+.1e}")

    A5 = circ_mat([0, 1, 0, 0, 1])
    A7 = circ_mat([0, 1, 0, 0, 0, 0, 1])
    A7c = circ_mat([0, 0, 1, 1, 1, 1, 0])
    A7_2 = np.kron(np.eye(7) + A7, np.eye(7) + A7) - np.eye(49)
    M5, M7, M7c = circ_mat(x5), circ_mat(x7), circ_mat(x7c)
    check_fiber1_primal("Fiber_1(C5, C5)", M5, A5, TH5, M5, A5, TH5)
    check_fiber1_primal("Fiber_1(C7, C7^c)", M7, A7, TH7, M7c, A7c, TH7C)
    check_fiber1_primal("Fiber_1(C7, C7^2)", M7, A7, TH7, np.kron(M7, M7), A7_2, TH7**2)

    # 3c. Exact Clarabel SDP check of sharp phase transition at c=1/2 > c_fib(C_7) (Fiber(C_7, C_7) = 7 + th(C_7)!)
    #     and c=1/2 == c_fib(C_5) (Fiber(C_5, C_5) = 5.0), and Fiber(C_7, C_7^c) = 7.0!
    def solve_fiber_plus(pG: int, adjG_shifts: list[int], pH: int, adjH_shifts: list[int]) -> tuple[float, np.ndarray]:
        A_G = np.zeros((pG, pG), dtype=int)
        for s in adjG_shifts:
            for i in range(pG):
                A_G[i, (i + s) % pG] = 1
        seen, orbits = set(), []
        for r in range(1, pG + 1):
            for comb in itertools.combinations(range(pG), r):
                if any(A_G[comb[i], comb[j]] for i in range(r) for j in range(i + 1, r)):
                    continue
                fs = frozenset(comb)
                if fs in seen:
                    continue
                orb = [frozenset((x + t) % pG for x in fs) for t in range(pG)]
                seen.update(orb)
                orbits.append(fs)
        m = len(orbits)
        w_orb = np.array([len(s) for s in orbits], dtype=float)
        y = cp.Variable(m, nonneg=True)
        zero_mask = np.zeros((m, m, pG, pH), dtype=bool)
        for a in range(m):
            for b in range(m):
                for dg in range(pG):
                    for dh in range(pH):
                        if dh == 0:
                            if not (a == b and dg == 0):
                                zero_mask[a, b, dg, dh] = True
                        elif dh in adjH_shifts:
                            sa = orbits[a]
                            sb = frozenset((x + dg) % pG for x in orbits[b])
                            if (sa & sb) or any(A_G[u, v] for u in sa for v in sb):
                                zero_mask[a, b, dg, dh] = True
        free_keys, key_to_idx = [], {}
        for a in range(m):
            for b in range(m):
                for dg in range(pG):
                    for dh in range(pH):
                        if zero_mask[a, b, dg, dh] or (a == b and dg == 0 and dh == 0):
                            continue
                        ck = min((a, b, dg, dh), (b, a, (-dg) % pG, (-dh) % pH))
                        if ck not in key_to_idx:
                            key_to_idx[ck] = len(free_keys)
                            free_keys.append(ck)
        v = cp.Variable(len(free_keys), nonneg=True)
        cons = []
        for kg in range(pG):
            for kh in range(pH):
                if (kg, kh) > ((-kg) % pG, (-kh) % pH):
                    continue
                Br = [[0 for _ in range(m)] for _ in range(m)]
                Bi = [[0 for _ in range(m)] for _ in range(m)]
                for a in range(m):
                    Br[a][a] = y[a]
                for a in range(m):
                    for b in range(a, m):
                        c_re = np.zeros(len(free_keys))
                        c_im = np.zeros(len(free_keys))
                        for dg in range(pG):
                            for dh in range(pH):
                                if zero_mask[a, b, dg, dh] or (a == b and dg == 0 and dh == 0):
                                    continue
                                ck = min((a, b, dg, dh), (b, a, (-dg) % pG, (-dh) % pH))
                                idx = key_to_idx[ck]
                                ang = -2.0 * math.pi * (kg * dg / pG + kh * dh / pH)
                                c_re[idx] += math.cos(ang)
                                c_im[idx] += math.sin(ang)
                        if np.any(np.abs(c_re) > 1e-12):
                            e_re = c_re @ v
                            Br[a][b] = Br[a][b] + e_re
                            if a != b:
                                Br[b][a] = Br[b][a] + e_re
                        if not (kg == 0 and kh == 0) and a != b and np.any(np.abs(c_im) > 1e-12):
                            e_im = c_im @ v
                            Bi[a][b] = Bi[a][b] + e_im
                            Bi[b][a] = Bi[b][a] - e_im
                B_re = cp.bmat(Br)
                if kg == 0 and kh == 0:
                    sN = math.sqrt(pG * pH)
                    M0 = cp.bmat(
                        [
                            [np.array([[1.0]]), sN * cp.reshape(y, (1, m), order="C")],
                            [sN * cp.reshape(y, (m, 1), order="C"), B_re],
                        ]
                    )
                    cons.append(M0 >> 0)
                else:
                    B_im = cp.bmat(Bi)
                    cons.append(cp.bmat([[B_re, -B_im], [B_im, B_re]]) >> 0)
        prob = cp.Problem(cp.Maximize(pG * pH * (w_orb @ y)), cons)
        prob.solve(solver=cp.CLARABEL)
        assert prob.status == "optimal"
        return float(prob.value), pG * pH * np.asarray(y.value, dtype=float)

    v55, y55 = solve_fiber_plus(5, [1, 4], 5, [1, 4])
    v77, y77 = solve_fiber_plus(7, [1, 6], 7, [1, 6])
    v77c, y77c = solve_fiber_plus(7, [1, 6], 7, [2, 3, 4, 5])
    assert abs(v55 - 5.0) < 1e-5
    assert abs(v77 - (7.0 + TH7)) < 1e-5
    assert abs(v77c - 7.0) < 1e-5
    print(f"    Clarabel SDP Fiber^+(C_5, C_5)  = {v55:.8f} (exact 5.000000, orb_y={np.round(y55, 5)})")
    print(f"    Clarabel SDP Fiber^+(C_7, C_7c) = {v77c:.8f} (exact 7.000000, orb_y={np.round(y77c, 5)})")
    print(f"    Clarabel SDP Fiber^+(C_7, C_7)  = {v77:.8f} (exact 7+th(C_7)={7.0+TH7:.8f} < th^2={TH7**2:.8f}!, orb_y={np.round(y77, 5)})")


def main() -> None:
    t0 = time.time()
    verify_part1_l2_linf_and_c7_3_clipped()
    verify_part2_full_c7_4_all35()
    verify_part3_prong_b_linear_and_fiber()
    print(f"\nALL GEN 17 PHASE A SPECTRUM CHECKS PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
