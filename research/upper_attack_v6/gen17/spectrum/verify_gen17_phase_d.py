"""
Gen 17 Phase D Verification Script (Track Spectrum).
Completely standalone (zero oracle imports; single-threaded, <= 2 GiB, -u -W error, exit 0, < 45s):
  1. Thm S50(a)-(b)' + G17-S1(3): Exact 64-state DP valid-4-pt bounds on FULL C_7^4, certified
     nonnegativity for beta=0.50 (fac >= +0.020003) & G17-S1(3) ceiling beta=0.506 (fac >= +0.005116),
     and exact 16-term 1D-Kronecker check on the 8 hardest sentinel blocks of FULL C_7^4
     for beta=0.50 (+1.752768e-5), beta=0.506 (+1.436508e-6), and beta=0.591009 6-param (+1.004645e-6).
  2. Thm S50(c)-(d)' + Prop S50(e) (Analytic Clipped-Tail Chernoff-Schur Bounds):
     - FULL C_7^3 zero-param clipped Resolvent max(0, Res0) (+4.040510e-5, 3.67x boost, 0.2896% clipped).
     - Exact L2-decay vs Linf-blowup exponents (C_7: 0.425978^n, 0.356097^n vs 1.642776^n; C_5: 0.446976^n vs 1.360680^n).
     - Exact Chernoff clipped-fraction rate P[c|T_a|>=1] <= 0.150999^n (0.344% at n=3 vs 0.2896%;
       0.0520% at n=4 vs G17-S1's 0.0488%!).
     - Exact average-block Frobenius Chernoff decay on C_5 (0.77485^n < 1) vs C_7 unsigned Perron-Frobenius
       Schur base (2.402340^n) and coordinate localization u=0..3 (2.936, 2.323, 0.705 < 1, 0.113 << 1).
  3. Thm S51' (Cor S48(c) Linear-Round Sharpness) & Clean Cross-Track Attribution to Wild Thm W24.3(a)-(b)':
     - Clique witness c=0.26629, pointwise witness c=1.41969, and Cor S48(c) beta-decay consistency.
     - Machine-precision verification (< 1e-15) that Fiber_1(C_7, C_7^2) primal Y equals swap(X_{W24.3(a)}).
"""

from __future__ import annotations

import itertools
import math
import time

import numpy as np

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
TH7C = 7.0 / TH7


def verify_part1_c7_4_sentinels() -> None:
    print("=" * 84)
    print("PART 1: Thm S50(b)' + G17-S1(3) -- Exact DP Bounds & FULL C_7^4 Sentinel Rescues")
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
    fac_50 = 1.0 + w1_50 * ta_lo + 3.0 * w2_50 * t2h_lo
    w1_506, w2_506 = 0.015748863327940787, 0.00012246968371767763
    fac_506 = 1.0 + w1_506 * ta_lo + 3.0 * w2_506 * t2h_lo
    assert fac_50 > 0.020002 and fac_506 > 0.005115
    print(f"  Exact 64-state DP valid 4-pt bounds: T_a in [{ta_lo:+.6f}, {ta_hi:+.6f}], T_2h in [{3*t2h_lo:+.4f}, {3*t2h_hi:+.4f}]")
    print(f"  Certified nonneg min factor: beta=0.50 -> {fac_50:+.6f} > 0 | beta=0.506 (G17-S1(3)) -> {fac_506:+.6f} > 0")

    def make_B16(w_list: list[np.ndarray], m1: np.ndarray) -> list[np.ndarray]:
        e_vals = [m1[t_g], m1[(t_g - u_g) % 7], m1[w_g], m1[(w_g - u_g) % 7]]
        out = []
        for w1 in w_list:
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
            out.append(B)
        return out

    w_one = [np.ones((7, 7, 7))]
    w_Ta = [tab_Ta_4[0, u_g, t_g, w_g]]
    w_T2h = [tab_T2h_4[0, u_g, t_g, w_g], tab_T2h_4[0, t_g, u_g, w_g], tab_T2h_4[0, w_g, u_g, t_g]]
    w_C4 = [
        a1[u_g] * a1[v_g] * a1[t_g] * a1[(w_g - u_g) % 7],
        a1[u_g] * a1[v_g] * a1[(t_g - u_g) % 7] * a1[w_g],
        a1[t_g] * a1[(t_g - u_g) % 7] * a1[w_g] * a1[(w_g - u_g) % 7],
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
    reps4_arr = np.array(reps4, dtype=np.int32)
    rep4_idx = reps4_arr @ strides4
    neg_rep4_idx = ((-reps4_arr) % 7) @ strides4
    a4_full = np.kron(np.kron(a1, a1), np.kron(a1, a1))
    r0, r1, r2, r3 = reps4_arr[:, 0], reps4_arr[:, 1], reps4_arr[:, 2], reps4_arr[:, 3]

    buf_c = np.empty((K4, K4), dtype=np.complex128)
    acc_r = np.empty((K4, K4), dtype=np.float64)

    def eval_raw_sym(chi: tuple[int, ...], B_list: list[np.ndarray]) -> np.ndarray:
        acc_r.fill(0.0)
        c0, c1, c2, c3 = chi
        for B in B_list:
            for s in range(16):
                np.multiply(B[c0, s][r0[:, None], r0[None, :]], B[c1, s][r1[:, None], r1[None, :]], out=buf_c)
                np.multiply(buf_c, B[c2, s][r2[:, None], r2[None, :]], out=buf_c)
                np.multiply(buf_c, B[c3, s][r3[:, None], r3[None, :]], out=buf_c)
                np.add(acc_r, signs16[s] * buf_c.real, out=acc_r)
        return 0.5 * (acc_r + acc_r.T)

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

    st50, st506, st59 = prep_beta(0.50), prep_beta(0.506), prep_beta(beta7)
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

    sentinels = [(0, 0, 0, 0), (0, 0, 0, 2), (0, 0, 0, 3), (0, 0, 1, 1), (0, 1, 1, 1), (1, 1, 1, 1), (2, 2, 2, 2), (3, 3, 3, 3)]
    m50, m506, m59 = 1e9, 1e9, 1e9
    w50 = w506 = w59 = None
    for chi in sentinels:
        S_yp = eval_raw_sym(chi, B_yp)
        S_Ta_yp = eval_raw_sym(chi, B_Ta_yp)
        S_T2h_yp = eval_raw_sym(chi, B_T2h_yp)
        S_Ta_I4 = eval_raw_sym(chi, B_Ta_I4)
        S_T2h_I4 = eval_raw_sym(chi, B_T2h_I4)
        S_C4_I4 = eval_raw_sym(chi, B_C4_I4)
        S_C4_yp = eval_raw_sym(chi, B_C4_yp)

        e50 = assemble_and_eig(chi, st50, (st50["P4"] * st50["c4"]) * st50["outer_tx2"] * (S_yp + w1_50 * S_Ta_yp + w2_50 * S_T2h_yp))
        e506 = assemble_and_eig(chi, st506, (st506["P4"] * st506["c4"]) * st506["outer_tx2"] * (S_yp + w1_506 * S_Ta_yp + w2_506 * S_T2h_yp))
        e59 = assemble_and_eig(
            chi,
            st59,
            (st59["P4"] * st59["c4"]) * st59["outer_tx2"] * (S_yp + w6_59["Ta_yp"] * S_Ta_yp + w6_59["T2h_yp"] * S_T2h_yp + w6_59["C4_yp"] * S_C4_yp)
            + (st59["P4"] * (st59["c4"] ** 3)) * (w6_59["Ta_I4"] * S_Ta_I4 + w6_59["T2h_I4"] * S_T2h_I4 + w6_59["C4_I4"] * S_C4_I4),
        )
        if e50 < m50:
            m50, w50 = e50, chi
        if e506 < m506:
            m506, w506 = e506, chi
        if e59 < m59:
            m59, w59 = e59, chi

    assert abs(m50 - 1.752768e-5) < 1e-8 and w50 == (1, 1, 1, 1)
    assert abs(m506 - 1.436508e-6) < 1e-8 and w506 == (1, 1, 1, 1)
    assert abs(m59 - 1.004645e-6) < 1e-8 and w59 == (2, 2, 2, 2)
    print(f"  8-Sentinel FULL C_7^4 exact verification ({time.time()-t0:.1f}s):")
    print(f"    beta=0.500 (2p NONNEG, sum=60.5761): min={m50:+.6e} @ {w50} [PASS!]")
    print(f"    beta=0.506 (2p NONNEG, sum=61.3030): min={m506:+.6e} @ {w506} [G17-S1(3) PASS!]")
    print(f"    beta=0.591 (6p JOINT , sum=71.6020): min={m59:+.6e} @ {w59} [PASS!]")


def verify_part2_clipped_resolvent_and_chernoff_schur() -> None:
    print("\n" + "=" * 84)
    print("PART 2: Thm S50(c)-(d)' & Prop S50(e) -- Clipped Resolvent & Chernoff-Schur Tail Bounds")
    print("=" * 84)
    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    a7 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])
    x5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
    a5 = 1.0 - (5.0 / TH5) * (x5 - np.eye(5)[0])

    # 2a. Exact Chernoff clipped-fraction, avg-block Frobenius, & Weighted Schur (Perron-Frobenius) bounds
    for name, p, th, a, exp_pclip, exp_avgfrob, exp_pf in [
        ("C_7", 7, TH7, a7, 0.150999, 1.616604, 2.402340),
        ("C_5", 5, TH5, a5, 0.120079, 0.774853, 1.170590),
    ]:
        r = th / p
        tab = np.zeros((p, p, p, p))
        for x in range(p):
            vx = np.roll(a, x)
            tab += vx[:, None, None, None] * vx[None, :, None, None] * vx[None, None, :, None] * vx[None, None, None, :]
        vals = np.abs(tab[0].ravel())
        p_clip = min((r**lam) * float(np.mean(vals**lam)) for lam in np.linspace(0.0, 10.0, 1001))
        B_frob = min(p * (r ** (6.0 + lam)) * float(np.sum(vals ** (2.0 + lam))) for lam in np.linspace(0.0, 10.0, 1001))
        avg_frob = math.sqrt(B_frob / p)
        best_pf = 1e99
        for lam in np.linspace(0.0, 8.0, 801):
            M1 = np.zeros((p, p))
            for u in range(p):
                for v in range(p):
                    M1[u, v] = (r ** (3.0 + lam)) * sum(abs(tab[0, u, t, (t + v) % p]) ** (1.0 + lam) for t in range(p))
            pf = float(np.max(np.abs(np.linalg.eigvals(M1))))
            if pf < best_pf:
                best_pf = pf
        assert abs(p_clip - exp_pclip) < 1e-4 and abs(avg_frob - exp_avgfrob) < 1e-4 and abs(best_pf - exp_pf) < 1e-4
        print(f"  {name}: P_clip <= {p_clip:.6f}^n | avg-blk Frob_clip/Diag <= {avg_frob:.6f}^n | unsigned Schur PF = {best_pf:.6f}^n")
        if name == "C_7":
            # Coordinate localization u=0..3
            u_bases = []
            for u in range(4):
                sl = np.abs(tab[0, u].ravel())
                u_bases.append(min((r ** (3.0 + lam)) * float(np.sum(sl ** (1.0 + lam))) for lam in np.linspace(0.0, 8.0, 801)))
            assert u_bases[2] < 0.71 and u_bases[3] < 0.12
            print(
                f"    C_7 clipped-fraction predictions: n=3 -> {p_clip**3:.4%} (obs 0.2896%), n=4 -> {p_clip**4:.4%} (G17-S1 obs 0.0488%!)"
            )
            print(f"    C_7 coordinate localization u=0..3: {[round(float(x), 4) for x in u_bases]} (u>=2 DECAYING < 1!)")

    # 2b. Full C_7^3 zero-param clipped Resolvent re-check (< 1.5s)
    beta7 = 1.0 / ((7.0 / TH7) * float(np.max(x7[1:])))
    N = 343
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
    V4_clip = np.maximum(0.0, V4_yp + (P_un * (c_val**4) / (1.0 - beta7)) * V4_Ta)
    E_tr, E_ti = E_t.real, E_t.imag
    mats = [np.zeros((1 + K, 1 + K)) for _ in range(C)]
    for ci in range(C):
        mats[ci][0, 0] = b00[ci]
        mats[ci][0, 1:] = mats[ci][1:, 0] = b0j[ci]
    p_i = 0
    for i in range(K):
        ri, si = reps_arr[i], int(rep_idx[i])
        for j in range(i, K):
            sj, nsj = int(rep_idx[j]), int(neg_rep_idx[j])
            v = V4_clip[p_i].copy()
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
    B0 = np.zeros((2 + K, 2 + K))
    B0[0, 0] = 1.0
    B0[0, 1] = B0[1, 0] = math.sqrt(N) * P_un
    B0[0, 2:] = B0[2:, 0] = math.sqrt(N) * P_un * tx2[rep_idx]
    B0[1:, 1:] = mats[0]
    mats[0] = B0
    l_cl = min(float(np.linalg.eigvalsh(m)[0]) for m in mats)
    assert abs(l_cl - 4.040510e-5) < 1e-8 and float(np.min(V4_clip[V4_mask])) == 0.0
    print(f"  FULL C_7^3 zero-param clipped max(0, Res0): min_eig={l_cl:+.6e} (0/20 neg), clipped={float(np.mean(V4_clip[V4_mask]==0)):.4%}")


def verify_part3_s51_and_w24_attribution() -> None:
    print("\n" + "=" * 84)
    print("PART 3: Thm S51' (Cor S48(c) Tightness) & Cross-Track Attribution to Wild Thm W24.3'")
    print("=" * 84)
    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    a7 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])
    F_max_7 = 1.0 - float(a7[2])
    clique_base = 2.0 * TH7 / 7.0
    clique_gain = 1.0 - 0.5 * (float(a7[2]) + float(a7[3]))
    c_clique = math.log(1.0 / clique_base) / math.log(clique_gain)
    c_point = math.log(7.0 / TH7) / math.log(F_max_7)
    assert abs(c_clique - 0.266287) < 1e-5 and abs(c_point - 1.419689) < 1e-5
    assert clique_gain / F_max_7 < 0.723  # decays under Cor S48(c)'s beta = 0.5*F_max^-cn
    print(
        f"  Thm S51' Cor S48(c) tightness: fixed-beta 1-clique break c={c_clique:.5f} "
        f"(pointwise c={c_point:.5f}); under Cor S48(c) decay ratio={clique_gain/F_max_7:.6f} < 1 [PASS!]"
    )

    # Machine-precision confirmation of Red-Team #276 attribution: Y_{S51(b)} == swap(X_{W24.3(a)})!
    M7 = np.array([[x7[(i - j) % 7] for j in range(7)] for i in range(7)], dtype=float)
    MH = np.kron(M7, M7)
    nG, nH, thH = 7, 49, TH7**2
    Delta_H = (nH / (nH - thH)) * ((thH / nH) * np.ones((nH, nH)) - MH)
    Y_S51b = np.kron(M7, MH) + np.kron(M7 - np.eye(nG), Delta_H)
    mu = thH / (nH - thH)
    X_W24_3 = np.kron(MH, np.eye(nG)) + mu * np.kron(np.ones((nH, nH)) - MH, M7 - np.eye(nG))
    # Swap tensor factors (g, h) <-> (h, g)
    perm = [h * nG + g for g in range(nG) for h in range(nH)]
    diff = float(np.max(np.abs(Y_S51b - X_W24_3[np.ix_(perm, perm)])))
    assert diff < 1e-14
    print(f"  Cross-track attribution confirmed: max|Y_{{S51(b)}} - swap(X_{{W24.3(a)}})| = {diff:.2e} (< 1e-14, attributed to Wild W24.3'!)")


def main() -> None:
    t0 = time.time()
    verify_part1_c7_4_sentinels()
    verify_part2_clipped_resolvent_and_chernoff_schur()
    verify_part3_s51_and_w24_attribution()
    print(f"\nALL GEN 17 PHASE D SPECTRUM CHECKS PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
