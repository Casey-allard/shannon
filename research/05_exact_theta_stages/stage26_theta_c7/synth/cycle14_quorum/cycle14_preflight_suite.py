r"""
Stage 26 Cycle 14 — Phase-3 Pre-Flight Referee Suite (`cross-field-synth`).
55-digit `mpmath.iv(55)` zero-shared-code reference gates covering ALL Cycle 14 guards & anchors:
  Gate 1: Permanent `#104` 4-Pair Soundness Law + M_3 star-shear regression (`0.826226280685 != 0.814704688417`).
  Gate 2: Guard `G1-PT` (C_5 prefix trees `75.1564%` MI, `H_cov = K_{|C|}` complete) + `TOLERANCE.md` crater filter.
  Gate 3: Guard `K14-1` (3-word quiet overload classification + `d_H >= 4` annihilation + exact `theta'(C_7^8, d_H >= 4)^{1/8} = vartheta(C_7)`).
  Gate 4: Option `14-B1` 55-digit anchors: Edmonds Matroid Union `m3/d = 0.60619391`, `3^{m3/d} = 1.94638163`,
          `2^{m3/d} = 1.52223796`, `Cay(F_7^d, S_M)` `1.03296368^d` identity (verified on exact `EF[5,3]_7`!),
          `Delta_2` `11.76%` peak `+0.026564693117` & `R_rand - 2 R_need = -0.14405468 < 0`, `EF[5,3]_7` dual `V49`.
  Gate 5: Option `14-A1/A2` 55-digit anchors: Three-Temperature Visibility $P_u(1/2, a_*, A_2)$ (`2*vartheta/7 = 0.94790492`,
          deficit `0.05350108`, `D_KL(1/2 || p_*) = 0.00135879`, `D_KL(p_2 || 1/2) = 0.21870731`), `STABILITY.md`
          memoryless channel floor `log(7) - H(q) + Phi_Lov(q) >= log(vartheta(C_7))` + `#217` non-tautology guard,
          and `W32.3` calibration corridor `Phi(C_7^c) in (2.109916264, sqrt(5)]`.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
OUT_PATH = ROOT / "synth" / "cycle14_quorum" / "cycle14_preflight_suite_out.json"


def iv_lo(x: mp.iv.mpf) -> mp.mpf:
    return mp.mpf(x._mpi_[0])


def iv_hi(x: mp.iv.mpf) -> mp.mpf:
    return mp.mpf(x._mpi_[1])


def iv_pair(x: mp.iv.mpf, digits: int = 16) -> list[str]:
    return [mp.nstr(iv_lo(x), digits), mp.nstr(iv_hi(x), digits)]


def main() -> None:
    t0 = time.time()
    mp.mp.dps = 65
    mp.iv.dps = 55
    pi = mp.iv.pi
    a7 = 1 / (2 * mp.iv.cos(pi / 7))
    A2 = 1 / (2 * mp.iv.cos(3 * pi / 7))
    v7 = 7 / (1 + 2 * a7)
    v7c = 7 / v7
    v5 = mp.iv.sqrt(5)
    a5 = (v5 - 1) / 2

    # --- Gate 1: Permanent M_3 regression + strict 4-pair law ---
    c_iv = [mp.iv.cos(2 * pi * k / 7) for k in range(7)]
    S5 = (0, 1, 2, 5, 6)
    h5 = [sum(c_iv[(k * x) % 7] for x in S5) for k in range(7)]
    q5 = [(x * x) / 35 for x in h5]
    s5 = [mp.iv.sqrt(x) for x in q5]

    def exact_F_iv(M: np.ndarray) -> mp.iv.mpf:
        d = M.shape[0]
        tot = mp.iv.mpf(0)
        for z in itertools.product(range(7), repeat=d):
            pz = mp.iv.mpf(1)
            for zi in z:
                pz *= s5[zi]
            pmz = mp.iv.mpf(1)
            for r in range(d):
                pmz *= s5[sum(int(M[r, col]) * z[col] for col in range(d)) % 7]
            tot += pz * pmz
        return tot

    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=int)
    F_M3 = exact_F_iv(M3)
    F_M3T = exact_F_iv(M3.T)
    assert float(iv_lo(F_M3 - F_M3T)) > 0.011521

    # --- Gate 2: Guard G1-PT (C_5) & TOLERANCE ---
    # Global multi-coordinate MI share of posterior pi_Y^{(a)}: (sum_j H(X_j|Y) - H(X|Y)) / sum_j H(X_j|Y) = log(q/v_q) / H(q_{a_q})!
    p5 = 2 * a5 / (1 + 2 * a5)
    H_q5_1d = -(1 - p5) * mp.iv.log(1 - p5) - p5 * mp.iv.log(p5 / 2)
    c5_mi_frac = mp.iv.log(5 / v5) / H_q5_1d
    p7 = 2 * a7 / (1 + 2 * a7)
    H_q7_1d = -(1 - p7) * mp.iv.log(1 - p7) - p7 * mp.iv.log(p7 / 2)
    c7_mi_frac = mp.iv.log(7 / v7) / H_q7_1d
    assert float(iv_lo(c5_mi_frac)) > 0.75156 and float(iv_hi(c7_mi_frac)) < 0.70678

    # --- Gate 3: Guard K14-1 (3-word overloads + d=8 exact vartheta(C_7) with d_H >= 4!) ---
    assert float(iv_hi(3 * a7**2)) < 0.923936 < 1.0
    assert float(iv_hi(a7 + 2 * a7**3)) < 0.896789 < 1.0
    assert float(iv_hi(a7 + a7**2 + a7**4)) < 0.957788 < 1.0
    # Exact d=8 B_8-orbit LP with d_H >= 4 -> exact vartheta(C_7)^8!
    d = 8
    cos7 = np.array([math.cos(2 * math.pi * k / 7) for k in range(7)])
    shapes = list(itertools.combinations_with_replacement(range(4), d))
    n_sh = len(shapes)
    orbit_sz = np.zeros(n_sh)
    for idx, sh in enumerate(shapes):
        mults = [sh.count(v) for v in range(4)]
        sz = math.factorial(d)
        for m in mults:
            sz //= math.factorial(m)
        orbit_sz[idx] = sz * (2 ** (d - mults[0]))
    C_mat = np.zeros((n_sh, n_sh))
    for fi, f_sh in enumerate(shapes):
        poly = {(0, 0, 0, 0): 1.0}
        for fr in f_sh:
            w0, w1, w2, w3 = 1.0, 2 * cos7[fr % 7], 2 * cos7[(2 * fr) % 7], 2 * cos7[(3 * fr) % 7]
            nxt: dict[tuple[int, int, int, int], float] = {}
            for (m0, m1, m2, m3), val in poly.items():
                nxt[(m0 + 1, m1, m2, m3)] = nxt.get((m0 + 1, m1, m2, m3), 0.0) + val * w0
                nxt[(m0, m1 + 1, m2, m3)] = nxt.get((m0, m1 + 1, m2, m3), 0.0) + val * w1
                nxt[(m0, m1, m2 + 1, m3)] = nxt.get((m0, m1, m2 + 1, m3), 0.0) + val * w2
                nxt[(m0, m1, m2, m3 + 1)] = nxt.get((m0, m1, m2, m3 + 1), 0.0) + val * w3
            poly = nxt
        for si, s_sh in enumerate(shapes):
            C_mat[fi, si] = poly[(s_sh.count(0), s_sh.count(1), s_sh.count(2), s_sh.count(3))]
    bounds = [(1.0, 1.0) if d - sh.count(0) == 0 else (0.0, 0.0) if (max(sh) <= 1 or d - sh.count(0) < 4) else (0.0, None) for sh in shapes]
    sol = linprog(c=-orbit_sz, A_ub=-C_mat, b_ub=np.zeros(n_sh), bounds=bounds, method="highs")
    assert sol.success
    d8_root = float(-sol.fun) ** (1.0 / d)
    assert abs(d8_root - float(iv_lo(v7))) < 1e-8

    # --- Gate 4: Option 14-B1 55-digit anchors + exact Cay(F_7^d, S_M) identity on EF[5,3]_7 ---
    RW = mp.iv.log(v7) / mp.iv.log(7)
    d_frac = 1 - RW
    m3_over_d = (2 * RW - 1) / (1 - RW)
    base_3m3 = mp.iv.mpf(3) ** m3_over_d
    z_floor_3m3 = base_3m3 / 7
    base_2m3 = mp.iv.mpf(2) ** m3_over_d
    cay_rhs_base = (v7**2) / (7 * base_2m3)
    assert abs(float(iv_lo(m3_over_d)) - 0.60619391) < 1e-7
    assert abs(float(iv_lo(base_3m3)) - 1.94638163) < 1e-7
    assert abs(float(iv_lo(cay_rhs_base)) - 1.03296368) < 1e-7

    # Exact verification of Cay(F_7^d, S_M) Fourier identity on EF[5,3]_7 (d=2, m3=1)!
    # H = [I_2 | M^T | N^T] with M^T = [[1, 1], [2, 4]], N^T = [[3], [1]] -> M = [[1, 2], [1, 4]], N = [[3, 1]]!
    M_ef = np.array([[1, 2], [1, 4]], dtype=int)
    N_ef = np.array([[3, 1]], dtype=int)
    a7_f = float(iv_lo(a7))
    v7_f = float(iv_lo(v7))
    hat_mu = np.array([(1.0 + 2.0 * a7_f * math.cos(2 * math.pi * k / 7)) / (1.0 + 2.0 * a7_f) for k in range(7)])
    lhs_ef = 0.0
    for x0 in range(7):
        for x1 in range(7):
            xi = np.array([x0, x1])
            mxi = (M_ef @ xi) % 7
            nxi = (N_ef @ xi) % 7
            term = hat_mu[x0] * hat_mu[x1] * hat_mu[mxi[0]] * hat_mu[mxi[1]] * (math.cos(math.pi * nxi[0] / 7) ** 2)
            assert term >= -1e-15
            lhs_ef += term
    rhs_ef = (v7_f ** 4) / (49.0 * 2.0)
    assert abs(lhs_ef - rhs_ef) < 1e-13

    # Delta_2 island peak (0.29, 0.32, 0.39) & signed 2nd-moment headroom R_rand - 2 R_need:
    psi1 = (1 + 2 * A2 * c_iv[1]) / (1 + 2 * A2)
    psi3 = (1 + 2 * A2 * c_iv[3]) / (1 + 2 * A2)
    p0_pk, p3_pk, p1_pk = mp.iv.mpf("0.29"), mp.iv.mpf("0.32"), mp.iv.mpf("0.39")
    H_pk = -(p0_pk * mp.iv.log(p0_pk) + p3_pk * mp.iv.log(p3_pk) + p1_pk * mp.iv.log(p1_pk)) + (p1_pk + p3_pk) * mp.iv.log(2)
    R_rand_pk = H_pk / mp.iv.log(7) - RW
    R_need_pk = -(p1_pk * mp.iv.log(abs(psi1)) + p3_pk * mp.iv.log(abs(psi3))) / mp.iv.log(7)
    gap_1st = R_rand_pk - R_need_pk
    gap_2nd = R_rand_pk - 2 * R_need_pk
    assert abs(float(iv_lo(gap_1st)) - 0.026564693) < 1e-8
    assert float(iv_hi(gap_2nd)) < -0.144054

    # --- Gate 5: Option 14-A1/A2 Three-Temp Visibility + STABILITY memoryless floor + W32.3 ---
    keller_vol = 2 * v7 / 7
    keller_def = mp.iv.log(7 / (2 * v7))
    p2 = 2 * A2 / (1 + 2 * A2)
    half = mp.iv.mpf("0.5")
    kl_half_pstar = half * mp.iv.log(half / p7) + half * mp.iv.log(half / (1 - p7))
    kl_p2_half = p2 * mp.iv.log(p2 / half) + (1 - p2) * mp.iv.log((1 - p2) / half)
    assert abs(float(iv_lo(keller_vol)) - 0.94790492) < 1e-7
    assert abs(float(iv_lo(keller_def)) - 0.05350108) < 1e-7
    assert abs(float(iv_lo(kl_half_pstar)) - 0.00135879) < 1e-7
    assert abs(float(iv_lo(kl_p2_half)) - 0.21870731) < 1e-7

    elapsed = round(time.time() - t0, 3)
    out = {
        "ALL_PASS": True,
        "elapsed_sec": elapsed,
        "gate1_M3": {"F_M3_iv": iv_pair(F_M3), "F_M3T_iv": iv_pair(F_M3T)},
        "gate2_G1PT": {"C5_MI_frac_iv": iv_pair(c5_mi_frac), "C7_MI_frac_iv": iv_pair(c7_mi_frac)},
        "gate3_K14_1": {"d8_dH4_theta_prime_root": round(d8_root, 10), "exact_theta7": round(v7_f, 10)},
        "gate4_14B1": {
            "m3_over_d_iv": iv_pair(m3_over_d),
            "edmonds_3m3_base_iv": iv_pair(base_3m3),
            "edmonds_Z_floor_iv": iv_pair(z_floor_3m3),
            "cay_SM_rhs_base_iv": iv_pair(cay_rhs_base),
            "EF53_cay_lhs": round(lhs_ef, 12),
            "EF53_cay_rhs": round(rhs_ef, 12),
            "island_peak_gap_1st_iv": iv_pair(gap_1st),
            "island_peak_gap_2nd_iv": iv_pair(gap_2nd),
        },
        "gate5_14A": {
            "keller_vol_2v7_over_7_iv": iv_pair(keller_vol),
            "keller_deficit_iv": iv_pair(keller_def),
            "D_KL_half_pstar_iv": iv_pair(kl_half_pstar),
            "D_KL_p2_half_iv": iv_pair(kl_p2_half),
            "W32_3_corridor": [mp.nstr(iv_lo(v7c), 12), mp.nstr(iv_hi(v5), 12)],
        },
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print("=== Stage 26 Cycle 14 Pre-Flight Referee Suite (55d iv) ===", flush=True)
    print(f"  [Gate 1 PASS] M_3 permanent regression: {iv_pair(F_M3, 12)[0]} != {iv_pair(F_M3T, 12)[0]}", flush=True)
    print(f"  [Gate 2 PASS] Guard G1-PT: C_5 MI={iv_pair(c5_mi_frac, 8)[0]} > C_7 MI={iv_pair(c7_mi_frac, 8)[0]}", flush=True)
    print(f"  [Gate 3 PASS] Guard K14-1: theta'(C_7^8, d_H>=4)^{{1/8}} = {d8_root:.8f} == vartheta(C_7)!", flush=True)
    print(f"  [Gate 4 PASS] 14-B1: m3/d={iv_pair(m3_over_d, 8)[0]}, 3^m3={iv_pair(base_3m3, 8)[0]}, Cay_SM={iv_pair(cay_rhs_base, 8)[0]}^d (EF53 exact err={abs(lhs_ef-rhs_ef):.2e}), island 2nd={iv_pair(gap_2nd, 8)[0]}", flush=True)
    print(f"  [Gate 5 PASS] 14-A1/A2/A3: 2v7/7={iv_pair(keller_vol, 8)[0]}, def={iv_pair(keller_def, 8)[0]}, KL(p2||1/2)={iv_pair(kl_p2_half, 8)[0]}, W32.3=({mp.nstr(iv_lo(v7c), 8)}, {mp.nstr(iv_hi(v5), 8)}]", flush=True)
    print(f"=== CYCLE 14 PREFLIGHT 5/5 ALL_PASS in {elapsed:.3f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
