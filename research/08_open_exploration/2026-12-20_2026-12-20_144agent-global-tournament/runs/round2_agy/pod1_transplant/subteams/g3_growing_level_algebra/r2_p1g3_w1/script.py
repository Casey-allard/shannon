#!/usr/bin/env python3
"""
r2_p1g3_w1: Exact symmetry-reduced block sizes, conditioning loss, and
spectral lower/upper behavior of growing-level k(d)=ceil(c log d)
Terwilliger/Lasserre relaxations on C_7^{boxtimes d} (d=2..12).

Environment: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
             /opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""

from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np

# ---------------------------------------------------------------------------
# 1. Exact Q(rho) cubic-ring arithmetic for C_7, rho = 2 cos(pi / 7)
#    Minimal polynomial: rho^3 - rho^2 - 2*rho + 1 = 0
# ---------------------------------------------------------------------------

def qrho_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    res = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            res[i + j] += a[i] * b[j]
    for deg in (4, 3):
        c = res[deg]
        if c:
            res[deg - 1] += c
            res[deg - 2] += 2 * c
            res[deg - 3] -= c
    return res[:3]


def qrho_eval(p: list[Fraction], rho: float) -> float:
    return sum(float(p[i]) * (rho ** i) for i in range(3))


def qrho_str(p: list[Fraction]) -> str:
    return f"({p[0]}) + ({p[1]})*rho + ({p[2]})*rho^2"


def exact_c7_and_c5_constants() -> dict:
    rho = 2.0 * math.cos(math.pi / 7.0)
    min_poly_res = rho**3 - rho**2 - 2.0 * rho + 1.0
    assert abs(min_poly_res) < 1e-14

    theta_c7_p = [Fraction(-1), Fraction(6), Fraction(-2)]
    theta_c7bar_p = [Fraction(5), Fraction(2), Fraction(-2)]
    prod_p = qrho_mul(theta_c7_p, theta_c7bar_p)
    assert prod_p == [Fraction(7), Fraction(0), Fraction(0)]

    r2_p = [Fraction(-1), Fraction(1), Fraction(0)]
    r3_p = [Fraction(0), Fraction(2), Fraction(-1)]
    sum_p = [
        (Fraction(1) if i == 0 else Fraction(0)) + 2 * r2_p[i] + 2 * r3_p[i]
        for i in range(3)
    ]
    assert sum_p == theta_c7_p

    q_N_p = [(Fraction(3) if i == 0 else Fraction(0)) + 2 * r2_p[i] for i in range(3)]
    q_N_p = [c / 7 for c in q_N_p]
    assert q_N_p == [Fraction(1, 7), Fraction(2, 7), Fraction(0)]

    theta_c7 = qrho_eval(theta_c7_p, rho)
    theta_c7bar = qrho_eval(theta_c7bar_p, rho)
    r2 = qrho_eval(r2_p, rho)
    r3 = qrho_eval(r3_p, rho)
    q_N = qrho_eval(q_N_p, rho)

    # Verify circulant eigenvalues of X_th = (1/7)*circ(1, 0, r2, r3, r3, r2, 0)
    eigs_c7 = [
        1.0 + 2.0 * r2 * math.cos(4.0 * math.pi * k / 7.0)
        + 2.0 * r3 * math.cos(6.0 * math.pi * k / 7.0)
        for k in range(4)
    ]
    assert abs(eigs_c7[0] - theta_c7) < 1e-13
    assert abs(eigs_c7[1]) < 1e-13 and abs(eigs_c7[2]) < 1e-13
    assert eigs_c7[3] > 1.8

    # Verify closed-form C_5 calibration control: theta(C_5) = sqrt(5)
    s5 = math.sqrt(5.0)
    r2_c5 = (s5 - 1.0) / 2.0
    q_N_c5 = (3.0 + 2.0 * r2_c5) / 5.0
    eigs_c5 = [1.0 + 2.0 * r2_c5 * math.cos(4.0 * math.pi * k / 5.0) for k in range(3)]
    assert abs(eigs_c5[0] - s5) < 1e-13 and abs(eigs_c5[1]) < 1e-13

    return {
        "rho": rho,
        "min_poly_residual": min_poly_res,
        "theta_C7_Qrho": qrho_str(theta_c7_p),
        "theta_C7": theta_c7,
        "theta_C7bar_Qrho": qrho_str(theta_c7bar_p),
        "theta_C7bar": theta_c7bar,
        "product_exact": int(prod_p[0]),
        "r2_Qrho": qrho_str(r2_p),
        "r2": r2,
        "r3_Qrho": qrho_str(r3_p),
        "r3": r3,
        "q_N_Qrho": qrho_str(q_N_p),
        "q_N": q_N,
        "q_N_over_theta_div_7": q_N / (theta_c7 / 7.0),
        "circulant_7Xth_eigs_k0_to_k3": eigs_c7,
        "Xth_rank": 3,
        "Xth_nullity": 4,
        "theta_LB_certified": 3.258840066218353,
        "c5_control": {
            "theta_C5": s5,
            "r2_C5": r2_c5,
            "q_N_C5": q_N_c5,
            "circulant_5Xth_eigs_k0_to_k2": eigs_c5,
            "c_star_lasserre_1_over_ln5": 1.0 / math.log(5.0),
            "del_base_5_over_3": 5.0 / 3.0,
        },
    }


# ---------------------------------------------------------------------------
# 2. Exact H_d = Z_2^d \rtimes S_d Schur-Weyl block sizes (k=3, k=4, general k)
# ---------------------------------------------------------------------------

def partitions(n: int, max_len: int | None = None, max_part: int | None = None):
    if max_part is None:
        max_part = n
    if n == 0:
        yield ()
        return
    if max_len == 0:
        return
    for p in range(min(n, max_part), 0, -1):
        for rest in partitions(n - p, None if max_len is None else max_len - 1, p):
            yield (p,) + rest


def hook_len(lam: tuple[int, ...], i: int, j: int) -> int:
    return (lam[i] - j) + (sum(1 for r in lam if r > j) - i) - 1


def schur_dim(lam: tuple[int, ...], r: int) -> int:
    if len(lam) > r:
        return 0
    num = 1
    den = 1
    for i, rlen in enumerate(lam):
        for j in range(rlen):
            num *= (r + j - i)
            den *= hook_len(lam, i, j)
    assert num % den == 0
    return num // den


def irrep_dim_S(lam: tuple[int, ...]) -> int:
    den = 1
    for i, rlen in enumerate(lam):
        for j in range(rlen):
            den *= hook_len(lam, i, j)
    return math.factorial(sum(lam)) // den


def irrep_dim_H(lam: tuple[int, ...], mu: tuple[int, ...]) -> int:
    d = sum(lam) + sum(mu)
    return math.comb(d, sum(mu)) * irrep_dim_S(lam) * irrep_dim_S(mu)


def compute_k3_blocks(d_max: int = 12) -> list[dict]:
    rows = []
    for d in range(1, d_max + 1):
        n_blks_V = 0
        n_blks_Nb = 0
        max_m_V = 0
        max_m_Nb = 0
        sum_mV2 = 0
        sum_mNb2 = 0
        sym_mV = 0
        sym_mNb = 0
        dim_V = 0
        dim_Nb = 0
        d3_detail = []
        for m in range(d + 1):
            for lam in partitions(d - m, max_len=4):
                for mu in partitions(m, max_len=3):
                    mV = schur_dim(lam, 4) * schur_dim(mu, 3)
                    mN = schur_dim(lam, 2) * schur_dim(mu, 1)
                    mNb = mV - mN
                    dH = irrep_dim_H(lam, mu)
                    dim_V += mV * dH
                    dim_Nb += mNb * dH
                    if mV > 0:
                        n_blks_V += 1
                        max_m_V = max(max_m_V, mV)
                        sum_mV2 += mV * mV
                        sym_mV += mV * (mV + 1) // 2
                    if mNb > 0:
                        n_blks_Nb += 1
                        max_m_Nb = max(max_m_Nb, mNb)
                        sum_mNb2 += mNb * mNb
                        sym_mNb += mNb * (mNb + 1) // 2
                    if d == 3:
                        d3_detail.append({
                            "lam": list(lam),
                            "mu": list(mu),
                            "dim_H": dH,
                            "m_V": mV,
                            "m_N0": mN,
                            "m_Nbar0": mNb,
                        })
        assert dim_V == 7**d
        assert dim_Nb == 7**d - 3**d
        assert sum_mV2 == math.comb(d + 24, d)
        row = {
            "d": d,
            "n_V": 7**d,
            "n_Nbar0": 7**d - 3**d,
            "n_blocks_V": n_blks_V,
            "n_blocks_Nbar0": n_blks_Nb,
            "max_block_V": max_m_V,
            "max_block_Nbar0": max_m_Nb,
            "sum_mV_sq_exact": sum_mV2,
            "sum_mNb_sq_exact": sum_mNb2,
            "sym_vars_V": sym_mV,
            "sym_vars_Nbar0": sym_mNb,
            "orbits_V_Hd": math.comb(d + 3, 3),
            "orbits_Nbar0_Hd": math.comb(d + 3, 3) - (d + 1),
            "float64_GB_one_max_block_Nb": (max_m_Nb * max_m_Nb * 8) / (1024**3),
        }
        if d == 3:
            row["d3_block_detail"] = d3_detail
        rows.append(row)
    return rows


def compute_k4_blocks(d_min: int = 2, d_max: int = 12) -> list[dict]:
    max_mH_V = {}
    max_s7 = {}
    for a in range(d_max + 1):
        best_H = 0
        for m in range(a + 1):
            for lam in partitions(a - m, 4):
                for mu in partitions(m, 3):
                    best_H = max(best_H, schur_dim(lam, 4) * schur_dim(mu, 3))
        max_mH_V[a] = best_H
        max_s7[a] = max(schur_dim(lam, 7) for lam in partitions(a, 7))

    # Cache exact (v, n, i) tuples per partition for fast Nb calculation
    h_tuples: dict[int, list[tuple[int, int]]] = {}
    s_tuples: dict[int, list[tuple[int, int, int, int]]] = {}
    for a in range(d_max + 1):
        ht = []
        for m in range(a + 1):
            for lam0 in partitions(a - m, 4):
                for mu0 in partitions(m, 3):
                    ht.append((schur_dim(lam0, 4) * schur_dim(mu0, 3),
                               schur_dim(lam0, 2) * schur_dim(mu0, 1)))
        h_tuples[a] = ht
        st = []
        for l in partitions(a, 7):
            st.append((schur_dim(l, 7), schur_dim(l, 3), schur_dim(l, 2), schur_dim(l, 1)))
        s_tuples[a] = st

    rows = []
    for d in range(d_min, d_max + 1):
        sym_V = max_s7[d]
        best_V = 0
        best_prof = (0, 0, 0, 0)
        for a0 in range(d):
            for a1 in range(d - a0):
                for a2 in range(d - a0 - a1 + 1):
                    a3 = d - a0 - a1 - a2
                    if a2 + a3 == 0:
                        continue
                    mv = max_mH_V[a0] * max_s7[a1] * max_s7[a2] * max_s7[a3]
                    if mv > best_V:
                        best_V = mv
                        best_prof = (a0, a1, a2, a3)
        a0, a1, a2, a3 = best_prof
        # Verify exact max m_Nbar(0, u) on the worst-case profile
        # (and check top-5 profiles for a3==0 possibility)
        best_Nb = 0
        for v0, n0 in h_tuples[a0]:
            for v1, n1, i1, _ in s_tuples[a1]:
                for v2, n2, _, i2 in s_tuples[a2]:
                    for v3, n3, _, _ in s_tuples[a3]:
                        mv = v0 * v1 * v2 * v3
                        mn = n0 * n1 * n2 * n3
                        mi = (n0 * i1 * i2) if a3 == 0 else 0
                        mnb = mv - 2 * mn + mi
                        if mnb > best_Nb:
                            best_Nb = mnb
        rows.append({
            "d": d,
            "sym_orbit_2d_max_block_V": sym_V,
            "worst_profile_a0_a1_a2_a3": list(best_prof),
            "worst_pointwise_max_block_V": best_V,
            "worst_pointwise_max_block_Nbar0u": best_Nb,
            "setwise_swap_index2_lower_bound_Nbar0u": (best_Nb + 1) // 2,
            "unreduced_Nbar0u_for_worst_prof": 7**d - 2 * 3**d + (3**a0 * 2**a1 if a3 == 0 else 0),
            "worst_block_over_7d": best_V / (7**d),
            "float64_GB_one_max_block_Nb": (best_Nb * best_Nb * 8) / (1024**3),
        })
    return rows


def verify_trivial_stabilizer_independent_set(d: int) -> dict:
    """
    Construct an explicit independent set S = {0, u^(1), ..., u^(s-1)} in C_7^{boxtimes d}
    of minimal size s = 1 + ceil(log_7(2d + 1)) and verify:
      1. S is pairwise non-adjacent in C_7^{boxtimes d}.
      2. Every coordinate column c_i = (u^(1)_i, ..., u^(s-1)_i) is nonzero and
         distinct up to +/- mod 7, hence the pointwise stabilizer H_d(S) is trivial!
    """
    # Minimum s such that (7^(s-1) - 1) / 2 >= d
    s_min = 2
    while (7**(s_min - 1) - 1) // 2 < d:
        s_min += 1
    r = s_min - 1  # number of non-zero vectors in S

    # Enumerate canonical nonzero representatives in (Z_7^r \ {0}) / {+-1}:
    # first nonzero entry in {1, 2, 3}
    canon_cols = []
    for col in itertools.product(range(7), repeat=r):
        first_nz = next((x for x in col if x != 0), None)
        if first_nz is not None and first_nz in (1, 2, 3):
            canon_cols.append(col)
    assert len(canon_cols) == (7**r - 1) // 2

    def is_indep(verts: list[tuple[int, ...]]) -> bool:
        for i in range(len(verts)):
            for j in range(i + 1, len(verts)):
                if all((verts[i][t] - verts[j][t]) % 7 in (0, 1, 6) for t in range(d)):
                    return False
        return True

    # Prefer columns containing {2,3,4,5} so pairwise independence holds immediately
    preferred = [c for c in canon_cols if any(x in (2, 3, 4, 5) for x in c)]
    chosen = preferred[:d] if len(preferred) >= d else canon_cols[:d]
    # Check independence; if r==1 and d==2 or 3, canonical cols are [(1,),(2,),(3,)]
    # which has (2,) and (3,) both >= 2, check u=(1,2,3): diff 0-u has 2,3 ok!
    # If r==2, check pairs u^(1), u^(2) and u^(1)-u^(2):
    S = [tuple([0] * d)] + [tuple(chosen[i][t] for i in range(d)) for t in range(r)]
    if not is_indep(S):
        # Greedy selection ensuring independence (guaranteed easy for r=2)
        pool = list(canon_cols)
        # Ensure first col has 2 or 3 in every row if possible
        for offset in range(len(pool)):
            cand = pool[offset:offset + d]
            if len(cand) < d:
                cand = pool[:d]
            S_try = [tuple([0] * d)] + [tuple(cand[i][t] for i in range(d)) for t in range(r)]
            if is_indep(S_try):
                chosen = cand
                S = S_try
                break
        if not is_indep(S):
            # Swap last column with one giving non-edge difference
            good = None
            base = [c for c in canon_cols if all(x in (2, 3) for x in c)]
            for c_sub in itertools.combinations(canon_cols, d):
                S_try = [tuple([0] * d)] + [tuple(c_sub[i][t] for i in range(d)) for t in range(r)]
                if is_indep(S_try):
                    good = list(c_sub)
                    S = S_try
                    break
            assert good is not None, f"Failed to find trivial-stab IS for d={d}, s={s_min}"
            chosen = good

    assert is_indep(S)
    # Verify exact triviality of pointwise stabilizer in H_d = Z_2^d \rtimes S_d:
    # A coordinate pair (i, j) can be mapped (possibly with sign flip) iff c_j == +-c_i mod 7,
    # and a single coordinate admits sign flip iff c_i == -c_i mod 7 (i.e. c_i == 0).
    for i in range(d):
        ci = chosen[i]
        assert any(x != 0 for x in ci)
        neg_ci = tuple((-x) % 7 for x in ci)
        for j in range(i + 1, d):
            assert chosen[j] != ci and chosen[j] != neg_ci

    return {
        "d": d,
        "s_sym_break_min": s_min,
        "k_sym_break_min": s_min + 2,
        "num_nonzero_Hd_colors": (7**r - 1) // 2,
        "example_S_size": len(S),
        "example_S": [list(v) for v in S],
        "verified_independent": True,
        "verified_pointwise_stabilizer_order": 1,
    }


# ---------------------------------------------------------------------------
# 3. Exact Lasserre level-r scaling & phase transition c* = 1 / ln(7)
# ---------------------------------------------------------------------------

def log10_fact(n: int) -> float:
    return math.lgamma(n + 1) / math.log(10.0)


def log10_I_j_lower_bound(d: int, j: int) -> float:
    """
    Exact lower bound on log10(|I_j(C_7^d)|):
      |I_j(G)| >= (1/j!) * prod_{t=0}^{j-1} (7^d - t * 3^d)
    valid whenever j * 3^d <= 7^d.
    """
    n = 7**d
    deg1 = 3**d
    assert j * deg1 < n
    s = -log10_fact(j)
    for t in range(j):
        s += math.log10(n - t * deg1)
    return s


def compute_lasserre_scaling(d_min: int = 2, d_max: int = 12) -> dict:
    c_star = 1.0 / math.log(7.0)
    c_rms = 1.0 / (2.0 * math.log(7.0))
    c_grid = [0.25, 0.5, round(c_star, 6), 1.0, 2.0, 3.0]
    table = []
    for d in range(d_min, d_max + 1):
        n = 7**d
        i2_exact = n * (n - 3**d) // 2
        i2_orbits_exact = math.comb(d + 3, 3) - (d + 1)
        log10_gamma = d * math.log10(14.0) + log10_fact(d)
        by_c = {}
        for c in c_grid:
            r = max(1, math.ceil(c * math.log(d)))
            # Lower bound on D_r(d) >= |I_r(C_7^d)|
            log10_Ir_lb = log10_I_j_lower_bound(d, r)
            log10_mtriv_lb = log10_Ir_lb - log10_gamma
            log10_rms_lb = log10_Ir_lb - 0.5 * log10_gamma
            by_c[str(c)] = {
                "r": r,
                "log10_Ir_LB": log10_Ir_lb,
                "log10_m_triv_LB": log10_mtriv_lb,
                "log10_rms_m_LB": log10_rms_lb,
            }
        table.append({
            "d": d,
            "log10_Gamma_d": log10_gamma,
            "I2_exact": i2_exact,
            "I2_Gamma_orbits_exact": i2_orbits_exact,
            "by_c": by_c,
        })
    return {
        "c_star_triv_1_over_ln7": c_star,
        "c_star_rms_1_over_2ln7": c_rms,
        "d_table": table,
    }


# ---------------------------------------------------------------------------
# 4. Conditioning loss & exact double-exponential gap thresholds (d=2..12)
# ---------------------------------------------------------------------------

def compute_conditioning_thresholds(c7_info: dict, sym_break_rows: list[dict]) -> list[dict]:
    theta = c7_info["theta_C7"]
    theta_bar = c7_info["theta_C7bar"]
    q_N = c7_info["q_N"]
    theta_lb = c7_info["theta_LB_certified"]
    c_star = 1.0 / math.log(7.0)
    log10_tbar = math.log10(theta_bar)

    sb_map = {r["d"]: r["s_sym_break_min"] for r in sym_break_rows}
    rows = []
    for d in range(2, 13):
        td = theta**d
        f1 = (3.0 / 7.0) ** d
        # Bucket 27 naive formula (corrected per §6 E1)
        b27_naive_Nbar = (1.0 - f1) * td
        # Exact unconditional B-matrix deletion bound for 1 vertex:
        uncond_1v = td - (f1 / (1.0 - f1)) * (td - 1.0)
        # Sharp product-N[0] B-matrix bound for 1 vertex:
        sharp_1v = (td * (1.0 - 2.0 * f1) + q_N**d) / (1.0 - f1)

        # k(d) * (3/7)^d for k(d) = ceil(c * ln d)
        k_del_frac = {}
        for c in (c_star, 1.0, 2.0, 4.0):
            k_val = max(1, math.ceil(c * math.log(d)))
            k_del_frac[f"c={c:.4f}"] = {
                "k": k_val,
                "k_times_3_7_pow_d": k_val * f1,
                "uncond_ratio_LB": 1.0 - (k_val * f1 / (1.0 - k_val * f1)) * (1.0 - 1.0 / td)
                if k_val * f1 < 1.0 else 0.0,
            }

        # Exact thresholds on s (number of conditioned vertices)
        base_7_3 = (7.0 / 3.0) ** d
        s_del_001 = math.ceil(0.01 * base_7_3)
        s_del_010 = math.ceil(0.10 * base_7_3)
        s_del_050 = math.ceil(0.50 * base_7_3)
        s_rate_330 = math.ceil(base_7_3 * (1.0 - (3.30 / theta) ** d))
        s_rate_lb = math.ceil(base_7_3 * (1.0 - (theta_lb / theta) ** d))

        # Float64 moment-matrix scale disparity: theta_bar^(r*d)
        scale_log10 = {}
        for label, r_val in [
            ("r=2_theta3", 2),
            ("r=3_theta4", 3),
            ("r=ceil_ln_d", max(1, math.ceil(math.log(d)))),
            ("r=ceil_2ln_d", max(1, math.ceil(2.0 * math.log(d)))),
        ]:
            scale_log10[label] = {
                "r": r_val,
                "rd": r_val * d,
                "log10_scale_ratio": r_val * d * log10_tbar,
            }

        rows.append({
            "d": d,
            "theta_d": td,
            "frac_single_N0_3_7_pow_d": f1,
            "bucket27_naive_Nbar_LB": b27_naive_Nbar,
            "uncond_1v_Nbar_LB": uncond_1v,
            "sharp_1v_Nbar_LB": sharp_1v,
            "one_plus_sharp_1v_over_theta_d": (1.0 + sharp_1v) / td,
            "k_log_d_deletion_fractions": k_del_frac,
            "s_del_1pct": s_del_001,
            "s_del_10pct": s_del_010,
            "s_del_50pct": s_del_050,
            "s_rate_3_30": s_rate_330,
            "s_rate_Theta_LB": s_rate_lb,
            "s_sym_break_min": sb_map[d],
            "gap_ratio_s_del_10pct_over_s_sym_break": s_del_010 / sb_map[d],
            "float64_moment_scale_log10": scale_log10,
        })
    return rows


# ---------------------------------------------------------------------------
# 5. Exact CLARABEL SDP measurements on C_7^d (d=1,2,3) & C_5^d (d=1,2)
# ---------------------------------------------------------------------------

def adj_strong_cycle(n_cyc: int, d: int) -> tuple[list[tuple[int, ...]], np.ndarray]:
    verts = list(itertools.product(range(n_cyc), repeat=d))
    n = len(verts)
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        vi = verts[i]
        for j in range(i + 1, n):
            vj = verts[j]
            if all((vi[t] - vj[t]) % n_cyc in (0, 1, n_cyc - 1) for t in range(d)):
                A[i, j] = A[j, i] = True
    return verts, A


def solve_theta_dense_clarabel(A: np.ndarray, schrijver: bool = False) -> dict:
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    psd_con = (B >> 0)
    tr_con = (cp.trace(B) == 1)
    ii, jj = np.where(np.triu(A, 1))
    cons = [psd_con, tr_con]
    edge_con = None
    if len(ii) > 0:
        edge_con = (B[ii, jj] == 0)
        cons.append(edge_con)
    if schrijver:
        cons.append(B >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(B) / float(n)), cons)
    prob.solve(solver="CLARABEL")
    B_sym = 0.5 * (B.value + B.value.T)
    D_sym = 0.5 * (psd_con.dual_value + psd_con.dual_value.T)
    min_peig = float(np.min(np.linalg.eigvalsh(B_sym)))
    min_deig = float(np.min(np.linalg.eigvalsh(D_sym)))
    max_eq = abs(float(tr_con.residual))
    if edge_con is not None:
        max_eq = max(max_eq, float(np.max(np.abs(edge_con.residual))))
    lam_tr = float(tr_con.dual_value) * float(n)
    val = float(prob.value) * float(n)
    # Compute explicit dual objective / gap (for Schrijver, subtract nonnegative dual slack bound)
    if not schrijver:
        Z = (lam_tr / float(n)) * np.eye(n) - np.ones((n, n)) / float(n)
        if edge_con is not None:
            for idx in range(len(ii)):
                dv = float(edge_con.dual_value[idx]) * 0.5
                Z[ii[idx], jj[idx]] += dv
                Z[jj[idx], ii[idx]] += dv
        Z = 0.5 * (Z + Z.T)
        dual_obj = lam_tr
        min_Seig = float(np.min(np.linalg.eigvalsh(Z)))
        gap = abs(dual_obj - val)
    else:
        dual_obj = lam_tr
        min_Seig = min_deig
        gap = abs(dual_obj - val)
    return {
        "value": val,
        "n_verts": n,
        "schrijver": schrijver,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": prob.status,
            "min_primal_eig": min_peig,
            "min_dual_eig": min(min_deig, min_Seig),
            "max_eq_residual": max_eq,
            "duality_gap": gap,
        },
    }


def partition_sign(p: tuple[int, ...]) -> int:
    return -1 if sum(1 for i in range(len(p)) for j in range(i + 1, len(p)) if p[i] > p[j]) % 2 else 1


def young_idempotent_basis(lam: tuple[int, ...], dim_r: int) -> np.ndarray:
    k = sum(lam)
    if k == 0:
        return np.array([[1.0]])
    rows, cols, pos = [], [[] for _ in range(lam[0])], 0
    for rlen in lam:
        row = list(range(pos, pos + rlen))
        rows.append(row)
        for j, v in enumerate(row):
            cols[j].append(v)
        pos += rlen

    def expand_perm(groups):
        out = []
        for tup in itertools.product(*(itertools.permutations(g) for g in groups)):
            p = list(range(k))
            for g, pg in zip(groups, tup):
                for orig, new in zip(g, pg):
                    p[orig] = new
            out.append((tuple(p), partition_sign(p)))
        return out

    R_T, C_T = expand_perm(rows), expand_perm(cols)
    tuples = list(itertools.product(range(dim_r), repeat=k))
    idx_map = {t: i for i, t in enumerate(tuples)}
    M = np.zeros((dim_r**k, dim_r**k))
    for r_p, _ in R_T:
        for c_p, sgn in C_T:
            rc = tuple(r_p[c_p[i]] for i in range(k))
            for i, t in enumerate(tuples):
                M[idx_map[tuple(t[rc[j]] for j in range(k))], i] += sgn
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    return U[:, : int(np.sum(s > 1e-10))]


def build_c7_Nbar_blocks(d: int):
    s2 = 1.0 / math.sqrt(2.0)
    T1 = np.zeros((7, 7))
    T1[0, 0] = 1.0
    T1[1, 1] = T1[6, 1] = T1[2, 2] = T1[5, 2] = T1[3, 3] = T1[4, 3] = s2
    T1[1, 4] = T1[2, 5] = T1[3, 6] = s2
    T1[6, 4] = T1[5, 5] = T1[4, 6] = -s2
    verts = list(itertools.product(range(7), repeat=d))
    nb_idx = np.where([any(x in (2, 3, 4, 5) for x in v) for v in verts])[0]
    T_d = T1
    for _ in range(d - 1):
        T_d = np.kron(T_d, T1)
    T_nb = T_d[nb_idx, :]
    blocks = []
    for m in range(d + 1):
        kE = d - m
        col_idx = np.array(
            [
                sum(c * (7 ** (d - 1 - pos)) for pos, c in enumerate(et + ot))
                for et in itertools.product(range(4), repeat=kE)
                for ot in itertools.product(range(4, 7), repeat=m)
            ],
            dtype=np.int32,
        )
        T_sub = T_nb[:, col_idx]
        for lam in partitions(kE, 4):
            BE = young_idempotent_basis(lam, 4)
            for mu in partitions(m, 3):
                BO = young_idempotent_basis(mu, 3)
                U, s, _ = np.linalg.svd(T_sub @ np.kron(BE, BO), full_matrices=False)
                rank = int(np.sum(s > 1e-10))
                if rank > 0:
                    dH = math.comb(d, m) * irrep_dim_S(lam) * irrep_dim_S(mu)
                    blocks.append((lam, mu, dH, U[:, :rank]))
    return [verts[i] for i in nb_idx], blocks


def solve_theta_Nbar_sym_clarabel(d: int) -> dict:
    nb_verts, blocks = build_c7_Nbar_blocks(d)
    n_nb = len(nb_verts)
    elems = [
        (signs, perm)
        for signs in itertools.product((1, -1), repeat=d)
        for perm in itertools.permutations(range(d))
    ]
    v_to_i = {v: i for i, v in enumerate(nb_verts)}

    def canonical_pair(u, v):
        best = None
        for signs, perm in elems:
            gu = tuple((signs[t] * u[perm[t]]) % 7 for t in range(d))
            gv = tuple((signs[t] * v[perm[t]]) % 7 for t in range(d))
            cand = (gu, gv) if gu <= gv else (gv, gu)
            if best is None or cand < best:
                best = cand
        return best

    u_orbits = {}
    for i, u in enumerate(nb_verts):
        sig = tuple(sorted(min(x, 7 - x) for x in u))
        if sig not in u_orbits:
            u_orbits[sig] = i
    edge_reps = {}
    for i in u_orbits.values():
        u = nb_verts[i]
        for j, v in enumerate(nb_verts):
            if j != i and all((u[t] - v[t]) % 7 in (0, 1, 6) for t in range(d)):
                cpair = canonical_pair(u, v)
                if cpair not in edge_reps:
                    edge_reps[cpair] = (i, j)

    g_perms = np.array(
        [
            [v_to_i[tuple((signs[t] * u[perm[t]]) % 7 for t in range(d))] for u in nb_verts]
            for signs, perm in elems
        ],
        dtype=np.int32,
    )

    # Rescale objective by 1/n_nb so primal and dual magnitudes are O(1)!
    Y_vars = [cp.Variable((U.shape[1], U.shape[1]), symmetric=True) for _, _, _, U in blocks]
    psd_cons = [Y >> 0 for Y in Y_vars]
    tr_con = (sum(cp.trace(Y) for Y in Y_vars) == 1)
    edge_cons = []
    C_edges = []
    A_rows = []
    for (i, j) in edge_reps.values():
        gi, gj = g_perms[:, i], g_perms[:, j]
        C_list = []
        norm_sq = 0.0
        for (_, _, _, U) in blocks:
            C = (1.0 / len(elems)) * (U[gi, :].T @ U[gj, :])
            C = 0.5 * (C + C.T)
            C_list.append(C)
            norm_sq += float(np.sum(C * C))
        scale = math.sqrt(norm_sq)
        C_list = [C / scale for C in C_list]
        C_edges.append(C_list)
        ec = (sum(cp.sum(cp.multiply(C, Y)) for C, Y in zip(C_list, Y_vars)) == 0)
        edge_cons.append(ec)
        vec = []
        for C in C_list:
            iu = np.triu_indices(C.shape[0])
            vv = C[iu].copy()
            vv[iu[0] != iu[1]] *= math.sqrt(2.0)
            vec.append(vv)
        A_rows.append(np.concatenate(vec))
    A_mat = np.array(A_rows)
    sv = np.linalg.svd(A_mat, compute_uv=False)
    constraint_cond = float(sv[0] / sv[-1])

    ones = np.ones(n_nb)
    obj_mats = []
    obj_terms = []
    for (_, _, _, U), Y in zip(blocks, Y_vars):
        s_vec = U.T @ ones
        M = np.outer(s_vec, s_vec) / float(n_nb)
        obj_mats.append(M)
        if np.linalg.norm(s_vec) > 1e-10:
            obj_terms.append(cp.sum(cp.multiply(M, Y)))

    prob = cp.Problem(cp.Maximize(sum(obj_terms)), psd_cons + [tr_con] + edge_cons)
    prob.solve(solver="CLARABEL")

    val = float(prob.value) * n_nb
    lam_tr = float(tr_con.dual_value)
    dual_val = lam_tr * n_nb
    z_e = [float(c.dual_value) for c in edge_cons]
    min_peig = min(float(np.min(np.linalg.eigvalsh(0.5 * (Y.value + Y.value.T)))) for Y in Y_vars)
    min_deig = min(
        float(np.min(np.linalg.eigvalsh(0.5 * (c.dual_value + c.dual_value.T)))) for c in psd_cons
    )
    min_Seig = float("inf")
    for b, (M, Y) in enumerate(zip(obj_mats, Y_vars)):
        S_b = lam_tr * np.eye(Y.shape[0]) - M
        for ze, Ce in zip(z_e, C_edges):
            S_b += ze * Ce[b]
        S_b = 0.5 * (S_b + S_b.T)
        min_Seig = min(min_Seig, float(np.min(np.linalg.eigvalsh(S_b))))
    max_eq = max(abs(float(c.residual)) for c in [tr_con] + edge_cons)
    gap = abs(dual_val - val)

    # Also compute eigenvalue condition number of optimal nonzero spectrum in each block
    all_pos_eigs = []
    for Y in Y_vars:
        ew = np.linalg.eigvalsh(0.5 * (Y.value + Y.value.T))
        all_pos_eigs.extend([float(x) for x in ew if x > 1e-6])
    opt_eig_ratio = (max(all_pos_eigs) / min(all_pos_eigs)) if all_pos_eigs else 0.0

    return {
        "d": d,
        "n_Nbar0": n_nb,
        "n_blocks": len(blocks),
        "block_sizes": [U.shape[1] for _, _, _, U in blocks],
        "n_edge_orbits": len(edge_reps),
        "constraint_matrix_cond": constraint_cond,
        "theta_Nbar0": val,
        "dual_theta_Nbar0": dual_val,
        "one_plus_theta_Nbar0": 1.0 + val,
        "opt_active_eig_ratio": opt_eig_ratio,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": prob.status,
            "min_primal_eig": min_peig,
            "min_dual_eig": min(min_deig, min_Seig),
            "max_eq_residual": max_eq,
            "duality_gap": gap,
        },
    }


def run_sdp_experiments(c7_info: dict) -> dict:
    theta_c7 = c7_info["theta_C7"]
    # d=1 C_7 and C_5
    verts7_1, A7_1 = adj_strong_cycle(7, 1)
    nb7_1 = [i for i, v in enumerate(verts7_1) if any(x in (2, 3, 4, 5) for x in v)]
    d1_nb = solve_theta_dense_clarabel(A7_1[np.ix_(nb7_1, nb7_1)], schrijver=False)

    # d=2 C_7: dense Nbar(0), Schrijver Nbar(0), and all 7 orbits of Nbar(0, u)
    verts7_2, A7_2 = adj_strong_cycle(7, 2)
    idx0 = verts7_2.index((0, 0))
    N0 = {i for i in range(49) if i == idx0 or A7_2[idx0, i]}
    nb7_2 = [i for i in range(49) if i not in N0]
    d2_nb_dense = solve_theta_dense_clarabel(A7_2[np.ix_(nb7_2, nb7_2)], schrijver=False)
    d2_nb_schriv = solve_theta_dense_clarabel(A7_2[np.ix_(nb7_2, nb7_2)], schrijver=True)
    d2_nb_sym = solve_theta_Nbar_sym_clarabel(2)
    assert abs(d2_nb_sym["theta_Nbar0"] - d2_nb_dense["value"]) < 1e-5

    # All 7 H_2-orbits of u in Nbar(0)
    seen = set()
    d2_pair_orbits = []
    for i in nb7_2:
        u = verts7_2[i]
        sig = tuple(sorted(min(x, 7 - x) for x in u))
        if sig not in seen:
            seen.add(sig)
            Nu = {j for j in range(49) if j == i or A7_2[i, j]}
            N0u = [j for j in range(49) if j not in (N0 | Nu)]
            res_t = solve_theta_dense_clarabel(A7_2[np.ix_(N0u, N0u)], schrijver=False)
            res_tp = solve_theta_dense_clarabel(A7_2[np.ix_(N0u, N0u)], schrijver=True)
            d2_pair_orbits.append({
                "orbit_sig": list(sig),
                "rep_u": list(u),
                "n_Nbar0u": len(N0u),
                "frac_deleted": 1.0 - len(N0u) / 49.0,
                "theta_Nbar0u": res_t["value"],
                "two_plus_theta": 2.0 + res_t["value"],
                "theta_prime_Nbar0u": res_tp["value"],
                "two_plus_theta_prime": 2.0 + res_tp["value"],
                "ratio_two_plus_theta_over_theta2": (2.0 + res_t["value"]) / (theta_c7**2),
                "theta_solver_receipt": res_t["solver_receipt"],
            })
    d2_pair_orbits.sort(key=lambda r: r["orbit_sig"])

    # d=3 C_7 symmetry-reduced Nbar(0)
    d3_nb_sym = solve_theta_Nbar_sym_clarabel(3)

    # C_5^2 control: Nbar(0)
    verts5_2, A5_2 = adj_strong_cycle(5, 2)
    i5_0 = verts5_2.index((0, 0))
    N5_0 = {i for i in range(25) if i == i5_0 or A5_2[i5_0, i]}
    nb5_2 = [i for i in range(25) if i not in N5_0]
    c5_d2_nb = solve_theta_dense_clarabel(A5_2[np.ix_(nb5_2, nb5_2)], schrijver=False)

    return {
        "c7_d1_Nbar0": {
            "theta_Nbar0": d1_nb["value"],
            "one_plus_theta_Nbar0": 1.0 + d1_nb["value"],
            "ratio_over_theta_d": (1.0 + d1_nb["value"]) / theta_c7,
            "solver_receipt": d1_nb["solver_receipt"],
        },
        "c7_d2_Nbar0_dense": d2_nb_dense,
        "c7_d2_Nbar0_schrijver": d2_nb_schriv,
        "c7_d2_Nbar0_sym": d2_nb_sym,
        "c7_d2_Nbar0u_all_7_orbits": d2_pair_orbits,
        "c7_d2_max_two_plus_theta": max(r["two_plus_theta"] for r in d2_pair_orbits),
        "c7_d2_max_two_plus_theta_prime": max(r["two_plus_theta_prime"] for r in d2_pair_orbits),
        "c7_d3_Nbar0_sym": d3_nb_sym,
        "c7_d3_ratio_one_plus_theta_Nbar0_over_theta3": d3_nb_sym["one_plus_theta_Nbar0"] / (theta_c7**3),
        "c5_d2_control_Nbar0": {
            "theta_Nbar0": c5_d2_nb["value"],
            "one_plus_theta_Nbar0": 1.0 + c5_d2_nb["value"],
            "ratio_over_5": (1.0 + c5_d2_nb["value"]) / 5.0,
            "solver_receipt": c5_d2_nb["solver_receipt"],
        },
    }


def main():
    c7_info = exact_c7_and_c5_constants()
    k3_blocks = compute_k3_blocks(12)
    k4_blocks = compute_k4_blocks(2, 12)
    sym_break = [verify_trivial_stabilizer_independent_set(d) for d in range(2, 13)]
    lasserre = compute_lasserre_scaling(2, 12)
    cond_thresholds = compute_conditioning_thresholds(c7_info, sym_break)
    sdp = run_sdp_experiments(c7_info)

    # Exact float64 precision collapse thresholds on r*d
    log10_tbar = math.log10(c7_info["theta_C7bar"])
    scale_thresholds = {
        "log10_theta_C7bar": log10_tbar,
        "rd_for_1e6_danger_zone": 6.0 / log10_tbar,
        "rd_for_1e10_residual_loss": 10.0 / log10_tbar,
        "rd_for_1e16_float64_collapse": 16.0 / log10_tbar,
    }

    output = {
        "agent": "r2_p1g3_w1",
        "pod": "pod1_transplant",
        "subteam": "g3_growing_level_algebra",
        "title": "Exact symmetry-reduced block sizes, conditioning loss, and spectral scaling of growing-level k(d)=ceil(c log d) Terwilliger/Lasserre relaxations on C_7^d (d=2..12)",
        "verdict": {
            "breaks_bucket27_volume_wall": False,
            "core_theorem": (
                "Double-exponential gap: growing level k(d)=ceil(c ln d) collapses symmetry completely "
                "(trivial pointwise stabilizer |H_d(S)|=1 at k >= 3+ceil(log_7(2d+1)), and Lasserre trivial "
                "irrep block size exp((c ln 7 - 1) d ln d) for c > c* = 1/ln(7) = 0.513898), "
                "while breaking Bucket 27's volume-deletion fraction wall k*(3/7)^d = Omega(1) requires "
                "k(d) = Omega((7/3)^d) = Omega(2.333333^d). Moreover, float64 moment-matrix scale disparity "
                "theta(Cbar_7)^{r*d} = 2.109916^{r*d} crosses 1e6 at rd=18.50 and exhausts all 53 float64 bits "
                "at rd=49.34."
            ),
            "bucket27_proof_gap_note": (
                "Lower-bounding theta(G - union N[v]) bounds s + max_S theta(G - union N[v]) from below, "
                "which is an UPPER bound on theta_{s+2}(G), NOT directly a feasible pseudo-moment lower bound "
                "on theta_{s+2}(G). At d=3, global PSD coupling gives theta_3=35.127881 (Bucket 27), strictly "
                "below 1+theta(Nbar(0)) = " + f"{sdp['c7_d3_Nbar0_sym']['one_plus_theta_Nbar0']:.6f}."
            ),
        },
        "exact_constants": c7_info,
        "float64_scale_thresholds": scale_thresholds,
        "k3_terwilliger_Hd_blocks_d1_to_d12": k3_blocks,
        "k4_terwilliger_blocks_d2_to_d12": k4_blocks,
        "explicit_trivial_stabilizer_sets_d2_to_d12": sym_break,
        "lasserre_Gamma_d_scaling_d2_to_d12": lasserre,
        "conditioning_loss_thresholds_d2_to_d12": cond_thresholds,
        "clarabel_sdp_experiments": sdp,
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n")

    # Concise stdout summary
    print(f"Wrote {out_path}")
    print(f"theta(C_7)={c7_info['theta_C7']:.12f}, theta(Cbar_7)={c7_info['theta_C7bar']:.12f}, q_N={c7_info['q_N']:.12f}")
    print(f"Lasserre phase transition c* = 1/ln(7) = {lasserre['c_star_triv_1_over_ln7']:.9f} (RMS: {lasserre['c_star_rms_1_over_2ln7']:.9f})")
    print(f"Float64 scale thresholds (rd): 1e6->{scale_thresholds['rd_for_1e6_danger_zone']:.2f}, "
          f"1e10->{scale_thresholds['rd_for_1e10_residual_loss']:.2f}, "
          f"1e16->{scale_thresholds['rd_for_1e16_float64_collapse']:.2f}")
    print(f"d=1 1+theta(Nbar0) = {sdp['c7_d1_Nbar0']['one_plus_theta_Nbar0']:.6f} ({sdp['c7_d1_Nbar0']['solver_receipt']['status']})")
    print(f"d=2 1+theta(Nbar0) = {1+sdp['c7_d2_Nbar0_dense']['value']:.6f} (sym: {sdp['c7_d2_Nbar0_sym']['one_plus_theta_Nbar0']:.6f}, "
          f"status={sdp['c7_d2_Nbar0_sym']['solver_receipt']['status']}, gap={sdp['c7_d2_Nbar0_sym']['solver_receipt']['duality_gap']:.2e})")
    print(f"d=2 max(2+theta(Nbar0u))={sdp['c7_d2_max_two_plus_theta']:.6f}, max(2+theta'(Nbar0u))={sdp['c7_d2_max_two_plus_theta_prime']:.6f}")
    print(f"d=3 1+theta(Nbar0) = {sdp['c7_d3_Nbar0_sym']['one_plus_theta_Nbar0']:.6f} "
          f"(ratio={sdp['c7_d3_ratio_one_plus_theta_Nbar0_over_theta3']:.6f}, "
          f"status={sdp['c7_d3_Nbar0_sym']['solver_receipt']['status']}, "
          f"min_dual_eig={sdp['c7_d3_Nbar0_sym']['solver_receipt']['min_dual_eig']:.2e}, "
          f"max_eq={sdp['c7_d3_Nbar0_sym']['solver_receipt']['max_eq_residual']:.2e}, "
          f"gap={sdp['c7_d3_Nbar0_sym']['solver_receipt']['duality_gap']:.2e})")
    print(f"C5 d=2 control: 1+theta(Nbar0) = {sdp['c5_d2_control_Nbar0']['one_plus_theta_Nbar0']:.6f} ({sdp['c5_d2_control_Nbar0']['solver_receipt']['status']})")


if __name__ == "__main__":
    main()
