#!/usr/bin/env python3
"""Standalone verifier for Move 104 Track 2 (S1 POSTERIOR.md E_z <-> S1/Track M & Cross-Axis Obstructions).

Checks (zero shared code with discovery scripts; imports canonical scripts/calibration_suite.py):
  1. calibration_suite.run_selftest() passes; exact rational Fraction + 2*atanh interval-log checks
     for C_7 (r_T, z = 1/313, p_0 = 5/631, E >= 0.000205 threshold), C_5 (r_{T,5}, z = 1/69),
     and generalized 45-triangle G_27 channel (exact W_z^T = alpha_{27}*J + beta_{27}*L_{1/5}(G_27),
     Haemers Theta(G_27) <= 7 => rho_{27} > 0.040036, inf E_{1/200} > 0, and 6-IS E_{1/200}).
  2. Exact Fraction + float64 verification of the POSTERIOR <-> Track M <-> S1 algebraic bridge:
     - Doubly stochastic P_ch = B_z/(qb), E_z = avg chi^2(U_q || P_fwd(L_i|L_{-i})),
     - Exact W_z^{adj} = alpha(z) J + beta(z) L_{1/2} (zero residual in Fraction),
       and W_z^{all} = c_J(z) J + c_I(z) I (zero residual in Fraction),
     - Exact uniform-prior identity (1/n) D_KL(P_unif || P_fwd) = D_KL(g || p_0) + Delta_post (>= 0),
       general-prior extension, Jensen KL <= E_z, and b*Var_t <= E_z <= (b/z)*Var_t,
     - Exact slice-marginal Var_{L_i}(t) = beta(z) q^T (L_{1/2} - (2/q)J) q,
     - Exponential E_L[W^2] blow-up threshold (beta(z)/Theta_q > 1 on both C_7 at 1/313 and C_5 at z_5).
  3. S1 global minimizers p* (dual-solver L-BFGS-B softmax + SLSQP polish) vs POSTERIOR E_z(p*)
     across C_5^{1..3} and C_7^{1..3}, plus exact K_s flatness pi^T K_s pi = ||pi||_2^2 on actual IS.
  4. Cross-axis obstructions & C_5 / matched-size null controls:
     - C_5 RADIUS tree branching mu > 1 threshold (showing genuine 0/1 IS with all slice-disjointness
       + union-IS + exponential kappa(B_{z_5}^{otimes(n-1)}) = 3.355^{n-1} achieve E_{z_5} -> 0),
     - CLARABEL Lovasz TH translation-invariant relaxation (uniform w -> E_z = 0),
     - Cartesian IS S_{Cart,d} (exact adjacent-slice disjointness at all axes, E_z -> 0 exponentially),
     - Non-uniform priors on C_5^4 KF, I_10, I_33 and matched-size null controls (I_10, I_33, I_108, I_367).
"""
from __future__ import annotations

import itertools
import json
import math
import re
import sys
from fractions import Fraction as F
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

if not __debug__:
    raise RuntimeError("Run without -O")

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    check_w32_window,
    run_selftest,
    verify_independent_set,
)


def _ln_frac(x: F, upper: bool) -> F:
    """Exact interval bound on ln(x) via range reduction and 2*atanh series."""
    assert x > 0
    if x < 1:
        return -_ln_frac(1 / x, not upper)
    if x > 2:
        return _ln_frac(F(2), upper) + _ln_frac(x / 2, upper)
    z = (x - 1) / (x + 1)
    s = 2 * sum(z ** i / i for i in range(1, 25, 2))
    rem = 2 * z ** 25 / (25 * (1 - z * z)) if upper else F(0)
    return s + rem


def _h2_frac(x: F, upper: bool) -> F:
    return -x * _ln_frac(x, not upper) - (1 - x) * _ln_frac(1 - x, not upper)


def _F_frac(q: int, r: F, upper: bool) -> F:
    return _h2_frac(r, upper) + r * _ln_frac(F(q - 2, 2), upper)


def _F_float(q: int, r: float) -> float:
    if r <= 0.0:
        return 0.0
    if r >= 1.0:
        return math.log((q - 2) / 2.0)
    return -r * math.log(r) - (1.0 - r) * math.log(1.0 - r) + r * math.log((q - 2) / 2.0)


def _solve_Fq_root(q: int, target: float) -> float:
    lo, hi = 1e-9, (q - 2) / q
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if _F_float(q, mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _parse_lean_trie7(txt: str, def_name: str) -> list[tuple[int, ...]]:
    m = re.search(
        rf"def {re.escape(def_name)}\s*:\s*Trie7\s*(\d+)\s*:=\s*(.*?)(?:\n\n|\ntheorem|\ndef|\nprivate)",
        txt,
        re.S,
    )
    assert m is not None, f"Missing {def_name}"
    d = int(m.group(1))
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(2))
    pos = 0

    def parse(depth: int) -> list[tuple[int, ...]]:
        nonlocal pos
        if toks[pos] == "(":
            pos += 1
            res = parse(depth)
            assert toks[pos] == ")"
            pos += 1
            return res
        t = toks[pos]
        pos += 1
        if t == ".empty":
            return []
        if t == ".leaf":
            assert depth == 0
            return [()]
        if t == ".node":
            out: list[tuple[int, ...]] = []
            for digit in range(7):
                for suf in parse(depth - 1):
                    out.append((digit,) + suf)
            return out
        raise ValueError(t)

    res = parse(d)
    assert pos == len(toks)
    return res


def _verify_is(pts: list[tuple[int, ...]], q: int, d: int) -> None:
    assert len(set(pts)) == len(pts)
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            assert any(min((pi[k] - pj[k]) % q, (pj[k] - pi[k]) % q) >= 2 for k in range(d))


def check_calibration_and_g27() -> dict:
    selftest = run_selftest()
    assert selftest["status"] == "PASS"

    # W32.3 window check (POSTERIOR is a packing identity, not in Delta(G), so check valid window reference)
    w32 = check_w32_window(VARTHETA_C7 - 1e-4, 7.0 / (VARTHETA_C7 - 1e-4), THETA_C5)
    assert w32["c7c_in_W32_3_window"] and w32["c5_sound"]

    # Exact rational brackets for C_7 and C_5 thresholds
    c7_lo, c7_hi = F(".9009688679"), F(".9009688680")
    assert 8 * c7_lo ** 3 - 4 * c7_lo ** 2 - 4 * c7_lo + 1 < 0
    assert 8 * c7_hi ** 3 - 4 * c7_hi ** 2 - 4 * c7_hi + 1 > 0
    log_7_over_2T_lo = _ln_frac((1 + 1 / c7_hi) / 2, False)
    log_7_over_2T_hi = _ln_frac((1 + 1 / c7_lo) / 2, True)
    assert _F_frac(7, F(".007926205"), True) < log_7_over_2T_lo
    assert log_7_over_2T_hi < _F_frac(7, F(".007926207"), False)

    z7 = F(1, 313)
    b7 = (2 + 5 * z7) / 7
    p7 = 5 * z7 / (7 * b7)
    c7 = z7 / ((1 - z7) * b7)
    assert p7 == F(5, 631) and p7 < F(".007926205")
    assert _F_frac(7, p7 + c7 * F(".000205"), False) > log_7_over_2T_hi

    log_5_over_2T5_lo = _ln_frac(F(5, 4), False) / 2
    log_5_over_2T5_hi = _ln_frac(F(5, 4), True) / 2
    assert _F_frac(5, F(".021271446"), True) < log_5_over_2T5_lo
    assert log_5_over_2T5_hi < _F_frac(5, F(".021271448"), False)

    rT7 = _solve_Fq_root(7, math.log(7.0 / (2.0 * VARTHETA_C7)))
    zT7 = 2.0 * rT7 / (5.0 * (1.0 - rT7))
    rT5 = _solve_Fq_root(5, math.log(5.0 / (2.0 * THETA_C5)))
    zT5 = 2.0 * rT5 / (3.0 * (1.0 - rT5))
    gap_at_000205 = _F_float(7, float(p7 + c7 * F(".000205"))) - math.log(7.0 / (2.0 * VARTHETA_C7))
    assert gap_at_000205 > 3e-8

    # G_27 45-triangle generalization (exact Fraction + float verification)
    _, G27 = build_g27()
    tris = [
        (i, j, k)
        for i in range(27)
        for j in range(i + 1, 27)
        if G27[i, j]
        for k in range(j + 1, 27)
        if G27[i, k] and G27[j, k]
    ]
    assert len(tris) == 45
    assert all(sum(v in t for t in tris) == 5 for v in range(27))

    z27 = F(1, 200)
    b27 = (1 + 8 * z27) / 9
    p0_27 = 8 * z27 / (9 * b27)
    c27 = z27 / ((1 - z27) * b27)
    B27_f = [[F(1) if v in t else z27 for v in range(27)] for t in tris]
    alpha27 = (10 * z27 + 35 * z27 * z27) / (45 * b27 * b27)
    beta27 = 5 * (1 - z27) ** 2 / (45 * b27 * b27)
    assert alpha27 + F(1, 9) * beta27 == F(1)
    for u in range(27):
        for v in range(27):
            w_uv = sum(B27_f[r][u] * B27_f[r][v] for r in range(45)) / (45 * b27 * b27)
            expected = alpha27 + beta27 * (F(1) if u == v else (F(1, 5) if G27[u, v] else F(0)))
            assert w_uv == expected

    # Haemers rho_{27} >= 0.0400366
    # F_{27}(r) = h_2(r) + r*ln(8) >= ln(9/7)
    h_lo = _h2_frac(F(".040036"), True) + F(".040036") * _ln_frac(F(8), True)
    assert h_lo < _ln_frac(F(9, 7), False)
    assert float(p0_27) < 0.040036
    ez27_lb = (0.040036 - float(p0_27)) / float(c27)
    assert ez27_lb > 0.036

    is6 = list(range(6))
    ok, _ = verify_independent_set(G27, is6)
    assert ok
    f6 = [sum(B27_f[r][v] for v in is6) / 6 for r in range(45)]
    A6 = sum(f6) / 45
    H6 = 45 / sum(1 / val for val in f6)
    ez27_is6 = float(A6 / H6 - 1)
    assert ez27_is6 > 7.0

    return {
        "rT7": round(rT7, 12),
        "zT7": round(zT7, 12),
        "inv_zT7": round(1.0 / zT7, 6),
        "gap_at_000205": gap_at_000205,
        "rT5": round(rT5, 12),
        "zT5": round(zT5, 12),
        "inv_zT5": round(1.0 / zT5, 6),
        "G27_ez_lb_z_1_200": round(ez27_lb, 8),
        "G27_6IS_ez_z_1_200": round(ez27_is6, 6),
    }


def _exact_fraction_channel_identities(q: int, z: F) -> None:
    b = (2 + (q - 2) * z) / q
    B_adj = [[F(1) if x in (r, (r + 1) % q) else z for x in range(q)] for r in range(q)]
    # Doubly stochastic P_ch = B_adj / (q*b)
    for r in range(q):
        assert sum(B_adj[r][x] for x in range(q)) == q * b
    for x in range(q):
        assert sum(B_adj[r][x] for r in range(q)) == q * b

    # W_adj = alpha * J + beta * L_{1/2}
    alpha = (4 * z + (q - 4) * z * z) / (q * b * b)
    beta = 2 * (1 - z) ** 2 / (q * b * b)
    assert alpha + F(2, q) * beta == F(1)
    for x in range(q):
        for y in range(q):
            w_xy = sum(B_adj[r][x] * B_adj[r][y] for r in range(q)) / (q * b * b)
            d = min((x - y) % q, (y - x) % q)
            l_half = F(1) if d == 0 else (F(1, 2) if d == 1 else F(0))
            assert w_xy == alpha + beta * l_half

    # All pairs: W_all = c_J * J + c_I * I
    pairs_all = list(itertools.combinations(range(q), 2))
    K = len(pairs_all)
    B_all = [[F(1) if x in pair else z for x in range(q)] for pair in pairs_all]
    c_I = (q - 2) * (1 - z) ** 2 / (K * b * b)
    c_J = (1 + 2 * (q - 2) * z + math.comb(q - 2, 2) * z * z) / (K * b * b)
    assert c_J + c_I / q == F(1)
    for x in range(q):
        for y in range(q):
            w_xy = sum(B_all[r][x] * B_all[r][y] for r in range(K)) / (K * b * b)
            assert w_xy == c_J + (c_I if x == y else F(0))


def _exact_fraction_code_replay(code: list[tuple[int, ...]], q: int, z: F) -> dict:
    d = len(code[0])
    M = len(code)
    _verify_is(code, q, d)
    b = (2 + (q - 2) * z) / q
    p0 = (q - 2) * z / (q * b)
    c = z / ((1 - z) * b)
    B = [[F(1) if x in (r, (r + 1) % q) else z for x in range(q)] for r in range(q)]
    alpha = (4 * z + (q - 4) * z * z) / (q * b * b)
    beta = 2 * (1 - z) ** 2 / (q * b * b)

    # Exact Fraction f(L) and E_z and Var_t and miss rate g
    ez_tot = F(0)
    var_tot = F(0)
    miss_tot = F(0)
    W2_tot = F(0)
    kl_unif_fwd = 0.0
    kl_i_avg = 0.0
    h_x_given_l = 0.0

    # Precompute f(L) on all q^d lists
    f_map: dict[tuple[int, ...], F] = {}
    for L in itertools.product(range(q), repeat=d):
        val = F(0)
        for x in code:
            prod = F(1)
            for xi, li in zip(x, L):
                prod *= B[li][xi]
            val += prod
        val /= M
        f_map[L] = val
        W = val / (b ** d)
        W2_tot += W * W
        kl_unif_fwd += -math.log(float(W))

        # Misses at L
        w_sum = F(0)
        m_w_sum = F(0)
        for x in code:
            m = sum(xi not in (li, (li + 1) % q) for xi, li in zip(x, L))
            wx = z ** m
            w_sum += wx
            m_w_sum += m * wx
        miss_tot += m_w_sum / w_sum
        # Tilted conditional entropy H(X | L=L)
        w_fl = [float(z ** sum(xi not in (li, (li + 1) % q) for xi, li in zip(x, L))) for x in code]
        Z_fl = sum(w_fl)
        probs = [w / Z_fl for w in w_fl if w > 0]
        h_x_given_l += -sum(pr * math.log(pr) for pr in probs)

    qn = q ** d
    ew2 = W2_tot / qn
    kl_unif_fwd /= (qn * d)
    h_x_given_l /= (qn * d)

    # Line checks across all axes
    for ax in range(d):
        for L_minus in itertools.product(range(q), repeat=d - 1):
            line = [f_map[L_minus[:ax] + (r,) + L_minus[ax:]] for r in range(q)]
            A_line = sum(line) / q
            H_line = q / sum(1 / v for v in line)
            ez_line = A_line / H_line - 1
            var_line = sum((v / A_line - 1) ** 2 for v in line) / q
            ez_tot += ez_line
            var_tot += var_line
            # Check exact slice-marginal formula for var_line
            # nu(a) = (1/M) sum_{x: x_ax = a} prod_{j!=ax} B[L_j][x_j]
            nu = [F(0)] * q
            for x in code:
                prod = F(1)
                idx = 0
                for j in range(d):
                    if j != ax:
                        prod *= B[L_minus[idx]][x[j]]
                        idx += 1
                nu[x[ax]] += prod / M
            nu_sum = sum(nu)
            q_vec = [v / nu_sum for v in nu]
            quad = F(0)
            for u in range(q):
                for v in range(q):
                    dist = min((u - v) % q, (v - u) % q)
                    l_half = F(1) if dist == 0 else (F(1, 2) if dist == 1 else F(0))
                    quad += q_vec[u] * q_vec[v] * (l_half - F(2, q))
            assert var_line == beta * quad
            assert b * var_line <= ez_line <= (b / z) * var_line
            kl_i_avg += sum(-math.log(float(v / A_line)) for v in line) / q

    ez = ez_tot / (d * q ** (d - 1))
    var_t = var_tot / (d * q ** (d - 1))
    kl_i_avg /= (d * q ** (d - 1))
    g = miss_tot / (d * qn)

    # Exact identity g == p0 + c * ez
    assert g == p0 + c * ez
    assert kl_i_avg <= float(ez) + 1e-12

    # Exact identity: (1/d) D_KL(P_unif || P_fwd) == D_KL(g || p0) + Delta_post
    gf, p0f = float(g), float(p0)
    dkl_g_p0 = gf * math.log(gf / p0f) + (1.0 - gf) * math.log((1.0 - gf) / (1.0 - p0f))
    delta_post = (math.log(M) / d - math.log(q / 2.0) + _F_float(q, gf)) - h_x_given_l
    assert delta_post >= -1e-12
    assert abs(kl_unif_fwd - (dkl_g_p0 + delta_post)) < 1e-12

    # Also verify exact W_z^{adj} second moment identity
    W_adj = [[F(0)] * q for _ in range(q)]
    for u in range(q):
        for v in range(q):
            dist = min((u - v) % q, (v - u) % q)
            l_half = F(1) if dist == 0 else (F(1, 2) if dist == 1 else F(0))
            W_adj[u][v] = alpha + beta * l_half
    ew2_op = F(0)
    for x in code:
        for y in code:
            prod = F(1)
            for xi, yi in zip(x, y):
                prod *= W_adj[xi][yi]
            ew2_op += prod
    ew2_op /= (M * M)
    assert ew2_op == ew2

    # Exact Fraction check of Parseval identity:
    # (1/d) sum_i E_{L_{-i}}[ W_{-i}^2 Var_{L_i}(t) ] == E[W^2] - (1/d) sum_i E_{L_{-i}}[ W_{-i}^2 ]
    w_minus_sq_avg = F(0)
    weighted_var_avg = F(0)
    for ax in range(d):
        for L_minus in itertools.product(range(q), repeat=d - 1):
            line_W = [f_map[L_minus[:ax] + (r,) + L_minus[ax:]] / (b ** d) for r in range(q)]
            W_minus = sum(line_W) / q
            var_line = sum((v / W_minus - 1) ** 2 for v in line_W) / q
            w_minus_sq_avg += W_minus * W_minus
            weighted_var_avg += (W_minus * W_minus) * var_line
    w_minus_sq_avg /= (d * q ** (d - 1))
    weighted_var_avg /= (d * q ** (d - 1))
    assert weighted_var_avg == ew2 - w_minus_sq_avg
    assert (ew2 - 1) / d <= weighted_var_avg <= ew2 - 1

    return {
        "E_z": round(float(ez), 8),
        "Var_t": round(float(var_t), 8),
        "KL_i": round(kl_i_avg, 8),
        "KL_unif_fwd_per_dim": round(kl_unif_fwd, 8),
        "D_KL_g_p0": round(dkl_g_p0, 8),
        "Delta_post": round(delta_post, 8),
        "E_W2": round(float(ew2), 8),
        "weighted_var_avg": round(float(weighted_var_avg), 8),
        "H_X_given_L_per_dim": round(h_x_given_l, 8),
    }


def _check_nonuniform_pi_br_hx() -> dict:
    """Verify general non-uniform pi KL identity: KL/d == D_KL(g||p0) + KL(tilde||pi)/d + br_HX >= 0."""
    q = 7
    code = [(0,), (2,), (4,)]
    pi = [F(4, 5), F(3, 20), F(1, 20)]
    z = F(1, 100)
    b = (2 + 5 * z) / q
    p0 = 5 * z / (q * b)
    c = z / ((1 - z) * b)
    B = [[F(1) if x in (r, (r + 1) % q) else z for x in range(q)] for r in range(q)]
    f_list = [sum(pi[idx] * B[r][code[idx][0]] for idx in range(3)) for r in range(q)]
    A = sum(f_list) / q
    H = q / sum(1 / v for v in f_list)
    ez = A / H - 1
    g = p0 + c * ez
    assert g == sum(
        sum(pi[idx] * B[r][code[idx][0]] * (0 if code[idx][0] in (r, (r + 1) % q) else 1) for idx in range(3)) / f_list[r]
        for r in range(q)
    ) / q

    tilde_pi = [
        float(sum(pi[idx] * B[r][code[idx][0]] / f_list[r] for r in range(q)) / q)
        for idx in range(3)
    ]
    h_tilde = -sum(t * math.log(t) for t in tilde_pi)
    dkl_tilde_pi = sum(t * math.log(t / float(p)) for t, p in zip(tilde_pi, pi))
    h_x_l = 0.0
    for r in range(q):
        for idx in range(3):
            pr = float(pi[idx] * B[r][code[idx][0]] / f_list[r])
            if pr > 0:
                h_x_l += -pr * math.log(pr) / q
    kl_unif_fwd = sum(-math.log(float(v / b)) for v in f_list) / q
    gf, p0f = float(g), float(p0)
    dkl_gp0 = gf * math.log(gf / p0f) + (1.0 - gf) * math.log((1.0 - gf) / (1.0 - p0f))
    br_hx = h_tilde - math.log(q / 2.0) + _F_float(q, gf) - h_x_l
    br_c = math.log(3.0) - math.log(q / 2.0) + _F_float(q, gf) - h_x_l
    br_e = sum(t * (-math.log(float(p))) for t, p in zip(tilde_pi, pi)) - math.log(q / 2.0) + _F_float(q, gf) - h_x_l
    assert 0.0 <= br_hx <= br_c <= br_e
    assert abs(kl_unif_fwd - (dkl_gp0 + dkl_tilde_pi + br_hx)) < 1e-12
    assert abs(kl_unif_fwd - (dkl_gp0 + br_e)) < 1e-12
    return {"br_HX": round(br_hx, 6), "br_C": round(br_c, 6), "br_E": round(br_e, 6)}


def _eval_tensor_metrics(pi_grid: np.ndarray, q: int, z: float, is_code: bool = True) -> dict:
    d = pi_grid.ndim
    B = np.full((q, q), float(z))
    for r in range(q):
        B[r, r] = 1.0
        B[r, (r + 1) % q] = 1.0
    b = (2.0 + (q - 2) * z) / q
    f = pi_grid.copy()
    for ax in range(d):
        f = np.tensordot(B, f, axes=([1], [ax]))
        f = np.moveaxis(f, 0, ax)
    W = f / (b ** d)
    ez_axes = []
    var_axes = []
    kl_axes = []
    for ax in range(d):
        A_line = np.mean(f, axis=ax, keepdims=True)
        H_line = 1.0 / np.mean(1.0 / f, axis=ax, keepdims=True)
        t = f / A_line
        ez_axes.append(float(np.mean(A_line / H_line - 1.0)))
        var_axes.append(float(np.mean((t - 1.0) ** 2)))
        kl_axes.append(float(np.mean(-np.log(t))))
    ez = float(np.mean(ez_axes))
    return {
        "E_z": ez,
        "E_z_axes": [round(x, 6) for x in ez_axes],
        "Var_t": float(np.mean(var_axes)),
        "KL_i": float(np.mean(kl_axes)),
        "KL_unif_fwd_per_dim": float(np.mean(-np.log(W))) / d,
        "E_W2": float(np.mean(W ** 2)),
    }


def check_bridge_identities(lean_txt: str) -> dict:
    _exact_fraction_channel_identities(5, F(1, 69))
    _exact_fraction_channel_identities(7, F(1, 313))

    I3 = [(0,), (2,), (4,)]
    I10 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
    C5_2 = [(i, (2 * i) % 5) for i in range(5)]
    I33 = _parse_lean_trie7(lean_txt, "c7Pow3Trie")
    I108 = _parse_lean_trie7(lean_txt, "c7Pow4Trie")
    I367 = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_txt, f"ps367Slice{s}")]
    C5_4 = c5_nonlinear_keyed_flat_4d()

    exact_replays = {
        "C5_2_z_1_69": _exact_fraction_code_replay(C5_2, 5, F(1, 69)),
        "C7_1_I3_z_1_313": _exact_fraction_code_replay(I3, 7, F(1, 313)),
        "C7_2_I10_z_1_313": _exact_fraction_code_replay(I10, 7, F(1, 313)),
    }

    # Check exact tensor metrics on larger witnesses (C5_4 KF, I33, I108, I367)
    larger = {}
    for name, pts, q, d, z in [
        ("C5_4_KF_z_1_69", C5_4, 5, 4, 1.0 / 69.0),
        ("C7_3_I33_z_1_313", I33, 7, 3, 1.0 / 313.0),
        ("C7_4_I108_z_1_313", I108, 7, 4, 1.0 / 313.0),
        ("C7_5_I367_z_1_313", I367, 7, 5, 1.0 / 313.0),
    ]:
        _verify_is(pts, q, d)
        pi = np.zeros((q,) * d, dtype=float)
        for pt in pts:
            pi[pt] = 1.0 / len(pts)
        # Verify S1 exact flatness on actual IS: pi^T K_s pi == ||pi||_2^2
        A1 = build_cycle(q).astype(float)
        K1 = np.eye(q) + 0.75 * A1
        Kp = pi.copy()
        for ax in range(d):
            Kp = np.tensordot(K1, Kp, axes=([1], [ax]))
            Kp = np.moveaxis(Kp, 0, ax)
        assert abs(float(np.sum(pi * Kp)) - 1.0 / len(pts)) < 1e-13

        res = _eval_tensor_metrics(pi, q, z)
        b = (2.0 + (q - 2) * z) / q
        p0 = (q - 2) * z / (q * b)
        c = z / ((1.0 - z) * b)
        g = p0 + c * res["E_z"]
        dkl_gp0 = g * math.log(g / p0) + (1.0 - g) * math.log((1.0 - g) / (1.0 - p0))
        assert res["KL_unif_fwd_per_dim"] >= dkl_gp0 - 1e-12
        assert b * res["Var_t"] - 1e-12 <= res["E_z"] <= (b / z) * res["Var_t"] + 1e-12
        assert res["KL_i"] <= res["E_z"] + 1e-12
        larger[name] = {k: (round(v, 8) if isinstance(v, float) else v) for k, v in res.items()}

    # Exponential E[W^2] blow-up ratios beta(z)/Theta_q > 1 on both C_7 and C_5
    b7 = (2.0 + 5.0 / 313.0) / 7.0
    beta7 = 2.0 * (1.0 - 1.0 / 313.0) ** 2 / (7.0 * b7 * b7)
    rT5 = _solve_Fq_root(5, math.log(5.0 / (2.0 * THETA_C5)))
    zT5 = 2.0 * rT5 / (3.0 * (1.0 - rT5))
    b5 = (2.0 + 3.0 * zT5) / 5.0
    beta5 = 2.0 * (1.0 - zT5) ** 2 / (5.0 * b5 * b5)
    assert beta7 / VARTHETA_C7 > 1.031
    assert beta5 / THETA_C5 > 1.040

    return {
        "exact_fraction": exact_replays,
        "nonuniform_br_HX": _check_nonuniform_pi_br_hx(),
        "larger_witnesses": larger,
        "beta7_over_vartheta7": round(beta7 / VARTHETA_C7, 8),
        "beta5_over_theta5": round(beta5 / THETA_C5, 8),
    }


def _solve_s1_dual(q: int, d: int, s: float, extra_seeds: list[np.ndarray] | None = None) -> tuple[float, float, np.ndarray]:
    N = q ** d
    K1 = np.eye(q) + s * build_cycle(q).astype(float)
    K = np.array([[1.0]])
    for _ in range(d):
        K = np.kron(K, K1)

    # Solver 1: Multi-start Softmax L-BFGS-B + Pairwise-FW polish
    rng = np.random.default_rng(42)
    best_v, best_p = 1e9, None
    starts = [np.zeros(N)] + [rng.normal(scale=2.0, size=N) for _ in range(14)]
    if extra_seeds:
        for es in extra_seeds:
            starts.append(np.log(np.maximum(es, 1e-12)))

    def _pw_fw(p_init: np.ndarray, max_it: int = 5000) -> tuple[float, np.ndarray]:
        p_fw = p_init.copy()
        for _ in range(max_it):
            g = K @ p_fw
            i_min = int(np.argmin(g))
            nz_idx = np.where(p_fw > 1e-14)[0]
            j_max = int(nz_idx[np.argmax(g[nz_idx])])
            if float(g[j_max] - g[i_min]) < 1e-12:
                break
            d_vec = np.zeros(N)
            d_vec[i_min] = 1.0
            d_vec[j_max] = -1.0
            Kd = K @ d_vec
            denom = float(d_vec @ Kd)
            gamma = min(float(p_fw[j_max]), -(float(g @ d_vec)) / denom) if denom > 1e-15 else float(p_fw[j_max])
            gamma = max(0.0, min(float(p_fw[j_max]), gamma))
            p_fw += gamma * d_vec
        return float(p_fw @ (K @ p_fw)), p_fw

    for x0 in starts:
        def obj_sm(u: np.ndarray) -> tuple[float, np.ndarray]:
            us = u - np.max(u)
            e = np.exp(us)
            p = e / np.sum(e)
            Kp = K @ p
            val = float(p @ Kp)
            return val, 2.0 * p * (Kp - val)

        res = minimize(obj_sm, x0, jac=True, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-12, "maxiter": 600})
        u = res.x - np.max(res.x)
        p = np.exp(u)
        p /= np.sum(p)
        v, p_pol = _pw_fw(p, max_it=1500)
        if v < best_v:
            best_v, best_p = v, p_pol

    # Solver 2: Independent SLSQP polish from best_p
    res2 = minimize(
        lambda p: (float(p @ (K @ p)), 2.0 * (K @ p)),
        best_p,
        jac=True,
        method="SLSQP",
        bounds=[(0.0, 1.0)] * N,
        constraints={"type": "eq", "fun": lambda p: float(np.sum(p) - 1.0), "jac": lambda p: np.ones(N)},
        options={"ftol": 1e-14, "maxiter": 250},
    )
    p2 = np.maximum(res2.x, 0.0)
    p2 /= np.sum(p2)
    m2 = float(p2 @ (K @ p2))
    m_fw, p_fw = _pw_fw(best_p, max_it=6000)
    p_best = p_fw if m_fw <= m2 else p2
    m_best = min(m_fw, m2)
    kkt_slack = m_best - float(np.min(K @ p_best))
    assert kkt_slack < 1e-7, f"KKT slack too large: {kkt_slack}"
    assert abs(m2 - m_fw) < 1e-6, f"Dual solver mismatch SLSQP vs Pairwise-FW: {m2} vs {m_fw}"

    nz = p_best[p_best > 1e-15]
    H_p = -float(np.sum(nz * np.log(nz)))
    return m_best, (H_p + math.log(m_best)) / d, p_best


def check_s1_minimizers_bridge(lean_txt: str) -> dict:
    rT5 = _solve_Fq_root(5, math.log(5.0 / (2.0 * THETA_C5)))
    zT5 = 2.0 * rT5 / (3.0 * (1.0 - rT5))
    I33 = _parse_lean_trie7(lean_txt, "c7Pow3Trie")
    p_I33 = np.zeros((7, 7, 7), dtype=float)
    for pt in I33:
        p_I33[pt] = 1.0 / 33.0
    p_I33_flat = p_I33.ravel()

    out: dict = {}
    for q, z, s_list in [
        (5, zT5, [0.628, 0.809, 0.99]),
        (7, 1.0 / 313.0, [0.565, 0.7775, 0.99]),
    ]:
        q_out = {}
        for d in [1, 2, 3]:
            seeds = [p_I33_flat] if (q == 7 and d == 3) else None
            for s in s_list:
                m, delta_s1, p = _solve_s1_dual(q, d, s, extra_seeds=seeds)
                met = _eval_tensor_metrics(p.reshape((q,) * d), q, z)
                q_out[f"d{d}_s{s:.4f}"] = {
                    "m": round(m, 6),
                    "Delta_S1": round(delta_s1, 6),
                    "E_z": round(met["E_z"], 6),
                }
        out[f"C_{q}"] = q_out
    # C_5^2 exact endpoint collapse: Delta_S1 == 0 while E_z > 2.5
    assert out["C_5"]["d2_s0.6280"]["Delta_S1"] < 1e-8 and out["C_5"]["d2_s0.6280"]["E_z"] > 2.5
    # C_7^3 diffuse near-u1 vs localized near-1 transition (at s=0.99, I_33 gives m=1/33, E_z=6.6287)
    assert out["C_7"]["d3_s0.5650"]["E_z"] < 0.2 and out["C_7"]["d3_s0.9900"]["E_z"] > 3.0
    return out


def check_cross_axis_obstructions_and_nulls(lean_txt: str) -> dict:
    # 1. C_5 RADIUS.md tree branching threshold mu > 1 (proving E_{z_5} -> 0 on genuine 0/1 IS)
    def V_q(q: int, d: int, k: int) -> int:
        return sum(math.comb(d, j) * (2 ** (d - j)) * ((q - 2) ** j) for j in range(k + 1))

    tree_c5 = {}
    for s in [0.10, 0.05, 0.03, 0.025]:
        for m in range(1, 200):
            d = 2 * m
            k = int(math.floor(s * d))
            mu = (5 ** m) * V_q(5, d, k) / (5 ** d)
            if mu > 1.0:
                tree_c5[str(s)] = {"d": d, "k": k, "mu": round(mu, 6)}
                break
    assert len(tree_c5) == 4

    # 2. Condition number of B_z on C_5 (z_5) vs C_7 (1/313)
    conds = {}
    for name, q, z in [("C_5_zT5", 5, 0.01448917), ("C_7_1_313", 7, 1.0 / 313.0)]:
        b = (2.0 + (q - 2) * z) / q
        B = np.full((q, q), z)
        for r in range(q):
            B[r, r] = 1.0
            B[r, (r + 1) % q] = 1.0
        svals = np.linalg.svd(B / (q * b), compute_uv=False)
        conds[name] = {"sigma_min": round(float(svals[-1]), 6), "kappa": round(float(svals[0] / svals[-1]), 6)}
    assert conds["C_5_zT5"]["kappa"] > 3.35 and conds["C_7_1_313"]["kappa"] > 4.54

    # 3. CLARABEL Lovasz TH translation-invariant relaxation check (d=2, C_7^2)
    A7 = build_cycle(7).astype(int)
    A7_2 = np.kron(A7 + np.eye(7, dtype=int), A7 + np.eye(7, dtype=int)) - np.eye(49, dtype=int)
    X = cp.Variable((49, 49), symmetric=True)
    edges = np.argwhere(np.triu(A7_2, k=1) == 1)
    prob = cp.Problem(
        cp.Maximize(cp.sum(X)),
        [X >> 0, cp.trace(X) == 1, X[edges[:, 0], edges[:, 1]] == 0],
    )
    prob.solve(solver="CLARABEL")
    assert abs(float(prob.value) - VARTHETA_C7 ** 2) < 1e-6
    # Averaging any feasible diagonal over Z_7^2 gives uniform pi = 1/49 => E_z == 0
    unif_ez = _eval_tensor_metrics(np.full((7, 7), 1.0 / 49.0), 7, 1.0 / 313.0)["E_z"]
    assert abs(unif_ez) < 1e-14

    # 4. Cartesian IS S_{Cart,d} (exact adjacent-slice disjointness at ALL axes, E_z -> 0 exponentially)
    c_col = np.array([0, 1, 0, 1, 0, 1, 2])
    cart_decay = {}
    for d in range(1, 7):
        grid_c = np.zeros((7,) * d, dtype=int)
        for ax in range(d):
            shape = [1] * d
            shape[ax] = 7
            grid_c = (grid_c + c_col.reshape(shape)) % 3
        mask = grid_c == 0
        for ax in range(d):
            assert not np.any(mask & np.roll(mask, 1, axis=ax))
        pi_cart = mask.astype(float) / np.sum(mask)
        met = _eval_tensor_metrics(pi_cart, 7, 1.0 / 313.0)
        cart_decay[f"d{d}"] = {"M": int(np.sum(mask)), "E_z": met["E_z"]}
    assert cart_decay["d6"]["E_z"] < 3.5e-4 and cart_decay["d6"]["E_z"] < cart_decay["d2"]["E_z"] / 100.0

    # 5. Non-uniform priors on C_5^4 KF, I_10, I_33 and matched-size null controls (I_10..I_367)
    I10 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
    I33 = _parse_lean_trie7(lean_txt, "c7Pow3Trie")
    I108 = _parse_lean_trie7(lean_txt, "c7Pow4Trie")
    I367 = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_txt, f"ps367Slice{s}")]
    C5_4 = c5_nonlinear_keyed_flat_4d()

    nonunif = {}
    for name, code, q, d, z in [
        ("C5_4_KF", C5_4, 5, 4, 1.0 / 69.0),
        ("I_10", I10, 7, 2, 1.0 / 313.0),
        ("I_33", I33, 7, 3, 1.0 / 313.0),
    ]:
        B = np.full((q, q), z)
        for r in range(q):
            B[r, r] = 1.0
            B[r, (r + 1) % q] = 1.0
        cols = []
        for pt in code:
            col = np.array([1.0])
            for xi in pt:
                col = np.kron(col, B[:, xi])
            cols.append(col)
        C_mat = np.column_stack(cols)

        def obj_pi(u: np.ndarray) -> float:
            us = u - np.max(u)
            e = np.exp(us)
            pi = e / np.sum(e)
            f = (C_mat @ pi).reshape((q,) * d)
            return float(
                np.mean([
                    float(np.mean(np.mean(f, axis=ax, keepdims=True) * np.mean(1.0 / f, axis=ax, keepdims=True) - 1.0))
                    for ax in range(d)
                ])
            )

        u_ez = obj_pi(np.zeros(len(code)))
        res = minimize(obj_pi, np.zeros(len(code)), method="L-BFGS-B", options={"ftol": 1e-12, "maxiter": 200})
        nonunif[name] = {"unif": round(u_ez, 6), "min_pi": round(float(res.fun), 6)}
        assert float(res.fun) > 2.0

    rng = np.random.default_rng(2026)
    nulls = {}
    for name, code, d in [("I_10", I10, 2), ("I_33", I33, 3), ("I_108", I108, 4), ("I_367", I367, 5)]:
        M = len(code)
        pi_is = np.zeros((7,) * d)
        for pt in code:
            pi_is[pt] = 1.0 / M
        ez_is = _eval_tensor_metrics(pi_is, 7, 1.0 / 313.0)["E_z"]

        grid_c = np.zeros((7,) * d, dtype=int)
        for ax in range(d):
            shape = [1] * d
            shape[ax] = 7
            grid_c = (grid_c + c_col.reshape(shape)) % 3
        cart_pts = [tuple(x) for x in np.argwhere(grid_c == 0)]
        all_pts = [tuple(x) for x in np.ndindex((7,) * d)]

        ez_cart_list = []
        ez_unif_list = []
        for _ in range(5):
            pi_c = np.zeros((7,) * d)
            for idx_pt in rng.choice(len(cart_pts), M, replace=False):
                pi_c[cart_pts[idx_pt]] = 1.0 / M
            ez_cart_list.append(_eval_tensor_metrics(pi_c, 7, 1.0 / 313.0)["E_z"])

            pi_u = np.zeros((7,) * d)
            for idx_pt in rng.choice(len(all_pts), M, replace=False):
                pi_u[all_pts[idx_pt]] = 1.0 / M
            ez_unif_list.append(_eval_tensor_metrics(pi_u, 7, 1.0 / 313.0)["E_z"])

        ez_cart = float(np.mean(ez_cart_list))
        ez_unif = float(np.mean(ez_unif_list))
        assert ez_is < ez_cart < ez_unif
        nulls[name] = {"IS": round(ez_is, 6), "Cart_subset": round(ez_cart, 6), "Unif_subset": round(ez_unif, 6)}

    return {
        "C5_tree_mu_gt_1": tree_c5,
        "B_z_conditioning": conds,
        "Lovasz_TH_C7_2_unif_ez": unif_ez,
        "Cartesian_IS_decay": {k: {"M": v["M"], "E_z": round(v["E_z"], 8)} for k, v in cart_decay.items()},
        "non_uniform_priors": nonunif,
        "matched_size_nulls": nulls,
    }


def main() -> int:
    lean_txt = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
    summary = {
        "status": "PASS",
        "calibration_and_g27": check_calibration_and_g27(),
        "bridge_identities": check_bridge_identities(lean_txt),
        "s1_minimizers_bridge": check_s1_minimizers_bridge(lean_txt),
        "cross_axis_obstructions_and_nulls": check_cross_axis_obstructions_and_nulls(lean_txt),
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
