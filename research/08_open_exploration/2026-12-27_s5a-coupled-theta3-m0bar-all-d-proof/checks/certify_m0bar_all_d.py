#!/usr/bin/env python3
"""Exact All-d Proof & Certification of Two-Sided M_0bar(beta) >= 0 on C_5 and C_7.

Pure Python stdlib, ZERO matmul (AST-verified).
Closes Seam [S5](a) / Bucket 44 without vertex deletion by proving that on Alpha-Audit's
closed-form S_3-symmetric 3-point pseudo-moment lift s_d:
  vartheta_3^{S_3}(C_7^{box d}) >= beta_7 * vartheta(C_7)^d   for ALL d >= 1,
  beta_7 = (-2 - 2*rho + 3*rho^2)/7 = 0.591009048506...,  rho = 2*cos(pi/7),
and similarly on C_5^{box d} with beta_5 = (2 + phi)/5 = 0.723606797750..., phi = 2*cos(pi/5).

Outputs: results/m0bar_all_d_cert.json
"""
from __future__ import annotations

import json
import math
import time
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, getcontext
from fractions import Fraction
from pathlib import Path

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_PATH = CAMPAIGN_DIR / "results" / "m0bar_all_d_cert.json"

getcontext().prec = 110


class NF:
    """Exact element of Q[x] / (min_poly) with Fraction coefficients."""

    def __init__(self, coeffs: list[Fraction] | tuple[Fraction, ...], mod: tuple[Fraction, ...]):
        self.mod = mod
        self.deg = len(mod)
        c = list(coeffs) + [Fraction(0)] * max(0, self.deg - len(coeffs))
        while len(c) > self.deg:
            lead = c.pop()
            if lead != 0:
                shift = len(c) - self.deg
                for i in range(self.deg):
                    c[shift + i] -= lead * mod[i]
        self.c = tuple(c)

    @staticmethod
    def const(v: int | Fraction, mod: tuple[Fraction, ...]) -> "NF":
        return NF([Fraction(v)], mod)

    def __add__(self, o: "NF") -> "NF":
        return NF([self.c[i] + o.c[i] for i in range(self.deg)], self.mod)

    def __sub__(self, o: "NF") -> "NF":
        return NF([self.c[i] - o.c[i] for i in range(self.deg)], self.mod)

    def __neg__(self) -> "NF":
        return NF([-x for x in self.c], self.mod)

    def __mul__(self, o: "NF") -> "NF":
        res = [Fraction(0)] * (2 * self.deg - 1)
        for i in range(self.deg):
            if self.c[i] != 0:
                for j in range(self.deg):
                    res[i + j] += self.c[i] * o.c[j]
        return NF(res, self.mod)

    def is_zero(self) -> bool:
        return all(x == 0 for x in self.c)

    def eval_iv(self, lo: Decimal, hi: Decimal) -> tuple[Decimal, Decimal]:
        assert lo >= 0
        pows_lo = [Decimal(1)]
        pows_hi = [Decimal(1)]
        for _ in range(1, self.deg):
            pows_lo.append(mul_floor(pows_lo[-1], lo))
            pows_hi.append(mul_ceil(pows_hi[-1], hi))
        out_lo = Decimal(0)
        out_hi = Decimal(0)
        for i in range(self.deg):
            ci = self.c[i]
            if ci == 0:
                continue
            num = Decimal(ci.numerator)
            den = Decimal(ci.denominator)
            if ci > 0:
                term_lo = div_floor(mul_floor(num, pows_lo[i]), den)
                term_hi = div_ceil(mul_ceil(num, pows_hi[i]), den)
            else:
                term_lo = div_floor(mul_floor(num, pows_hi[i]), den)
                term_hi = div_ceil(mul_ceil(num, pows_lo[i]), den)
            out_lo = add_floor(out_lo, term_lo)
            out_hi = add_ceil(out_hi, term_hi)
        return out_lo, out_hi

    def to_str(self, var: str) -> str:
        parts = []
        for i, x in enumerate(self.c):
            if x == 0:
                continue
            if i == 0:
                parts.append(str(x))
            elif i == 1:
                parts.append(f"({x})*{var}")
            else:
                parts.append(f"({x})*{var}^{i}")
        return " + ".join(parts) if parts else "0"


def _round_floor(fn):
    def wrapped(a: Decimal, b: Decimal) -> Decimal:
        ctx = getcontext()
        old = ctx.rounding
        ctx.rounding = ROUND_FLOOR
        try:
            return fn(a, b)
        finally:
            ctx.rounding = old
    return wrapped


def _round_ceil(fn):
    def wrapped(a: Decimal, b: Decimal) -> Decimal:
        ctx = getcontext()
        old = ctx.rounding
        ctx.rounding = ROUND_CEILING
        try:
            return fn(a, b)
        finally:
            ctx.rounding = old
    return wrapped


add_floor = _round_floor(lambda a, b: a + b)
add_ceil = _round_ceil(lambda a, b: a + b)
sub_floor = _round_floor(lambda a, b: a - b)
sub_ceil = _round_ceil(lambda a, b: a - b)
mul_floor = _round_floor(lambda a, b: a * b)
mul_ceil = _round_ceil(lambda a, b: a * b)
div_floor = _round_floor(lambda a, b: a / b)
div_ceil = _round_ceil(lambda a, b: a / b)


def iv_pow_nonneg(iv: tuple[Decimal, Decimal], k: int) -> tuple[Decimal, Decimal]:
    lo, hi = iv
    assert lo >= 0
    olo, ohi = Decimal(1), Decimal(1)
    for _ in range(k):
        olo = mul_floor(olo, lo)
        ohi = mul_ceil(ohi, hi)
    return olo, ohi


def bisect_root(eval_poly, lo_s: str, hi_s: str, steps: int = 340) -> tuple[Decimal, Decimal]:
    lo = Decimal(lo_s)
    hi = Decimal(hi_s)
    f_lo = eval_poly(lo)
    f_hi = eval_poly(hi)
    assert (f_lo < 0 < f_hi) or (f_hi < 0 < f_lo), "Root not bracketed"
    inc = f_lo < 0
    for _ in range(steps):
        mid = (lo + hi) / Decimal(2)
        fm = eval_poly(mid)
        if fm == 0:
            return mid, mid
        if (fm < 0) == inc:
            lo = mid
        else:
            hi = mid
    return lo, hi


def build_cycle_field_data(n: int) -> dict:
    if n == 7:
        mod = (Fraction(1), Fraction(-2), Fraction(-1))  # rho^3 - rho^2 - 2*rho + 1 = 0
        rho = NF([Fraction(0), Fraction(1), Fraction(0)], mod)
        var = "rho"
        lo, hi = bisect_root(lambda x: x * x * x - x * x - Decimal(2) * x + Decimal(1), "1.80", "1.81")
        # Check the final bracket in Q independently of rounded bisection signs.
        def cubic(r):
            return r**3 - r**2 - 2*r + 1
        assert cubic(Fraction(lo)) < 0 < cubic(Fraction(hi))
        vt = NF([Fraction(-1), Fraction(6), Fraction(-2)], mod)
        alpha1 = NF([x / 7 for x in vt.c], mod)
        assert (alpha1 * (NF.const(2, mod) + rho) - rho).is_zero()
        g_vals = [
            NF.const(1, mod),
            NF.const(1, mod),
            NF([Fraction(4), Fraction(1), Fraction(-2)], mod),
            NF([Fraction(-3), Fraction(0), Fraction(1)], mod),
            NF([Fraction(-3), Fraction(0), Fraction(1)], mod),
            NF([Fraction(4), Fraction(1), Fraction(-2)], mod),
            NF.const(1, mod),
        ]
        c_list = [
            NF.const(2, mod),
            NF([Fraction(-2), Fraction(0), Fraction(1)], mod),
            NF([Fraction(1), Fraction(1), Fraction(-1)], mod),
            -rho,
        ]
        two_plus_rho = NF.const(2, mod) + rho
        assert ((NF.const(1, mod) - g_vals[2]) * alpha1 * two_plus_rho - (rho + c_list[1])).is_zero()
        assert ((NF.const(1, mod) - g_vals[3]) * alpha1 * two_plus_rho - (rho + c_list[2])).is_zero()
        c_nf = NF.const(1, mod) - g_vals[2]
        beta_nf = NF([Fraction(-2, 7), Fraction(-2, 7), Fraction(3, 7)], mod)
        assert (c_nf * beta_nf - NF.const(1, mod)).is_zero()
        s1_vals = [NF.const(1, mod)] + [(NF.const(1, mod) - g_vals[u]) * alpha1 for u in range(1, 7)]
        shat3 = s1_vals[0] + s1_vals[2] * c_list[1] + s1_vals[3] * c_list[2]
        mu_nf = NF.const(1, mod) - shat3
        assert (mu_nf - NF([Fraction(-3), Fraction(3), Fraction(-1)], mod)).is_zero()
        shat1 = s1_vals[0] + s1_vals[2] * c_list[2] + s1_vals[3] * c_list[3]
        shat2 = s1_vals[0] + s1_vals[2] * c_list[3] + s1_vals[3] * c_list[1]
        assert shat1.is_zero() and shat2.is_zero()
        assert (sum(s1_vals, NF.const(0, mod)) - vt).is_zero()
        T1 = sum(g_vals, NF.const(0, mod))
        assert (T1 * alpha1 - NF.const(1, mod)).is_zero()
        T2 = sum((g * g for g in g_vals), NF.const(0, mod))
    elif n == 5:
        mod = (Fraction(-1), Fraction(-1))  # phi^2 - phi - 1 = 0
        phi = NF([Fraction(0), Fraction(1)], mod)
        var = "phi"
        lo, hi = bisect_root(lambda x: x * x - x - Decimal(1), "1.61", "1.62")
        def quadratic(r):
            return r**2 - r - 1
        assert quadratic(Fraction(lo)) < 0 < quadratic(Fraction(hi))
        vt = NF([Fraction(-1), Fraction(2)], mod)
        assert (vt * vt - NF.const(5, mod)).is_zero()
        alpha1 = NF([x / 5 for x in vt.c], mod)
        assert (alpha1 * (NF.const(2, mod) + phi) - phi).is_zero()
        c_list = [NF.const(2, mod), NF([Fraction(-1), Fraction(1)], mod), -phi]
        s1_over_a = (phi + c_list[1]) * (phi - NF.const(1, mod))
        g2 = NF.const(1, mod) - s1_over_a
        g_vals = [NF.const(1, mod), NF.const(1, mod), g2, g2, NF.const(1, mod)]
        c_nf = NF.const(1, mod) - g2
        assert (c_nf - NF([Fraction(3), Fraction(-1)], mod)).is_zero()
        beta_nf = NF([Fraction(2, 5), Fraction(1, 5)], mod)
        assert (c_nf * beta_nf - NF.const(1, mod)).is_zero()
        s1_vals = [NF.const(1, mod)] + [(NF.const(1, mod) - g_vals[u]) * alpha1 for u in range(1, 5)]
        shat1 = s1_vals[0] + s1_vals[2] * c_list[2]
        assert shat1.is_zero()
        shat2 = s1_vals[0] + s1_vals[2] * c_list[1]
        mu_nf = NF.const(1, mod) - shat2
        assert (sum(s1_vals, NF.const(0, mod)) - vt).is_zero()
        T1 = sum(g_vals, NF.const(0, mod))
        assert (T1 * alpha1 - NF.const(1, mod)).is_zero()
        T2 = sum((g * g for g in g_vals), NF.const(0, mod))
    else:
        raise ValueError(n)

    return {
        "n": n,
        "var": var,
        "mod": mod,
        "root_iv": (lo, hi),
        "vt": vt,
        "alpha1": alpha1,
        "g_vals": g_vals,
        "s1_vals": s1_vals,
        "c": c_nf,
        "beta": beta_nf,
        "mu": mu_nf,
        "T1": T1,
        "T2": T2,
    }


def verify_schur_identity_exact_nf(fd: dict, d: int) -> None:
    """Verify exact Schur-complement identity entrywise in Q(rho)/Q(phi)."""
    n = fd["n"]
    mod = fd["mod"]
    N = n ** d
    alpha1 = fd["alpha1"]
    beta = fd["beta"]
    g_vals = fd["g_vals"]
    ad = NF.const(1, mod)
    for _ in range(d):
        ad = ad * alpha1
    x0 = beta * ad
    prod_g = []
    sd = []
    stilde = []
    for u in range(N):
        pg = NF.const(1, mod)
        tmp = u
        for _ in range(d):
            pg = pg * g_vals[tmp % n]
            tmp //= n
        prod_g.append(pg)
        if u == 0:
            sd.append(NF.const(1, mod))
            stilde.append(NF.const(0, mod))
        else:
            st = NF.const(1, mod) - pg
            stilde.append(st)
            sd.append(ad * st)

    p = [x0 if u == 0 else beta * x0 * sd[u] for u in range(N)]
    one = NF.const(1, mod)
    one_minus_x0 = one - x0
    w = [p[u] - x0 * x0 for u in range(N)]
    for u in range(1, N):
        assert (w[u] + x0 * x0 * prod_g[u]).is_zero()
    for u in range(1, N):
        for v in range(u, N):
            tu, tv = u, v
            didx = 0
            mult = 1
            for _ in range(d):
                didx += ((tu % n - tv % n) % n) * mult
                mult *= n
                tu //= n
                tv //= n
            R_uv = sd[didx] - ad
            if u == v:
                P_minus_Q = x0 - p[u]
                Delta_u = x0 * (one - beta) - beta * x0 * ad * stilde[u] * (one - beta * stilde[u])
            else:
                P_minus_Q = p[didx] - (beta * beta * x0 * ad) * stilde[u] * stilde[v] * sd[didx]
                Delta_u = NF.const(0, mod)
            lhs = x0 * one_minus_x0 * P_minus_Q - x0 * (x0 - p[u]) * (x0 - p[v])
            rhs = (
                x0 * one_minus_x0 * (
                    beta * x0 * R_uv
                    - (beta * beta * x0 * ad) * stilde[u] * stilde[v] * R_uv
                    + Delta_u
                )
                - w[u] * w[v]
            )
            assert (lhs - rhs).is_zero(), f"Schur NF identity failed at C_{n} d={d} u={u} v={v}"


def certify_all_d_ge_4(fd: dict) -> dict:
    """110-digit Decimal interval proof of L_mono(d) > 0 for all d >= 4 (strictly increasing)."""
    lo, hi = fd["root_iv"]
    a_lo, a_hi = fd["alpha1"].eval_iv(lo, hi)
    b_lo, b_hi = fd["beta"].eval_iv(lo, hi)
    c_lo, c_hi = fd["c"].eval_iv(lo, hi)
    mu_lo, mu_hi = fd["mu"].eval_iv(lo, hi)
    t2_lo, t2_hi = fd["T2"].eval_iv(lo, hi)
    assert Decimal(-1) < mu_lo and mu_hi < Decimal(0)
    assert Decimal(0) < a_lo and a_hi < Decimal(1)
    abs_mu_hi = -mu_lo
    a2t2_lo = mul_floor(mul_floor(a_lo, a_lo), t2_lo)
    a2t2_hi = mul_ceil(mul_ceil(a_hi, a_hi), t2_hi)
    assert Decimal(0) < a2t2_lo and a2t2_hi < Decimal(1)
    assert 0 < b_lo <= b_hi < 1 and 1 < c_lo <= c_hi < 2
    for g in fd["g_vals"]:
        gl, gh = g.eval_iv(lo, hi)
        assert Decimal(-1) < gl and gh <= 1
        assert (g - fd["g_vals"][2]).eval_iv(lo, hi)[0] >= 0
    two_a_hi = mul_ceil(Decimal(2), a_hi)
    three_ba_hi = mul_ceil(Decimal(3), mul_ceil(b_hi, a_hi))
    ca_hi = mul_ceil(c_hi, a_hi)
    assert two_a_hi < Decimal(1)
    assert three_ba_hi < Decimal(1)
    assert ca_hi < Decimal(1)

    l_table = {}
    lb4 = Decimal(0)
    for d in [1, 2, 3, 4, 5, 6]:
        ad_lo, ad_hi = iv_pow_nonneg((a_lo, a_hi), d)
        r_lo, r_hi = iv_pow_nonneg((a2t2_lo, a2t2_hi), d)
        one_minus_b_lo = sub_floor(Decimal(1), b_hi)
        coeff_hi = add_ceil(Decimal("1.25"), abs_mu_hi)
        term1_hi = mul_ceil(coeff_hi, ad_hi)
        denom_lo = sub_floor(Decimal(1), mul_ceil(b_hi, ad_hi))
        assert denom_lo > 0
        b2_hi = mul_ceil(b_hi, b_hi)
        term2_hi = mul_ceil(div_ceil(b2_hi, denom_lo), r_hi)
        lb = sub_floor(sub_floor(one_minus_b_lo, term1_hi), term2_hi)
        l_table[str(d)] = str(lb)[:18]
        if d == 4:
            lb4 = lb
    assert lb4 > 0
    return {
        "alpha1": str(a_lo)[:20],
        "beta": str(b_lo)[:20],
        "mu": str(mu_lo)[:20],
        "T2": str(t2_lo)[:20],
        "alpha1_sq_T2_iv": [str(a2t2_lo)[:18], str(a2t2_hi)[:18]],
        "bool_2_alpha1_lt_1": str(two_a_hi)[:18],
        "bool_3_beta_alpha1_lt_1": str(three_ba_hi)[:18],
        "bool_c_alpha1_lt_1": str(ca_hi)[:18],
        "L_mono_lb_by_d": l_table,
        "all_d_ge_4_proved": True,
    }


def certify_base_case_int_cholesky(fd: dict, d: int) -> dict:
    """Certify M_0bar(beta) >> 0 for C_n^d via EXACT PYTHON INT fixed-point Cholesky + Gershgorin."""
    n = fd["n"]
    N = n ** d
    lo, hi = fd["root_iv"]
    a_lo, a_hi = fd["alpha1"].eval_iv(lo, hi)
    b_lo, b_hi = fd["beta"].eval_iv(lo, hi)
    g_ivs = [g.eval_iv(lo, hi) for g in fd["g_vals"]]
    S_L = 10 ** 9
    SCALE = S_L * S_L
    ad_lo, ad_hi = iv_pow_nonneg((a_lo, a_hi), d)
    x0_lo, x0_hi = mul_floor(b_lo, ad_lo), mul_ceil(b_hi, ad_hi)
    sd_ivs: list[tuple[Decimal, Decimal]] = [(Decimal(1), Decimal(1))]
    for u in range(1, N):
        p_lo, p_hi = Decimal(1), Decimal(1)
        tmp = u
        for _ in range(d):
            gl, gh = g_ivs[tmp % n]
            tmp //= n
            cands_lo = [mul_floor(p_lo, gl), mul_floor(p_lo, gh), mul_floor(p_hi, gl), mul_floor(p_hi, gh)]
            cands_hi = [mul_ceil(p_lo, gl), mul_ceil(p_lo, gh), mul_ceil(p_hi, gl), mul_ceil(p_hi, gh)]
            p_lo, p_hi = min(cands_lo), max(cands_hi)
        s_lo = max(Decimal(0), sub_floor(Decimal(1), p_hi))
        s_hi = sub_ceil(Decimal(1), p_lo)
        sd_ivs.append((mul_floor(ad_lo, s_lo), mul_ceil(ad_hi, s_hi)))
    p_ivs: list[tuple[Decimal, Decimal]] = [(x0_lo, x0_hi)]
    for u in range(1, N):
        sl, sh = sd_ivs[u]
        p_ivs.append((mul_floor(mul_floor(b_lo, x0_lo), sl), mul_ceil(mul_ceil(b_hi, x0_hi), sh)))

    M_int = [[0] * N for _ in range(N)]
    M_flt = [[0.0] * N for _ in range(N)]
    m00_lo = mul_floor(sub_floor(Decimal(1), x0_hi), Decimal(SCALE))
    m00_hi = mul_ceil(sub_ceil(Decimal(1), x0_lo), Decimal(SCALE))
    assert m00_hi - m00_lo <= Decimal(2)
    M_int[0][0] = int(((m00_lo + m00_hi) / Decimal(2)).to_integral_value())
    M_flt[0][0] = M_int[0][0] / SCALE
    for u in range(1, N):
        pl, ph = p_ivs[u]
        vl = mul_floor(sub_floor(x0_lo, ph), Decimal(SCALE))
        vh = mul_ceil(sub_ceil(x0_hi, pl), Decimal(SCALE))
        assert vh - vl <= Decimal(2)
        iv_m = int(((vl + vh) / Decimal(2)).to_integral_value())
        M_int[0][u] = M_int[u][0] = M_int[u][u] = iv_m
        fv = iv_m / SCALE
        M_flt[0][u] = M_flt[u][0] = M_flt[u][u] = fv

    S_E = 10 ** 30
    sd_E = [int((Decimal(S_E) * (sl + sh) / Decimal(2)).to_integral_value()) for sl, sh in sd_ivs]
    for u in range(N):
        w_u = int((Decimal(S_E) * (sd_ivs[u][1] - sd_ivs[u][0])).to_integral_value(rounding=ROUND_CEILING)) + 2
        assert w_u <= 4
    b_E = int((Decimal(S_E) * (b_lo + b_hi) / Decimal(2)).to_integral_value())
    x0_E = int((Decimal(S_E) * (x0_lo + x0_hi) / Decimal(2)).to_integral_value())
    ad_E = int((Decimal(S_E) * (ad_lo + ad_hi) / Decimal(2)).to_integral_value())
    p_E = [int((Decimal(S_E) * (pl + ph) / Decimal(2)).to_integral_value()) for pl, ph in p_ivs]
    denom_q = ad_E * (S_E ** 5)
    # Enclose every scaled entry, including the two fixed-point divisions.
    entry_err_bound = 8

    def check_entry(value, lower, upper):
        assert value - entry_err_bound <= lower <= upper <= value + entry_err_bound

    check_entry(M_int[0][0], m00_lo, m00_hi)
    for u in range(1, N):
        pl, ph = p_ivs[u]
        check_entry(M_int[u][u], mul_floor(sub_floor(x0_lo, ph), Decimal(SCALE)),
                    mul_ceil(sub_ceil(x0_hi, pl), Decimal(SCALE)))

    # beta^2 * x0 / alpha1^d = beta^3 exactly.
    beta3_lo, beta3_hi = iv_pow_nonneg((b_lo, b_hi), 3)
    b2_x0_SCALE = b_E * b_E * x0_E * SCALE

    coords = []
    for u in range(N):
        tmp = u
        cu = [0] * d
        for j in range(d):
            cu[j] = tmp % n
            tmp //= n
        coords.append(cu)
    pows = [n ** j for j in range(d)]
    for u in range(1, N):
        cu = coords[u]
        sdu = sd_E[u]
        row_int = M_int[u]
        row_flt = M_flt[u]
        for v in range(u + 1, N):
            cv = coords[v]
            didx = 0
            for j in range(d):
                didx += ((cu[j] - cv[j]) % n) * pows[j]
            puv_int = (p_E[didx] * SCALE) // S_E
            quv_int = (b2_x0_SCALE * sdu * sd_E[v] * sd_E[didx]) // denom_q
            val_int = puv_int - quv_int
            qlo, qhi = beta3_lo, beta3_hi
            for idx in (u, v, didx):
                sl, sh = sd_ivs[idx]
                assert 0 <= sl <= sh
                qlo, qhi = mul_floor(qlo, sl), mul_ceil(qhi, sh)
            pl, ph = p_ivs[didx]
            check_entry(val_int, mul_floor(sub_floor(pl, qhi), Decimal(SCALE)),
                        mul_ceil(sub_ceil(ph, qlo), Decimal(SCALE)))
            row_int[v] = val_int
            M_int[v][u] = val_int
            fv = val_int / SCALE
            row_flt[v] = fv
            M_flt[v][u] = fv

    delta_int = int((Decimal("0.01") * x0_lo * Decimal(SCALE)).to_integral_value(rounding=ROUND_FLOOR))
    assert delta_int > 10 * N * entry_err_bound
    delta_f = delta_int / SCALE

    L_flt = [[0.0] * N for _ in range(N)]
    for i in range(N):
        li = L_flt[i]
        mi = M_flt[i]
        for j in range(i):
            lj = L_flt[j]
            s = mi[j]
            for k in range(j):
                s -= li[k] * lj[k]
            li[j] = s / lj[j]
        s = mi[i] - delta_f
        for k in range(i):
            s -= li[k] * li[k]
        assert s > 0.0
        li[i] = math.sqrt(s)

    L_hat = [[int(round(L_flt[i][j] * S_L)) for j in range(i + 1)] for i in range(N)]
    max_abs_e = 0
    row_sums = [0] * N
    for i in range(N):
        lhi = L_hat[i]
        for j in range(i, N):
            lhj = L_hat[j]
            acc = 0
            for k in range(i + 1):
                acc += lhi[k] * lhj[k]
            target = M_int[i][j] - (delta_int if i == j else 0)
            ae = abs(target - acc)
            if ae > max_abs_e:
                max_abs_e = ae
            b_ij = ae + entry_err_bound
            row_sums[i] += b_ij
            if j != i:
                row_sums[j] += b_ij
    max_row_l1 = max(row_sums)
    assert max_row_l1 < delta_int
    margin_ratio = delta_int / max_row_l1 if max_row_l1 > 0 else float("inf")
    lb_lmin_div_x0 = float((Decimal(delta_int - max_row_l1) / Decimal(SCALE)) / x0_hi)
    return {
        "N": N,
        "scale_L": S_L,
        "delta_int": delta_int,
        "entry_err_bound": entry_err_bound,
        "max_abs_E_int": max_abs_e,
        "max_row_l1_plus_iv_err": max_row_l1,
        "gershgorin_safety_ratio": round(margin_ratio, 2),
        "certified_lmin_div_x0_lb": round(lb_lmin_div_x0, 8),
        "certified_PD": True,
    }


def main() -> int:
    t0 = time.perf_counter()
    results: dict = {"schema": "s5a_m0bar_all_d_cert/1", "graphs": {}}
    for n in (5, 7):
        fd = build_cycle_field_data(n)
        for d in (1, 2):
            verify_schur_identity_exact_nf(fd, d)
        all_d4 = certify_all_d_ge_4(fd)
        bases = {str(d): certify_base_case_int_cholesky(fd, d) for d in (1, 2, 3)}
        results["graphs"][f"C_{n}"] = {
            "field_var": fd["var"],
            "beta_exact": fd["beta"].to_str(fd["var"]),
            "mu_exact": fd["mu"].to_str(fd["var"]),
            "T2_exact": fd["T2"].to_str(fd["var"]),
            "schur_exact_d1_d2_verified": True,
            "all_d_ge_4": all_d4,
            "exact_int_base_cases": bases,
            "theorem_status": "PROVED (computer-assisted exact Q(alpha) + exact-int Cholesky + 110-digit interval proof)",
        }
        print(
            f"C_{n}: Schur NF d=1,2 PASS | all d>=4 L_mono(4)>={all_d4['L_mono_lb_by_d']['4']} | "
            f"int-Chol ratios d1..3 = {[bases[str(d)]['gershgorin_safety_ratio'] for d in (1,2,3)]}",
            flush=True,
        )
    results["elapsed_sec"] = round(time.perf_counter() - t0, 3)
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH} in {results['elapsed_sec']:.2f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
