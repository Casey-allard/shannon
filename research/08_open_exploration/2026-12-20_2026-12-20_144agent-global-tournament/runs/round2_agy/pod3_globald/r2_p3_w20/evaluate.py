#!/opt/homebrew/opt/python@3.15/bin/python3
r"""Repaired integer-M edge-shell Gibbs KL lower bound (r2_p3_w20).

Repairs p3_w23's irrational-|I| flaw (assuming |I| = vartheta(C_7)^d and
supp(q) subseteq B>=1) by formulating the exact Donsker-Varadhan Gibbs KL
lower bound on ALL q^d - 1 nonzero characters Z_q^d \ {0} for LITERAL integer
sizes:
    M_floor = floor(vartheta(C_7)^d) in {121, 401, 1333, 4424}
    M_ceil  = ceil(vartheta(C_7)^d)  in {122, 402, 1334, 4425}
and identically for C_5 at:
    M_floor = floor(sqrt(5)^d)       in {25, 55, 125, 279}
    M_ceil  = ceil(sqrt(5)^d)        in {25, 56, 125, 280}.

Key exact identities (valid for EVERY literal integer M in {1..q^d-1}):
1. For any 0-1 independent set I of size M, q(chi) = |p_hat(chi)|^2/(q^d/M - 1)
   on Z_q^d \ {0} satisfies
       E_q[e_r] = ebar_r(q, d, M) := -C(d, r) 2^r / (q^d/M - 1),   r = 1..d.
2. The Lovasz eigenvalue K_hat_d(chi) = prod_j (1 + e_Lov * 2 cos(2 pi chi_j/q))
   satisfies the exact identity K_hat_d(chi) = 1 + sum_{r=1}^d e_Lov^r e_r(chi),
   hence automatically forces
       E_q[K_hat_d] = kbar(q, d, M) := (q^d/M - (q/vartheta(C_q))^d)/(q^d/M - 1).
3. For M = ceil(vartheta(C_7)^d) (and C_5 odd d=5,7), kbar < 0 strictly while
   K_hat_d >= 0 everywhere; the explicit dual ray lam(t) = -t (e_Lov^r)_{r=1}^d
   certifies D_KL(q || u) >= +inf (empty feasible set = Lovasz's theorem,
   Bucket 3, restated as Donsker-Varadhan infeasibility).
4. For M = floor(vartheta(C_7)^d), kbar > 0 strictly, so B_0-leakage IS allowed
   (with exact Markov sandwich s_0 in [kbar/k_max_B0, kbar/k_min_B0]). We certify:
     - D_full_LB: lower bound on D_KL(q || u_{Z_q^d\{0}}) via explicit lam_raw
     - D_lov:     Lovasz-only (Bucket 3) Gibbs KL from K_hat_d = kbar alone
     - D_exc_LB:  D_full_LB - D_lov_UB (excess strictly beyond Lovasz alone)
     - D_cond_b1_LB: lower bound on conditional D_KL(q_{B>=1} || u_{B>=1})
       allowing ALL B_0-leakage compatible with K_hat_d = kbar, via explicit
       verified triple (lambda, alpha, mu).
   All dual bounds are independently verified in 100-digit directed-rounding
   interval arithmetic (Decimal, prec=100) using exact integer orbit counts.

Honest scope disclosure:
- This completely repairs p3_w23's irrational-|I| assumption
  (assumes_irrational_integer_size = False).
- However, it does NOT prove Theta(C_7) < vartheta(C_7) and intentionally
  FAILS Gate v8's species1.c5_null_separation check because D_exc_LB on tight
  C_5 at floor(sqrt(5)^d) = (25, 55, 125, 279) is strictly positive
  (0.015421, 0.011534, 0.008650, 0.005888 >> 1e-9), and the minimizing Gibbs
  spectrum q* satisfies the pointwise Fourier cap with wide margin.
"""
from __future__ import annotations

import json
import math
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, localcontext
from typing import Any

import numpy as np
from scipy.optimize import brentq, minimize

CANDIDATE_ID = "R2-P3-W20-INT-M-EDGE-SHELL-GIBBS-KL"
METRIC_NAME = "integer_m_lovasz_excess_gibbs_kl_nats"
DIMS = (4, 5, 6, 7)
PREC = 100
EXP_ULP_PAD = Decimal("1e-85")


# ---------------------------------------------------------------------------
# Rigorous 100-digit directed-rounding interval arithmetic helpers
# ---------------------------------------------------------------------------
class IV:
    """Closed interval [lo, hi] of Decimal values with directed rounding."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: Decimal, hi: Decimal | None = None) -> None:
        if hi is None:
            hi = lo
        if lo > hi:
            raise ValueError(f"Inverted interval: [{lo}, {hi}]")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "IV":
        d = Decimal(n)
        return IV(d, d)

    def __add__(self, other: "IV") -> "IV":
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            lo = self.lo + other.lo
            ctx.rounding = ROUND_CEILING
            hi = self.hi + other.hi
        return IV(lo, hi)

    def __sub__(self, other: "IV") -> "IV":
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            lo = self.lo - other.hi
            ctx.rounding = ROUND_CEILING
            hi = self.hi - other.lo
        return IV(lo, hi)

    def __neg__(self) -> "IV":
        return IV(self.hi.copy_negate(), self.lo.copy_negate())

    def __mul__(self, other: "IV") -> "IV":
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            lo = min(
                self.lo * other.lo,
                self.lo * other.hi,
                self.hi * other.lo,
                self.hi * other.hi,
            )
            ctx.rounding = ROUND_CEILING
            hi = max(
                self.lo * other.lo,
                self.lo * other.hi,
                self.hi * other.lo,
                self.hi * other.hi,
            )
        return IV(lo, hi)

    def __truediv__(self, other: "IV") -> "IV":
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("Interval division straddles zero")
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            lo = min(
                self.lo / other.lo,
                self.lo / other.hi,
                self.hi / other.lo,
                self.hi / other.hi,
            )
            ctx.rounding = ROUND_CEILING
            hi = max(
                self.lo / other.lo,
                self.lo / other.hi,
                self.hi / other.lo,
                self.hi / other.hi,
            )
        return IV(lo, hi)

    def __pow__(self, n: int) -> "IV":
        if n == 0:
            return IV.from_int(1)
        if n < 0:
            return IV.from_int(1) / (self ** (-n))
        res = IV.from_int(1)
        base = self
        k = n
        while k > 0:
            if k & 1:
                res = res * base
            k >>= 1
            if k:
                base = base * base
        return res

    def exp(self) -> "IV":
        with localcontext() as ctx:
            ctx.prec = PREC
            # Use default rounding + explicit relative pad for transcendental safety.
            lo_raw = self.lo.exp()
            hi_raw = self.hi.exp()
            lo = lo_raw * (Decimal(1) - EXP_ULP_PAD)
            hi = hi_raw * (Decimal(1) + EXP_ULP_PAD)
        return IV(lo, hi)

    def ln(self) -> "IV":
        if self.lo <= 0:
            raise ValueError(f"ln of non-positive interval [{self.lo}, {self.hi}]")
        with localcontext() as ctx:
            ctx.prec = PREC
            lo_raw = self.lo.ln()
            hi_raw = self.hi.ln()
            lo = lo_raw - EXP_ULP_PAD * (Decimal(1) + abs(lo_raw))
            hi = hi_raw + EXP_ULP_PAD * (Decimal(1) + abs(hi_raw))
        return IV(lo, hi)

    def to_float(self) -> float:
        with localcontext() as ctx:
            ctx.prec = PREC
            return float((self.lo + self.hi) / Decimal(2))


def iv_from_float(x: float) -> IV:
    """Exact Decimal representation of an IEEE-754 float64 value."""
    d = Decimal.from_float(float(x))
    return IV(d, d)


def iv_rho_c7() -> IV:
    """Rigorous bracket for rho = 2 cos(pi/7), root of t^3 - t^2 - 2t + 1 = 0."""
    lo, hi = Decimal("1.8"), Decimal("1.81")
    with localcontext() as ctx:
        ctx.prec = PREC
        for _ in range(340):
            mid = (lo + hi) / Decimal(2)
            # Check exact sign via interval evaluation of p(mid)
            iv_m = IV(mid, mid)
            p_m = iv_m ** 3 - iv_m ** 2 - IV.from_int(2) * iv_m + IV.from_int(1)
            if p_m.hi < 0:
                lo = mid
            elif p_m.lo > 0:
                hi = mid
            else:
                break
    return IV(lo, hi)


def iv_sqrt5() -> IV:
    """Rigorous bracket for sqrt(5)."""
    with localcontext() as ctx:
        ctx.prec = PREC
        ctx.rounding = ROUND_FLOOR
        lo = Decimal(5).sqrt()
        ctx.rounding = ROUND_CEILING
        hi = Decimal(5).sqrt()
        while lo * lo > Decimal(5):
            lo -= Decimal("1e-95")
        while hi * hi < Decimal(5):
            hi += Decimal("1e-95")
    return IV(lo, hi)


def iv_cycle_constants(q: int) -> dict[str, Any]:
    """Exact algebraic interval constants for C_7 (in Q(rho)) and C_5 (in Q(sqrt(5)))."""
    if q == 7:
        rho = iv_rho_c7()
        vart = (IV.from_int(7) * rho) / (IV.from_int(2) + rho)
        e_lov = IV.from_int(1) / rho
        cos_iv = [
            IV.from_int(2),
            rho ** 2 - IV.from_int(2),
            -(rho ** 2) + rho + IV.from_int(1),
            -rho,
        ]
        k1_iv = [
            IV.from_int(1) + e_lov * cos_iv[0],
            IV.from_int(1) + e_lov * cos_iv[1],
            IV.from_int(1) + e_lov * cos_iv[2],
            IV.from_int(0),  # 1 + (1/rho)*(-rho) == 0 identically
        ]
        mult = [1, 2, 2, 2]
        bad_idx = 3
        good_base = 5
    elif q == 5:
        s5 = iv_sqrt5()
        phi = (IV.from_int(1) + s5) / IV.from_int(2)
        vart = s5
        e_lov = IV.from_int(1) / phi
        cos_iv = [
            IV.from_int(2),
            phi - IV.from_int(1),
            -phi,
        ]
        k1_iv = [
            s5,  # 1 + 2*(phi-1) == sqrt(5) identically
            IV.from_int(3) - phi,
            IV.from_int(0),  # 1 + (1/phi)*(-phi) == 0 identically
        ]
        mult = [1, 2, 2]
        bad_idx = 2
        good_base = 3
    else:
        raise ValueError(f"Unsupported cycle length q={q}")
    return {
        "q": q,
        "vartheta": vart,
        "e_lov": e_lov,
        "cos_iv": cos_iv,
        "k1_iv": k1_iv,
        "mult": mult,
        "bad_idx": bad_idx,
        "good_base": good_base,
    }


def exact_floor_ceil(iv_val: IV) -> tuple[int, int]:
    """Certify exact floor and ceil from an interval that does not straddle an integer."""
    f_lo = int(iv_val.lo)
    f_hi = int(iv_val.hi)
    if f_lo != f_hi:
        # Check exact integer case (e.g., sqrt(5)^4 == 25)
        if f_hi == f_lo + 1 and iv_val.lo <= Decimal(f_hi) <= iv_val.hi:
            return f_hi, f_hi
        raise RuntimeError(f"Interval too wide to certify integer floor/ceil: [{iv_val.lo}, {iv_val.hi}]")
    if iv_val.lo == Decimal(f_lo) and iv_val.hi == Decimal(f_lo):
        return f_lo, f_lo
    return f_lo, f_lo + 1


# ---------------------------------------------------------------------------
# Exact integer D_{2q}^d x S_d orbit-type table and polynomial DP
# ---------------------------------------------------------------------------
def build_type_table_exact(q: int, d: int, consts: dict[str, Any]) -> tuple[np.ndarray, list[int], np.ndarray, np.ndarray, np.ndarray]:
    mult = consts["mult"]
    k_types = len(mult)
    fact = [math.factorial(i) for i in range(d + 1)]
    types: list[tuple[int, ...]] = []
    counts: list[int] = []

    def rec(i: int, rem: int, denom_f: int, mult_p: int, cur: tuple[int, ...]) -> None:
        if i == k_types - 1:
            c = rem
            types.append(cur + (c,))
            cnt = (fact[d] // (denom_f * fact[c])) * (mult_p * (mult[i] ** c))
            counts.append(cnt)
            return
        for c in range(rem + 1):
            rec(i + 1, rem - c, denom_f * fact[c], mult_p * (mult[i] ** c), cur + (c,))

    rec(0, d, 1, 1, ())
    assert sum(counts) == q ** d
    types_arr = np.array(types, dtype=np.int16)
    lcs = np.array([math.log(c) for c in counts], dtype=np.float64)
    cos_f = np.array([x.to_float() for x in consts["cos_iv"]], dtype=np.float64)
    k1_f = np.array([x.to_float() for x in consts["k1_iv"]], dtype=np.float64)
    k_hat_f = np.ones(len(types), dtype=np.float64)
    for i in range(k_types):
        k_hat_f *= k1_f[i] ** types_arr[:, i]
    return types_arr, counts, lcs, cos_f, k_hat_f


def elem_sym_float(types: np.ndarray, cos_vals: np.ndarray, d: int) -> np.ndarray:
    n = types.shape[0]
    dp = np.zeros((n, d + 1), dtype=np.float64)
    dp[:, 0] = 1.0
    for i in range(types.shape[1]):
        v = float(cos_vals[i])
        max_c = int(types[:, i].max())
        for step in range(1, max_c + 1):
            active = types[:, i] >= step
            dp[active, 1:] += v * dp[active, :-1]
    return dp[:, 1:]


def elem_sym_iv(type_row: tuple[int, ...], cos_iv: list[IV], d: int) -> list[IV]:
    dp = [IV.from_int(0) for _ in range(d + 1)]
    dp[0] = IV.from_int(1)
    for i, c in enumerate(type_row):
        v = cos_iv[i]
        for _ in range(int(c)):
            for r in range(d, 0, -1):
                dp[r] = dp[r] + v * dp[r - 1]
    return dp[1:]


def k_hat_iv_for_type(type_row: tuple[int, ...], k1_iv: list[IV]) -> IV:
    res = IV.from_int(1)
    for i, c in enumerate(type_row):
        if c:
            res = res * (k1_iv[i] ** int(c))
    return res


def exact_piecewise_min_mu(rhs: np.ndarray, k_b0: np.ndarray, s0: float, k_bar: float) -> tuple[float, float]:
    """Exact global minimum of f(mu) = s0 * max_i (rhs_i - mu * k_i) + mu * k_bar.

    Because f(mu) is continuous piecewise-linear and convex, its exact minimum
    is attained at a breakpoint (rhs_i - rhs_j) / (k_i - k_j) where the slope
    crosses zero. We evaluate exact slopes via subgradient scan.
    """
    n = len(k_b0)
    # Handle unique k values by keeping only maximum rhs for each k
    uniq_map: dict[float, float] = {}
    for rv, kv in zip(rhs.tolist(), k_b0.tolist()):
        if kv not in uniq_map or rv > uniq_map[kv]:
            uniq_map[kv] = rv
    ks = sorted(uniq_map.keys())
    rs = [uniq_map[k] for k in ks]

    # Upper convex hull of points (-k, r) gives exact piecewise-linear max(r - mu*k)
    # Slope of r - mu*k wrt mu is -k; as mu increases, active k decreases.
    # Build upper envelope of lines L_j(mu) = rs[j] - ks[j] * mu in decreasing k order.
    lines = sorted(zip(ks, rs), key=lambda t: (-t[0], -t[1]))
    hull: list[tuple[float, float]] = []
    breaks: list[float] = []  # mu where hull[i] hands off to hull[i+1]

    def cross_mu(a: tuple[float, float], b: tuple[float, float]) -> float:
        # a[1] - a[0]*mu == b[1] - b[0]*mu => mu = (a[1] - b[1]) / (a[0] - b[0])
        return (a[1] - b[1]) / (a[0] - b[0])

    for k, r in lines:
        if hull and abs(hull[-1][0] - k) <= 0.0:
            continue
        while len(hull) >= 2 and cross_mu(hull[-1], (k, r)) <= breaks[-1]:
            hull.pop()
            breaks.pop()
        if hull:
            breaks.append(cross_mu(hull[-1], (k, r)))
        hull.append((k, r))

    # On segment i, slope of f(mu) is k_bar - s0 * hull[i][0] (increasing in i since k decreases).
    best_mu = 0.0
    if len(hull) == 1:
        best_mu = 0.0
    else:
        chosen = False
        for i in range(len(hull)):
            slope = k_bar - s0 * hull[i][0]
            if slope >= 0.0:
                best_mu = breaks[0] if i == 0 else breaks[i - 1]
                chosen = True
                break
        if not chosen:
            best_mu = breaks[-1]

    # Verify across all candidate breakpoints for complete floating-point safety
    cands = breaks if breaks else [best_mu]
    best_val = math.inf
    for mu in cands:
        val = s0 * float(np.max(rhs - mu * k_b0)) + mu * k_bar
        if val < best_val:
            best_val = val
            best_mu = mu
    alpha = float(np.max(rhs - best_mu * k_b0))
    return alpha, best_mu


def solve_integer_m_case(q: int, d: int, m_int: int, consts: dict[str, Any], label: str) -> dict[str, Any]:
    """Solve and 100-digit interval-certify the exact Donsker-Varadhan problem for integer M."""
    types, counts, lcs, cos_f, k_hat_f = build_type_table_exact(q, d, consts)
    keep0 = types[:, 0] < d
    types = types[keep0]
    counts = [c for c, flag in zip(counts, keep0.tolist()) if flag]
    lcs = lcs[keep0]
    k_hat_f = k_hat_f[keep0]

    bad_idx = consts["bad_idx"]
    good_base = consts["good_base"]
    n_total = q ** d
    n_nonzero = n_total - 1
    n_b1 = n_total - (good_base ** d)

    # Exact interval kbar = (q^d/M - (q/vartheta)^d) / (q^d/M - 1)
    iv_n_tot = IV.from_int(n_total)
    iv_m = IV.from_int(m_int)
    iv_denom = iv_n_tot / iv_m - IV.from_int(1)
    iv_q_over_v = IV.from_int(q) / consts["vartheta"]
    iv_kbar = (iv_n_tot / iv_m - (iv_q_over_v ** d)) / iv_denom
    iv_targets = [-(IV.from_int(math.comb(d, r) * (2 ** r)) / iv_denom) for r in range(1, d + 1)]

    # Case 1: Strictly infeasible M > vartheta^d (certified via exact interval sign kbar.hi < 0)
    if iv_kbar.hi < 0:
        e_lov_f = consts["e_lov"].to_float()
        return {
            "label": label,
            "q": q,
            "d": d,
            "M": m_int,
            "rho_effective": m_int ** (1.0 / d),
            "feasible": False,
            "infeasibility_certificate": "exact_interval_kbar_negative",
            "kbar_interval_lo": str(iv_kbar.lo)[:28],
            "kbar_interval_hi": str(iv_kbar.hi)[:28],
            "kbar_float": iv_kbar.to_float(),
            "dual_ray_unit_direction": [e_lov_f ** r for r in range(1, d + 1)],
            "dkl_full_lb_nats": None,
            "dkl_lov_nats": None,
            "dkl_excess_over_lov_lb_nats": None,
            "dkl_cond_b1_lb_nats": None,
            "note": (
                "Since kbar.hi < 0 strictly and K_hat_d(chi) >= 0 on all Z_q^d\\{0}, "
                "the explicit dual ray lam(t) = -t*(e_Lov,...,e_Lov^d) certifies "
                "D_KL(q || u) >= t*|kbar| -> +inf (Lovasz's theorem, Bucket 3)."
            ),
        }

    # Exact integer case: sqrt(5)^4 = 25, sqrt(5)^6 = 125
    is_exact_tight = (iv_kbar.lo <= 0 <= iv_kbar.hi) and (q == 5 and d % 2 == 0 and m_int == 5 ** (d // 2))
    denom_f = n_total / float(m_int) - 1.0
    kbar_f = 0.0 if is_exact_tight else iv_kbar.to_float()

    # Exact 100-digit interval e_r and K_hat tables for every nonzero orbit type
    n_types = len(counts)
    iv_counts = [IV.from_int(c) for c in counts]
    iv_e_mat = [elem_sym_iv(tuple(int(x) for x in types[i]), consts["cos_iv"], d) for i in range(n_types)]
    iv_k_vec = [k_hat_iv_for_type(tuple(int(x) for x in types[i]), consts["k1_iv"]) for i in range(n_types)]
    iv_n_nz = IV.from_int(n_nonzero)
    iv_n_b1 = IV.from_int(n_b1)
    iv_log_nz = iv_n_nz.ln()
    iv_log_b1 = iv_n_b1.ln()

    # 1. Lovasz-only baseline (Bucket 3)
    if is_exact_tight:
        iv_dkl_lov = (iv_n_nz / iv_n_b1).ln()
        t_lov_f = None
        mask_active = types[:, bad_idx] >= 1
        types_s = types[mask_active]
        lcs_s = lcs[mask_active]
        idx_active = [i for i in range(n_types) if mask_active[i]]
        log_ref_f = math.log(n_b1)
        iv_log_ref = iv_log_b1
        iv_s0_min = IV.from_int(0)
        iv_s0_max = IV.from_int(0)
    else:
        assert iv_kbar.lo > 0, f"Unexpected straddling kbar: [{iv_kbar.lo}, {iv_kbar.hi}]"

        def fk(t: float) -> float:
            z = lcs + t * (k_hat_f - kbar_f)
            z -= z.max()
            ez = np.exp(z)
            return float(np.sum(ez * (k_hat_f - kbar_f)) / ez.sum())

        lo_t, hi_t = -1.0, 1.0
        while fk(lo_t) > 0.0:
            lo_t *= 2.0
        while fk(hi_t) < 0.0:
            hi_t *= 2.0
        t_lov_f = float(brentq(fk, lo_t, hi_t, xtol=1e-15, rtol=1e-13))

        # Certify D_lov UPPER bound via 1D exact Newton in 100-digit Decimal (so D_exc = D_full_LB - D_lov_UB is exact!)
        # For any fixed t*, primal p(t*) has exact KL = t* E_p[K] - log E_u[exp(t* K)].
        # At the exact root t_opt where E_p[K] = kbar, D_lov = t_opt * kbar - log E_u[exp(t_opt K)].
        # Even simpler: solve t_opt to ~1e-80 in Decimal -> primal/dual agree to ~1e-80, giving a 100-digit interval!
        t_dec = Decimal.from_float(t_lov_f)
        with localcontext() as ctx:
            ctx.prec = PREC
            for _ in range(12):
                # Compute weighted sum in Decimal
                zs = [((iv_k_vec[i].lo + iv_k_vec[i].hi) / Decimal(2)) * t_dec for i in range(n_types)]
                zm = max(zs)
                ws = [Decimal(counts[i]) * (zs[i] - zm).exp() for i in range(n_types)]
                s_w = sum(ws)
                ks_mid = [(iv_k_vec[i].lo + iv_k_vec[i].hi) / Decimal(2) for i in range(n_types)]
                mean_k = sum(ws[i] * ks_mid[i] for i in range(n_types)) / s_w
                var_k = sum(ws[i] * ((ks_mid[i] - mean_k) ** 2) for i in range(n_types)) / s_w
                k_mid = (iv_kbar.lo + iv_kbar.hi) / Decimal(2)
                step = (k_mid - mean_k) / var_k
                t_dec += step
                if abs(step) < Decimal("1e-70"):
                    break
        iv_t_opt = IV(t_dec, t_dec)
        # Dual lower bound at t_dec (using exact intervals!)
        # Shift by max center exponent to prevent overflow/underflow
        with localcontext() as ctx:
            ctx.prec = PREC
            exps_lov_mid = [
                ((iv_t_opt * (iv_k_vec[i] - iv_kbar)).lo + (iv_t_opt * (iv_k_vec[i] - iv_kbar)).hi) / Decimal(2)
                for i in range(n_types)
            ]
        shift_lov = IV(max(exps_lov_mid))
        s_lov = IV.from_int(0)
        for i in range(n_types):
            s_lov = s_lov + iv_counts[i] * (iv_t_opt * (iv_k_vec[i] - iv_kbar) - shift_lov).exp()
        iv_dkl_lov_lb = -(shift_lov + s_lov.ln() - iv_log_nz)

        # Rigorous bracket [t_lo_d, t_hi_d] enclosing true t_lov* (inside prec=100 context!)
        eps_t = Decimal("1e-40")
        with localcontext() as ctx:
            ctx.prec = PREC
            t_lo_d, t_hi_d = t_dec - eps_t, t_dec + eps_t

        def mean_k_iv(td: Decimal) -> IV:
            it = IV(td, td)
            with localcontext() as ctx:
                ctx.prec = PREC
                em = [((it * iv_k_vec[i]).lo + (it * iv_k_vec[i]).hi) / Decimal(2) for i in range(n_types)]
            sh = IV(max(em))
            sw = IV.from_int(0)
            swk = IV.from_int(0)
            for i in range(n_types):
                wt = iv_counts[i] * (it * iv_k_vec[i] - sh).exp()
                sw = sw + wt
                swk = swk + wt * iv_k_vec[i]
            return swk / sw

        mk_lo = mean_k_iv(t_lo_d)
        mk_hi = mean_k_iv(t_hi_d)
        assert mk_lo.hi < iv_kbar.lo and mk_hi.lo > iv_kbar.hi, "t_dec bracket failed to enclose true t_lov*"

        # By convexity of KL: since mk_lo < kbar < mk_hi, a convex mix of p(t_lo) and p(t_hi)
        # is feasible at kbar, so D_lov(kbar) <= max(KL(p(t_lo)||u), KL(p(t_hi)||u)).
        def kl_primal_at_t(td: Decimal) -> IV:
            it = IV(td, td)
            with localcontext() as ctx:
                ctx.prec = PREC
                em = [((it * iv_k_vec[i]).lo + (it * iv_k_vec[i]).hi) / Decimal(2) for i in range(n_types)]
            sh = IV(max(em))
            sw = IV.from_int(0)
            swk = IV.from_int(0)
            for i in range(n_types):
                wt = iv_counts[i] * (it * iv_k_vec[i] - sh).exp()
                sw = sw + wt
                swk = swk + wt * iv_k_vec[i]
            kp = swk / sw
            return it * kp - (sh + sw.ln() - iv_log_nz)

        kl_lo_t = kl_primal_at_t(t_lo_d)
        kl_hi_t = kl_primal_at_t(t_hi_d)
        iv_dkl_lov = IV(iv_dkl_lov_lb.lo, max(kl_lo_t.hi, kl_hi_t.hi))

        types_s = types
        lcs_s = lcs
        idx_active = list(range(n_types))
        log_ref_f = math.log(n_nonzero)
        iv_log_ref = iv_log_nz

        # Exact Markov B_0-leakage sandwich s_0 in [kbar / k_max_B0, kbar / k_min_B0]
        k_b0_ivs = [iv_k_vec[i] for i in range(n_types) if types[i, bad_idx] == 0]
        iv_k_min_b0 = IV(min(x.lo for x in k_b0_ivs), min(x.hi for x in k_b0_ivs))
        iv_k_max_b0 = IV(max(x.lo for x in k_b0_ivs), max(x.hi for x in k_b0_ivs))
        iv_s0_min = iv_kbar / iv_k_max_b0
        iv_s0_max = iv_kbar / iv_k_min_b0

    # 2. Full e_1..e_d Donsker-Varadhan optimization (float64 Newton)
    e_mat_f = elem_sym_float(types_s, cos_f, d)
    targets_f = np.array([-(math.comb(d, r) * (2.0 ** r)) / denom_f for r in range(1, d + 1)], dtype=np.float64)
    f_centered = e_mat_f - targets_f[None, :]
    col_scale = np.maximum(np.max(np.abs(f_centered), axis=0), 1.0)
    f_scaled = f_centered / col_scale[None, :]
    u_svd, s_svd, vt_svd = np.linalg.svd(f_scaled, full_matrices=False)
    keep = s_svd > 1e-12 * s_svd[0]
    f_basis = u_svd[:, keep]
    rank = int(keep.sum())

    def obj_grad(lam: np.ndarray) -> tuple[float, np.ndarray]:
        z = lcs_s + f_basis @ lam
        zm = float(z.max())
        ez = np.exp(z - zm)
        s_ez = float(ez.sum())
        return zm + math.log(s_ez) - log_ref_f, (ez @ f_basis) / s_ez

    def hess(lam: np.ndarray) -> np.ndarray:
        z = lcs_s + f_basis @ lam
        zm = float(z.max())
        ez = np.exp(z - zm)
        p = ez / ez.sum()
        fc = f_basis - (p @ f_basis)
        return (fc.T * p) @ fc

    res = minimize(
        obj_grad,
        np.zeros(rank, dtype=np.float64),
        jac=True,
        hess=hess,
        method="trust-ncg",
        options={"gtol": 1e-13, "maxiter": 300},
    )
    lam_raw_f = (vt_svd[keep].T @ (res.x / s_svd[keep])) / col_scale

    # Float64 primal diagnostics (cap ratio, shell shares, residual, B0 mass)
    z_f = lcs_s + f_centered @ lam_raw_f
    zm_f = float(z_f.max())
    ez_f = np.exp(z_f - zm_f)
    s_f = float(ez_f.sum())
    log_p_f = z_f - zm_f - math.log(s_f)
    p_f = np.exp(log_p_f)
    dkl_primal_f = float(np.sum(p_f * (log_p_f + log_ref_f - lcs_s)))
    dkl_dual_f = -(zm_f + math.log(s_f) - log_ref_f)
    max_q_cap = float(np.max(np.exp(log_p_f - lcs_s))) * denom_f
    moment_resid = float(np.max(np.abs((p_f @ f_centered) / col_scale)))
    b0_mass_qstar = 0.0 if is_exact_tight else float(p_f[types_s[:, bad_idx] == 0].sum())
    shells = {
        f"b{b}": float(p_f[types_s[:, bad_idx] == b].sum())
        for b in range(0 if not is_exact_tight else 1, d + 1)
    }

    # 3. Independent 100-digit interval certification of D_full_LB at EXACT float64 lam_raw
    iv_lam = [iv_from_float(float(x)) for x in lam_raw_f]
    dots: list[IV] = []
    mids: list[Decimal] = []
    for idx in idx_active:
        acc = IV.from_int(0)
        e_row = iv_e_mat[idx]
        for r in range(d):
            acc = acc + iv_lam[r] * (e_row[r] - iv_targets[r])
        dots.append(acc)
        with localcontext() as ctx:
            ctx.prec = PREC
            mids.append((acc.lo + acc.hi) / Decimal(2))
    shift_full = IV(max(mids))
    s_full = IV.from_int(0)
    for pos, idx in enumerate(idx_active):
        s_full = s_full + iv_counts[idx] * (dots[pos] - shift_full).exp()
    iv_dkl_sub_lb = -(shift_full + s_full.ln() - iv_log_ref)
    if is_exact_tight:
        iv_dkl_full_lb = iv_dkl_sub_lb + iv_dkl_lov
        # Since exact D_exc = D_dkl_sub_lb on tight exact integer C_5^4, C_5^6:
        dkl_exc_lb_dec = iv_dkl_sub_lb.lo
    else:
        iv_dkl_full_lb = iv_dkl_sub_lb
        with localcontext() as ctx:
            ctx.prec = PREC
            ctx.rounding = ROUND_FLOOR
            dkl_exc_lb_dec = iv_dkl_full_lb.lo - iv_dkl_lov.hi

    # 4. Certified conditional B>=1 KL lower bound (allowing ALL B_0-leakage obeying K_hat = kbar!)
    if is_exact_tight:
        dkl_cond_b1_lb_dec = iv_dkl_sub_lb.lo
        cond_cert = {
            "exact_b0_zero": True,
            "s0_interval_lo": "0",
            "s0_interval_hi": "0",
            "dkl_cond_b1_lb_nats": None if dkl_cond_b1_lb_dec is None else float(dkl_cond_b1_lb_dec),
        }
    else:
        if iv_s0_max.hi >= Decimal(1):
            dkl_cond_b1_lb_dec = None
            cond_cert = {
                "exact_b0_zero": False,
                "s0_interval_lo": str(iv_s0_min.lo)[:24],
                "s0_interval_hi": "1",
                "raw_markov_s0_max": str(iv_s0_max.hi)[:24],
                "dkl_cond_b1_lb_nats": None,
                "note": "Markov upper bound on s_0 is >= 1 (small M regime); conditional B>=1 linear-fractional bound skipped to avoid s_0=1 pole.",
            }
        else:
            m_b0 = types[:, bad_idx] == 0
            idx_b0 = [i for i in range(n_types) if m_b0[i]]
            idx_b1 = [i for i in range(n_types) if not m_b0[i]]
            e_b0_f = elem_sym_float(types[m_b0], cos_f, d)
            rhs_b0_f = e_b0_f @ lam_raw_f
            k_b0_f = k_hat_f[m_b0]
            s0_lo_f = iv_s0_min.to_float()
            s0_hi_f = iv_s0_max.to_float()
            # Pick exact (alpha, mu) at whichever endpoint is worst for this lam_raw
            a1, mu1 = exact_piecewise_min_mu(rhs_b0_f, k_b0_f, s0_lo_f, kbar_f)
            a2, mu2 = exact_piecewise_min_mu(rhs_b0_f, k_b0_f, s0_hi_f, kbar_f)
            best_cond_lb = Decimal("-1e9")
            best_mu_f = mu2
            best_alpha_iv = IV.from_int(0)
            iv_lam_dot_ebar = IV.from_int(0)
            for r in range(d):
                iv_lam_dot_ebar = iv_lam_dot_ebar + iv_lam[r] * iv_targets[r]
            # Precompute exact interval lse on B>=1 for lam_raw
            b1_dots: list[IV] = []
            b1_mids: list[Decimal] = []
            for idx in idx_b1:
                acc = IV.from_int(0)
                e_row = iv_e_mat[idx]
                for r in range(d):
                    acc = acc + iv_lam[r] * e_row[r]
                b1_dots.append(acc)
                with localcontext() as ctx:
                    ctx.prec = PREC
                    b1_mids.append((acc.lo + acc.hi) / Decimal(2))
            sh_b1 = IV(max(b1_mids))
            s_b1 = IV.from_int(0)
            for pos, idx in enumerate(idx_b1):
                s_b1 = s_b1 + iv_counts[idx] * (b1_dots[pos] - sh_b1).exp()
            iv_lse_b1 = sh_b1 + s_b1.ln() - iv_log_b1

            for mu_cand in (mu1, mu2):
                iv_mu = iv_from_float(mu_cand)
                # Exact certified alpha >= max_{chi in B_0\{0}} (lam.e(chi) - mu*K_hat(chi))
                alpha_hi = None
                for idx in idx_b0:
                    acc = IV.from_int(0)
                    e_row = iv_e_mat[idx]
                    for r in range(d):
                        acc = acc + iv_lam[r] * e_row[r]
                    diff = acc - iv_mu * iv_k_vec[idx]
                    if alpha_hi is None or diff.hi > alpha_hi:
                        alpha_hi = diff.hi
                assert alpha_hi is not None
                iv_alpha = IV(alpha_hi, alpha_hi)
                # Monotone linear-fractional in s0 -> exact min is at endpoints s0_min, s0_max
                g_at_min = (iv_lam_dot_ebar - iv_alpha * iv_s0_min - iv_mu * iv_kbar) / (IV.from_int(1) - iv_s0_min) - iv_lse_b1
                g_at_max = (iv_lam_dot_ebar - iv_alpha * iv_s0_max - iv_mu * iv_kbar) / (IV.from_int(1) - iv_s0_max) - iv_lse_b1
                cand_lb = min(g_at_min.lo, g_at_max.lo)
                if cand_lb > best_cond_lb:
                    best_cond_lb = cand_lb
                    best_mu_f = mu_cand
                    best_alpha_iv = iv_alpha
            dkl_cond_b1_lb_dec = best_cond_lb
            cond_cert = {
                "exact_b0_zero": False,
                "s0_interval_lo": str(iv_s0_min.lo)[:24],
                "s0_interval_hi": str(iv_s0_max.hi)[:24],
                "mu_cert": best_mu_f,
                "alpha_cert_hi": float(best_alpha_iv.hi),
                "dkl_cond_b1_lb_nats": None if dkl_cond_b1_lb_dec is None else float(dkl_cond_b1_lb_dec),
            }

    dkl_full_lb_f = float(iv_dkl_full_lb.lo)
    dkl_lov_f = iv_dkl_lov.to_float()
    dkl_lov_width = float(iv_dkl_lov.hi - iv_dkl_lov.lo)
    dkl_exc_lb_f = float(dkl_exc_lb_dec)

    return {
        "label": label,
        "q": q,
        "d": d,
        "M": m_int,
        "rho_effective": m_int ** (1.0 / d),
        "feasible": True,
        "is_exact_tight_integer": is_exact_tight,
        "n_nonzero": n_nonzero,
        "n_b1": n_b1,
        "n_types_active": len(idx_active),
        "constraint_rank": rank,
        "kbar_float": kbar_f,
        "kbar_interval_lo": str(iv_kbar.lo)[:28],
        "kbar_interval_hi": str(iv_kbar.hi)[:28],
        "dkl_full_lb_nats": dkl_full_lb_f,
        "dkl_full_primal_float": dkl_primal_f if not is_exact_tight else dkl_primal_f + dkl_lov_f,
        "dkl_lov_nats": dkl_lov_f,
        "dkl_lov_interval_width": dkl_lov_width,
        "dkl_excess_over_lov_lb_nats": dkl_exc_lb_f,
        "dkl_cond_b1_lb_nats": None if dkl_cond_b1_lb_dec is None else float(dkl_cond_b1_lb_dec),
        "dkl_full_minus_ln_b0_lb_nats": float(iv_dkl_full_lb.lo - (iv_n_nz / iv_n_b1).ln().hi),
        "primal_dual_gap_float": abs(dkl_primal_f - dkl_dual_f),
        "max_scaled_moment_residual": moment_resid,
        "max_q_over_fourier_cap": max_q_cap,
        "b0_mass_qstar": b0_mass_qstar,
        "pinsker_tv_exc_lb": math.sqrt(max(dkl_exc_lb_f, 0.0) / 2.0),
        "lambda_raw": [float(x) for x in lam_raw_f],
        "cond_b1_certificate": cond_cert,
        "gibbs_shell_shares": shells,
        "interval_precision_digits": PREC,
    }


def main() -> int:
    c7_consts = iv_cycle_constants(7)
    c5_consts = iv_cycle_constants(5)

    values: dict[str, float] = {}
    c5_control: dict[str, float] = {}
    c7_floor: dict[str, Any] = {}
    c7_ceil: dict[str, Any] = {}
    c5_floor: dict[str, Any] = {}
    c5_ceil: dict[str, Any] = {}
    integer_bounds: dict[str, Any] = {}

    for d in DIMS:
        v7 = c7_consts["vartheta"] ** d
        f7, ce7 = exact_floor_ceil(v7)
        v5 = c5_consts["vartheta"] ** d
        f5, ce5 = exact_floor_ceil(v5)
        integer_bounds[f"d{d}"] = {
            "C7_vartheta_pow_d_lo": str(v7.lo)[:35],
            "C7_vartheta_pow_d_hi": str(v7.hi)[:35],
            "C7_floor": f7,
            "C7_ceil": ce7,
            "C5_sqrt5_pow_d_lo": str(v5.lo)[:35],
            "C5_sqrt5_pow_d_hi": str(v5.hi)[:35],
            "C5_floor": f5,
            "C5_ceil": ce5,
        }

        r7_fl = solve_integer_m_case(7, d, f7, c7_consts, f"C7_d{d}_floor_M{f7}")
        r7_ce = solve_integer_m_case(7, d, ce7, c7_consts, f"C7_d{d}_ceil_M{ce7}")
        r5_fl = solve_integer_m_case(5, d, f5, c5_consts, f"C5_d{d}_floor_M{f5}")
        r5_ce = solve_integer_m_case(5, d, ce5, c5_consts, f"C5_d{d}_ceil_M{ce5}")

        c7_floor[f"d{d}"] = r7_fl
        c7_ceil[f"d{d}"] = r7_ce
        c5_floor[f"d{d}"] = r5_fl
        c5_ceil[f"d{d}"] = r5_ce

        values[f"d{d}"] = r7_fl["dkl_excess_over_lov_lb_nats"]
        c5_control[f"d{d}"] = r5_fl["dkl_excess_over_lov_lb_nats"]

    payload = {
        "species": "species1",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "values": values,
        "c5_control": c5_control,
        "is_certified_all_coords": True,
        "assumes_irrational_integer_size": False,
        "certification_scope": {
            "is_certified_all_7d_coordinates": True,
            "assumes_irrational_integer_size": False,
            "object_certified": (
                "Exact 100-digit directed-rounding interval Donsker-Varadhan lower bound "
                "D_exc_LB = D_full_LB - D_lov_UB on D_KL(q || u_{Z_q^d\\{0}}) - D_lov for "
                "every 0-1 independent set I in C_7^{boxplus d} of literal integer size "
                "M = floor(vartheta(C_7)^d) in {121,401,1333,4424}, plus exact infeasibility "
                "certificates (kbar < 0, D_KL >= +inf) for M = ceil(vartheta(C_7)^d) in "
                "{122,402,1334,4425}."
            ),
            "proves_theta_c7_below_vartheta": False,
            "c5_null_separation_passed": all(v <= 1e-9 for v in c5_control.values()),
            "why_not_theta_obstruction": (
                "Repairing p3_w23's irrational-|I| assumption preserves strict positivity on "
                "tight C_5 at M = floor(sqrt(5)^d) = (25,55,125,279) (D_exc_LB = 0.015421, "
                "0.011534, 0.008650, 0.005888 >> 1e-9), so Gate v8 species1.c5_null_separation "
                "strictly FAILS. Moreover, M = ceil(vartheta^d) infeasibility is only Lovasz's "
                "theorem (Bucket 3), and at M = floor(vartheta^d) the minimizing Gibbs spectrum "
                "q* satisfies the pointwise Fourier cap with wide margin (0.0298 down to 0.0032)."
            ),
        },
        "diagnostics": {
            "exact_integer_bounds": integer_bounds,
            "c7_floor": c7_floor,
            "c7_ceil": c7_ceil,
            "c5_floor": c5_floor,
            "c5_ceil": c5_ceil,
        },
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
