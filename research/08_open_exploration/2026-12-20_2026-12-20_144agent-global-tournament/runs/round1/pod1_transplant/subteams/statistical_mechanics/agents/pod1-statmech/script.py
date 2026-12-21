#!/usr/bin/env python3
"""Quantitative obstruction to statistical-mechanics upper bounds on Theta(C7).

Pod 1d (statistical mechanics / cluster expansions), subteam lead artifact.

What this script computes (all deterministic, no randomness):

A. Certified rational interval for vartheta(C7) = 7 cos(pi/7)/(1+cos(pi/7)),
   using a 90-digit Decimal evaluation of cos(pi/7).

B. Exact independence polynomials Z_{C7}(x) and Z_{C7^2}(x) (C7^⊠2) by an exact
   integer transfer matrix over the 29 independent sets of C7.  For C7^2 this
   reproduces i_10 = 980 and Z(1) = 1,796,859 and the real-rootedness / minimum
   zero modulus 0.07315032478886943 recorded in the obstruction map (Bucket 28).

C. Four quantitative "contraction-regime" thresholds on C7^d (d=1..7), where
   N = 7^d, closed-neighbourhood size 3^d, degree D_d = 3^d - 1:
     * target density rho_d = (vartheta(C7)/7)^d of a hypothetical
       (vartheta-eps)^d independent set;
     * rigorous activity lower bound lambda_min(rho_d) = rho_d/(1-rho_d)
       (monotonicity of the hard-core model in the edge set);
     * rigorous Kotecky-Preiss/Mayer convergence threshold
       lambda_KP(d) = 1/(e * 3^d);
     * exact Bethe/tree uniqueness threshold
       lambda_u(D) = (D-1)^(D-1)/(D-2)^D  (D>=3), lambda_u(2)=+infinity.
   Exact rational/interval comparisons give:
     lambda_min(rho_d) > lambda_KP(d) for every d=1..7, with ratio
     e * (3*vartheta/7)^d / (1-rho_d) growing like 1.4219^d;
     lambda_min(rho_d) > lambda_u(3^d-1) for every d >= 3 (and not at d=2);
     lambda_min(rho_d) > 1/(3^d-2) (Dobrushin sufficient bound) for d >= 2.
   So even the sharp exact tree benchmark is already outside the attainable
   unordered/contracting regime at the capacity-scale density for d >= 3.

D. Exact hard-core densities of C7 (d=1) and C7^2 (d=2) computed from the exact
   independence polynomials at the relevant thresholds.  On C7^2 the density at
   the Lee-Yang zero-free radius (0.07315) is 0.0457, at lambda_min(rho_2) is
   0.0933, at the tree uniqueness threshold 0.4903 is 0.1121, while the target
   density is rho_2 = 0.2246 > alpha(C7^2)/49 = 10/49 = 0.2041.  Thus the
   Lee-Yang zero-free disk and the uniqueness regime both sit far below the
   capacity-scale density already for d=2, where the target itself is
   unattainable on the finite graph.

The script prints one JSON object.  Status labels:
  * exact: integer polynomial coefficients, exact rational comparisons;
  * decimal-interval: theta enclosure computed with Decimal;
  * numerical: root moduli and hard-core densities (double precision).

No candidate graph functional is proposed here (negative obstruction artifact).
"""
from __future__ import annotations

import json
import math
from decimal import Decimal, getcontext
from fractions import Fraction

# ---------------------------------------------------------------------------
# Constants and exact rational bounds
# ---------------------------------------------------------------------------
getcontext().prec = 110
PI_STR = (
    "3.14159265358979323846264338327950288419716939937510582097494459230781640628620899"
    "862803482534211706798214808651328230664709384460955058223172535940812848111745028410270193"
)

# Known certified decimal value from the obstruction map:
MAP_THETA = "3.3176672073940954"


def decimal_cos(x: Decimal) -> Decimal:
    """Taylor cos for |x| <= 1, alternating series remainder bounded by next term."""
    term = Decimal(1)
    s = term
    k = 0
    x2 = x * x
    while True:
        k += 2
        term = -term * x2 / Decimal((k - 1) * k)
        if abs(term) < Decimal(1).scaleb(-105):
            break
        s += term
    return s


def theta_decimal_rounded(th_dec: str) -> Decimal:
    return Decimal(th_dec).quantize(Decimal("0.0000000000000001"))


def theta_interval() -> tuple[Fraction, Fraction, str]:
    pi = Decimal(PI_STR)
    c = decimal_cos(pi / Decimal(7))
    theta = Decimal(7) * c / (Decimal(1) + c)
    # Truncate the 110-digit computation to a 40-digit rational enclosure.
    lo = Fraction(int(theta.scaleb(40)), 10**40)
    hi = lo + Fraction(1, 10**40)
    return lo, hi, format(theta, ".50f")


# ---------------------------------------------------------------------------
# Exact independence polynomial via transfer matrix
# ---------------------------------------------------------------------------
class Poly:
    """Sparse polynomial with nonnegative integer coefficients (dict k -> c)."""

    __slots__ = ("c",)

    def __init__(self, coeffs: dict[int, int] | None = None):
        self.c = {k: v for k, v in (coeffs or {}).items() if v}

    @staticmethod
    def zero() -> "Poly":
        return Poly()

    @staticmethod
    def one() -> "Poly":
        return Poly({0: 1})

    @staticmethod
    def mono(k: int) -> "Poly":
        return Poly({k: 1})

    def is_zero(self) -> bool:
        return not self.c

    def __add__(self, other: "Poly") -> "Poly":
        out = dict(self.c)
        for k, v in other.c.items():
            out[k] = out.get(k, 0) + v
        return Poly(out)

    def __mul__(self, other: "Poly") -> "Poly":
        if not self.c or not other.c:
            return Poly.zero()
        out: dict[int, int] = {}
        for i, a in self.c.items():
            for j, b in other.c.items():
                out[i + j] = out.get(i + j, 0) + a * b
        return Poly(out)


def poly_mul_mat(A, B, n):
    C = [[Poly.zero() for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if A[i][k].is_zero():
                continue
            aik = A[i][k]
            for j in range(n):
                if not B[k][j].is_zero():
                    C[i][j] = C[i][j] + aik * B[k][j]
    return C


def poly_pow_mat(M, e, n):
    R = [[Poly.one() if i == j else Poly.zero() for j in range(n)] for i in range(n)]
    while e:
        if e & 1:
            R = poly_mul_mat(R, M, n)
        e >>= 1
        if e:
            M = poly_mul_mat(M, M, n)
    return R


def independent_sets_cycle(p: int) -> list[int]:
    out = []
    for mask in range(1 << p):
        ok = True
        for i in range(p):
            if ((mask >> i) & 1) and ((mask >> ((i + 1) % p)) & 1):
                ok = False
                break
        if ok:
            out.append(mask)
    return out


def compatible_rows(a: int, b: int, p: int) -> bool:
    """Strong-product adjacency between C7 rows: columns equal or adjacent."""
    for i in range(p):
        if (a >> i) & 1:
            for j in range(p):
                if (b >> j) & 1 and ((j - i) % p) in (0, 1, p - 1):
                    return False
    return True


def independence_poly_square_cycle(p: int) -> list[int]:
    """Z_{C_p ⊠ C_p}(x) exactly via trace of a p-th power transfer matrix.

    State = independent set of C_p in one row.  Weight x^{|state|} per row.
    """
    states = independent_sets_cycle(p)
    n = len(states)
    T = [[Poly.zero() for _ in range(n)] for _ in range(n)]
    for i, a in enumerate(states):
        for j, b in enumerate(states):
            if compatible_rows(a, b, p):
                T[i][j] = Poly.mono(bin(b).count("1"))
    Tp = poly_pow_mat(T, p, n)
    z = Poly.zero()
    for i in range(n):
        z = z + Tp[i][i]
    deg = max(z.c)
    return [z.c.get(k, 0) for k in range(deg + 1)]


def poly_eval(coeffs: list[int], x: float) -> float:
    acc = 0.0
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def density(coeffs: list[int], lam: float, n_sites: int) -> float:
    z = poly_eval(coeffs, lam)
    zp = sum(k * c * lam ** (k - 1) for k, c in enumerate(coeffs) if k > 0)
    return lam * zp / (n_sites * z)


def roots_of_poly(coeffs: list[int]) -> list[complex]:
    """Roots of sum coeffs[k] x^k using numpy companion eigenvalues."""
    import numpy as np

    # np.roots expects descending coefficients.
    return list(np.roots(list(reversed(coeffs))))


def json_safe(obj):
    """Convert numpy scalar types (e.g. numpy.bool_) to builtin JSON types."""
    if isinstance(obj, dict):
        return {k: json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_safe(v) for v in obj]
    if type(obj).__module__.startswith("numpy"):
        return obj.item()
    return obj


# ---------------------------------------------------------------------------
# Exact Sturm-sequence certification of the roots of Z_{C7^2}(-x)
# ---------------------------------------------------------------------------
def _ptrim(p):
    p = [Fraction(x) for x in p]
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def _pderiv(p):
    if len(p) <= 1:
        return [Fraction(0)]
    return _ptrim([Fraction(i) * p[i] for i in range(1, len(p))])


def _pdivmod(a, b):
    a = _ptrim(a)
    b = _ptrim(b)
    if b == [0]:
        raise ZeroDivisionError
    q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        d = len(a) - len(b)
        c = a[-1] / b[-1]
        q[d] = c
        for i in range(len(b)):
            a[d + i] -= c * b[i]
        a = _ptrim(a)
    return _ptrim(q), _ptrim(a if a else [0])


def sturm_sequence(p):
    p = _ptrim(p)
    seq = [p, _pderiv(p)]
    while seq[-1] != [Fraction(0)]:
        _, r = _pdivmod(seq[-2], seq[-1])
        if r == [Fraction(0)]:
            break
        seq.append([-x for x in r])
    return seq


def _sign_at_inf(p, plus):
    s = 1 if p[-1] > 0 else -1
    if not plus and (len(p) - 1) % 2 == 1:
        s = -s
    return s


def _variations(seq, point=None, plus=True):
    signs = []
    for p in seq:
        if point is None:
            s = _sign_at_inf(p, plus)
        else:
            v = sum(c * point**i for i, c in enumerate(p))
            if v == 0:
                continue
            s = 1 if v > 0 else -1
        signs.append(s)
    return sum(1 for a, b in zip(signs, signs[1:]) if a != b)


def exact_sturm_certificate(z_coeffs: list[int]) -> dict:
    """Q(x) = Z(-x); positive roots of Q are negatives of roots of Z.

    For the C7^2 independence polynomial all coefficients are positive, so Z has
    no positive roots; Q has all-alternating coefficients so Q has no negative
    roots (Descartes).  Sturm counts prove exactly 10 distinct positive roots of
    Q, hence all 10 roots of Z are real and negative, and isolate the smallest
    one in the rational interval (731503/10^7, 731504/10^7).
    """
    q = [Fraction(z_coeffs[k] * ((-1) ** k)) for k in range(len(z_coeffs))]
    seq = sturm_sequence(q)
    v_inf_neg = _variations(seq, plus=False)
    v_inf_pos = _variations(seq, plus=True)
    v_zero = _variations(seq, point=Fraction(0))
    total_real_q = v_inf_neg - v_inf_pos
    positive_real_q = v_zero - v_inf_pos
    a = Fraction(731503, 10_000_000)
    b = Fraction(731504, 10_000_000)
    roots_below_a = v_zero - _variations(seq, point=a)
    roots_between = _variations(seq, point=a) - _variations(seq, point=b)
    return {
        "Q(x)=Z(-x)_degree": len(q) - 1,
        "sturm_sequence_length": len(seq),
        "distinct_real_roots_of_Q_exact": total_real_q,
        "positive_real_roots_of_Q_exact": positive_real_q,
        "all_10_roots_of_Z_real_negative_exact": (
            total_real_q == 10 and positive_real_q == 10
        ),
        "smallest_zero_modulus_bracket": [
            f"{a.numerator}/{a.denominator}",
            f"{b.numerator}/{b.denominator}",
        ],
        "roots_of_Q_in_(0,731503/1e7)_exact": roots_below_a,
        "roots_of_Q_in_(731503/1e7,731504/1e7)_exact": roots_between,
        "smallest_zero_modulus_bracketed": (roots_below_a == 0 and roots_between == 1),
    }


# ---------------------------------------------------------------------------
def main() -> int:
    th_lo, th_hi, th_dec = theta_interval()
    theta_float = float(th_dec)
    result: dict = {
        "script": "pod1-statmech/script.py",
        "status": {
            "theta_enclosure": "decimal-interval",
            "independence_polynomials": "exact (integer transfer matrix)",
            "threshold_comparisons": "exact rational + certified theta interval",
            "root_moduli_and_densities": "numerical (double precision from exact polynomials)",
            "root_realness_and_min_root_bracket": "exact rational Sturm sequence",
        },
        "theta_C7": {
            "decimal_50_digits": th_dec,
            "rational_lower": str(th_lo),
            "rational_upper": str(th_hi),
            "map_value_rounded_16_digits": MAP_THETA,
            "map_value_matches_decimal_to_16_digits": format(theta_decimal_rounded(th_dec), ".16f") == MAP_THETA,
        },
    }

    # ---- Exact independence polynomials -----------------------------------
    z1 = [1, 7, 14, 7]  # 1 + 7x + 14x^2 + 7x^3
    z2 = independence_poly_square_cycle(7)
    expected_z2 = [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]
    alpha1 = max(k for k, c in enumerate(z1) if c)
    alpha2 = max(k for k, c in enumerate(z2) if c)
    result["independence_polynomials"] = {
        "C7": {"coeffs": z1, "degree": alpha1, "Z(1)": sum(z1), "i_alpha": z1[alpha1]},
        "C7_sq": {
            "coeffs": z2,
            "degree": alpha2,
            "Z(1)": sum(z2),
            "i_alpha": z2[alpha2],
            "matches_obstruction_map_i10_980_and_Z1_1796859": (
                z2 == expected_z2 and z2[10] == 980 and sum(z2) == 1796859
            ),
        },
    }

    # ---- Exact root geometry of Z(C7^2; x) --------------------------------
    roots1 = roots_of_poly(z1)
    roots2 = roots_of_poly(z2)
    max_imag2 = float(max(abs(r.imag) for r in roots2))
    max_real2 = float(max(r.real for r in roots2))
    real_parts_max_imag1 = float(max(abs(r.imag) for r in roots1))
    min_mod2 = float(min(abs(r) for r in roots2))
    min_mod1 = float(min(abs(r) for r in roots1))
    # validate roots by normalized residual on the unit-scaled polynomial
    scale = max(abs(r) for r in roots2)
    resid2 = []
    for r in roots2:
        val = sum(c * r**k for k, c in enumerate(z2))
        mag = sum(abs(c * r**k) for k, c in enumerate(z2))
        resid2.append(abs(val) / mag if mag else 0.0)
    result["lee_yang_roots"] = {
        "C7": {
            "roots": [str(complex(r)) for r in sorted(roots1, key=lambda z: abs(z))],
            "all_real": max(abs(r.imag) for r in roots1) < 1e-12,
            "max_real_part": max(r.real for r in roots1),
            "min_zero_modulus": min_mod1,
            "min_zero_modulus_matches_stage11": abs(min_mod1 - 0.263) < 1e-2,
        },
        "C7_sq": {
            "num_roots": len(roots2),
            "max_abs_imag": max_imag2,
            "max_real_part": max_real2,
            "all_roots_real_negative": (max_imag2 < 1e-9 and max_real2 < 0),
            "min_zero_modulus": min_mod2,
            "map_min_zero_modulus_0.07315": abs(min_mod2 - 0.07315) < 1e-4,
            "max_relative_residual": max(resid2),
            "roots_sorted_by_modulus": [str(complex(r)) for r in sorted(roots2, key=lambda z: abs(z))],
        },
    }
    result["lee_yang_exact_sturm_certificate"] = exact_sturm_certificate(z2)

    # ---- Thresholds and exact comparisons (d = 1..7) -----------------------
    rows = []
    all_kp_gap = True
    tree_gap_from_d = None
    dobrushin_gap_from_d = None
    for d in range(1, 8):
        nd = 7**d
        closed_nbhd = 3**d
        D = closed_nbhd - 1
        # interval for (theta/7)^d
        rho_lo = (th_lo / 7) ** d
        rho_hi = (th_hi / 7) ** d
        rho_mid = (rho_lo + rho_hi) / 2
        # exact monotone interval for lambda_min = rho/(1-rho)
        lmin_lo = rho_lo / (1 - rho_lo)
        lmin_hi = rho_hi / (1 - rho_hi)
        # rigorous Kotecky-Preiss threshold lambda = 1/(e * 3^d)
        # use a rational lower bound for e: 2718281828459045/10^15 < e
        e_lo = Fraction(2718281828459045, 10**15)
        lkp_hi = Fraction(1, 1) / (e_lo * closed_nbhd)  # lambda_KP is slightly below this
        kp_gap = lmin_lo > lkp_hi
        all_kp_gap = all_kp_gap and kp_gap
        # Dobrushin sufficient threshold lambda < 1/(3^d - 2)
        dob = Fraction(1, closed_nbhd - 2)
        dob_gap = lmin_lo > dob
        if dob_gap and dobrushin_gap_from_d is None:
            dobrushin_gap_from_d = d
        # exact Bethe/tree uniqueness threshold
        if D == 2:
            lu = None
            tree_gap = False
            lu_str = "+infinity (degree-2 tree is a line)"
        else:
            lu = Fraction((D - 1) ** (D - 1), (D - 2) ** D)
            tree_gap = lmin_lo > lu
            if tree_gap and tree_gap_from_d is None:
                tree_gap_from_d = d
            lu_str = (
                f"{float(lu):.12g} = {lu.numerator}/{lu.denominator}"
                if D <= 8
                else f"{float(lu):.12g} (exact rational; numerator bit_length={lu.numerator.bit_length()}, denominator bit_length={lu.denominator.bit_length()})"
            )
        rows.append(
            {
                "d": d,
                "sites_7^d": nd,
                "closed_neighborhood_3^d": closed_nbhd,
                "degree_D": D,
                "target_density_rho_d": float(rho_mid),
                "lambda_min_rigorous_lower": float(lmin_lo),
                "lambda_KP_upper": float(lkp_hi),
                "lambda_KP_gap_exact": kp_gap,
                "lambda_min_over_lambda_KP_lower": float(lmin_lo / lkp_hi),
                "dobrushin_1_over_(3^d-2)": float(dob),
                "lambda_min_above_dobrushin_exact": dob_gap,
                "tree_uniqueness_lambda_u": lu_str,
                "lambda_min_above_tree_uniqueness_exact": tree_gap,
                "lambda_min_over_lambda_u": (
                    None
                    if D == 2
                    else float(lmin_lo / lu)
                ),
            }
        )
    result["contraction_thresholds"] = {
        "rows": rows,
        "crossover_summary": {
            "rigorous_KR_KP_gap_all_d_1_to_7": all_kp_gap,
            "dobrushin_gap_first_d": dobrushin_gap_from_d,
            "exact_tree_uniqueness_gap_first_d": tree_gap_from_d,
            "asymptotic_ratio_base_3theta_over_7": 3 * theta_float / 7,
            "note": (
                "lambda_min is a rigorous lower bound on any activity whose hard-core "
                "mean density equals rho_d; lambda_KP is a rigorous Kotecky-Preiss/Mayer "
                "polymer convergence radius; lambda_u is the exact hard-core uniqueness "
                "threshold on the D-regular tree (Bethe/cavity benchmark)."
            ),
        },
    }

    # ---- Exact-polynomial hard-core densities on C7 and C7^2 ---------------
    # C7: lambda values; N=7
    d1_points = {}
    for name, lam in [
        ("lee_yang_radius", min_mod1),
        ("lambda_min_rho1", float((th_lo / 7) / (1 - th_lo / 7))),
        ("lambda_KP_1", 1.0 / (math.e * 3)),
        ("one", 1.0),
        ("ten", 10.0),
    ]:
        d1_points[name] = {"lambda": lam, "density": density(z1, lam, 7)}
    d2_points = {}
    lam_min2 = float((th_lo / 7) ** 2 / (1 - (th_lo / 7) ** 2))
    lu8 = float(Fraction(7**7, 6**8))
    for name, lam in [
        ("lee_yang_radius", min_mod2),
        ("lambda_KP_2", 1.0 / (math.e * 9)),
        ("dobrushin_2", 1.0 / 7.0),
        ("lambda_min_rho2", lam_min2),
        ("tree_uniqueness_lambda_u_8", lu8),
        ("one", 1.0),
        ("ten", 10.0),
    ]:
        d2_points[name] = {"lambda": lam, "density": density(z2, lam, 49)}
    result["hard_core_density_at_thresholds"] = {
        "C7": {
            "target_density_rho1": float(th_lo / 7),
            "alpha_over_N": alpha1 / 7,
            "points": d1_points,
            "target_exceeds_alpha_over_N": bool(float(th_lo / 7) > alpha1 / 7),
        },
        "C7_sq": {
            "target_density_rho2": float((th_lo / 7) ** 2),
            "alpha_over_N": alpha2 / 49,
            "points": d2_points,
            "target_exceeds_alpha_over_N": bool(float((th_lo / 7) ** 2) > alpha2 / 49),
            "density_at_tree_uniqueness_below_target": bool(
                d2_points["tree_uniqueness_lambda_u_8"]["density"]
                < float((th_lo / 7) ** 2)
            ),
            "density_at_lee_yang_radius_below_target": bool(
                d2_points["lee_yang_radius"]["density"] < float((th_lo / 7) ** 2)
            ),
        },
    }

    print(json.dumps(json_safe(result), indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
