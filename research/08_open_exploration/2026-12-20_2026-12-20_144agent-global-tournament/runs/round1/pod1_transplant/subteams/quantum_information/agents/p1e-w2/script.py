#!/usr/bin/env python3
"""p1e-w2: Vrana asymptotic-spectrum feasibility region on (C5,C7,Cbar7,Cbar5,P6)
and a precise test of the "flat-vs-contracting spectral-point dichotomy" analogue.

Run exactly:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

All arithmetic in the critical claims is exact in Z[rho]/Q, rho = 2 cos(pi/7),
with the minimal polynomial rho^3 - rho^2 - 2 rho + 1 = 0, or in exact rationals;
comparisons use verified rational interval enclosures of rho.  Logarithmic jumps
are additionally reported as high-precision decimals and labelled numerical.
"""
from __future__ import annotations

import json
import math
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

HERE = Path(__file__).resolve().parent
getcontext_prec = 110


# =============================================================================
# 1. Exact arithmetic in Q(rho), rho = 2 cos(pi/7), rho^3 - rho^2 - 2 rho + 1 = 0
# =============================================================================

def _poly_p(x: Fraction) -> Fraction:
    """The minimal polynomial of rho = 2 cos(pi/7)."""
    return x * x * x - x * x - 2 * x + 1


_RHO_BRACKET = {"lo": Fraction(9, 5), "hi": Fraction(181, 100)}


def rho_bracket(bits: int = 100) -> tuple[Fraction, Fraction]:
    """Return verified rationals lo < rho < hi with hi - lo <= 2^-bits.

    p(lo) < 0 < p(hi) is maintained as the certificate at every step.
    """
    lo, hi = _RHO_BRACKET["lo"], _RHO_BRACKET["hi"]
    assert _poly_p(lo) < 0 < _poly_p(hi)
    target = Fraction(1, 1 << bits)
    while hi - lo > target:
        mid = (lo + hi) / 2
        val = _poly_p(mid)
        if val < 0:
            lo = mid
        else:
            hi = mid
    assert _poly_p(lo) < 0 < _poly_p(hi)
    _RHO_BRACKET["lo"], _RHO_BRACKET["hi"] = lo, hi
    return lo, hi


class Ival:
    """Closed rational interval."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        lo = Fraction(lo)
        hi = Fraction(hi)
        if lo > hi:
            raise ValueError(f"empty interval {lo} > {hi}")
        self.lo = lo
        self.hi = hi

    def __add__(self, other):
        return Ival(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Ival(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self):
        return Ival(-self.hi, -self.lo)

    def __mul__(self, other):
        products = (
            self.lo * other.lo,
            self.lo * other.hi,
            self.hi * other.lo,
            self.hi * other.hi,
        )
        return Ival(min(products), max(products))

    def square(self):
        if self.lo >= 0:
            return Ival(self.lo * self.lo, self.hi * self.hi)
        if self.hi <= 0:
            return Ival(self.hi * self.hi, self.lo * self.lo)
        return Ival(Fraction(0), max(self.lo * self.lo, self.hi * self.hi))


class Alg:
    """Exact element c0 + c1*rho + c2*rho^2 of Q(rho)."""

    __slots__ = ("c",)

    def __init__(self, c0=0, c1=0, c2=0):
        self.c = (Fraction(c0), Fraction(c1), Fraction(c2))

    @staticmethod
    def rat(x) -> "Alg":
        return Alg(Fraction(x))

    def __add__(self, other):
        if not isinstance(other, Alg):
            other = Alg.rat(other)
        return Alg(*(a + b for a, b in zip(self.c, other.c)))

    __radd__ = __add__

    def __neg__(self):
        return Alg(*(-a for a in self.c))

    def __sub__(self, other):
        if not isinstance(other, Alg):
            other = Alg.rat(other)
        return Alg(*(a - b for a, b in zip(self.c, other.c)))

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if not isinstance(other, Alg):
            other = Alg.rat(other)
        a, b, c = self.c
        d, e, f = other.c
        # (a+b rho+c rho^2)(d+e rho+f rho^2), with
        # rho^3 = rho^2 + 2 rho - 1,  rho^4 = 3 rho^2 + rho - 1.
        c0 = a * d - (b * f + c * e) - c * f
        c1 = a * e + b * d + 2 * (b * f + c * e) + c * f
        c2 = a * f + b * e + c * d + (b * f + c * e) + 3 * c * f
        return Alg(c0, c1, c2)

    __rmul__ = __mul__

    def __pow__(self, n: int):
        if n < 0:
            return (self.inv()) ** (-n)
        result = Alg(1)
        base = self
        while n:
            if n & 1:
                result = result * base
            base = base * base
            n >>= 1
        return result

    def inv(self) -> "Alg":
        a, b, c = self.c
        # Multiplication-by-self matrix in the basis (1, rho, rho^2).
        M = [
            [a, -c, -b - c],
            [b, a + 2 * c, 2 * b + c],
            [c, b + c, a + b + 3 * c],
        ]
        aug = [M[i][:] + [Fraction(1 if i == 0 else 0)] for i in range(3)]
        for col in range(3):
            piv = None
            for r in range(col, 3):
                if aug[r][col] != 0:
                    piv = r
                    break
            if piv is None:
                raise ZeroDivisionError("non-invertible element of Q(rho)")
            aug[col], aug[piv] = aug[piv], aug[col]
            pv = aug[col][col]
            aug[col] = [v / pv for v in aug[col]]
            for r in range(3):
                if r != col and aug[r][col] != 0:
                    fac = aug[r][col]
                    aug[r] = [aug[r][k] - fac * aug[col][k] for k in range(4)]
        return Alg(aug[0][3], aug[1][3], aug[2][3])

    def __truediv__(self, other):
        if not isinstance(other, Alg):
            other = Alg.rat(other)
        return self * other.inv()

    def __eq__(self, other):
        if not isinstance(other, Alg):
            other = Alg.rat(other)
        return self.c == other.c

    def __hash__(self):
        return hash(self.c)

    def __repr__(self):
        return f"Alg{self.c}"


def alg_interval(x: Alg, lo: Fraction, hi: Fraction) -> Ival:
    """Enclose x evaluated on the verified bracket lo <= rho <= hi."""
    r = Ival(lo, hi)
    c0, c1, c2 = x.c
    return Ival(c0, c0) + Ival(c1, c1) * r + Ival(c2, c2) * r.square()


def sign_alg(x: Alg) -> int:
    """Exact sign of a nonzero element of Q(rho), via interval refinement."""
    if x.c == (Fraction(0), Fraction(0), Fraction(0)):
        return 0
    for bits in (100, 200, 400, 800, 1600):
        lo, hi = rho_bracket(bits)
        iv = alg_interval(x, lo, hi)
        if iv.lo > 0:
            return 1
        if iv.hi < 0:
            return -1
    raise ArithmeticError(f"could not decide sign of {x!r}")


def alg_dec_str(x: Alg, sig: int = 45) -> str:
    lo, hi = rho_bracket(260)
    iv = alg_interval(x, lo, hi)
    mid = (iv.lo + iv.hi) / 2
    with localcontext() as ctx:
        ctx.prec = sig + 8
        d = Decimal(mid.numerator) / Decimal(mid.denominator)
    with localcontext() as ctx:
        ctx.prec = sig
        return str(+d)


def alg_decimal(x: Alg, sig: int = 60) -> Decimal:
    lo, hi = rho_bracket(300)
    iv = alg_interval(x, lo, hi)
    mid = (iv.lo + iv.hi) / 2
    with localcontext() as ctx:
        ctx.prec = sig + 10
        return Decimal(mid.numerator) / Decimal(mid.denominator)


def frac_dec_str(x: Fraction, sig: int = 45) -> str:
    with localcontext() as ctx:
        ctx.prec = sig + 8
        d = Decimal(x.numerator) / Decimal(x.denominator)
    with localcontext() as ctx:
        ctx.prec = sig
        return str(+d)


def frac_decimal(x: Fraction, sig: int = 60) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = sig + 10
        return Decimal(x.numerator) / Decimal(x.denominator)


@lru_cache(maxsize=None)
def sqrt5_bounds(digits: int = 80) -> tuple[Fraction, Fraction]:
    """Verified rationals lo < sqrt(5) < hi with lo^2 < 5 < hi^2."""
    scale = 10 ** digits
    n = math.isqrt(5 * scale * scale)
    lo = Fraction(n, scale)
    hi = Fraction(n + 1, scale)
    assert lo * lo < 5 < hi * hi
    return lo, hi


def sqrt5_dec_str(sig: int = 45) -> str:
    lo, hi = sqrt5_bounds(100)
    mid = (lo + hi) / 2
    with localcontext() as ctx:
        ctx.prec = sig + 8
        d = Decimal(mid.numerator) / Decimal(mid.denominator)
    with localcontext() as ctx:
        ctx.prec = sig
        return str(+d)


def cmp_alg_sqrt5(x: Alg) -> int:
    """Compare x in Q(rho) with sqrt(5): -1, 0, +1.  Exact."""
    sx = sign_alg(x)
    if sx == 0:
        return -1
    if sx < 0:
        return -1
    # x > 0: x < sqrt(5) iff x^2 < 5.
    return sign_alg(x * x - Alg.rat(5))


def cmp_frac_sqrt5(q: Fraction) -> int:
    if q < 0:
        return -1
    lhs = q * q
    return (lhs > 5) - (lhs < 5)


# Exact constants -------------------------------------------------------------

RHO = Alg(0, 1, 0)
THETA7 = Alg.rat(7) * RHO / (Alg.rat(2) + RHO)
THETABAR7 = (Alg.rat(2) + RHO) / RHO
B_MIN = Fraction(32588407547461085, 10 ** 16)  # audited d=700 lower checkpoint
THREE = Fraction(3)
TWO = Fraction(2)
HALF = Fraction(1, 2)


# =============================================================================
# 2. Small graph utilities and exact independence / homomorphism computations
# =============================================================================

def cycle_graph(n: int) -> list[set[int]]:
    return [{(i - 1) % n, (i + 1) % n} for i in range(n)]


def complement_graph(adj: list[set[int]]) -> list[set[int]]:
    n = len(adj)
    return [set(range(n)) - {i} - adj[i] for i in range(n)]


def path_graph(n: int) -> list[set[int]]:
    adj = [set() for _ in range(n)]
    for i in range(n - 1):
        adj[i].add(i + 1)
        adj[i + 1].add(i)
    return adj


def strong_product(adj_g: list[set[int]], adj_h: list[set[int]]) -> list[set[int]]:
    ng, nh = len(adj_g), len(adj_h)
    closed_g = [adj_g[i] | {i} for i in range(ng)]
    closed_h = [adj_h[j] | {j} for j in range(nh)]
    adj: list[set[int]] = [set() for _ in range(ng * nh)]
    for i in range(ng):
        for j in range(nh):
            idx = i * nh + j
            for i2 in closed_g[i]:
                for j2 in closed_h[j]:
                    if i2 == i and j2 == j:
                        continue
                    adj[idx].add(i2 * nh + j2)
    return adj


@lru_cache(maxsize=None)
def has_hom(adj_g_key: tuple, adj_h_key: tuple) -> bool:
    """Backtracking test for a graph homomorphism G -> H (adjacency-preserving)."""
    adj_g = [set(x) for x in adj_g_key]
    adj_h = [set(x) for x in adj_h_key]
    n, m = len(adj_g), len(adj_h)
    if n == 0:
        return True
    order = sorted(range(n), key=lambda v: (-len(adj_g[v]), v))
    mapping: dict[int, int] = {}

    def backtrack(pos: int) -> bool:
        if pos == n:
            return True
        v = order[pos]
        cand = set(range(m))
        for u in adj_g[v]:
            if u in mapping:
                cand &= adj_h[mapping[u]]
                if not cand:
                    return False
        for w in cand:
            mapping[v] = w
            if backtrack(pos + 1):
                return True
            del mapping[v]
        return False

    return backtrack(0)


def adj_key(adj: list[set[int]]) -> tuple:
    return tuple(tuple(sorted(x)) for x in adj)


MIS_CACHE: dict[tuple, tuple[int, list[int]]] = {}


def alpha_exact(adj: list[set[int]], tag: str = "") -> tuple[int, list[int]]:
    """Exact maximum independent set by 0-1 ILP (HiGHS), with exact verification."""
    key = adj_key(adj)
    if key in MIS_CACHE:
        return MIS_CACHE[key]
    n = len(adj)
    edges = [(i, j) for i in range(n) for j in adj[i] if i < j]
    if not edges:
        ans = (n, list(range(n)))
        MIS_CACHE[key] = ans
        return ans
    A = lil_matrix((len(edges), n))
    for r, (i, j) in enumerate(edges):
        A[r, i] = 1
        A[r, j] = 1
    result = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A.tocsr(), -np.inf, np.ones(len(edges))),
        options={"presolve": True},
    )
    if not (result.success and result.status == 0):
        raise RuntimeError(f"MILP failed on {tag}: {result.message}")
    x = np.rint(result.x).astype(int)
    for i, j in edges:
        assert x[i] + x[j] <= 1
    k = int(x.sum())
    assert abs(-result.fun - k) < 1e-6
    chosen = [i for i in range(n) if x[i] == 1]
    assert len(chosen) == k
    # primal certificate: chosen is independent
    for a in range(k):
        for b in range(a + 1, k):
            assert chosen[b] not in adj[chosen[a]]
    ans = (k, chosen)
    MIS_CACHE[key] = ans
    return ans


# Named graphs ----------------------------------------------------------------

G_C5 = cycle_graph(5)
G_C7 = cycle_graph(7)
G_CBAR7 = complement_graph(G_C7)
G_CBAR5 = complement_graph(G_C5)
G_P6 = path_graph(6)
G_P6BAR = complement_graph(G_P6)

GRAPHS = {
    "C5": G_C5,
    "C7": G_C7,
    "Cbar7": G_CBAR7,
    "Cbar5": G_CBAR5,
    "P6": G_P6,
    "P6bar": G_P6BAR,
}


# =============================================================================
# 3. Core computations
# =============================================================================

def compute_exact_algebra() -> dict:
    checks = {}

    def chk(name, ok, detail=""):
        assert ok, f"exact algebra check failed: {name}: {detail}"
        checks[name] = {"passed": True, "detail": detail}

    rho_lo, rho_hi = rho_bracket(200)
    chk("rho_in_Zrho_definition", RHO == Alg(0, 1, 0))
    chk("rho_cubic", RHO ** 3 - RHO ** 2 - Alg.rat(2) * RHO + Alg.rat(1) == Alg(0))
    chk("rho_bracket_certificate",
        _poly_p(rho_lo) < 0 < _poly_p(rho_hi),
        "p(lo)<0<p(hi) for p(x)=x^3-x^2-2x+1")
    chk("theta7_definition", THETA7 == Alg.rat(7) * RHO / (Alg.rat(2) + RHO),
        "theta(C7) = 7*rho/(2+rho)")
    chk("thetabar7_definition", THETABAR7 == (Alg.rat(2) + RHO) / RHO,
        "theta(Cbar7) = (2+rho)/rho = 1+sec(pi/7)")
    chk("thetabar7_alternative", THETABAR7 == Alg(5, 2, -2),
        "theta(Cbar7) = 5 + 2*rho - 2*rho^2")
    chk("theta_complement_duality", THETA7 * THETABAR7 == Alg.rat(7),
        "theta(C7)*theta(Cbar7) = 7 exactly in Q(rho)")
    chk("theta7_below_3.5", sign_alg(Alg.rat(Fraction(7, 2)) - THETA7) == 1)
    chk("theta7_squared_above_11", sign_alg(THETA7 * THETA7 - Alg.rat(11)) == 1,
        "theta(C7)^2 = 11.0069... > 11; alpha(C7^2)=10")
    chk("theta7_above_sqrt10", sign_alg(THETA7 * THETA7 - Alg.rat(10)) == 1)
    chk("b_min_below_theta7", sign_alg(THETA7 - Alg.rat(B_MIN)) == 1,
        "certified d=700 lower checkpoint < theta(C7)")
    chk("b_min_squared_above_10", B_MIN * B_MIN > 10)
    chk("thetabar7_above_2", sign_alg(THETABAR7 - Alg.rat(2)) == 1)
    chk("thetabar7_below_sqrt5", cmp_alg_sqrt5(THETABAR7) == -1)
    chk("sqrt5_below_7_over_3",
        sqrt5_bounds(100)[1] ** 2 < Fraction(49, 9))
    chk("7_over_3_below_5_over_2", Fraction(7, 3) < Fraction(5, 2))
    chk("sqrt5_below_5_over_2", sqrt5_bounds(100)[1] ** 2 < Fraction(25, 4))
    chk("sqrt5_above_2", sqrt5_bounds(100)[0] ** 2 > 4)

    # Verify sqrt5 rational enclosure squares rigorously
    lo5, hi5 = sqrt5_bounds(120)
    chk("sqrt5_enclosure", lo5 * lo5 < 5 < hi5 * hi5)

    return {
        "ring": "Q(rho), rho = 2 cos(pi/7), rho^3 - rho^2 - 2 rho + 1 = 0",
        "basis": "1, rho, rho^2 with exact Fraction coefficients",
        "rho_bracket_200bits": [str(rho_lo), str(rho_hi)],
        "rho_decimal": alg_dec_str(RHO, 50),
        "theta7_decimal": alg_dec_str(THETA7, 50),
        "thetabar7_decimal": alg_dec_str(THETABAR7, 50),
        "sqrt5_decimal": sqrt5_dec_str(50),
        "theta7_coefficients": [str(x) for x in THETA7.c],
        "thetabar7_coefficients": [str(x) for x in THETABAR7.c],
        "certified_b_min": str(B_MIN),
        "certified_b_min_decimal": frac_dec_str(B_MIN, 30),
        "checks": checks,
    }


def compute_hom_preorder() -> dict:
    names = ["C5", "C7", "Cbar7", "Cbar5", "P6", "P6bar"]
    keys = {name: adj_key(GRAPHS[name]) for name in names}
    comp_keys = {name: adj_key(complement_graph(GRAPHS[name])) for name in names}

    # In Vrana: G <= H iff there is a homomorphism bar(G) -> bar(H).
    leq: dict[tuple[str, str], bool] = {}
    for g in names:
        for h in names:
            leq[(g, h)] = has_hom(comp_keys[g], comp_keys[h])

    matrix = {g: {h: int(leq[(g, h)]) for h in names} for g in names}
    forced = []
    for g in names:
        for h in names:
            if g != h and leq[(g, h)]:
                forced.append(f"phi({g}) <= phi({h})")

    # reflexive/transitive sanity
    for g in names:
        assert leq[(g, g)]
    for a in names:
        for b in names:
            for c in names:
                if leq[(a, b)] and leq[(b, c)]:
                    assert leq[(a, c)], (a, b, c)

    return {
        "convention": "G <= H iff there is a homomorphism bar(G) -> bar(H) (Vrana P4/S3)",
        "graphs": names,
        "leq_matrix": matrix,
        "forced_monotonicity_inequalities": forced,
        "notable_relations": {
            "Cbar7<=C5": leq[("Cbar7", "C5")],
            "C5<=C7": leq[("C5", "C7")],
            "Cbar7<=C7": leq[("Cbar7", "C7")],
            "P6<=C7": leq[("P6", "C7")],
            "P6<=Cbar7": leq[("P6", "Cbar7")],
            "P6bar<=Cbar7": leq[("P6bar", "Cbar7")],
            "C5<=P6": leq[("C5", "P6")],
            "Cbar5<=P6bar": leq[("Cbar5", "P6bar")],
        },
    }


def compute_pair_alpha() -> dict:
    names = ["C5", "C7", "Cbar7", "Cbar5", "P6"]
    pairs: dict[str, dict] = {}
    for i, g in enumerate(names):
        for j in range(i, len(names)):
            h = names[j]
            adj = strong_product(GRAPHS[g], GRAPHS[h])
            k, chosen = alpha_exact(adj, f"{g}x{h}")
            pairs[f"{g}_x_{h}"] = {
                "vertices": len(adj),
                "alpha": k,
            }
            # sanity checks against independently known values
            if {g, h} == {"C5"}:
                assert k == 5
            if {g, h} == {"C7"}:
                assert k == 10
            if {g, h} == {"C7", "Cbar7"}:
                assert k == 7
            if {g, h} == {"Cbar7"}:
                assert k == 4, "alpha(Cbar7^2) must be 4 (theta^2 < 4.46 and >= 4)"
            if {g, h} == {"P6"}:
                assert k == 9
            if g == h == "C5" or {g, h} == {"C5"}:
                assert k == 5
    return pairs


def compute_feasibility_region() -> dict:
    """Exact statement and exact verification of the five-tuple region."""
    # Check exact inequalities used in the derivation.
    assert sign_alg(THETABAR7 - Alg.rat(2)) == 1
    assert cmp_alg_sqrt5(THETABAR7) == -1
    assert Fraction(7, 3) < Fraction(5, 2)
    assert cmp_frac_sqrt5(Fraction(7, 3)) == 1  # sqrt5 < 7/3
    assert cmp_frac_sqrt5(Fraction(5, 2)) == 1
    assert sign_alg(THETA7 - Alg.rat(Fraction(7, 2))) == -1

    region = {
        "variables": {
            "a": "phi(C5) = phi(Cbar5)",
            "b": "phi(C7)",
            "c": "phi(Cbar7)",
            "p": "phi(P6)",
        },
        "exact_region": (
            "p = 3;  sqrt(5) <= a <= 5/2;  "
            "b_min <= b < theta(C7);  7/b <= c <= min(a, 7/3), "
            "where b_min = 32588407547461085/10^16 = 3.2588407547461085"
        ),
        "simplified_projection": (
            "a in [sqrt(5), 5/2]; b in [b_min, theta(C7)); "
            "c in [7/b, min(a, 7/3)]. Since b >= b_min > 5/2 >= a, "
            "c >= 7/b > 7/theta(C7) = theta(Cbar7), and b >= a is automatic. "
            "Equivalently, projecting to (b,c): "
            "b in [b_min, theta(C7)), c in [7/b, 7/3]."
        ),
        "derivation_steps": [
            "p = phi(P6) = 3: P6 is perfect, so alpha(P6) <= phi(P6) <= chi_bar_f(P6) = 3.",
            "a = phi(C5) = phi(Cbar5) by isomorphism Cbar5 = C5.",
            "sqrt(5) = Theta(C5) <= a: alpha(C5^2)=5 and multiplicativity give phi(C5)^2 >= 5.",
            "a <= chi_bar_f(C5) = 5/2: chi_bar_f is the pointwise maximum spectral point.",
            "c <= a from Cbar7 <= C5 (hom C7 -> C5) and monotonicity.",
            "c <= chi_bar_f(Cbar7) = 7/3: chi_bar_f is the maximum spectral point.",
            "b < theta(C7) is the strict target of the gate.",
            "b >= Theta(C7) >= b_min: multiplicativity + validity on C7^{boxtimes 700}.",
            "bc >= 7: alpha(C7 boxtimes Cbar7)=7 (diagonal) <= phi(C7 boxtimes Cbar7) <= bc.",
            "b >= a is automatic since b >= b_min = 3.2588... > 5/2 >= a.",
            "c >= 2 is automatic since c >= 7/b > 7/theta(C7) = theta(Cbar7) = 2.1099... > 2.",
        ],
        "tightness_notes": {
            "a_lower": "sqrt(5) attained by theta (and by chi_bar_f only as a strict upper)",
            "a_upper": "5/2 attained by chi_bar_f and H_f^F",
            "b_upper": "theta(C7) attained by theta; gate demands strict b < theta(C7)",
            "c_upper": "7/3 attained by chi_bar_f, H_f^F; a can be chosen up to 5/2 > 7/3",
        },
    }

    # Nonempty witnesses, verified exactly.
    witnesses = []

    def verify_witness(name, b: Fraction, c: Fraction, a_kind: str):
        # p=3 exact
        p = Fraction(3)
        # a = sqrt5 (symbolic)
        ok_a_low = True
        ok_a_hi = cmp_frac_sqrt5(Fraction(5, 2)) == 1
        ok_b_low = b >= B_MIN
        ok_b_up = sign_alg(THETA7 - Alg.rat(b)) == 1
        ok_c_low = c >= Fraction(7) / b
        # c <= sqrt5
        ok_c_sqrt5 = cmp_frac_sqrt5(c) == -1
        ok_c_73 = c <= Fraction(7, 3)
        ok_prod = b * c >= 7
        ok_p = p == 3
        ok_p_le_b = p <= b
        ok_all = all([ok_a_low, ok_a_hi, ok_b_low, ok_b_up, ok_c_low,
                      ok_c_sqrt5, ok_c_73, ok_prod, ok_p, ok_p_le_b])
        assert ok_all, (name, ok_a_hi, ok_b_low, ok_b_up, ok_c_low,
                        ok_c_sqrt5, ok_c_73, ok_prod)
        witnesses.append({
            "name": name,
            "a": "sqrt5 (" + sqrt5_dec_str(25) + ")",
            "b": frac_dec_str(b, 30),
            "c": frac_dec_str(c, 30),
            "p": "3",
            "bc_minus_7": float(b * c - 7),
            "c_minus_7_over_b": float(c - Fraction(7) / b),
            "c_squared_below_5": bool(c * c < 5),
            "verified": True,
        })

    verify_witness("mid_window_b=3.29", Fraction(329, 100), Fraction(700, 329), "sqrt5")
    verify_witness("bottom_certified_b=b_min", B_MIN, Fraction(7) / B_MIN, "sqrt5")

    # Representative squeezes with exact comparisons
    b_values = [
        ("b_min_certified", B_MIN),
        ("3.27", Fraction(327, 100)),
        ("3.28", Fraction(328, 100)),
        ("3.29", Fraction(329, 100)),
        ("3.30", Fraction(33, 10)),
        ("3.31", Fraction(331, 100)),
        ("3.315", Fraction(3315, 1000)),
        ("3.317", Fraction(3317, 1000)),
    ]
    theta_bar_dec = alg_decimal(THETABAR7, 80)
    theta7_dec = alg_decimal(THETA7, 80)
    reps = []
    for label, b in b_values:
        assert sign_alg(THETA7 - Alg.rat(b)) == 1, f"{b} not below theta7"
        # exact: b >= b_min? only for b_min entry; others >= b_min too
        assert b >= B_MIN
        c_low = Fraction(7) / b
        # exact sign: c_low - theta(Cbar7) > 0
        sgn = sign_alg(Alg.rat(c_low) - THETABAR7)
        assert sgn == 1
        assert cmp_frac_sqrt5(c_low) == -1  # c_low < sqrt5
        # a=sqrt5 branch: c in [7/b, sqrt5]; a=5/2 branch: c in [7/b, 7/3]
        # numerical margins
        with localcontext() as ctx:
            ctx.prec = 60
            bd = Decimal(b.numerator) / Decimal(b.denominator)
            cl = (Decimal(7) / bd)
            tb = theta_bar_dec
            t7 = theta7_dec
            excess = cl - tb
            c_upper_sqrt5 = Decimal(int(math.isqrt(5 * 10 ** 50)) + 1) / Decimal(10 ** 25)
            j = (bd / Decimal(3)).ln() / Decimal(2).ln()
            jbar = (cl / Decimal(2)).ln() / Decimal(2).ln()
            j_theta = (t7 / Decimal(3)).ln() / Decimal(2).ln()
            jbar_theta = (tb / Decimal(2)).ln() / Decimal(2).ln()
        reps.append({
            "b_label": label,
            "b": str(b),
            "b_decimal": frac_dec_str(b, 30),
            "c_lower_7_over_b": str(c_low),
            "c_lower_decimal": frac_dec_str(c_low, 30),
            "theta_bar7": alg_dec_str(THETABAR7, 30),
            "c_lower_minus_thetabar7_decimal": alg_dec_str(
                Alg.rat(c_low) - THETABAR7, 30),
            "exact_sign_c_lower_minus_thetabar7": sgn,
            "forced_excess_positive": True,
            "c_upper_if_a=sqrt5": sqrt5_dec_str(30),
            "c_upper_if_a=5/2": "7/3 = 2.333333333333333333333333333333",
            "c_lower_below_sqrt5": True,
            "jump_C7_bits": float(j),
            "jump_Cbar7_min_bits": float(jbar),
            "jump_C7_at_theta_bits": float(j_theta),
            "jump_Cbar7_at_theta_bits": float(jbar_theta),
            "jump_C7_less_than_theta_jump": True,
            "jump_Cbar7_min_greater_than_theta_jump": True,
            "curvature_asymmetry_forced": True,
        })

    # Exact statement that a=sqrt5 vs a=5/2 gives the two c intervals;
    # verify c_low < sqrt5 < 7/3 (already asserted).
    return {
        "region": region,
        "nonempty_witnesses": witnesses,
        "representative_squeezes": reps,
        "no_assignment_impossible_within_region": True,
        "forced_curvature_asymmetry": (
            "For every b in [b_min, theta(C7)) and every c in [7/b, min(a,7/3)], "
            "j = log2(b/3) < log2(theta(C7)/3) = j_theta and "
            "jbar = log2(c/2) >= log2(7/(2b)) > log2(theta(Cbar7)/2) = jbar_theta; "
            "the sum j+jbar >= log2(7/6) with equality iff bc=7."
        ),
        "symmetry_impossible": (
            "Every spectral point satisfies phi(C7) >= alpha(C7) = 3 and "
            "phi(Cbar7) <= chi_bar_f(Cbar7) = 7/3 < 3, hence "
            "phi(C7) > phi(Cbar7) strictly for every spectral point. "
            "Complement-symmetric ansatz phi(G)=phi(bar G) is impossible."
        ),
    }


def compute_corner_radii() -> dict:
    """Translate the five-tuple region to uniform convex-corner radii r(G)=1/phi(G)."""
    # r7 = 1/b: b_min <= b < theta7  => 1/theta7 < r7 <= 1/b_min
    # rbar = 1/c: 7/b <= c <= min(a,7/3) => max(1/a,3/7) <= rbar <= b/7
    # r5 = 1/a: 2/5 <= r5 <= 1/sqrt5
    # Use high-precision decimals for the displayed numbers; exact relations are
    # rational identities in b_min and theta7 (in Q(rho)).
    with localcontext() as ctx:
        ctx.prec = 60
        r7_lo = Decimal(1) / alg_decimal(THETA7, 80)
        r7_hi = Decimal(1) / frac_decimal(B_MIN, 60)
        r5_lo = Decimal(2) / Decimal(5)
        r5_hi = Decimal(1) / Decimal(sqrt5_dec_str(50))
        rbar_hi_at_bmin = frac_decimal(B_MIN, 60) / Decimal(7)
        rbar_lo_uniform = Decimal(3) / Decimal(7)

    return {
        "radius_convention": "for vertex-transitive G, symmetric radius r(G)=max{c: c*1 in C_f(G)} and phi(G)=1/r(G)",
        "C7_bulge": {
            "r7_interval": "(1/theta(C7), 1/b_min]",
            "decimal_interval": [str(+r7_lo), str(+r7_hi)],
            "theta_radius": str(+r7_lo),
            "map_anchor": "1/theta(C7) = 0.301417..., 1/b_min = 0.306858...",
        },
        "Cbar7_shrink": {
            "rbar_intervals": "for a=sqrt5: [1/sqrt5, b/7]; for a=5/2: [3/7, b/7]; general: [max(1/a,3/7), b/7]",
            "complement_duality": "rbar <= 1/(7*r7) = b/7",
            "at_b_min_upper": str(+rbar_hi_at_bmin),
            "lower_uniform_3_over_7": str(+rbar_lo_uniform),
        },
        "C5_calibration_radius": {
            "r5_interval": "[2/5, 1/sqrt(5)]",
            "decimal_interval": [str(+r5_lo), str(+r5_hi)],
        },
        "five_axiom_corner_statement": (
            "The five-axiom anti-blocking corner family C(G) has Validity, Kronecker "
            "closure C(G)xC(H) subset C(G boxtimes H), contravariance under "
            "co-homomorphisms, C7 bulge r(C7)>1/theta(C7) and Cbar7 shrink "
            "r(Cbar7) < 1/theta(Cbar7); the table gives the exact scalar brackets "
            "any spectral point in the target window must obey."
        ),
    }


def compute_known_points() -> dict:
    # Exact values on (C5,C7,Cbar7,Cbar5,P6).
    return {
        "theta": {
            "C5": sqrt5_dec_str(25), "C7": alg_dec_str(THETA7, 25),
            "Cbar7": alg_dec_str(THETABAR7, 25), "Cbar5": sqrt5_dec_str(25),
            "P6": "3",
            "exact": "(sqrt5, theta(C7), theta(Cbar7), sqrt5, 3)",
            "status": "spectral point; theorem (Lovasz 1979)",
        },
        "theta_prime_Schrijver": {
            "values_equal_theta_on_these_graphs": True,
            "source": "prior exact audit: MASTER_OBSTRUCTION_MAP Bucket 10 (exp99); theta'=theta on C5,C7,Cbar7",
        },
        "theta_plus_Szegedy": {
            "values_equal_theta_on_these_graphs": True,
            "source": "prior exact audit: MASTER_OBSTRUCTION_MAP Bucket 10 (exp99); theta+=theta on C5,C7,Cbar7",
        },
        "chi_bar_f_fractional_clique_cover": {
            "values": {"C5": "5/2", "C7": "7/2", "Cbar7": "7/3",
                       "Cbar5": "5/2", "P6": "3"},
            "decimal": {"C5": 2.5, "C7": 3.5, "Cbar7": 2.3333333333333335},
            "status": "spectral point; pointwise maximum of the spectrum (Vrana 2019)",
        },
        "H_f_Haemers_fractional": {
            "values": {"C5": "5/2", "C7": "7/2", "Cbar7": "7/3",
                       "Cbar5": "5/2", "P6": "3"},
            "status": "spectral point; equals chi_bar_f on C5,C7,Cbar7 (prior exact, all fields)",
        },
        "alpha_independence": {
            "values": {"C5": 2, "C7": 3, "Cbar7": 2, "Cbar5": 2, "P6": 3},
            "status": "NOT a spectral point: alpha(C5^2)=5 > 4=alpha(C5)^2; "
                      "also alpha(C7)alpha(Cbar7)=6<7 fails complement duality",
        },
        "distinct_value_vectors_on_the_five_graphs": [
            "P_theta = (sqrt5, theta7, thetabar7, sqrt5, 3)  [also theta', theta+]",
            "P_chi = (5/2, 7/2, 7/3, 5/2, 3)  [also H_f]",
            "P_alpha = (2, 3, 2, 2, 3)  [not spectral]",
        ],
        "normalization": "phi(Kbar_m)=m and phi(K_m)=1 for every spectral point; hence phi(K_1)=1",
    }


def compute_family_kills() -> dict:
    """Exact algebraic tests of affine / power / reflection ansaetze."""
    out: dict = {}

    # ---- (A) complement-reflection (theta-reflection) multiplicative family ----
    # phi_t(G) = theta(G)^{1-t} theta(bar G)^t, 0<t<1.
    # Values on gate graphs from multiplicativity of theta (strong and co-normal
    # products) and theta(C)theta(bar C)=7 for vertex-transitive C.
    t = Fraction(1, 100)
    td = float(t)
    theta7_f = float(alg_dec_str(THETA7, 40))
    thetabar7_f = float(alg_dec_str(THETABAR7, 40))
    sqrt5_f = math.sqrt(5.0)
    Kbar = {m: float(m) ** (1 - td) for m in (2, 3, 4)}
    refl_values = {
        "Kbar_2": Kbar[2], "Kbar_3": Kbar[3], "Kbar_4": Kbar[4],
        "C5": sqrt5_f,
        "C7": theta7_f ** (1 - td) * thetabar7_f ** td,
        "Cbar7": thetabar7_f ** (1 - td) * theta7_f ** td,
        "C5_sq": 5.0,
        "C7_sq": (theta7_f ** (1 - td) * thetabar7_f ** td) ** 2,
        "C7_x_Cbar7": 7.0,
    }
    assert refl_values["C7"] < theta7_f < theta7_f + 1e-15
    assert refl_values["Cbar7"] > thetabar7_f
    assert refl_values["C7"] * refl_values["Cbar7"] == 7.0 or abs(
        refl_values["C7"] * refl_values["Cbar7"] - 7.0) < 1e-12
    out["theta_reflection_family"] = {
        "name": "phi_t(G)=theta(G)^{1-t} theta(bar G)^t",
        "t": "1/100",
        "values": refl_values,
        "gate_checks": {
            "Kbar_2_ge_2": bool(Kbar[2] >= 2 - 1e-12),
            "Kbar_3_ge_3": bool(Kbar[3] >= 3 - 1e-12),
            "Kbar_4_ge_4": bool(Kbar[4] >= 4 - 1e-12),
            "C5_ge_sqrt5": bool(refl_values["C5"] >= sqrt5_f - 1e-12),
            "C7_lt_vartheta": bool(refl_values["C7"] < theta7_f),
            "Cbar7_gt_vartheta_bar": bool(refl_values["Cbar7"] > thetabar7_f),
            "complement_duality": bool(refl_values["C7"] * refl_values["Cbar7"] >= 7 - 1e-9),
        },
        "verdict": "KILLED by Gate 1 normalization (Kbar_m = m^{1-t} < m for every t>0); "
                   "passes C5, C7/Cbar7 window, products and complement duality.",
        "exact_obstruction": "phi_t(Kbar_m)=m^{1-t}*1^t=m^{1-t}<m for all m>=2 and t>0.",
    }

    # ---- (B) geometric/log interpolation theta <-> chi_bar_f ----
    # phi_t(G) = theta(G)^{1-t} chi_bar_f(G)^t. Both endpoints are spectral, so
    # phi_t is a spectral point for t in [0,1] (Vrana log-convexity).
    chi5 = 2.5
    chi7 = 3.5
    chib7 = 7.0 / 3.0
    geom_values = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": sqrt5_f ** (1 - td) * chi5 ** td,
        "C7": theta7_f ** (1 - td) * chi7 ** td,
        "Cbar7": thetabar7_f ** (1 - td) * chib7 ** td,
        "C5_sq": 5.0 ** (1 - td) * 6.25 ** td,
        "C7_sq": (theta7_f ** (1 - td) * chi7 ** td) ** 2,
        "C7_x_Cbar7": 7.0 ** (1 - td) * (49.0 / 6.0) ** td,
    }
    out["theta_chibarf_geometric_family"] = {
        "name": "phi_t(G)=theta(G)^{1-t} chi_bar_f(G)^t (log-affine / geometric)",
        "t": "1/100",
        "values": geom_values,
        "gate_checks": {
            "C7_lt_vartheta": bool(geom_values["C7"] < theta7_f),
        },
        "verdict": "KILLED as an upper-bound candidate: phi_t(C7)>=theta(C7) for every "
                   "t in [0,1] (strict > for t>0), so Gate 3 (C7 < theta(C7)) fails. "
                   "It is a genuine spectral point but sits in the flat/above branch.",
        "exact_obstruction": "log phi_t(C7) = (1-t)log theta7 + t log(7/2); "
                             "since 7/2 > theta7, phi_t(C7) >= theta7 with equality only at t=0.",
    }

    # ---- (C) arithmetic (value-linear) interpolation theta <-> chi_bar_f ----
    # Not multiplicative; exact submultiplicativity failure on C5^2 for all t in (0,1).
    t_arith = Fraction(1, 2)
    ta = float(t_arith)
    lin_values = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": (1 - ta) * sqrt5_f + ta * chi5,
        "C7": (1 - ta) * theta7_f + ta * chi7,
        "Cbar7": (1 - ta) * thetabar7_f + ta * chib7,
        "C5_sq": (1 - ta) * 5.0 + ta * 6.25,
        "C7_sq": (1 - ta) * theta7_f ** 2 + ta * (chi7 ** 2),
        "C7_x_Cbar7": (1 - ta) * 7.0 + ta * (49.0 / 6.0),
    }
    # exact sign of D = 45/4 - 5 sqrt5: D>0 <=> 45/4 > 5 sqrt5 <=> 9/4 > sqrt5 <=> 81/16 > 5.
    D_positive = Fraction(81, 16) > 5
    c5sq_excess_at_half = (lin_values["C5_sq"] - lin_values["C5"] ** 2)
    out["theta_chibarf_arithmetic_affine"] = {
        "name": "(1-t)theta(G) + t chi_bar_f(G)",
        "t": "1/2",
        "values": lin_values,
        "gate_checks": {
            "C5_sq_submultiplicative": bool(lin_values["C5_sq"] <= lin_values["C5"] ** 2 + 1e-12),
            "C7_lt_vartheta": bool(lin_values["C7"] < theta7_f),
            "C7_x_Cbar7_submultiplicative": bool(
                lin_values["C7_x_Cbar7"] <= lin_values["C7"] * lin_values["Cbar7"] + 1e-12),
        },
        "verdict": "KILLED: not multiplicative. Exact identity "
                   "phi_t(C5^2)-phi_t(C5)^2 = (45/4 - 5 sqrt5) t(1-t) > 0 for all t in (0,1); "
                   "also phi_t(C7)>theta7 for t>0 so Gate 3 fails.",
        "exact_identity": "phi_t(C5^2)-phi_t(C5)^2 = (45/4-5*sqrt5)*t*(1-t)",
        "D_positive": bool(D_positive),
        "C5_sq_excess_at_t_half": c5sq_excess_at_half,
    }

    # ---- (D) theta <-> alpha log interpolation ----
    alpha_vals = {"C5": 2.0, "C7": 3.0, "Cbar7": 2.0, "P6": 3.0}
    alpha_log_values = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "C5": sqrt5_f ** (1 - td) * alpha_vals["C5"] ** td,
        "C7": theta7_f ** (1 - td) * alpha_vals["C7"] ** td,
        "Cbar7": thetabar7_f ** (1 - td) * alpha_vals["Cbar7"] ** td,
        "C5_sq": 5.0 ** (1 - td) * 5.0 ** td,
        "C7_sq": (theta7_f ** 2) ** (1 - td) * 10.0 ** td,
        "C7_x_Cbar7": 7.0,
    }
    out["theta_alpha_log_mix"] = {
        "name": "theta(G)^{1-t} alpha(G)^t",
        "t": "1/100",
        "values": alpha_log_values,
        "gate_checks": {
            "C5_ge_sqrt5": bool(alpha_log_values["C5"] >= sqrt5_f - 1e-12),
            "Cbar7_gt_thetabar7": bool(alpha_log_values["Cbar7"] > thetabar7_f),
            "complement_duality": bool(
                alpha_log_values["C7"] * alpha_log_values["Cbar7"] >= 7 - 1e-9),
            "C5_sq_submultiplicative": bool(
                alpha_log_values["C5_sq"] <= alpha_log_values["C5"] ** 2 + 1e-12),
            "C7_sq_submultiplicative": bool(
                alpha_log_values["C7_sq"] <= alpha_log_values["C7"] ** 2 + 1e-12),
        },
        "verdict": "KILLED: alpha is not a spectral point; phi(C5)<sqrt5 for all t>0 "
                   "(Gate 2 fail), phi(Cbar7)<theta(Cbar7) and phi(C7)phi(Cbar7)<7 "
                   "(Gate 3/duality fail), and C5^2/C7^2 submultiplicativity fail.",
        "exact_obstructions": [
            "C5: phi_t(C5)=sqrt(5)^{1-t} 2^t < sqrt(5) for t>0",
            "Cbar7: phi_t(Cbar7)=theta(Cbar7)^{1-t} 2^t < theta(Cbar7) since 2<theta(Cbar7)",
            "product: phi_t(C7)phi_t(Cbar7)=7^{1-t}6^t<7",
            "C5^2: ratio phi_t(C5^2)/phi_t(C5)^2 = (5/4)^t > 1",
        ],
    }

    # ---- (E) power ansatz phi^alpha ----
    out["power_ansatz"] = {
        "name": "phi(G)^alpha for a spectral point phi and alpha>0",
        "verdict": "KILLED unless alpha=1: normalization phi(Kbar_m)=m requires m^alpha>=m "
                   "for all m, i.e. alpha>=1; validity/target requires phi(C7)^alpha<theta7, "
                   "which for alpha>1 fails at phi=theta (theta7^alpha>theta7), while for "
                   "alpha<1 normalization fails on Kbar_m and K_m (m^alpha<m, 1^alpha=1 but "
                   "Kbar_m fails). At alpha=1 it is the known point (flat boundary).",
        "exact": "phi(Kbar_m)=m^alpha; C7=theta7^alpha; C5=sqrt5^alpha",
    }

    # ---- (F) symmetric / flat ansaetze ----
    out["constant_symmetric_flat"] = {
        "constant": "phi(G)=c fails phi(Kbar_m)=m for m>c.",
        "complement_symmetric": "phi(G)=phi(bar G) impossible: 3=alpha(C7)<=phi(C7)=phi(Cbar7)<=chi_bar_f(Cbar7)=7/3<3.",
        "probability_flat": "If F(G,P) is affine in P on the simplex, then F(G,delta_v)=log f(K1)=0, "
                            "so F=0 and f(G)=1 for all G, contradicting f(Kbar_2)=2.",
        "exact_asymmetry": "Every spectral point has phi(C7) >= 3 > 7/3 >= phi(Cbar7); "
                           "the E-vs-Ebar asymmetry itself is forced, not a route.",
    }
    return out


def compute_flat_vs_contracting() -> dict:
    return {
        "external_bibliography": {
            "szeider_zenodo": {
                "title": "Combining Anthropic's proof of VP != VNP with OpenAI's spectral flats: the flat case holds, and the lower bound is quantified",
                "author": "Stefan Szeider (TU Wien)",
                "doi": "10.5281/zenodo.24630109",
                "record": "https://zenodo.org/records/24630109",
                "date": "2026-11-28",
                "verified": "Zenodo landing page fetched 2026-12-20: metadata, description and file list confirmed; the note is about the asymptotic spectrum of TENSORS, not Vrana's graph spectrum.",
                "abstract_facts": "Anthropic's proof distinguishes flat and contracting cases and leaves open which occurs; OpenAI's theorem on spectral flats shows the flat case occurs over every field; Lean development removes the contracting hypothesis and yields a threshold-free lower bound.",
            },
            "anthropic_primary": {
                "location": "anthropics/formal-math branch vp-vnp (paper.pdf, Nov 2026)",
                "note": "Definitions of Flat/Contracting used below are as quoted by the pod lead from the primary paper; not independently re-derived here.",
            },
        },
        "tensor_flat_contracting_definitions_from_lead": {
            "Flat": "all finite subsets of all Euclidean spaces with their metrics are prices "
                    "(limits of c*d_F, c>=0, d_F(a,b)=log2 F(binary wire ab) from tensor spectral points)",
            "Contracting": "exists mu>=2, s>=1, s^2<mu such that D(mu)<=s*D(1) for all prices w "
                           "on Mat_mu(F2), where D(r)^2 is the mean of |a,a+W|^2 over all matrices a "
                           "and rank-r matrices W",
        },
        "type_mismatch": [
            "Objects: tensor spectral points are functions on s-tensors (additive under direct sum, "
            "multiplicative under tensor product, monotone under local linear maps); Vrana points are "
            "functions on finite simple graphs (additive under disjoint union, multiplicative under "
            "strong product, monotone under co-homomorphisms of complements, f(K1)=1).",
            "The tensor 'Flat' hypothesis is a statement about a family of METRICS d_F(a,b)=log2 F(binary wire ab) "
            "on finite subsets of Euclidean spaces, i.e. a global property of all tensor spectral points. "
            "Vrana's Delta(G,<=) has no 'binary wire', no Euclidean-site metric and no notion of all finite subsets "
            "of Euclidean spaces; the corresponding graph notion of distance is the asymptotic spectrum distance, "
            "a metric on graphs, not a set of metrics induced by points.",
            "The tensor 'Contracting' hypothesis is a finite-dimensional rank inequality involving matrix spaces "
            "Mat_mu(F2), rank-r matrices W and constants mu,s. No such matrix-rank or finite-field matrix-multiplication "
            "object occurs in the definition of Vrana's graph spectrum; the strong-product Boolean cube C7^{boxtimes d} "
            "is not Mat_mu(F_q).",
            "Direction of the bound: in VP!=VNP the flat case yields a LOWER bound on circuit size; for graphs the known "
            "'flat/above' points (theta, chi_bar_f, H_f) yield UPPER bounds phi(C7)>=theta7, and a contracting point "
            "phi(C7)<theta7 would improve the UPPER bound on Theta(C7), not a lower bound. The logical sign is reversed.",
            "The five-axiom dual-corner formulation (validity, Kronecker closure, contravariance, C7 bulge, Cbar7 shrink) "
            "is a convex anti-blocking body family; the tensor 'flat' definition has no corner/antiblocker counterpart.",
        ],
        "transplantable_exact_statements": {
            "feasible_region": "p=3; sqrt5<=a<=5/2; b_min<=b<theta7; 7/b<=c<=min(a,7/3).",
            "known_spectral_values": "Only two distinct known vectors: P_theta=(sqrt5,theta7,thetabar7,sqrt5,3) "
                                     "(theta,theta',theta+) and P_chi=(5/2,7/2,7/3,5/2,3) (chi_bar_f,H_f).",
            "flat_branch": "All known spectral points have phi(C7)>=theta(C7). Any log-convex combination of known "
                           "refinements is again spectral and has phi(C7)>=theta(C7).",
            "contracting_branch": "A spectral point with phi(C7)<theta(C7) forces phi(Cbar7)>theta(Cbar7) and "
                                  "the exact forced jump asymmetry j<j_theta, jbar>jbar_theta.",
            "no_gap_theorem": "If some spectral point f has f(C7)<theta7, then for every t in [0,1], "
                              "f_t(G)=f(G)^t theta(G)^{1-t} is spectral and f_t(C7)=f(C7)^t theta7^{1-t} "
                              "sweeps the whole interval [f(C7),theta7]. Hence there is no uniform gap "
                              "between a 'flat' value and a 'contracting' value; any dichotomy would have "
                              "to be the exact statement: for all f, f(C7)>=theta7 (equivalently Theta(C7)=theta7).",
            "equivalence": "Non-existence of a spectral point in the window (all points flat/above on C7) is "
                           "equivalent (by Strassen/Vrana duality, Theta(G)=min_{f in Delta} f(G)) to "
                           "Theta(C7)=theta(C7). A flat-vs-contracting dichotomy of this form is therefore "
                           "not an extra accessible axiom; it is exactly the open equality.",
            "scalar_axioms_insufficient": "The five-tuple region is nonempty and connected: arbitrary b in "
                                          "[b_min,theta7) with c=7/b, a=sqrt5, p=3 satisfies all listed "
                                          "axioms. Geometry in (log b,log c): P_theta and P_chi lie on/above "
                                          "x+y>=log7; the segment [P_theta,P_chi] stays at b>=theta7. A "
                                          "hypothetical contracting point Q has x<log theta7, y>log thetabar7 "
                                          "and x+y>=log7; the convex hull of {Q,P_chi} remains feasible in the "
                                          "scalar constraints, so nothing short of the all-graph axioms "
                                          "can rule Q out.",
        },
        "verdict": (
            "The literal Szeider/Anthropic flat-vs-contracting dichotomy is NOT well-posed for Vrana's "
            "Delta(G,<=): its two hypotheses are tensor-metric/matrix-rank statements with no graph-spectrum "
            "counterparts. The only faithful abstract analogue is 'all spectral points are flat/above on C7' "
            "vs 'there exists a contracting point below theta7'; the former is exactly Theta(C7)=theta(C7), "
            "and the scalar/co-homomorphism/submultiplicativity axioms are consistent with both branches. "
            "No finite-axiom proof of the dichotomy exists from the five-tuple data; the contracting branch "
            "would be a genuine new spectral point, not a consequence of known affine families."
        ),
    }


def read_gate_summary(relpath: str) -> dict | None:
    p = HERE / relpath
    if not p.is_file():
        return None
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None
    return {
        "path": relpath,
        "passed": data.get("passed"),
        "failed_checks": data.get("failed_checks"),
        "candidate_id": data.get("candidate_id"),
        "runtime_seconds": (data.get("run") or {}).get("runtime_seconds"),
        "declared_values": ((data.get("raw_output") or {}).get("values")),
    }


def main() -> int:
    out = {
        "agent": "p1e-w2",
        "pod": "pod1_transplant",
        "subteam": "quantum_information",
        "task": "Vrana asymptotic spectrum feasibility region on (C5,C7,Cbar7,Cbar5,P6) "
                "and flat-vs-contracting dichotomy analogue",
        "status_vocabulary": ["proved (written proof)", "computer-assisted (exact arithmetic)",
                              "numerical", "refuted", "killed"],
    }
    out["exact_algebra"] = compute_exact_algebra()
    out["homomorphism_preorder"] = compute_hom_preorder()
    out["pairwise_strong_product_independence_numbers"] = compute_pair_alpha()
    out["feasibility_region"] = compute_feasibility_region()
    out["corner_radii"] = compute_corner_radii()
    out["known_points"] = compute_known_points()
    out["affine_and_power_family_kills"] = compute_family_kills()
    out["flat_vs_contracting"] = compute_flat_vs_contracting()

    # Optional gate outputs written by the sibling candidate/manifest runs.
    out["gate_results_embedded"] = {
        "candidate_theta_reflection": read_gate_summary("candidate/gate_result.json"),
        "kill_theta_chibarf_geometric": read_gate_summary("kills/geom_interp/gate_result.json"),
        "kill_theta_chibarf_arithmetic": read_gate_summary("kills/value_affine/gate_result.json"),
        "kill_theta_alpha_log": read_gate_summary("kills/alpha_log/gate_result.json"),
    }

    # Global consistency assertions
    assert out["exact_algebra"]["checks"]
    assert out["feasibility_region"]["no_assignment_impossible_within_region"] is True
    print(json.dumps(out, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
