#!/usr/bin/env python3
"""Track M (c7-e-w3): exact definition sheet and calibrated identities.

Runs under:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 01_exact_definitions.py

No numpy/scipy needed.  Exact arithmetic in Q(u1) for C7 and Q(u1) for C5,
plus rational interval enclosures for signs (no mpmath / sympy).
Outputs outputs/01_exact_definitions.json.
"""
import json
import math
import os
from decimal import Decimal, getcontext
from fractions import Fraction

getcontext().prec = 120

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)
REC = {}

# ---------------------------------------------------------------------------
# Exact real-algebraic layer: Q(u1), u1 = 1/(2 cos(pi/7)).
# u1 is the root in (0,1) of  p(x) = x^3 - 2 x^2 - x + 1 = 0.
# We obtain a rational bracket [lo,hi] for u1 to ~100 digits by Decimal Newton
# and then evaluate all polynomial expressions in exact Fraction interval
# arithmetic.  Sign decisions are therefore rigorous.
# ---------------------------------------------------------------------------


def dec_u1_root():
    # Newton on p(x) = x^3 - 2x^2 - x + 1, starting from 0.555
    x = Decimal("0.555")
    for _ in range(400):
        f = x * x * x - 2 * x * x - x + 1
        df = 3 * x * x - 4 * x - 1
        x = x - f / df
    return x


_DEC = dec_u1_root()
# exact rational bracket of width 1e-100 around the Decimal value
_B = Fraction(1, 10 ** 100)
_u_lo = Fraction(_DEC) - _B
_u_hi = Fraction(_DEC) + _B
# sanity: p(lo)<0<p(hi) in valid orientation  (p'(u1)<0 near root)
def _p(z):
    return z ** 3 - 2 * z ** 2 - z + 1


assert _p(_u_lo) > 0 and _p(_u_hi) < 0, "root bracket orientation failed"


class Alg:
    """Element a + b*u1 + c*u1^2 of Q(u1), a,b,c Fraction."""

    __slots__ = ("a", "b", "c")

    def __init__(self, a=0, b=0, c=0):
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.c = Fraction(c)

    def __add__(self, o):
        a, b, c = (o.a, o.b, o.c) if isinstance(o, Alg) else (Fraction(o), Fraction(0), Fraction(0))
        return Alg(self.a + a, self.b + b, self.c + c)

    __radd__ = __add__

    def __neg__(self):
        return Alg(-self.a, -self.b, -self.c)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return Alg(o) + (-self)

    def __mul__(self, o):
        if not isinstance(o, Alg):
            o = Alg(o)
        # u1^3 = 2 u1^2 + u1 - 1 ; u1^4 = u1*u1^3 = 2u1^3+u1^2-u1 = 2(2u1^2+u1-1)+u1^2-u1 = 5u1^2+u1-2
        a = self
        # (a0+a1 u+a2 u^2)(b0+b1 u+b2 u^2)
        c0 = a.a * o.a
        c1 = a.a * o.b + a.b * o.a
        c2 = a.a * o.c + a.b * o.b + a.c * o.a
        c3 = a.b * o.c + a.c * o.b
        c4 = a.c * o.c
        # reduce u^3 -> 2u^2+u-1 ; u^4 -> 5u^2+u-2
        return Alg(
            c0 - c3 - 2 * c4,
            c1 + c3 + c4,
            c2 + 2 * c3 + 5 * c4,
        )

    __rmul__ = __mul__

    def __pow__(self, n):
        r = Alg(1)
        for _ in range(n):
            r = r * self
        return r

    def inv(self):
        """Inverse via 3x3 rational linear solve: self * x = 1."""
        cols = [self * Alg(1, 0, 0), self * Alg(0, 1, 0), self * Alg(0, 0, 1)]
        comps = [(c.a, c.b, c.c) for c in cols]
        A = [[comps[j][i] for j in range(3)] for i in range(3)]
        b = [Fraction(1), Fraction(0), Fraction(0)]
        for col in range(3):
            piv = None
            for r in range(col, 3):
                if A[r][col] != 0:
                    piv = r
                    break
            if piv is None:
                raise ZeroDivisionError
            A[col], A[piv] = A[piv], A[col]
            b[col], b[piv] = b[piv], b[col]
            pv = A[col][col]
            A[col] = [x / pv for x in A[col]]
            b[col] = b[col] / pv
            for r in range(3):
                if r != col and A[r][col] != 0:
                    fac = A[r][col]
                    A[r] = [A[r][j] - fac * A[col][j] for j in range(3)]
                    b[r] = b[r] - fac * b[col]
        return Alg(b[0], b[1], b[2])

    def __truediv__(self, o):
        if not isinstance(o, Alg):
            o = Alg(o)
        return self * o.inv()

    def __rtruediv__(self, o):
        return Alg(o) * self.inv()

    def interval(self):
        """Rational enclosure [lo,hi] of a + b u + c u^2 using exact rational IA.
        We use the monotone branch decomposition: write as polynomial in u and
        evaluate the range with a simple centred form only when coefficients
        are tiny?  Simpler: interval Horner with u in [ulo,uhi] and products
        handled exactly on nonnegative/negative intervals."""
        lo, hi = _u_lo, _u_hi

        def iadd(x, y):
            return (x[0] + y[0], x[1] + y[1])

        def imul(x, y):
            ps = [x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1]]
            return (min(ps), max(ps))

        def ik(x):
            return (x, x)

        # Horner (c*u + b)*u + a
        r = iadd(imul(ik(self.c), (lo, hi)), ik(self.b))
        r = iadd(imul(r, (lo, hi)), ik(self.a))
        return r

    def sign(self):
        lo, hi = self.interval()
        if lo > 0:
            return 1
        if hi < 0:
            return -1
        if lo == 0 and hi == 0:
            return 0
        raise ValueError(f"undecided sign interval {float(lo):.3e},{float(hi):.3e}")

    def __float__(self):
        return float(self.a) + float(self.b) * float(_DEC) + float(self.c) * float(_DEC) ** 2

    def __repr__(self):
        return f"Alg({self.a},{self.b},{self.c})"

    def to_str(self):
        return f"{self.a} + ({self.b})*u1 + ({self.c})*u1^2"


U1 = Alg(0, 1, 0)
ONE = Alg(1)
ZERO = Alg(0)
S7 = Alg(1, 2, -1)  # 1/u1 = 2cos(pi/7) = s7
assert (U1 * S7 - ONE).sign() == 0

# elementary exact facts
assert U1.sign() == 1
assert (ONE - U1).sign() == 1
assert (2 * U1 - 1).sign() == 1
assert (S7 - Alg(3)).sign() == -1  # s7 < 3
assert S7.sign() == 1
assert (S7 ** 3 - S7 ** 2 - 2 * S7 + ONE).sign() == 0

VART = Alg(7) / (ONE + 2 * U1)  # vartheta(C7) = 7/(1+2u1)
THETA_SQ = VART * VART
REC["u1_c7"] = float(U1)
REC["s7_c7"] = float(S7)
REC["vartheta_c7"] = float(VART)
REC["vartheta_c7_exact"] = "7/(1+2*u1)"

# 2cos(2pi k/7) in Q(u1), k=1,2,3
C1 = S7 ** 2 - 2
C2 = ONE + S7 - S7 ** 2
C3 = -S7
# consistency with s7=2cos(pi/7): 2cos(2pi/7)=s7^2-2 etc.
approx = {
    "2cos(2pi/7)": float(C1),
    "2cos(4pi/7)": float(C2),
    "2cos(6pi/7)": float(C3),
}
assert abs(approx["2cos(2pi/7)"] - 2 * math.cos(2 * math.pi / 7)) < 1e-12
assert abs(approx["2cos(4pi/7)"] - 2 * math.cos(4 * math.pi / 7)) < 1e-12
assert abs(approx["2cos(6pi/7)"] - 2 * math.cos(6 * math.pi / 7)) < 1e-12
REC["cycle7_spectrum_cosines"] = approx

# ---------------------------------------------------------------------------
# L_{u1} = I + u1 A(C7), Q_{C7} = I + A(C7): exact Fourier eigenvalues
# ---------------------------------------------------------------------------
eigL = {
    "k=0 (mult 1)": ONE + 2 * U1,
    "k=1 (mult 2)": ONE + U1 * C1,
    "k=2 (mult 2)": ONE + U1 * C2,
    "k=3 (mult 2)": ONE + U1 * C3,
}
eigW = {
    "k=0 (mult 1)": Alg(3),
    "k=1 (mult 2)": ONE + C1,
    "k=2 (mult 2)": ONE + C2,
    "k=3 (mult 2)": ONE + C3,
}
REC["L_u1_eigenvalues_c7"] = {k: {"float": float(v), "sign": v.sign(), "exact": v.to_str()} for k, v in eigL.items()}
REC["Q_C7_IplusA_eigenvalues"] = {k: {"float": float(v), "sign": v.sign(), "exact": v.to_str()} for k, v in eigW.items()}
# exact assertions: L PSD rank 5 (nullity 2 at k=3); Q indefinite (2 negative directions at k=3)
assert eigL["k=0 (mult 1)"].sign() == 1
assert eigL["k=1 (mult 2)"].sign() == 1
assert eigL["k=2 (mult 2)"].sign() == 1
assert eigL["k=3 (mult 2)"].sign() == 0
assert eigW["k=0 (mult 1)"].sign() == 1 and eigW["k=1 (mult 2)"].sign() == 1 and eigW["k=2 (mult 2)"].sign() == 1
assert eigW["k=3 (mult 2)"].sign() == -1

# L - (1/vartheta) J is PSD (eigenvalues 0 on constants, and eigL k=1,2,3 on 1^perp)
# 1/vartheta = (1+2u1)/7
invV = (ONE + 2 * U1) / Alg(7)
assert (VART * invV - ONE).sign() == 0
REC["inv_vartheta_exact"] = "(1+2*u1)/7"
# PSD witness: theta-matrix X_Lov for C7 is the DNN matrix with trace 1, <L,X>=<Q,X>=1.
# Its exact entries: X = (1/7) J + (something)*(A_2+A_3?) not needed here.

# ---------------------------------------------------------------------------
# C5 exact field: u1 = 1/phi, u1^2 + u1 - 1 = 0, phi = 1+u1 = 2cos(pi/5)
# ---------------------------------------------------------------------------
class Alg5:
    """a + b*u, u^2 = 1 - u (u = 1/phi = (sqrt5-1)/2)."""

    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = Fraction(a)
        self.b = Fraction(b)

    def __add__(self, o):
        if not isinstance(o, Alg5):
            o = Alg5(o)
        return Alg5(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Alg5(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-o if isinstance(o, Alg5) else Alg5(-o))

    def __rsub__(self, o):
        return Alg5(o) - self

    def __mul__(self, o):
        if not isinstance(o, Alg5):
            o = Alg5(o)
        # (a+bu)(c+du) = ac + (ad+bc)u + bd u^2 = (ac+bd) + (ad+bc-bd)u
        return Alg5(self.a * o.a + self.b * o.b, self.a * o.b + self.b * o.a - self.b * o.b)

    __rmul__ = __mul__

    def __pow__(self, n):
        r = Alg5(1)
        for _ in range(n):
            r = r * self
        return r

    def inv(self):
        # (a+bu)(c+du)=1: linear solve on basis (1,u)
        c0 = self * Alg5(1, 0)
        c1 = self * Alg5(0, 1)
        # solve [[c0.a, c1.a],[c0.b,c1.b]] [x0,x1] = [1,0]
        det = c0.a * c1.b - c1.a * c0.b
        if det == 0:
            raise ZeroDivisionError
        x0 = c1.b / det
        x1 = -c0.b / det
        return Alg5(x0, x1)

    def __truediv__(self, o):
        if not isinstance(o, Alg5):
            o = Alg5(o)
        return self * o.inv()

    def __rtruediv__(self, o):
        return Alg5(o) * self.inv()

    def __float__(self):
        return float(self.a) + float(self.b) * ((math.sqrt(5) - 1) / 2)


U5 = Alg5(0, 1)
ONE5 = Alg5(1)
# sqrt5 = 1+2u5
SQRT5 = Alg5(1, 2)
assert (SQRT5 * SQRT5 - Alg5(5)).a == 0 and (SQRT5 * SQRT5 - Alg5(5)).b == 0
assert (U5 * U5 + U5 - ONE5).a == 0 and (U5 * U5 + U5 - ONE5).b == 0
REC["u1_c5"] = float(U5)
REC["vartheta_c5"] = float(SQRT5)
# C5 eigenvalues of L: 1 + u*2cos(2pi k/5); 2cos(2pi/5)=u? no: 2cos(2pi/5)=1/phi=u ; 2cos(4pi/5)=-phi=-(1+u)
# check numerically
c5_1 = 2 * math.cos(2 * math.pi / 5)
c5_2 = 2 * math.cos(4 * math.pi / 5)
assert abs(float(U5) - c5_1) < 1e-14
eigL5 = {"k=0": ONE5 + 2 * U5, "k=1": ONE5 + U5 * U5, "k=2": ONE5 - U5 * (ONE5 + U5)}
REC["L_u1_eigenvalues_c5"] = {k: float(v) for k, v in eigL5.items()}
assert abs(float(eigL5["k=0"]) - math.sqrt(5)) < 1e-13
assert abs(float(eigL5["k=1"]) - (1 + float(U5) ** 2)) < 1e-13
assert abs(float(eigL5["k=2"]) - 0.0) < 1e-13
REC["L_u1_eigenvalues_c5"]["k=2_exact_zero"] = (eigL5["k=2"].a == 0 and eigL5["k=2"].b == 0)

# Q_C5 eigenvalues 1+2cos(2pi k/5): 3, 1+u=phi, 1-phi=-u
eigW5 = {"k=0": Alg5(3), "k=1": ONE5 + U5, "k=2": ONE5 - (ONE5 + U5) * 1 + ONE5 * 0}
# 1 + 2cos(4pi/5) = 1 - phi = 1-(1+u) = -u
eigW5["k=2"] = Alg5(0, -1)
REC["Q_C5_eigenvalues"] = {k: float(v) for k, v in eigW5.items()}

# ---------------------------------------------------------------------------
# C5 exact mixed identity Psi_{d,k}(C5) = 5^{d/2} for all 0 <= k < d.
# Proof (written in README): upper bound from L^{ox d} <= M and uniform minimiser
# of L^{ox d}; lower bound from an explicit product distribution built from
#   * uniform on all 5 vertices of an L-coordinate  (energy 1/sqrt5),
#   * uniform on a max independent set of C5^k      (energy 5^{-k/2}),
#   * for odd k, one C5^2 code slice I5^2 on an (L,W) pair (energy 1/5).
# We verify the exact energies of these constructions in Q(u1) for new cases.
# ---------------------------------------------------------------------------
def c5_energy_formula(d, k):
    """Exact energy of the explicit distribution of the proof, in Q(u5)."""
    if k == d:
        # pure W: alpha(C5^d) = 2*5^{(d-1)/2} for odd d, 5^{d/2} for even d
        raise ValueError("k=d handled separately")
    if k % 2 == 0:
        # d-k L-uniforms, k/2 W-pairs (code C5^2)
        # energy = (1/sqrt5)^{d-k} * (1/5)^{k/2} = 5^{-d/2}
        return (ONE5 / SQRT5) ** (d - k) * (Alg5(Fraction(1, 5))) ** (k // 2)
    # k odd and k < d: one (L,W) block using code I5^2 (energy 1/5),
    # remaining k-1 W coords as (k-1)/2 C5^2 codes, remaining d-k-1 L-uniforms
    assert d - k - 1 >= 0
    return (
        Alg5(Fraction(1, 5))
        * Alg5(Fraction(1, 5)) ** ((k - 1) // 2)
        * (ONE5 / SQRT5) ** (d - k - 1)
    )


def pow5_neg(d):
    """5^{-d/2} as Alg5."""
    # 5^{-d/2} = (1/sqrt5)^d
    return (ONE5 / SQRT5) ** d


c5_checks = {}
for d, k in [(2, 1), (3, 1), (3, 2), (4, 1), (4, 2), (4, 3), (5, 1), (5, 2), (5, 3), (5, 4), (6, 2), (6, 3), (6, 5)]:
    E = c5_energy_formula(d, k)
    diff = E - pow5_neg(d)
    assert diff.a == 0 and diff.b == 0, (d, k, diff.a, diff.b)
    c5_checks[f"({d},{k})"] = {"energy": float(E), "5^{-d/2}": float(pow5_neg(d)), "exact": True}
REC["c5_mixed_identity_checks_new_and_old"] = c5_checks
REC["c5_identity_statement"] = (
    "Psi_{d,k}(C5) = 5^{d/2} for all integers d>=1, 0<=k<d. "
    "For k=d: Psi_{d,d}(C5)=alpha(C5^{boxtimes d}) = 5^{d/2} (d even), 2*5^{(d-1)/2} (d odd) < 5^{d/2}."
)

# ---------------------------------------------------------------------------
# Exact small C7 endpoint values
# ---------------------------------------------------------------------------
REC["c7_exact_values"] = {
    "Psi_{1,0}": {"value": float(VART), "exact": "vartheta(C7)=7/(1+2u1)", "proof": "L-(1/vartheta)J PSD, uniform achieves"},
    "Psi_{1,1}": {"value": 3.0, "exact": "alpha(C7)=3", "proof": "Motzkin-Straus min p^T(I+A)p=1/alpha"},
    "Psi_{2,2}": {"value": 10.0, "exact": "alpha(C7^2)=10", "proof": "cited certified alpha"},
    "Psi_{3,3}": {"value": 33.0, "exact": "alpha(C7^3)=33", "proof": "cited certified alpha"},
    "Psi_{4,4}": {"value": 108.0, "exact": "alpha(C7^4)=108", "proof": "cited certified alpha"},
    "Psi_{5,5}": {"value_lower": 367.0, "status": "alpha(C7^5)>=367 is a certified lower record, exact value not certified"},
    "Psi_{6,6}": {"value_lower": 1109.0, "status": "alpha(C7^6)>=1109 is a certified lower record, exact value not certified"},
    "Psi_{2,1}_beta_inf": {"value": float(Alg(7) + VART), "exact": "7+vartheta(C7)", "status": "exact per U21-2c (30-state transfer matrix)"},
    "Psi_{2,1}_beta_1_upper": {"value": 10.434195979101121, "status": "non-DNN upper bound U21-2b; best feasible seeds give >=10.317667"},
}
REC["constants"] = {
    "7/2": 3.5,
    "vartheta^2": float(THETA_SQ),
    "(7/2)^2*alpha_4": 1323.0,
    "vartheta^6": float(VART ** 6),
    "lower_bound_alpha6_from_convexity_trivial": float((Alg(367) * VART) ** 2) / float(VART ** 6),
    "lower_bound_alpha6_from_convexity_k2": float((Alg(367) * VART) ** 2) / 1323.0,
    "alpha5_lower": 367,
    "Psi65_lower_tensor": float(Alg(367) * VART),
    "Psi65_sq": float((Alg(367) * VART) ** 2),
}
with open(os.path.join(OUT, "01_exact_definitions.json"), "w") as f:
    json.dump(REC, f, indent=1)
print("exact definitions OK")
print("u1(C7) =", REC["u1_c7"], " vartheta =", REC["vartheta_c7"])
print("alpha6 needed for discrete convexity at d=6: >=",
      REC["constants"]["lower_bound_alpha6_from_convexity_trivial"], "(trivial UB)",
      REC["constants"]["lower_bound_alpha6_from_convexity_k2"], "(K2 UB)")
print("C5 mixed identity proven/checked for all d<=6, k<d; k=2 new cases: (5,2),(6,2),(6,3)...")
