#!/usr/bin/env python3
"""Standalone audit helpers for Pod V / c7-v-w4.

Zero shared code with any pod.  Only stdlib + numpy/scipy/cvxpy (for
independent calibration).  Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>
"""
from __future__ import annotations

from decimal import Decimal, getcontext
from fractions import Fraction
import itertools
import math


# ---------------------------------------------------------------- constants
# certified corridor (repo ground truth, read-only)
THETA_C7_LOWER_CERTIFIED = "3.2588407547461085"
THETA_C7_LOWER_LEAN = "3.258840066218353"
ROW_DEP_CLAIM = "3.258840854198368095938177042064"  # external report only
THETA_C5 = "2.236067977499789696409173668731276235440618359611525724270897"


def _dec_cos(x: Decimal, prec: int = 90) -> Decimal:
    """cos(x) via Taylor series; x reduced to [-pi, pi]."""
    getcontext().prec = prec + 10
    # pi to > 100 digits (Machin-like known constant)
    PI = Decimal(
        "3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148086513282306647093844609550582231725359408128"
    )
    # reduce
    two_pi = 2 * PI
    x = x % two_pi
    if x > PI:
        x -= two_pi
    sign = Decimal(1)
    if x > PI / 2:
        x = PI - x
        sign = Decimal(-1)
    elif x < -PI / 2:
        x = -PI - x
        sign = Decimal(-1)
    # now x in [-pi/2, pi/2]; Taylor
    term = Decimal(1)
    s = Decimal(1)
    x2 = x * x
    k = 1
    while True:
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        s += term
        if abs(term) < Decimal(10) ** (-(prec + 5)):
            break
        k += 1
        if k > 500:
            break
    return sign * s


def theta_c7(prec: int = 80) -> Decimal:
    """Lovasz theta of C7 = 7 cos(pi/7)/(1+cos(pi/7)) high precision."""
    getcontext().prec = prec + 20
    PI = Decimal(
        "3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148086513282306647093844609550582231725359408128"
    )
    c = _dec_cos(PI / 7, prec + 10)
    return (7 * c) / (1 + c)


def theta_c7_float() -> float:
    return 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


# ---------------------------------------------------------- graph helpers
def cycle_adj(n: int):
    """Adjacency (0/1 list of lists) of cycle C_n."""
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = 1
        A[i][(i - 1) % n] = 1
    return A


def strong_adj(A, B):
    """Adjacency of A strong-product B: (a,b)~(a',b') iff a~a' and b~b'
    where ~ includes equality on each factor, not both equal."""
    n, m = len(A), len(B)
    N = n * m
    M = [[0] * N for _ in range(N)]
    for a in range(n):
        for b in range(m):
            u = a * m + b
            for ap in range(n):
                if ap != a and not A[a][ap]:
                    continue
                for bp in range(m):
                    if bp != b and not B[b][bp]:
                        continue
                    if ap == a and bp == b:
                        continue
                    v = ap * m + bp
                    M[u][v] = M[v][u] = 1
    return M


def cycle_power_adj(d: int, base: int = 7):
    """Adjacency of C_base^{boxtimes d} in lexicographic (base-d) order."""
    A = cycle_adj(base)
    if d == 0:
        return [[0]]
    M = A
    for _ in range(d - 1):
        M = strong_adj(M, A)
    return M


def build_g27():
    """Haemers G_27 = complement of Schlafli = SRG(27,10,1,5) on the 27 lines.

    Independent reimplementation (same combinatorial definition as
    calibration_suite.py, no import).  verts: a_i, b_i (i<6), c_{i,j} (i<j).
    """
    verts = ([("a", i) for i in range(6)]
             + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])
    assert len(verts) == 27

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu, tv) in (("a", "b"), ("b", "a")):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = [[0] * 27 for _ in range(27)]
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i][j] = 1
    # self-verify SRG(27,10,1,5)
    deg = [sum(row) for row in A]
    assert deg == [10] * 27, deg
    A2 = [[sum(A[i][k] * A[k][j] for k in range(27)) for j in range(27)]
          for i in range(27)]
    for i in range(27):
        for j in range(27):
            if i == j:
                assert A2[i][j] == 10
            elif A[i][j]:
                assert A2[i][j] == 1
            else:
                assert A2[i][j] == 5
    return A


# ---------------------------------------------------------- exact alpha
def alpha_milp(A):
    """Exact alpha(G) via HiGHS MILP.  Returns (value, selected_indices)."""
    import numpy as np
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix

    n = len(A)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i][j]]
    E = len(edges)
    M = lil_matrix((E, n), dtype=float)
    for k, (i, j) in enumerate(edges):
        M[k, i] = 1.0
        M[k, j] = 1.0
    c = -np.ones(n)
    cons = [LinearConstraint(M.tocsr(), -np.inf, np.ones(E))]
    res = milp(c=c, integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=cons,
               options={"presolve": True, "mip_rel_gap": 0.0})
    if not res.success:
        raise RuntimeError(f"MILP failed: {res.message}")
    x = np.rint(res.x).astype(int)
    # verify feasibility & optimality claim from status
    for (i, j) in edges:
        assert x[i] + x[j] <= 1
    return int(round(-res.fun)), [int(i) for i in range(n) if x[i]]


def alpha_from_witness(A, sel):
    """Validate a claimed independent set against adjacency A."""
    sel = sorted(set(int(i) for i in sel))
    for a, b in itertools.combinations(sel, 2):
        if A[a][b]:
            return False
    return True


# ---------------------------------------------------------- rate brackets
def root_cmp(M: int, d: int, r: str | Fraction):
    """Return -1/0/+1 for M^(1/d) vs rational r (exact integer arithmetic)."""
    if isinstance(r, str):
        r = Fraction(r)
    a, b = r.numerator, r.denominator
    assert b > 0
    lhs = M * b ** d
    rhs = a ** d
    return (lhs > rhs) - (lhs < rhs)


def bracket_rate(M: int, d: int, prec: int = 50):
    """Decimal bracket [lo, hi] of M^(1/d) (integer powers), plus exact compare
    with theta(C7), certified lower, row-dep report, theta(C5)."""
    from decimal import localcontext
    with localcontext() as ctx:
        ctx.prec = prec
        lo = Decimal(M) ** (Decimal(1) / Decimal(d))
        # exact integer bracket at 10^-30 around lo
        base = 10 ** 30
        # find integer floor of 10^30 * root by binary search on k^d <= M*10^(30d)
        target = M * (10 ** (30 * d))

        # exact integer floor of target^(1/d) by binary search
        def iroot(n, e):
            lo, hi = 0, 1 << ((n.bit_length() + e - 1) // e + 1)
            while lo + 1 < hi:
                mid = (lo + hi) // 2
                if mid ** e <= n:
                    lo = mid
                else:
                    hi = mid
            return lo

        k = iroot(target, d)
        assert k ** d <= target < (k + 1) ** d
        # k <= root*10^30 < k+1
        lo_s = f"{k // base}.{str(k % base).zfill(30)}"
        hi_s = f"{(k + 1) // base}.{str((k + 1) % base).zfill(30)}"
        out = {"M": M, "d": d, "lo30": lo_s, "hi30": hi_s}
        for name, val in (
            ("certified_lower", THETA_C7_LOWER_CERTIFIED),
            ("rowdep_report", ROW_DEP_CLAIM),
            ("theta_c7", None),
        ):
            if val is None:
                continue
            fr = Fraction(val)
            out["vs_" + name] = root_cmp(M, d, fr)
        out["vs_theta_exact"] = root_cmp(M, d, Fraction(theta_c7(50)))
        return out


if __name__ == "__main__":
    print("theta(C7) 80d =", theta_c7(80))
    print("theta(C7) flt =", repr(theta_c7_float()))
    # SG(27,10,1,5) check
    G = build_g27()
    print("G27 edges:", sum(sum(r) for r in G) // 2)
    print("alpha(C7) =", alpha_milp(cycle_adj(7))[0])
    print("alpha(C5) =", alpha_milp(cycle_adj(5))[0])
