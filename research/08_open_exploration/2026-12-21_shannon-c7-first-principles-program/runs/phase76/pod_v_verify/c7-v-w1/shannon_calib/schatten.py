"""Exact rational certificates for Schatten-p fitting / block functionals.

Definitions (Pod A w4 phase 0; classical single-matrix / fractional block):

  fit(G)  = { M in Q^{n x n} : M_vv = 1, M_uv = 0 for non-edges u != v }
  F_p(G)  = inf_{M in fit(G)} ||M||_p^p          (p>0)
  d-representation: M in Q^{nd x nd}, M_vv = I_d, M_uv = 0_d for non-edges
  G_p(G)  = inf_{d>=1} inf_{M d-rep} ||M||_p^p / d

This module verifies rational witnesses from above (upper bounds on the inf):
  * exact fitting-matrix constraints,
  * exact rank over Q,
  * exact certified Schatten-p sum via charpoly(M^T M), square-free
    decomposition, Sturm root isolation and rational power brackets.
An explicit rational witness gives a rigorous UPPER bound on G_p; it can never
certify the infimum from below.
"""
from __future__ import annotations

from fractions import Fraction

from .constants import rank_q
from .fields import is_psd_ordered
from .graphs import Graph
from .interval import Interval, nth_root_fraction, rational_power_fraction
from .polynomial import (ONE, ZERO, degree, is_zero, poly_abs_normalize,
                         poly_add, poly_deriv, poly_divmod, poly_eval, poly_gcd,
                         poly_high, poly_mul, poly_monic, poly_scale, poly_sub,
                         root_count, bisect_isolated_root)

F = Fraction


# ---------------------------------------------------------------------------
# Exact matrix helpers
# ---------------------------------------------------------------------------

def mat_frac(M):
    return [[F(x) for x in row] for row in M]


def matmul_q(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)]
            for i in range(n)]


def transpose_q(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def identity_frac(n):
    return [[F(1) if i == j else F(0) for j in range(n)] for i in range(n)]


def verify_block_representation(M, G: Graph, d: int) -> dict:
    """Exact check that M is a d-representation of G (Fraction entries)."""
    n = G.n
    if len(M) != n * d or any(len(row) != n * d for row in M):
        return {"ok": False, "reason": "wrong matrix size"}
    Z = F(0)
    one = F(1)
    diag_ok = True
    nonedge_zero = True
    bad_diag = []
    bad_nonedge = []
    for u in range(n):
        for a in range(d):
            for b in range(d):
                val = F(M[u * d + a][u * d + b])
                if val != (one if a == b else Z):
                    diag_ok = False
                    if len(bad_diag) < 3:
                        bad_diag.append([u, a, b, str(val)])
        for v in range(n):
            if u == v or G.has_edge(u, v):
                continue
            for a in range(d):
                for b in range(d):
                    val = F(M[u * d + a][v * d + b])
                    if val != Z:
                        nonedge_zero = False
                        if len(bad_nonedge) < 3:
                            bad_nonedge.append([u, v, a, b, str(val)])
    return {
        "ok": diag_ok and nonedge_zero,
        "diagonal_blocks_identity": diag_ok,
        "nonedge_blocks_zero": nonedge_zero,
        "bad_diag_sample": bad_diag,
        "bad_nonedge_sample": bad_nonedge,
        "n": n, "d": d, "matrix_size": n * d,
    }


def verify_fitting_matrix(M, G: Graph) -> dict:
    return verify_block_representation(M, G, 1)


# ---------------------------------------------------------------------------
# Characteristic polynomial, square-free decomposition, root isolation
# ---------------------------------------------------------------------------

def charpoly_leverrier_q(A):
    """Characteristic polynomial det(xI-A) high-to-low via Faddeev-LeVerrier.

    Returns tuple of Fractions from x^n down to constant term.
    """
    n = len(A)
    A = mat_frac(A)
    B = identity_frac(n)
    coeffs = [F(1)]
    for k in range(1, n + 1):
        AB = matmul_q(A, B)
        tr = sum(AB[i][i] for i in range(n))
        ck = -tr / k
        coeffs.append(ck)
        B = [[AB[i][j] + (ck if i == j else F(0)) for j in range(n)] for i in range(n)]
    return tuple(coeffs)


def squarefree_factors_by_multiplicity(p_high):
    """Return {multiplicity: squarefree polynomial (high-to-low)} for p.

    G_k = gcd(p, p', ..., p^{(k-1)}) = prod_i f_i^{max(i-k+1,0)} for
    p = prod_i f_i^i.  Then W_k = G_k / G_{k+1} = prod_{i>=k} f_i and the
    exact-multiplicity-k factor is W_k / W_{k+1}.
    """
    f = poly_high(list(p_high))
    Gs = [f]
    while degree(Gs[-1]) > 0:
        dG = poly_deriv(Gs[-1])
        Gnext = poly_gcd(Gs[-1], dG) if not is_zero(dG) else ONE
        Gs.append(Gnext)
    # W_k = G_k / G_{k+1}, k >= 1 (index Gs[k-1] is G_k)
    Ws = []
    for k in range(1, len(Gs)):
        q, rem = poly_divmod(Gs[k - 1], Gs[k])
        assert is_zero(rem)
        Ws.append(q)
    Ws.append(ONE)  # W_{K+1}=1
    factors = {}
    for k in range(1, len(Gs)):
        q, rem = poly_divmod(Ws[k - 1], Ws[k])
        assert is_zero(rem)
        if degree(q) > 0:
            factors[k] = q
    return factors


def isolate_all_real_roots_squarefree(q, lo, hi, bits=50):
    """All real roots of squarefree q in (lo,hi), endpoints non-roots.

    Returns list of (root_lo, root_hi) rational intervals; exact rational roots
    are returned as point intervals.
    """
    q = tuple(q)
    out = []

    def rec(qq, a, b):
        cnt = root_count(qq, a, b)
        if cnt == 0:
            return
        if cnt == 1:
            l, h, _ = bisect_isolated_root(qq, a, b, bits)
            out.append((l, h))
            return
        mid = (a + b) / 2
        if poly_eval(qq, mid) == 0:
            out.append((mid, mid))
            # divide out (x - mid)
            factor = poly_high([1, -mid])
            q2, rem = poly_divmod(qq, factor)
            assert is_zero(rem)
            if degree(q2) > 0:
                rec(q2, a, b)
            return
        rec(qq, a, mid)
        rec(qq, mid, b)

    if degree(q) > 0:
        rec(q, F(lo), F(hi))
    return out


def spectral_radius_bound_q(A):
    """Rational R with every eigenvalue of A in [-R,R] (Gershgorin)."""
    n = len(A)
    best = F(0)
    for i in range(n):
        s = F(0)
        for j in range(n):
            s += abs(F(A[i][j]))
        if s > best:
            best = s
    return best + 1


def certify_schatten_p_upper(M, d: int, p, bits: int = 50) -> dict:
    """Rigorous upper bound on G_p from a rational d-representation M.

    Computes B = M^T M exactly, its characteristic polynomial, square-free
    factors, isolates all real eigenvalues of B with Sturm/bisection, and
    evaluates sum_i sigma_i^p / d = sum_i lambda_i^(p/2)/d with rational power
    brackets (p must be a nonnegative rational).
    """
    p = F(p)
    M = mat_frac(M)
    size = len(M)
    B = matmul_q(transpose_q(M), M)
    cp = charpoly_leverrier_q(B)             # high-to-low
    poly_by_mult = squarefree_factors_by_multiplicity(cp)
    R = spectral_radius_bound_q(B)
    lo, hi = -R, R
    # ensure endpoints are not roots; if they are, shift slightly
    q_all = poly_high(list(cp))
    while poly_eval(q_all, lo) == 0:
        lo -= 1
    while poly_eval(q_all, hi) == 0:
        hi += 1
    total = Interval(0)
    singular_value_groups = []
    for mult, q in sorted(poly_by_mult.items()):
        roots = isolate_all_real_roots_squarefree(q, lo, hi, bits)
        for (rl, rh) in roots:
            # B=M^T M is PSD: eigenvalues >=0
            if rh < 0:
                # certified negative eigenvalue would contradict PSD; flag
                raise ArithmeticError(f"negative eigenvalue bracket [{rl},{rh}] for M^T M")
            l_abs = max(F(0), rl)
            h_abs = max(F(0), rh)
            # sigma^p = lambda^(p/2)
            pw_lo = rational_power_fraction(l_abs, p / 2, bits).lo if l_abs > 0 else F(0)
            pw_hi = rational_power_fraction(h_abs, p / 2, bits).hi if h_abs > 0 else F(0)
            contribution = Interval(mult * pw_lo, mult * pw_hi)
            total = total + contribution
            singular_value_groups.append({
                "multiplicity": mult,
                "eigenvalue_of_MTM_bracket": [str(rl), str(rh)],
                "eigenvalue_approx": float((rl + rh) / 2),
                "singular_value_approx": float((rl + rh) / 2) ** 0.5,
            })
    bound = total / d
    return {
        "p": str(p),
        "d": d,
        "matrix_size": size,
        "characteristic_polynomial_MTM_high_to_low": [str(c) for c in cp],
        "distinct_eigenvalue_groups": singular_value_groups,
        "schatten_p_sum_bracket_lo": str(total.lo),
        "schatten_p_sum_bracket_hi": str(total.hi),
        "G_p_upper_bracket_lo": str(bound.lo),
        "G_p_upper_bracket_hi": str(bound.hi),
        "G_p_upper_approx": float(bound.midpoint),
        "certified": True,
        "note": "explicit rational d-representation gives a certified UPPER bound on G_p(G); not a lower bound and not a Theta proof.",
    }


# ---------------------------------------------------------------------------
# Explicit clique-partition representation (Pod A w4, phase 0)
# ---------------------------------------------------------------------------

def clique_block_representation(q: int) -> list[list[int]]:
    """d=2 integer representation N of C_q: q disjoint [[1,1],[1,1]] blocks.

    Coordinates are (i,a), i in Z_q, a in {0,1}.  For each i the pair
    {(i,0), ((i+1) mod q, 1)} forms a rank-1 block [[1,1],[1,1]]; diagonal
    blocks are I_2; all other vertex-pair blocks are 0.
    """
    n = q
    N = [[0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        a = 2 * i
        b = 2 * ((i + 1) % n) + 1
        N[a][a] = 1
        N[b][b] = 1
        N[a][b] = 1
        N[b][a] = 1
    return N


def verify_clique_block_bound(q: int, p_values, theta_hi=None) -> dict:
    """Exact verification of G_p(C_q) <= (q/2)*2^p from the explicit d=2 rep."""
    from .graphs import cycle
    from .polynomial import theta_c7_bracket
    G = cycle(q)
    N = clique_block_representation(q)
    rep = verify_block_representation(N, G, 2)
    Nq = mat_frac(N)
    N2 = matmul_q(Nq, Nq)
    twoN = [[2 * x for x in row] for row in Nq]
    n2_eq_2n = all(N2[i][j] == twoN[i][j] for i in range(2 * q) for j in range(2 * q))
    tr = sum(Nq[i][i] for i in range(2 * q))
    rank = rank_q(Nq)
    # N^2 = 2N and symmetric => eigenvalues in {0,2}; trace=2q => 2 with mult q
    assert rep["ok"] and n2_eq_2n and tr == 2 * q and rank == q
    if theta_hi is None and q == 7:
        _, theta_hi, _ = theta_c7_bracket(200)
    rows = {}
    for p in p_values:
        p = F(p)
        # ||N||_p^p = q * 2^p ; divide by d=2
        two_p = rational_power_fraction(F(2), p, 80)
        bound = Interval(F(q, 2)) * two_p
        entry = {
            "p": str(p),
            "G_p_upper_lo": str(bound.lo),
            "G_p_upper_hi": str(bound.hi),
            "G_p_upper_approx": float(bound.midpoint),
        }
        if q == 7 and theta_hi is not None:
            entry["below_vartheta"] = bound.hi < theta_hi
            entry["beats_theta"] = bound.hi < theta_hi
        rows[str(p)] = entry
    return {
        "q": q,
        "representation_valid": rep["ok"],
        "N_squared_eq_2N": n2_eq_2n,
        "trace_N": tr,
        "rank_N": rank,
        "singular_values": f"2 with multiplicity {q}; 0 with multiplicity {q}",
        "analytic_bound": f"G_p(C_{q}) <= ({q}/2) * 2^p for all p>0",
        "p_rows": rows,
        "infimum_as_p_to_0": f"{q}/2",
        "beats_vartheta_C7_for_any_tested_p": any(r.get("below_vartheta") for r in rows.values()),
        "note": "explicit clique-partition block witness (d=2); bound > theta(C7) for every p>0 since (7/2)*2^p > 3.5 > theta.",
    }
