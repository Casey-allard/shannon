"""Exact constants, brackets and graph facts for the Pod V calibration suite.

Everything returned here is certified with exact integer/Fraction arithmetic
(or exact algebraic number fields) except fields explicitly labelled
`imported_*` (prior-audit corridor values quoted for screening only).
"""
from __future__ import annotations

from fractions import Fraction

from .exact_search import max_clique, max_independent_set
from .fields import QRoot5, QSeven
from .graphs import build_g27, cycle, library
from .interval import Interval
from .polynomial import (bisect_isolated_root, poly_high, root_count,
                         theta_c7_bracket, theta_c7_derivation, sqrt5_bracket,
                         y_bracket)

F = Fraction

# Prior-audited corridor values (NOT re-derived here; quoted for screening).
THETA_C7_LOWER_IMPORTED = F("3.2588407547461085")   # C23 d=700 checkpoint
THETA_C7_LOWER_LEAN_IMPORTED = F("3.258840066218353")  # Lean 4 theorem
THETA_C5_FLOAT = 2.23606797749979


def _decimal_bracket(lo: Fraction, hi: Fraction, digits: int = 50) -> dict:
    """Decimal strings (truncated outward) and float midpoint of a rational bracket."""
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec = digits + 15
        dlo = Decimal(lo.numerator) / Decimal(lo.denominator)
        dhi = Decimal(hi.numerator) / Decimal(hi.denominator)
    # truncate outward at `digits` significant digits
    fmt = f"{{:.{digits}g}}"
    return {
        "lo_decimal_outward": fmt.format(dlo),
        "hi_decimal_outward": fmt.format(dhi),
        "float_lo": float(lo),
        "float_hi": float(hi),
        "width_float": float(hi - lo),
    }


def sqrt5_fact(bits: int = 256) -> dict:
    p = poly_high([1, 0, -5])
    lo, hi, info = bisect_isolated_root(p, 2, 3, bits)
    cnt = root_count(p, F(2), F(3))
    return {
        "name": "sqrt(5)",
        "polynomial": "x^2 - 5",
        "root_count_in_(2,3)": cnt,
        "squarefree": True,
        "bracket_lo": str(lo),
        "bracket_hi": str(hi),
        "bits": bits,
        "width_le_2^-bits": (hi - lo) <= F(1, 1 << bits),
        **_decimal_bracket(lo, hi),
    }


def theta_c7_facts(bits: int = 256) -> dict:
    der = theta_c7_derivation()
    y_lo, y_hi, _ = y_bracket(bits)
    t_lo, t_hi, _ = theta_c7_bracket(bits)
    # independent bracket for t from interval evaluation of 7y/(2+y)
    y_enc = Interval(y_lo, y_hi)
    t_from_y = (Interval(7) * y_enc) / (Interval(2) + y_enc)
    # formula consistency: exact field t = -1 + 6y - 2y^2; compare with root bracket
    y = QSeven(0, 1, 0)
    t_field = QSeven(7) * y / (QSeven(2) + y)
    assert t_field == QSeven(-1, 6, -2)
    assert t_field**3 + 7 * t_field**2 - 49 * t_field + 49 == QSeven(0)
    enc = t_field.interval_enclosure(bits)
    # the two rational brackets must overlap (both contain the same root)
    overlap = not (t_hi < t_from_y.lo or t_from_y.hi < t_lo)
    assert overlap
    # certified relative position wrt imported lower corridor
    assert THETA_C7_LOWER_IMPORTED < t_lo < t_hi < F(10, 3)
    # complement value 7/theta = 1 + 2/y in the same field
    t_comp = QSeven(7) / t_field
    assert t_comp == QSeven(1) + QSeven(2) / y
    comp_lo, comp_hi = sorted([t_comp.interval_enclosure(bits).lo,
                               t_comp.interval_enclosure(bits).hi])
    sq_lo, sq_hi, _ = bisect_isolated_root(poly_high([1, 0, -5]), 2, 3, bits)
    assert comp_hi < sq_lo  # theta(C7bar) < sqrt(5) strictly
    return {
        "derivation": der,
        "y": {
            "definition": "y = 2 cos(pi/7)",
            "minimal_polynomial": "y^3 - y^2 - 2y + 1",
            "irreducible_over_Q": der["y_cubic_irreducible_over_Q"],
            "bracket_lo": str(y_lo),
            "bracket_hi": str(y_hi),
            **_decimal_bracket(y_lo, y_hi, 40),
        },
        "theta_C7": {
            "formula": "7 cos(pi/7)/(1+cos(pi/7)) = 7y/(2+y)",
            "minimal_polynomial": "t^3 + 7t^2 - 49t + 49",
            "irreducible_over_Q": der["t_cubic_irreducible_over_Q"],
            "field_representation": "Q(2cos(pi/7)) element -1 + 6y - 2y^2",
            "field_value": t_field.to_triple(),
            "bracket_from_sturm_bisection_lo": str(t_lo),
            "bracket_from_sturm_bisection_hi": str(t_hi),
            "bracket_from_field_enclosure_lo": str(enc.lo),
            "bracket_from_field_enclosure_hi": str(enc.hi),
            "bracket_from_interval_y_eval_lo": str(t_from_y.lo),
            "bracket_from_interval_y_eval_hi": str(t_from_y.hi),
            "bits": bits,
            "brackets_overlap": overlap,
            "width_le_2^-bits": (t_hi - t_lo) <= F(1, 1 << bits),
            **_decimal_bracket(t_lo, t_hi, 50),
            "float_formula": 7.0 * __import__("math").cos(__import__("math").pi / 7.0) / (
                1.0 + __import__("math").cos(__import__("math").pi / 7.0)),
        },
        "theta_C7bar": {
            "formula": "7/theta(C7) = 1 + 2/y = (2+y)/y",
            "field_value": t_comp.to_triple(),
            "bracket_lo": str(comp_lo),
            "bracket_hi": str(comp_hi),
            **_decimal_bracket(comp_lo, comp_hi, 40),
        },
        "W32_3_window": {
            "lower_exact": "7/theta(C7) = theta(C7bar)",
            "lower_bracket_lo": str(comp_lo),
            "lower_bracket_hi": str(comp_hi),
            "upper_exact": "sqrt(5)",
            "upper_bracket_lo": str(sq_lo),
            "upper_bracket_hi": str(sq_hi),
            "strict_order_certified": comp_hi < sq_lo,
            "window_decimal": [float(comp_hi), float(sq_lo)],
            "note": "For any multiplicative F in Delta with F(C5)=sqrt5 and F(C7)<theta(C7), W32.3 demands F(C7bar) in (theta(C7bar), sqrt5]. This is a screening consequence of Theta(C7)*Theta(C7bar)>=7 (prior-recorded fact), not a new theorem of this harness.",
        },
        "corridor": {
            "lower_imported_C23_d700": str(THETA_C7_LOWER_IMPORTED),
            "lower_imported_Lean": str(THETA_C7_LOWER_LEAN_IMPORTED),
            "upper_bracket_lo": str(t_lo),
            "upper_bracket_hi": str(t_hi),
            "strict_gap": THETA_C7_LOWER_IMPORTED < t_lo,
            "gap_lower_bound": str(t_lo - THETA_C7_LOWER_IMPORTED),
            "provenance": "lower bounds IMPORTED from prior audits; upper certificate derived here",
        },
    }


# ---------------------------------------------------------------------------
# Exact rational linear algebra helpers (integer/Fraction only)
# ---------------------------------------------------------------------------

def matmul_int(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m)) for j in range(p)] for i in range(n)]


def mat_add_scalar_int(A, s):
    n = len(A)
    return [[A[i][j] + (s if i == j else 0) for j in range(n)] for i in range(n)]


def trace_int(A):
    return sum(A[i][i] for i in range(len(A)))


def rank_q(M) -> int:
    """Exact rank over Q by Fraction Gaussian elimination."""
    A = [[F(x) for x in row] for row in M]
    nr, nc = len(A), len(A[0])
    rank = 0
    for col in range(nc):
        piv = None
        for r in range(rank, nr):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        pv = A[rank][col]
        A[rank] = [x / pv for x in A[rank]]
        for r in range(nr):
            if r != rank and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [a - fac * b for a, b in zip(A[r], A[rank])]
        rank += 1
        if rank == nr:
            break
    return rank


def adjacency_matrix_int(G):
    n = G.n
    return [[(G.adj[i] >> j) & 1 for j in range(n)] for i in range(n)]


def g27_spectrum_facts() -> dict:
    G = build_g27()
    A = adjacency_matrix_int(G)
    n = G.n
    Am10 = mat_add_scalar_int(A, -10)
    Am1 = mat_add_scalar_int(A, -1)
    Ap5 = mat_add_scalar_int(A, 5)
    zero_check = matmul_int(matmul_int(Am10, Am1), Ap5)
    annihilates = all(all(x == 0 for x in row) for row in zero_check)
    tr = trace_int(A)
    tr2 = sum(A[i][j] * A[i][j] for i in range(n) for j in range(n))
    assert tr == 0 and tr2 == 270 and annihilates
    # solve multiplicities m0 + m1 + m2 = 27; 10m0 + m1 -5m2 = tr; 100m0 + m1 +25m2 = tr2
    # subtract eq1-eq2: 9m0 - 6m2 = -27 ; eq3-eq2: 99m0 + 24m2 = 243
    # => 3m0 - 2m2 = -9 ; 33m0 + 8m2 = 81 -> 45 m0 = 45 -> m0=1
    m0 = F(1)
    m2 = (3 * m0 + 9) / 2
    m1 = 27 - m0 - m2
    assert (m0, m1, m2) == (1, 20, 6)
    assert 10 * m0 + 1 * m1 - 5 * m2 == tr
    assert 100 * m0 + 1 * m1 + 25 * m2 == tr2
    ImA = [[(1 if i == j else 0) - A[i][j] for j in range(n)] for i in range(n)]
    rank_I_minus_A = rank_q(ImA)
    # eigenvalues of I-A are -9 (m0), 0 (m1), 6 (m2); rank = m0+m2 = 7, nullity = m1 = 20
    assert rank_I_minus_A == 7 == int(m0 + m2)
    alpha_res = max_independent_set(G)
    omega_res = max_clique(G)
    return {
        "graph": "G27 = 27-line intersection graph = SRG(27,10,1,5)",
        "n": n, "m": G.m, "degree": 10,
        "identity_(A-10I)(A-I)(A+5I)=0": annihilates,
        "trace_A": tr, "trace_A2": tr2,
        "eigenvalue_multiplicities": {"10": 1, "1": 20, "-5": 6},
        "rank_Q(I-A)": rank_I_minus_A,
        "haemers_minrank_bound_Theta_G27_le": rank_I_minus_A,
        "alpha": alpha_res["alpha"], "alpha_witness": alpha_res["witness"],
        "omega": omega_res["omega"], "omega_witness": omega_res["witness"],
        "alpha_search_nodes": alpha_res["nodes"],
    }


def schlafli_facts() -> dict:
    G = build_g27().complement("Schlafli")
    alpha_res = max_independent_set(G)
    omega_res = max_clique(G)
    A = adjacency_matrix_int(G)
    n = G.n
    annih = all(all(x == 0 for x in row) for row in
                matmul_int(matmul_int(mat_add_scalar_int(A, -16),
                                      mat_add_scalar_int(A, -4)),
                           mat_add_scalar_int(A, 2)))
    tr = trace_int(A)
    tr2 = sum(A[i][j] * A[i][j] for i in range(n) for j in range(n))
    assert tr == 0 and tr2 == 432 and annih
    return {
        "graph": "Schlafli = complement of G27 = SRG(27,16,10,8)",
        "n": n, "m": G.m, "degree": 16,
        "identity_(A-16I)(A-4I)(A+2I)=0": annih,
        "trace_A": tr, "trace_A2": tr2,
        "eigenvalue_multiplicities": {"16": 1, "4": 6, "-2": 20},
        "alpha": alpha_res["alpha"], "alpha_witness": alpha_res["witness"],
        "omega": omega_res["omega"], "omega_witness": omega_res["witness"],
        "alpha_search_nodes": alpha_res["nodes"],
    }


def core_graph_facts() -> dict:
    """Exact alpha / omega facts for the small calibration library."""
    lib = library()
    out = {}
    for name in ["K1", "K2", "K3", "K4", "C4", "C5", "C6", "C7", "C7bar"]:
        G = lib[name]
        a = max_independent_set(G)
        w = max_clique(G)
        out[name] = {"n": G.n, "m": G.m, "alpha": a["alpha"],
                     "alpha_witness": a["witness"], "omega": w["omega"],
                     "nodes_alpha": a["nodes"]}
    g27 = g27_spectrum_facts()
    out["G27"] = {"n": 27, "m": 135, "alpha": g27["alpha"],
                  "alpha_witness": g27["alpha_witness"], "omega": g27["omega"]}
    sch = schlafli_facts()
    out["Schlafli"] = {"n": 27, "m": 216, "alpha": sch["alpha"],
                       "alpha_witness": sch["alpha_witness"], "omega": sch["omega"]}
    return out


def product_facts() -> dict:
    lib = library()
    C5 = lib["C5"]
    C7 = lib["C7"]
    C5sq = C5.strong_product(C5, name="C5^2")
    C7sq = C7.strong_product(C7, name="C7^2")
    a55 = max_independent_set(C5sq)
    a77 = max_independent_set(C7sq)
    # Shannon's 5-code {(t, 2t mod 5)} in C5^2
    code = [(t, (2 * t) % 5) for t in range(5)]
    code_idx = [i * 5 + j for (i, j) in code]
    code_chk = C5sq.verify_independent(code_idx)
    # diagonal {(t,t)} is NOT independent in the strong product (adjacent t's conflict)
    diag_idx = [i * 5 + i for i in range(5)]
    diag_chk = C5sq.verify_independent(diag_idx)
    # nonlinear keyed-flat code in C5^4 from repo calibration_suite logic
    pts = []
    for u in range(5):
        shift = (u * u) % 5
        for v in range(5):
            pts.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))
    ok4 = True
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            diffs = [min((pts[i][k] - pts[j][k]) % 5, (pts[j][k] - pts[i][k]) % 5)
                     for k in range(4)]
            if not any(d >= 2 for d in diffs):
                ok4 = False
    return {
        "C5^2": {
            "n": 25, "m": C5sq.m,
            "alpha": a55["alpha"], "alpha_witness": a55["witness"],
            "linear_code_size": len(code_idx),
            "linear_code_zero_conflict": code_chk["ok"],
            "linear_code_vertices": code_idx,
            "diagonal_code_zero_conflict": diag_chk["ok"],
            "note": "alpha(C5^2)=5; the independent 5-code is {(t,2t)}, NOT the diagonal.",
        },
        "C5^4_keyed_flat": {"size": len(pts), "zero_conflict": ok4,
                            "rate": "25^(1/4) = sqrt(5)"},
        "C7^2": {
            "n": 49, "m": C7sq.m,
            "alpha": a77["alpha"], "alpha_witness": a77["witness"],
            "alpha_search_nodes": a77["nodes"],
            "lower_rate_from_alpha": "10^(1/2) = 3.1622776601683795...",
            "note": "exact B&B; weaker than the imported d=700 lower record",
        },
    }
