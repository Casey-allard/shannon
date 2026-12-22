"""Exact PSD sign-rank / box-secant certificates (Pod A candidate).

r_+(G) = min { rank X : X PSD, X_ii > 0 all i, X_ij < 0 for all non-edges i!=j }
Phi_box(G) = 1 + r_+(G).

Upper bounds on r_+ are certified by explicit rational/algebraic PSD witnesses;
the lower bound r_+ >= alpha(G) - 1 follows from the Perron-Frobenius lemma
(alpha <= 1 + r_+, proved in Pod A w1; proof sketch included in the report).
"""
from __future__ import annotations

from fractions import Fraction

from .constants import rank_q
from .fields import QRoot5, QSeven, is_psd_ordered
from .graphs import Graph, cycle
from .interval import Interval, nth_root_fraction
from .polynomial import theta_c7_bracket

F = Fraction


def verify_signrank_rational(X, G: Graph) -> dict:
    """Exact verification that rational symmetric X is a PSD sign-rank witness."""
    n = G.n
    if len(X) != n or any(len(row) != n for row in X):
        return {"ok": False, "reason": "wrong shape"}
    M = [[F(x) for x in row] for row in X]
    symmetric = all(M[i][j] == M[j][i] for i in range(n) for j in range(n))
    diag_pos = all(M[i][i] > 0 for i in range(n))
    nonedges_neg = all(M[i][j] < 0 for i in range(n) for j in range(n)
                       if i != j and not G.has_edge(i, j))
    psd = is_psd_ordered(M, field_zero=F(0))
    rank = rank_q(M)
    return {
        "ok": symmetric and diag_pos and nonedges_neg and psd["psd"],
        "symmetric": symmetric, "diag_positive": diag_pos,
        "nonedges_negative": nonedges_neg, "psd": psd["psd"],
        "psd_rank": psd.get("rank"), "rank_Q": rank,
        "rank_matches": rank == psd.get("rank"),
    }


def verify_signrank_integer_factor(V, G: Graph) -> dict:
    """Exact integer-factor certificate: X = V V^T, entries from integer V.

    PSD is automatic; rank(X)=rank(V) over Q; sign conditions are checked on
    the integer Gram matrix exactly.
    """
    n = G.n
    if len(V) != n:
        return {"ok": False, "reason": "wrong shape"}
    r = len(V[0])
    if any(len(row) != r for row in V):
        return {"ok": False, "reason": "ragged V"}
    Vq = [[F(x) for x in row] for row in V]
    Gram = [[sum(Vq[i][k] * Vq[j][k] for k in range(r)) for j in range(n)] for i in range(n)]
    symmetric = all(Gram[i][j] == Gram[j][i] for i in range(n) for j in range(n))
    diag_pos = all(Gram[i][i] > 0 for i in range(n))
    nonedges_neg = all(Gram[i][j] < 0 for i in range(n) for j in range(n)
                       if i != j and not G.has_edge(i, j))
    rankV = rank_q(Vq)
    rankGram = rank_q(Gram)
    return {
        "ok": symmetric and diag_pos and nonedges_neg and rankV == r and rankGram == r,
        "symmetric": symmetric, "diag_positive": diag_pos,
        "nonedges_negative": nonedges_neg,
        "max_nonedge_integer": str(max(Gram[i][j] for i in range(n) for j in range(n)
                                       if i != j and not G.has_edge(i, j))),
        "min_diagonal_integer": str(min(Gram[i][i] for i in range(n))),
        "rank_V_over_Q": rankV, "rank_Gram_over_Q": rankGram, "r": r,
        "psd_automatic_by_factorization": True,
        "signrank_upper_bound": rankGram,
    }


def verify_signrank_field(X, G: Graph, tag: str) -> dict:
    """Exact verification over QRoot5 or QSeven (used for regular polygons)."""
    n = G.n
    if tag == "Q(sqrt5)":
        zero = QRoot5(0, 0)
    elif tag == "Q(2cos(pi/7))":
        zero = QSeven(0, 0, 0)
    else:
        raise ValueError(tag)
    symmetric = all(X[i][j] == X[j][i] for i in range(n) for j in range(n))
    diag_pos = all(X[i][i] > zero for i in range(n))
    nonedges_neg = all(X[i][j] < zero for i in range(n) for j in range(n)
                       if i != j and not G.has_edge(i, j))
    psd = is_psd_ordered(X, field_zero=zero)
    return {
        "ok": symmetric and diag_pos and nonedges_neg and psd["psd"],
        "symmetric": symmetric, "diag_positive": diag_pos,
        "nonedges_negative": nonedges_neg, "psd": psd["psd"],
        "psd_rank": psd.get("rank"), "rank_matches": psd.get("rank"),
        "field": tag,
    }


def _two_cos_2pi_k_over_7(k: int) -> QSeven:
    """2 cos(2*pi*k/7) in Q(y), y=2cos(pi/7)."""
    y = QSeven(0, 1, 0)
    n = 2 * k
    if n == 0:
        return QSeven(2)
    a, b = QSeven(2), y
    for _ in range(2, n + 1):
        a, b = b, y * b - a
    return b


def regular_polygon_witness(n: int):
    """X_ij = cos(2*pi*(i-j)/n): PSD rank 2 witness for r_+(C_n) <= 2 (n=5,7)."""
    G = cycle(n)
    if n == 5:
        tag = "Q(sqrt5)"
        c1 = QRoot5(F(-1, 4), F(1, 4))    # cos(2pi/5) = (sqrt5-1)/4
        c2 = QRoot5(F(-1, 4), F(-1, 4))   # cos(4pi/5) = -(sqrt5+1)/4
        vals = [QRoot5(1, 0), c1, c2, c2, c1]
        X = [[vals[(i - j) % 5] for j in range(5)] for i in range(5)]
    elif n == 7:
        tag = "Q(2cos(pi/7))"
        vals = []
        for d in range(7):
            vals.append(_two_cos_2pi_k_over_7((d * (7 + 0)) % 7) / QSeven(2) if d == 0 else None)
        # cos(2*pi*d/7) = 2cos(2*pi*d/7)/2 using P_{2d}(y)
        vals = [_two_cos_2pi_k_over_7(d) / QSeven(2) for d in range(7)]
        X = [[vals[(i - j) % 7] for j in range(7)] for i in range(7)]
    else:
        raise ValueError("only C5, C7 explicit fields")
    return X, tag, G


def box_secant_polygon_facts() -> dict:
    out = {}
    for n in (5, 7):
        X, tag, G = regular_polygon_witness(n)
        res = verify_signrank_field(X, G, tag)
        assert res["ok"] and res["psd_rank"] == 2, (n, res)
        out[f"C{n}"] = {
            "field": tag, "witness_psd_rank": res["psd_rank"],
            "sign_conditions_ok": res["ok"],
            "r_plus_upper": 2,
            "lower_from_alpha_minus_1": 1 if n == 5 else 2,
            "note": "regular-polygon Gram X_ij=cos(2pi(i-j)/n); for C5 lower >= alpha-1=1 and rank1 impossible with negative nonedge entries; for C7 lower >= alpha-1=2 gives r_+=2 exactly.",
        }
    # exact r_+(C7)=2 lower explanation: rank 1 PSD has all entries same sign
    return out


def box_secant_calibration(V_c7sq=None) -> dict:
    """Exact box-secant data. If V_c7sq (49x10 integer factor) supplied, verify it."""
    from .exact_search import max_independent_set
    from .graphs import library
    C7 = library()["C7"]
    C7sq = C7.strong_product(C7)
    a1 = max_independent_set(C7)["alpha"]
    a2 = max_independent_set(C7sq)["alpha"]
    out = {
        "alpha_C7": a1, "alpha_C7sq": a2,
        "lemma_alpha_le_1_plus_rplus": "proved in Pod A w1 via Perron-Frobenius: a PSD matrix with positive diagonal and negative entries on all pairs inside an independent set has nullity <= 1, so rank >= |I|-1.",
        "r_plus_C7_upper": 2,
        "r_plus_C7sq_lower_from_alpha": a2 - 1,
        "Phi_box_C7_upper": 3,
        "Phi_box_C7sq_lower": 1 + (a2 - 1),
        "submultiplicativity_violation": (1 + (a2 - 1)) > (1 + 2) ** 2,
        "note": "Phi_box(C7)=3, Phi_box(C7^2)>=10>9=Phi_box(C7)^2: Phi_box is NOT submultiplicative; finite n=2 level only.",
    }
    if V_c7sq is not None:
        res = verify_signrank_integer_factor(V_c7sq, C7sq)
        assert res["ok"], res
        r_up = res["rank_Gram_over_Q"]
        out["C7sq_integer_factor_certificate"] = {
            "ok": res["ok"], "r_upper": r_up,
            "rank_V": res["rank_V_over_Q"], "max_nonedge_integer": res["max_nonedge_integer"],
            "min_diagonal_integer": res["min_diagonal_integer"],
            "signrank_bracket": [a2 - 1, r_up],
            "Phi_box_bracket": [a2, 1 + r_up],
        }
        # (1 + r_upper)^(1/2) exact bracket vs theta(C7)
        rate = nth_root_fraction(F(1 + r_up), 2, 80)
        th_lo, th_hi, _ = theta_c7_bracket(200)
        out["C7sq_integer_factor_certificate"].update({
            "finite_rate_upper_bracket_lo": str(rate.lo),
            "finite_rate_upper_bracket_hi": str(rate.hi),
            "finite_rate_upper_approx": float(rate.midpoint),
            "finite_rate_below_vartheta": rate.hi < th_lo,
            "theta_bracket_lo": str(th_lo),
            "finite_level_only": True,
        })
    return out
