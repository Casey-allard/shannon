#!/usr/bin/env python3
"""Pod V lead exact calibration / law-audit harness (stdlib only for the core).

Pinned invocation:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error pod_v_harness.py

All exact facts below are proved with integer / Fraction arithmetic only:
  * alpha(C5)=2, alpha(C7)=3 (exhaustive branch-and-bound)
  * alpha(G27)=6, clique number omega(G27)=3 on the explicit SRG(27,10,1,5)
    built from the 27-line model (integer adjacency checks)
  * rank_Q(I - A_G27) = 7  (exact Gaussian elimination over Fraction)
      -> Haemers rank bound Theta(G27) <= 7
  * vartheta(C5) = sqrt(5) and vartheta(C7) = 7c/(1+c), c=cos(pi/7),
    where theta_C7 is the root of x^3 + 7x^2 - 49x + 49 = 0 in (3,4),
    certified by exact rational polynomial sign bisection.
  * Theta(C7) lower corridor 3.2588407547461085 is an imported prior-audited
    fact (C23/d700 records); it is used only as a necessary condition on a
    candidate upper bound: F(C7) must be >= 3.2588407547461085.
  * W32.3 complement-sacrifice window: for an upper-bound functional F with
    F(C5)=sqrt(5), F(C7)<vartheta(C7) requires F(C7^c) > 7/vartheta(C7).
    (Product inequality Theta(C7)*Theta(C7^c)>=7 is a prior-recorded fact.)

Law-audit verdict vocabulary:
  LAW_OK        property proved for the stated domain
  LAW_FAIL      explicit counterexample found (falsifies candidate)
  LAW_OPEN      not established; exact proof obligation stated
  LAW_NA        not applicable / dimensional mismatch
  OVERCLAIM     finite-level datum quoted as all-n Theta bound
"""
from __future__ import annotations

import json
import hashlib
import sys
from fractions import Fraction as F

# ----------------------------------------------------------------------------
# Exact interval / algebraic root certification
# ----------------------------------------------------------------------------

def poly_eval(coeffs, x):
    """coeffs high->low; exact evaluation at Fraction x."""
    acc = F(0)
    for c in coeffs:
        acc = acc * x + c
    return acc


def isolate_root(coeffs, lo: F, hi: F, bits: int):
    """Return (lo,hi) as Fractions with sign change and width <= 2^-bits.
    Requires poly(lo)<0<poly(hi) (or reverse); asserts it."""
    flo, fhi = poly_eval(coeffs, lo), poly_eval(coeffs, hi)
    assert flo != 0 and fhi != 0 and (flo < 0 < fhi or fhi < 0 < flo), (flo, fhi)
    target = F(1, 2 ** bits)
    while hi - lo > target:
        mid = (lo + hi) / 2
        fm = poly_eval(coeffs, mid)
        if fm == 0:
            return mid, mid
        if (fm < 0) == (flo < 0):
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
    return lo, hi


def root_bracket_report(name, coeffs, lo, hi, bits=160):
    l, h = isolate_root(coeffs, F(lo), F(hi), bits)
    return {
        "name": name,
        "polynomial_high_to_low": [str(c) for c in coeffs],
        "bracket_lo": str(l),
        "bracket_hi": str(h),
        "lo_decimal": float(l),
        "hi_decimal": float(h),
        "width": float(h - l),
        "width_le_2^-bits": (h - l) <= F(1, 2 ** bits),
    }


def sqrt5_bracket(bits=160):
    # root of x^2-5 in (2,3)
    return isolate_root([1, 0, -5], F(2), F(3), bits)


# ----------------------------------------------------------------------------
# Small exact graph library (bitmask adjacency)
# ----------------------------------------------------------------------------

def cycle_adj(q):
    adj = [0] * q
    for i in range(q):
        adj[i] |= 1 << ((i + 1) % q)
        adj[i] |= 1 << ((i - 1) % q)
    return adj


def complement_adj(adj):
    n = len(adj)
    full = (1 << n) - 1
    return [full & ~(adj[i] | (1 << i)) for i in range(n)]


def strong_product_adj(a, b):
    na, nb = len(a), len(b)
    n = na * nb
    adj = [0] * n
    for i in range(na):
        for j in range(nb):
            u = i * nb + j
            m = 0
            for i2 in range(na):
                for j2 in range(nb):
                    if (i2, j2) == (i, j):
                        continue
                    if (i2 == i or (a[i] >> i2) & 1) and (j2 == j or (b[j] >> j2) & 1):
                        m |= 1 << (i2 * nb + j2)
            adj[u] = m
    return adj


def build_g27():
    """Explicit 27-line model; adjacency = SRG(27,10,1,5)."""
    verts = ([("a", i) for i in range(6)] + [("b", i) for i in range(6)]
             + [("c", i, j) for i in range(6) for j in range(i + 1, 6)])

    def intersect(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    n = len(verts)
    adj = [0] * n
    for i in range(n):
        for j in range(n):
            if intersect(verts[i], verts[j]):
                adj[i] |= 1 << j
    assert all(((adj[i] >> i) & 1) == 0 for i in range(n))
    assert all(bin(adj[i]).count("1") == 10 for i in range(n))
    # exact SRG checks: A^2 diag = 10; adjacent common neighbors = 1; nonadjacent = 5
    for i in range(n):
        for j in range(n):
            common = bin(adj[i] & adj[j]).count("1")
            if i == j:
                assert common == 10
            elif (adj[i] >> j) & 1:
                assert common == 1
            else:
                assert common == 5
    return verts, adj


def max_clique_size(adj):
    """Exact maximum clique via Bron-Kerbosch-with-bitset branch and bound."""
    n = len(adj)
    best = 0

    def rec(r_size, p):
        nonlocal best
        if p == 0:
            best = max(best, r_size)
            return
        if r_size + bin(p).count("1") <= best:
            return
        # pivot: vertex in p maximizing |N(v) & p|
        pp = p
        piv = -1
        piv_c = -1
        while pp:
            b = pp & -pp
            v = b.bit_length() - 1
            pp ^= b
            c = bin(adj[v] & p).count("1")
            if c > piv_c:
                piv_c, piv = c, v
        cand = p & ~adj[piv] if piv >= 0 else p
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            cand ^= b
            rec(r_size + 1, p & adj[v])
            p &= ~b
            if r_size + bin(p).count("1") <= best:
                return

    rec(0, (1 << n) - 1)
    return best


def find_independent_set(adj, target=None):
    """Exact max independent set via max clique on complement."""
    c = complement_adj(adj)
    n = len(adj)
    best = []
    # reuse a simple branch-and-bound returning one optimum
    best_size = 0

    def rec(cur, p):
        nonlocal best, best_size
        if p == 0:
            if len(cur) > best_size:
                best_size = len(cur)
                best = list(cur)
            return
        if len(cur) + bin(p).count("1") <= best_size:
            return
        pp = p
        piv, piv_c = -1, -1
        while pp:
            b = pp & -pp
            v = b.bit_length() - 1
            pp ^= b
            cnt = bin(c[v] & p).count("1")
            if cnt > piv_c:
                piv_c, piv = cnt, v
        cand = p & ~c[piv] if piv >= 0 else p
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            cand ^= b
            rec(cur + [v], p & c[v])
            p &= ~b
            if len(cur) + bin(p).count("1") <= best_size:
                return

    rec([], (1 << n) - 1)
    if target is not None:
        assert best_size == target, (best_size, target)
    return best, best_size


def rank_q(matrix_int):
    """Exact rank over Q of an integer matrix (list of lists)."""
    m = [[F(x) for x in row] for row in matrix_int]
    nr, nc = len(m), len(m[0])
    rank = 0
    for col in range(nc):
        piv = None
        for r in range(rank, nr):
            if m[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        pv = m[rank][col]
        m[rank] = [x / pv for x in m[rank]]
        for r in range(nr):
            if r != rank and m[r][col] != 0:
                fac = m[r][col]
                m[r] = [a - fac * b for a, b in zip(m[r], m[rank])]
        rank += 1
        if rank == nr:
            break
    return rank


def adjacency_matrix(adj):
    n = len(adj)
    return [[(adj[i] >> j) & 1 for j in range(n)] for i in range(n)]


def verify_independent(adj, verts):
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            assert not ((adj[verts[i]] >> verts[j]) & 1)
    return True


# ----------------------------------------------------------------------------
# Candidate functional law audit (numeric inputs with exact bracket checks)
# ----------------------------------------------------------------------------

# Imported certified corridor (prior exact audits):
THETA_C7_LOWER = F(32588407547461085, 10 ** 16)     # 3.2588407547461085
THETA_C7_LOWER_LEAN = F(3258840066218353, 10 ** 15)  # 3.258840066218353


def classify_upper_candidate(values, *, theta_c7_bracket=None, eps=1e-9):
    """Adversarial screen of a proposed multiplicative upper-bound functional F.

    values: dict with optional keys 'C5','C5b2','C7','C7c','C7b2','G27','G27b2',
            'K2','K1' (floats or Fractions).
    theta_c7_bracket: (lo,hi) Fractions for vartheta(C7), default computed here.

    Returns dict of law violations discovered from the supplied values.  This is
    a *screen*, not a proof: passing only means no contradiction was found.
    """
    if theta_c7_bracket is None:
        th_lo, th_hi = isolate_root([1, 7, -49, 49], F(3), F(4), 160)
    else:
        th_lo, th_hi = theta_c7_bracket
    sq_lo, sq_hi = sqrt5_bracket(160)
    out = {"violations": [], "warnings": [], "notes": []}

    def val(k):
        v = values.get(k)
        return None if v is None else F(v) if isinstance(v, int) else F(str(v))

    c5 = val("C5")
    c7 = val("C7")
    g27 = val("G27")
    if c5 is not None:
        # exact theta(C5)=sqrt5; rigorous comparisons on rationals/decimals
        if c5 < sq_lo:
            out["violations"].append({"law": "normalization_or_calibration_C5", "detail": f"F(C5)={c5} < sqrt5 lower bracket"})
        elif c5 > sq_hi:
            out["warnings"].append({"law": "C5_not_tight", "detail": f"F(C5)={float(c5):.12f} > sqrt5; valid but not tight"})
    if c7 is not None:
        if c7 < THETA_C7_LOWER:
            out["violations"].append({"law": "lower_corridor_C7", "detail": f"F(C7)={c7} < certified Theta(C7) lower bound {THETA_C7_LOWER}"})
        out["notes"].append({"law": "C7_comparison_vartheta", "F_C7": str(c7), "beats_vartheta": c7 < th_lo, "vartheta_bracket": [str(th_lo), str(th_hi)]})
    if g27 is not None:
        if g27 < 6:
            out["violations"].append({"law": "G27_calibration", "detail": f"F(G27)={g27} < alpha(G27)=6 <= Theta(G27)"})
        elif g27 > 9:
            out["warnings"].append({"law": "G27_weaker_than_vartheta", "detail": f"F(G27)={g27} > 9=vartheta(G27); weaker than Lovasz"})
        else:
            out["notes"].append({"law": "G27_in_[6,9]", "F_G27": str(g27)})
    # multiplicativity / monotonicity checks when paired values supplied
    pairs = [("C5", "C5b2"), ("C7", "C7b2"), ("G27", "G27b2")]
    for base, sq in pairs:
        a, b = val(base), val(sq)
        if a is not None and b is not None:
            # submultiplicativity of the square: F(G^2) <= F(G)^2
            if b > a * a:
                out["violations"].append({"law": "submultiplicativity_square", "detail": f"F({base}^2)={b} > F({base})^2={a*a}"})
            # normalization: F(G^2) >= alpha(G^2) >= alpha(G) (monotone under induced subgraph)
            if a is not None and b < a:
                out["violations"].append({"law": "monotonicity_power", "detail": f"F({base}^2)={b} < F({base})={a}"})
    # exact alpha values for simple normalization checks
    if c5 is not None and c5 < 2:
        out["violations"].append({"law": "normalization_alpha_C5", "detail": "F(C5)<alpha(C5)=2"})
    if c7 is not None and c7 < 3:
        out["violations"].append({"law": "normalization_alpha_C7", "detail": "F(C7)<alpha(C7)=3"})
    if g27 is not None and g27 < 6:
        out["violations"].append({"law": "normalization_alpha_G27", "detail": "F(G27)<alpha(G27)=6"})
    # C7 complement window (W32.3) if both C7 and C7c values provided
    c7c = val("C7c")
    if c7 is not None and c7c is not None:
        # Theta(C7)*Theta(C7c) >= 7  => for an upper bound F >= Theta, F(C7)*F(C7c) >= 7
        # (tolerance 1e-9 absorbs decimal rounding of supplied float literals)
        if c7 * c7c < F(7) - F(1, 10 ** 9):
            out["violations"].append({"law": "complement_product", "detail": f"F(C7)F(C7c)={float(c7*c7c):.12f} < 7 (outside 1e-9 tolerance)"})
        if c7 < th_lo - F(1, 10 ** 12) and c7c <= F(7) / th_hi + F(1, 10 ** 9):
            out["violations"].append({"law": "W32.3_window", "detail": f"F(C7)<vartheta but F(C7c)={float(c7c):.12f} <= 7/vartheta; violates complement-sacrifice window"})
        out["notes"].append({"law": "W32.3", "window": [str(F(7) / th_hi), str(sq_hi)], "F_C7c": str(c7c)})
    out["passes_screen"] = len(out["violations"]) == 0
    return out


# ----------------------------------------------------------------------------
# Main self-test / receipt
# ----------------------------------------------------------------------------

def main():
    receipt = {"harness": "pod_v_harness.py", "version": "1.0", "exact_core": "stdlib Fraction/int only"}

    # --- exact graph facts
    c5, c7 = cycle_adj(5), cycle_adj(7)
    a5_set, a5 = find_independent_set(c5, target=2)
    a7_set, a7 = find_independent_set(c7, target=3)
    verify_independent(c5, a5_set)
    verify_independent(c7, a7_set)
    c7c = complement_adj(c7)
    a7c_set, a7c = find_independent_set(c7c)
    receipt["graphs"] = {
        "C5": {"n": 5, "alpha": a5, "witness": a5_set, "edge_count": sum(bin(x).count("1") for x in c5) // 2},
        "C7": {"n": 7, "alpha": a7, "witness": a7_set, "edge_count": sum(bin(x).count("1") for x in c7) // 2},
        "C7bar": {"n": 7, "alpha": a7c, "witness": a7c_set, "edge_count": sum(bin(x).count("1") for x in c7c) // 2},
    }

    verts, g27 = build_g27()
    g27_alpha_set, g27_alpha = find_independent_set(g27)
    g27_omega = max_clique_size(g27)
    verify_independent(g27, g27_alpha_set)
    A27 = adjacency_matrix(g27)
    IminusA = [[(1 if i == j else 0) - A27[i][j] for j in range(27)] for i in range(27)]
    rank_IminusA = rank_q(IminusA)
    # also rank of I + A and A for context
    IplusA = [[(1 if i == j else 0) + A27[i][j] for j in range(27)] for i in range(27)]
    rank_IplusA = rank_q(IplusA)
    rank_A = rank_q(A27)
    receipt["G27"] = {
        "model": "27 lines: a_i,b_i (i<6), c_ij (i<j<6); adjacency=intersect; exact SRG(27,10,1,5) checks passed",
        "n": 27, "degree": 10,
        "alpha": g27_alpha, "alpha_witness": [str(verts[i]) for i in g27_alpha_set],
        "omega": g27_omega,
        "rank_Q(I-A)": rank_IminusA,
        "rank_Q(I+A)": rank_IplusA,
        "rank_Q(A)": rank_A,
        "haemers_upper_bound": rank_IminusA,
        "vartheta_exact": 9,
        "theta_bracket": "6 <= Theta(G27) <= 7 < 9 = vartheta(G27)",
        "calibration_reading": "G27 theta=9, alpha=6 (the brief's 'G27 theta=9/alpha=6' = theta 9, alpha 6); Haemers rank bound gives Theta(G27)<=7.",
    }
    assert g27_alpha == 6 and g27_omega == 3 and rank_IminusA == 7, (g27_alpha, g27_omega, rank_IminusA)

    # --- exact algebraic constants
    receipt["algebraic_constants"] = {
        "sqrt5": root_bracket_report("sqrt(5)", [1, 0, -5], 2, 3),
        "vartheta_C7": root_bracket_report(
            "vartheta(C7)=7c/(1+c), c=cos(pi/7); c satisfies 8c^3-4c^2-4c+1=0",
            [1, 7, -49, 49], 3, 4),
    }
    th_lo, th_hi = isolate_root([1, 7, -49, 49], F(3), F(4), 200)
    sq_lo, sq_hi = sqrt5_bracket(200)
    receipt["algebraic_constants"]["vartheta_C7"]["bracket_lo"] = str(th_lo)
    receipt["algebraic_constants"]["vartheta_C7"]["bracket_hi"] = str(th_hi)
    receipt["algebraic_constants"]["sqrt5"]["bracket_lo"] = str(sq_lo)
    receipt["algebraic_constants"]["sqrt5"]["bracket_hi"] = str(sq_hi)
    # cross-check float formula agrees inside bracket
    import math
    th_float = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    receipt["algebraic_constants"]["vartheta_C7"]["float_formula"] = th_float
    # float64 formula can differ from the exact root in the last ulp; compare with tolerance
    receipt["algebraic_constants"]["vartheta_C7"]["float_formula_error"] = abs(th_float - float(th_lo))
    receipt["algebraic_constants"]["vartheta_C7"]["float_formula_within_1e-12"] = abs(th_float - float(th_lo)) < 1e-12
    assert receipt["algebraic_constants"]["vartheta_C7"]["float_formula_within_1e-12"]
    # W32.3 boundary 7/vartheta bracket
    inv_lo, inv_hi = F(7) / th_hi, F(7) / th_lo
    receipt["algebraic_constants"]["W32.3_C7bar_lower"] = {
        "exact_bracket": [str(inv_lo), str(inv_hi)], "decimal": float(inv_lo)}
    receipt["algebraic_constants"]["corridor"] = {
        "Theta_C7_lower_imported_C23_d700": str(THETA_C7_LOWER),
        "Theta_C7_lower_imported_Lean": str(THETA_C7_LOWER_LEAN),
        "Theta_C7_upper_exact_bracket": [str(th_lo), str(th_hi)],
        "strict_gap_present": THETA_C7_LOWER < th_lo,
        "gap_width_lower_bound": str(th_lo - THETA_C7_LOWER),
    }

    # --- C5^2 exact witness alpha(C5^2)=5 (Shannon)
    c5sq = strong_product_adj(c5, c5)
    # the standard 5-code {(t,2t)} in C5^2: independent because any two distinct t,u
    # differ by 1 or 2 in coord 1, and in coord 2 the differences are 2 or 4 = -1 mod 5,
    # so at least one coordinate difference is a non-edge (2 or 3).
    code = [t * 5 + (2 * t) % 5 for t in range(5)]
    verify_independent(c5sq, code)
    _, a25 = find_independent_set(c5sq)
    receipt["C5_squared"] = {"n": 25, "alpha": a25, "linear_witness_size": 5,
                             "theta_product": 5.0, "note": "diagonal {(t,t)} is NOT independent in C5^2"}
    assert a25 == 5

    # --- exact finite-level lower-bound anchors: alpha(C7 boxtimes C7)=10
    c7sq = strong_product_adj(c7, c7)
    c7sq_set, a7sq = find_independent_set(c7sq)
    verify_independent(c7sq, c7sq_set)
    receipt["C7_squared"] = {"n": 49, "alpha_exact": a7sq,
                             "witness": c7sq_set,
                             "rate": a7sq ** (1.0 / 2.0),
                             "note": "exact branch-and-bound; alpha(C7^2)=10"}
    assert a7sq == 10

    # --- exact complement-product theorem witness: alpha(C7 boxtimes C7bar) >= 7
    # diagonal {(v,v)} is independent in G boxtimes Gbar for every graph G
    c7xc7bar = strong_product_adj(c7, c7c)
    diag7 = [v * 7 + v for v in range(7)]
    verify_independent(c7xc7bar, diag7)
    # exact alpha(C7 boxtimes C7bar) by branch and bound
    _, a7x7bar = find_independent_set(c7xc7bar)
    receipt["complement_product_witness"] = {
        "n": 49, "alpha_exact": a7x7bar, "diagonal_size": 7, "zero_conflict": True,
        "implication": "any valid upper-bound F has F(C7)*F(C7bar) >= alpha(C7 boxtimes C7bar) >= 7",
    }

    # --- C5^4 nonlinear keyed-flat code size 25 (from repo calibration suite logic, independent check)
    pts = []
    for u in range(5):
        shift = (u * u) % 5
        for v in range(5):
            pts.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))
    def conf_check(p, q):
        return any(min((p[k] - q[k]) % 5, (q[k] - p[k]) % 5) >= 2 for k in range(4))
    ok = all(conf_check(pts[i], pts[j]) for i in range(25) for j in range(i + 1, 25))
    receipt["C5_pow4_nonlinear_code"] = {"size": 25, "zero_conflict": ok, "matches_theta_4": 25.0}
    assert ok

    # --- law-screen smoke tests (self-tests of the classifier)
    tests = {
        "valid_theta_itself": {"C5": 2.23606797749979, "C7": 3.3176672073940954, "G27": 9.0, "C7c": 2.109916264174742},
        "invalid_low_C7": {"C5": 2.23606797749979, "C7": 3.1, "G27": 7.0},
        "weak_high_C5": {"C5": 2.5, "C7": 3.3, "G27": 7.0},
        "invalid_C7_product_violation": {"C5": 2.23606797749979, "C7": 3.29, "C7c": 2.0, "G27": 7.0},
        "invalid_supermultiplicative_square": {"C5": 2.23606797749979, "C5b2": 5.1, "C7": 3.3, "G27": 7.0},
    }
    receipt["classifier_selftests"] = {}
    for name, vals in tests.items():
        r = classify_upper_candidate(vals)
        receipt["classifier_selftests"][name] = {"passes_screen": r["passes_screen"],
                                                 "violations": r["violations"]}
    assert receipt["classifier_selftests"]["valid_theta_itself"]["passes_screen"] is True
    assert receipt["classifier_selftests"]["invalid_low_C7"]["passes_screen"] is False
    assert receipt["classifier_selftests"]["weak_high_C5"]["passes_screen"] is True
    assert receipt["classifier_selftests"]["invalid_C7_product_violation"]["passes_screen"] is False
    assert receipt["classifier_selftests"]["invalid_supermultiplicative_square"]["passes_screen"] is False

    # exact integrity hash of this script
    try:
        with open(__file__, "rb") as fh:
            receipt["script_sha256"] = hashlib.sha256(fh.read()).hexdigest()
    except Exception:
        pass
    receipt["status"] = "ALL_EXACT_SELFTESTS_PASSED"
    print(json.dumps(receipt, indent=2, sort_keys=True))
    return receipt


if __name__ == "__main__":
    main()
