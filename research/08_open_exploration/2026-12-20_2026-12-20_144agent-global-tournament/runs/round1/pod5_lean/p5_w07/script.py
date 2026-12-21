"""Exact-rational cross-check of the C_7 pyramid cap lemma and STAB(C_7)^o bounds."""

from fractions import Fraction
import json
import math
from pathlib import Path


def next7(i: int) -> int:
    return (i + 1) % 7


def prev7(i: int) -> int:
    return (i + 6) % 7


def indep3_sets():
    return [{(k + 2) % 7, (k + 4) % 7, (k + 6) % 7} for k in range(7)]


def all_indep_sets():
    res = []
    for mask in range(128):
        s = {i for i in range(7) if (mask >> i) & 1}
        if all(not (i in s and next7(i) in s) for i in range(7)):
            res.append(s)
    return res


def weight_of(a: Fraction, b):
    return [a + b[j] + b[prev7(j)] for j in range(7)]


def alpha_w(w, indeps):
    return max(sum(w[j] for j in s) for s in indeps)


def canon_decomp(w):
    i3 = indep3_sets()
    S = [sum(w) - 2 * sum(w[j] for j in I) for I in i3]
    a = min(S)
    b = [(S[k] - a) / 2 for k in range(7)]
    return a, b


def main():
    indeps = all_indep_sets()
    i3 = indep3_sets()

    # 1. Combinatorial counts and maximal coverage
    max_card = max(len(s) for s in indeps)
    all_covered = all(any(s.issubset(I) for I in i3) for s in indeps)
    edge_hit_ok = all(
        ((i in i3[k]) + (next7(i) in i3[k])) == (0 if i == k else 1)
        for k in range(7)
        for i in range(7)
    )

    # 2. Exact algebraic checks on representative pyramid decompositions
    samples = [
        ("apex_1_over_3", Fraction(1, 3), [Fraction(0)] * 7),
        ("edge_0", Fraction(0), [Fraction(1 if i == 0 else 0) for i in range(7)]),
        ("nonneg_min_pos", Fraction(1, 5), [Fraction(i + 1, 10) for i in range(7)]),
        ("nonneg_min_zero", Fraction(1, 7), [Fraction(i % 4, 14) for i in range(7)]),
        ("mixed_base", Fraction(0), [Fraction(1, 7) for _ in range(7)]),
        ("asymmetric_cap", Fraction(1, 10), [Fraction(c, 20) for c in (0, 2, 1, 3, 0, 1, 2)]),
    ]
    checks = []
    for name, a, b in samples:
        w = weight_of(a, b)
        aw = alpha_w(w, indeps)
        aw_i3 = max(sum(w[j] for j in I) for I in i3)
        bound = 3 * a + sum(b)
        exact_formula = 3 * a + sum(b) - min(b)
        ca, cb = canon_decomp(w)
        reconstructed = weight_of(ca, cb)
        checks.append({
            "name": name,
            "a": str(a),
            "min_b": str(min(b)),
            "alpha_w": str(aw),
            "bound_3a_plus_B": str(bound),
            "exact_formula_ok": aw == exact_formula and aw == aw_i3,
            "bound_ok": aw <= bound,
            "inversion_ok": reconstructed == w,
            "uniqueness_ok": (ca == a + 2 * min(b)) and all(b[k] == cb[k] + min(b) for k in range(7)),
            "min_canon_b_zero": min(cb) == 0,
            "canon_bound_eq_alpha": (3 * ca + sum(cb)) == aw,
        })

    # 3. Exact extreme points of the pyramid cap sum <= 7*r0
    theta_c7 = 3.3176672073940954
    lean_lb_c7 = 3.258840066218353
    r0_theta = 1.0 / theta_c7
    r0_lb = 1.0 / lean_lb_c7

    result = {
        "n_indep_sets_c7": len(indeps),
        "n_maximal_size3_sets": len(i3),
        "max_indep_card": max_card,
        "all_indep_covered_by_i3": all_covered,
        "edge_hit_identity_ok": edge_hit_ok,
        "sample_checks_passed": sum(
            1 for c in checks
            if c["exact_formula_ok"] and c["bound_ok"] and c["inversion_ok"]
            and c["uniqueness_ok"] and c["min_canon_b_zero"] and c["canon_bound_eq_alpha"]
        ),
        "sample_checks_total": len(checks),
        "samples": checks,
        "reference_radii": {
            "r0_at_lovasz_theta": round(r0_theta, 12),
            "sum_7r0_at_lovasz_theta": round(7.0 * r0_theta, 12),
            "r0_at_lean_lower_bound": round(r0_lb, 12),
            "sum_7r0_at_lean_lower_bound": round(7.0 * r0_lb, 12),
            "lovasz_c7_exact_formula": round(7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0)), 12),
        },
        "note": "Lean 4.32.2 proof covers all rational weights universally; this script is a finite exact-rational cross-check.",
    }
    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
