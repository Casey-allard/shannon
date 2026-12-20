#!/usr/bin/env python3
"""Exact Gate-1 refutation of the rank-inequality corner homotopy.

Candidate (lead note):
    C_a(H) = {x >= 0 : sum_{v in S} x_v <= alpha_H(S)
                         + a (tau_f(H[S]) - alpha_H(S)) for all S subset V(H)}
    f_a(G) = 2^{max_P H_{C_a(bar G)}(P)},  a >= 0.

For a vertex-transitive H, the maximum-entropy distribution is uniform and
    f_a(G) = 1 / mu_a(H),  mu_a(H) = max {t : t 1 in C_a(H)}.

For 0 <= a <= 1 the closed forms used below are exact on vertex-transitive G.
For a >= 1, C_a(H)=QSTAB(H) and f_a(G)=alpha(G) on vertex-transitive G; the
rational formula is NOT extrapolated into that range.

This script is deliberately narrow: it verifies (i) the exact closed forms
used in the critical Gate-1 inequality for 0 < a <= 1 (in particular a=2/5),
(ii) the small-subset radii for n <= 7 by enumeration, and (iii) the exact
rational inequality showing C5^2 violates submultiplicativity for every
0 < a <= 1; the a >= 1 values are handled separately by the alpha(G)
statement.  It is not a certificate that C_a is a convex-corner functor; the
negative result needs no such assertion.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT.parent / "results"


def theta7() -> F:
    """Decimal rational enclosure of vartheta(C7), never used as exact."""
    return F(3317667207395, 10**12)


def f_c5(a: F) -> F:
    return F(10, 4 + a)


def f_c5_sq_lower(a: F) -> F:
    # Uniform vector from S = V(H) alone; the true value can only be larger.
    return F(25, 4 + a)


def f_c7(a: F) -> F:
    return F(21, 6 + a)


def f_c7bar(a: F) -> F:
    return F(14, 6 + a)


def f_c7_sq_lower(a: F) -> F:
    return F(490, 40 + 9 * a)


def f_c7_c7bar_lower(a: F) -> F:
    return F(49, 6 + a)


def gate_report(a: F) -> dict:
    vc7 = f_c7(a)
    vbar = f_c7bar(a)
    vc5 = f_c5(a)
    return {
        "a": str(a),
        "f_C5": float(vc5),
        "f_C7": float(vc7),
        "f_C7bar": float(vbar),
        "f_C5sq_lower": float(f_c5_sq_lower(a)),
        "f_C7sq_lower": float(f_c7_sq_lower(a)),
        "f_C7_prod_C7bar_lower": float(f_c7_c7bar_lower(a)),
        "Gate2_C5_ge_sqrt5": float(vc5) >= math.sqrt(5),
        "Gate3_C7_lt_theta": float(vc7) < float(theta7()),
        "Gate3_C7bar_gt_thetabar": float(vbar) > 1.0 + 1.0 / math.cos(math.pi / 7),
        "Gate3_product_ge_7": float(vc7 * vbar) >= 7.0,
        "submult_C5sq": float(f_c5_sq_lower(a)) <= float(vc5 * vc5),
        "submult_C7sq": float(f_c7_sq_lower(a)) <= float(vc7 * vc7),
        "submult_C7_C7bar": float(f_c7_c7bar_lower(a)) <= float(vc7 * vbar),
    }


def cycle(n: int) -> list[int]:
    return [(1 << ((i - 1) % n)) | (1 << ((i + 1) % n)) for i in range(n)]


def complement(adj: list[int]) -> list[int]:
    n = len(adj)
    full = (1 << n) - 1
    return [((full ^ (1 << i)) ^ adj[i]) for i in range(n)]


def is_clique(mask: int, adj: list[int]) -> bool:
    vs = [i for i in range(len(adj)) if (mask >> i) & 1]
    for j in range(len(vs)):
        for i in range(j):
            if not ((adj[vs[j]] >> vs[i]) & 1):
                return False
    return True


def indep_number(mask: int, adj: list[int]) -> int:
    # Small exhaustive recursion (n <= 7 in this script).
    best = 0

    def rec(rem: int, cur: int) -> None:
        nonlocal best
        if cur + rem.bit_count() <= best:
            return
        if rem == 0:
            best = max(best, cur)
            return
        bit = rem & -rem
        v = bit.bit_length() - 1
        rec(rem & ~bit, cur)
        rec(rem & ~(bit | adj[v]), cur + 1)

    rec(mask, 0)
    return best


def enumerate_small() -> list[dict]:
    """Enumerate all vertex subsets for C5, C7 and bar(C7).

    tau_f(H[S]) is the fractional clique-cover optimum:
        min sum_K y_K : sum_{K ni v} y_K >= 1, y_K >= 0.
    HiGHS is used as a numerical LP oracle; values are rounded to rationals
    with tiny denominators and also compared with the equivalent dual LP.
    """
    import numpy as np
    from scipy.optimize import linprog

    rows: list[dict] = []
    records = [("C5", cycle(5)), ("C7", cycle(7)), ("barC7", complement(cycle(7)))]
    a = F(2, 5)
    for name, adj in records:
        n = len(adj)
        vals = []
        for mask in range(1, 1 << n):
            vs = [i for i in range(n) if (mask >> i) & 1]
            cliques = []
            for sm in range(1, 1 << len(vs)):
                cm = 0
                for k, v in enumerate(vs):
                    if (sm >> k) & 1:
                        cm |= 1 << v
                if is_clique(cm, adj):
                    cliques.append([k for k, v in enumerate(vs) if (cm >> v) & 1])
            A = np.zeros((len(vs), len(cliques)), dtype=float)
            for j, K in enumerate(cliques):
                for k in K:
                    A[k, j] = 1.0
            res = linprog(
                np.ones(len(cliques)),
                A_ub=-A,
                b_ub=-np.ones(len(vs)),
                bounds=(0.0, None),
                method="highs",
            )
            if not res.success:
                raise RuntimeError(f"LP oracle failed on {name} mask {mask}: {res.message}")
            tau = F(float(res.fun)).limit_denominator(1000)
            if abs(float(tau) - res.fun) > 1e-7:
                raise RuntimeError(f"LP value not rational to tolerance: {res.fun}")
            alpha = indep_number(mask, adj)
            b = F(alpha) + a * (tau - alpha)
            vals.append((b / len(vs), mask, alpha, tau))
        vals.sort(key=lambda t: t[0])
        Vmask = (1 << n) - 1
        vrow = next(t for t in vals if t[1] == Vmask)
        rows.append(
            {
                "H": name,
                "n": n,
                "a": str(a),
                "min_ratio": str(vals[0][0]),
                "min_mask": vals[0][1],
                "min_alpha": vals[0][2],
                "min_tau": str(vals[0][3]),
                "V_ratio": str(vrow[0]),
                "V_alpha": vrow[2],
                "V_tau": str(vrow[3]),
                "min_at_V": vals[0][0] == vrow[0],
            }
        )
    return rows


def main() -> None:
    checks: dict[str, object] = {}

    # 1. Universal exact Gate-1 failure for a > 0 on C5^2.
    # f_a(C5^2) >= 25/(4+a), f_a(C5)^2 = 100/(4+a)^2.
    # 25/(4+a) > 100/(4+a)^2 iff a > 0, valid for 0 < a <= 1; for a >= 1 use
    # f(C5^2)=alpha(C5^2)=5 > 4=2^2.
    checks["universal_C5sq_inequality"] = {
        "symbolic": "25/(4+a) > 100/(4+a)^2 iff a > 0",
        "verified_for_examples": {},
    }
    for a in [F(1, 100), F(1, 4), F(2, 5), F(47, 100), F(1, 2), F(1)]:
        lhs = f_c5_sq_lower(a)
        rhs = f_c5(a) ** 2
        checks["universal_C5sq_inequality"]["verified_for_examples"][str(a)] = bool(lhs > rhs)

    # 2. Representative feasible-window point a=2/5.
    a = F(2, 5)
    rep = gate_report(a)
    checks["representative"] = rep

    # 3. Necessary threshold from the S=V lower bound on f_a(C7).
    # f_a(C7) >= 21/(6+a) < theta => a > 21/theta - 6.
    theta_hi = theta7()
    threshold = F(21) / theta_hi - 6
    checks["necessary_threshold"] = {
        "a_gt": float(threshold),
        "a_gt_exact_reference": str(threshold),
        "note": "Using a rational upper enclosure theta < 3317667207395/10^12; true threshold is slightly smaller.",
    }

    # 4. Small-subset enumeration (n <= 7) validating exact values used above.
    checks["small_enumeration"] = enumerate_small()

    # 4b. A graph-dependent repair attempt: a(G) = lambda*u + mu*u^2,
    # u = log2 theta(G), additive under strong product.
    #
    # IMPORTANT piecewise behavior of C_a on vertex-transitive G:
    #   0 <= a <= 1: f_a(G) = n / [omega(G) + a (n/alpha(G) - omega(G))].
    #   a >= 1:      C_a contains QSTAB and the maximum-clique bound gives
    #                f_a(G) = alpha(G)  (not the extrapolated a<=1 formula).
    # The sample passes the selected n=1,2 gate checks.  At n=3, a>1 so
    # f_a(C7^3)=alpha(C7^3)=33.  At n=6, a>1 so f_a(C7^6)=alpha(C7^6)>=1109.
    # Hence submultiplicativity fails between C7^3 and itself:
    #   f(C7^6) >= 1109 > 1089 = 33^2 = f(C7^3)^2.
    # The values alpha(C7^3)=33 and alpha(C7^6)>=1109 are the certified
    # finite-power facts recorded in RESULTS.md.
    lam, mu = 0.18, 0.01
    u7 = math.log2(float(theta7()))
    theta_ctrl = {"lambda": lam, "mu": mu, "u7_approx": u7, "powers": []}
    for n in [1, 2, 3, 6]:
        an = lam * n * u7 + mu * (n * u7) ** 2
        alpha_known = {1: 3, 2: 10, 3: 33, 6: 1109}[n]
        if an <= 1.0:
            r = 2**n
            q = (7**n) / alpha_known
            D = (1 - an) * r + an * q
            fn = (7**n) / D
            regime = "a<=1 closed form"
            valid = fn >= alpha_known - 1e-9
        else:
            # f_a=alpha on vertex-transitive G; alpha may be only lower-bounded.
            fn = alpha_known
            regime = "a>=1: f=alpha(G) (lower-bound entry)"
            valid = True
        theta_ctrl["powers"].append(
            {
                "n": n,
                "a": an,
                "alpha_known_or_lower": alpha_known,
                "f_value_or_lower": fn,
                "regime": regime,
                "valid_at_this_bound": valid,
            }
        )
    theta_ctrl["failure"] = {
        "pair": "C7^3 x C7^3 = C7^6",
        "f_C7pow3": 33.0,
        "f_C7pow3_squared": 1089.0,
        "f_C7pow6_lower": 1109.0,
        "submult_fails": 1109.0 > 1089.0,
    }
    checks["theta_controlled_repair"] = theta_ctrl
    p1 = theta_ctrl["powers"][0]
    p2 = theta_ctrl["powers"][1]
    p3 = theta_ctrl["powers"][2]
    p6 = theta_ctrl["powers"][3]
    assert p1["a"] <= 1.0 and p1["f_value_or_lower"] < float(theta7())
    assert p1["f_value_or_lower"] > 3.2588407547461085
    assert p2["a"] <= 1.0
    assert p3["a"] > 1.0 and p3["f_value_or_lower"] == 33.0
    assert p6["a"] > 1.0 and p6["f_value_or_lower"] >= 1109.0
    assert theta_ctrl["failure"]["submult_fails"] is True

    # 5. Explicit closed-form algebra for 0 < a <= 1 on C5^2 and C7 x barC7:
    #  f(C5^2)=25/(4+a) > 100/(4+a)^2 = f(C5)^2,
    #  f(C7 x barC7)=49/(6+a) > 294/(6+a)^2 = f(C7)f(barC7).
    # For a >= 1 the values are alpha(G): 5>4 and 7>6 respectively.
    checks["C7_C7bar_inequality"] = {}
    for a in [F(1, 100), F(1, 4), F(2, 5), F(1, 2), F(1)]:
        lhs = f_c7_c7bar_lower(a)
        rhs = f_c7(a) * f_c7bar(a)
        checks["C7_C7bar_inequality"][str(a)] = bool(lhs > rhs)

    # Require the decisive statements.
    assert all(checks["universal_C5sq_inequality"]["verified_for_examples"].values())
    assert all(checks["C7_C7bar_inequality"].values())
    assert rep["Gate2_C5_ge_sqrt5"] is True
    assert rep["Gate3_C7_lt_theta"] is True
    assert rep["Gate3_C7bar_gt_thetabar"] is True
    assert rep["Gate3_product_ge_7"] is True
    assert rep["submult_C5sq"] is False
    assert rep["submult_C7_C7bar"] is False
    for row in checks["small_enumeration"]:
        assert row["min_at_V"] is True, row

    RESULTS.mkdir(parents=True, exist_ok=True)
    out = RESULTS / "rank_homotopy_results.json"
    out.write_text(json.dumps(checks, indent=2, sort_keys=True) + "\n")
    print(json.dumps(checks, indent=2, sort_keys=True))
    print(f"\nWROTE {out}")
    print("VERDICT: constant-a homotopy REFUTED at Gate 1 for every a > 0.")
    print("The theta-controlled repair fails submultiplicativity on C7^3 x C7^3 (f(C7^6)>=1109 > 33^2).")


if __name__ == "__main__":
    main()
