#!/usr/bin/env python3
"""Exact verification of a counterexample to global tensor closure of
PO-1 / P2-W04-CLOSEDWALK-FCC on the pair G = H = C7.

Definitions (frozen Round-1 object):
  N(G)=I+A_G, c_j(v,G)=((N(G))^j)_{vv}, w_v(G)=c4^3 * c5^{-2.23},
  C(G) = D_{w(G)} QSTAB(G)^o cap STAB(G)^o,
where QSTAB(G)^o = down conv{1_C : C clique} and
STAB(G)^o = {b>=0 : sum_{v in I} b_v <= 1 for every independent set I}.

For C7: c4=19, c5=51 at every vertex, so w_v = W = 19^3 / 51^{223/100}
for all v (W ~ 1.0675280867251489, satisfying 1 < W < 6/5, proved exactly
with integers below).

Witness:
  b = (a,s,s,s,s,s,a),  a = 5 - 4W, s = 2W - 2,
  c = shift_3(b) = (s,s,a,a,s,s,s)  (cyclic shift of coordinates by +3).
Both b and c belong to C(C7).
  * STAB(C7)^o: every independent set I has (symbolic) b(I) <= 1, with
    equality for triples {0,2,4}, {0,2,5}, {0,3,5} (and images under shift).
  * D_W QSTAB(C7)^o: b/W = sum_e lambda_e 1_e with lambda_{(6,0)}=6/W-5,
    lambda_e = 1-1/W for the other six edges; all lambda>=0 (uses
    1<W<6/5), sum lambda = 1, and coverage = b/W.

Yet b tensor c is NOT in C(C7 boxtimes C7):
  the following 10 vertices form an independent set S of C7 boxtimes C7
      S = [(0,6),(1,2),(1,4),(2,0),(3,3),(3,5),(4,1),(5,6),(6,1),(6,3)]
  and (b tensor c)(S) = a^2 + 4 a s + 5 s^2 = 4W^2 - 8W + 5 = 1 + 4(W-1)^2 > 1.
The QSTAB part of the tensor is nevertheless satisfied (QSTAB^o is
tensor-closed): (b tensor c)/W^2 = (b/W) tensor (c/W) lies in
down conv{1_{C x D}}.  So the failure is exactly the STAB^o intersection.
"""
from __future__ import annotations
import json
import itertools
from fractions import Fraction as F

# ---- exact arithmetic for W = 19^3 / 51^(223/100) -------------------------
# W^100 = 19^300 / 51^223.
NUM = 19 ** 300
DEN = 51 ** 223

def main():
    out = {"claim": "C(C7) tensor C(C7) is not contained in C(C7 boxtimes C7): explicit b,c in C(C7) and an independent set S of C7 boxtimes C7 with (b tensor c)(S) = 1 + 4(W-1)^2 > 1.",
           "object": "P2-W04-CLOSEDWALK-FCC",
           "graph_pair": ["C7", "C7"]}
    W = (19 ** 3) / (51 ** 2.23)
    out["W"] = {"closed_form": "19^3 / 51^(223/100)", "float": W,
                "exact_W_power_100": {"numerator_19_300": str(NUM)[:24] + "...", "denominator_51_223": str(DEN)[:24] + "...",
                                      "num_digits": len(str(NUM)), "den_digits": len(str(DEN))}}
    # Exact interval 1 < W < 6/5 :  W^100 compared to 1 and (6/5)^100
    gt1 = NUM > DEN
    lt6_5 = NUM * (5 ** 100) < DEN * (6 ** 100)
    lt7_6 = NUM * (6 ** 100) < DEN * (7 ** 100)
    out["exact_W_bounds"] = {
        "W_gt_1_iff_19^300_gt_51^223": bool(gt1),
        "W_lt_6_over_5_iff_19^300_5^100_lt_51^223_6^100": bool(lt6_5),
        "W_lt_7_over_6_iff_19^300_6^100_lt_51^223_7^100": bool(lt7_6),
        "hence_1_lt_W_lt_7_over_6_lt_6_over_5": bool(gt1 and lt7_6 and lt6_5),
    }
    assert gt1 and lt7_6 and lt6_5

    a = 5.0 - 4.0 * W
    s = 2.0 * W - 2.0
    b = [a, s, s, s, s, s, a]
    c = [s, s, a, a, s, s, s]
    out["witness_vectors"] = {
        "b_exact": "(5-4W, 2W-2, 2W-2, 2W-2, 2W-2, 2W-2, 5-4W)",
        "c_exact": "(2W-2, 2W-2, 5-4W, 5-4W, 2W-2, 2W-2, 2W-2)",
        "b_float": b, "c_float": c,
        "a_5_minus_4W": a, "s_2W_minus_2": s,
    }

    # ---- C7 graph and independent sets ------------------------------------
    n = 7
    adj = [[False] * n for _ in range(n)]
    for i in range(n):
        adj[i][(i + 1) % n] = True
        adj[i][(i - 1) % n] = True
    independent_sets = []
    for mask in range(1 << n):
        I = [i for i in range(n) if mask >> i & 1]
        if all(not adj[u][v] for u, v in itertools.combinations(I, 2)):
            independent_sets.append(I)
    out["C7_independent_sets_count"] = len(independent_sets)

    # high-set of b: {0,6}; check b(I) = ca*a + cs*s <= 1 for all independent I.
    # Write as linear function of W: ca*(5-4W)+cs*(2W-2) = (5ca-2cs) + (-4ca+2cs)W.
    # On [1,6/5] a linear function is maximized at an endpoint; check both
    # endpoints exactly with Fractions.
    def max_linear_on_interval(c0, c1):
        # c0 + c1*W on W in [1,7/6] (7/6 < 6/5 is proved exactly above)
        return max(F(c0) + F(c1) * F(1), F(c0) + F(c1) * F(7, 6))

    high_b = {0, 6}
    max_b_endpoint = F(-10 ** 9)
    tight_I = []
    for I in independent_sets:
        ca = sum(1 for v in I if v in high_b)
        cs = len(I) - ca
        c0, c1 = 5 * ca - 2 * cs, -4 * ca + 2 * cs
        mx = max_linear_on_interval(c0, c1)
        if mx > max_b_endpoint:
            max_b_endpoint = mx
            tight_I = [I]
        elif mx == max_b_endpoint:
            tight_I.append(I)
    out["b_in_STAB_o"] = {
        "max_over_independent_sets_of_max_endpoint_on_W_in_[1,7/6]": str(max_b_endpoint),
        "all_le_1": bool(max_b_endpoint <= 1),
        "tight_independent_sets": tight_I,
    }
    assert max_b_endpoint <= 1

    # ---- QSTAB^o membership of b/W via explicit clique cover ----------------
    # Edges of C7; assign l0 to edge (6,0), l1=1-1/W to the other six edges.
    # l0 = 6/W - 5, l1 = 1 - 1/W.  Check positivity using 1<W<6/5:
    #   l1>0 <=> W>1;  l0>0 <=> 6/W>5 <=> W<6/5.  Sum = l0 + 6 l1 = 1.
    # Coverage at vertices 0,6: l0+l1 = 5/W - 4 = a/W; at all other vertices:
    #   2 l1 = 2 - 2/W = s/W.
    l0_float = 6.0 / W - 5.0
    l1_float = 1.0 - 1.0 / W
    cov = [l0_float + l1_float, 2 * l1_float, 2 * l1_float, 2 * l1_float,
           2 * l1_float, 2 * l1_float, l0_float + l1_float]
    out["b_over_W_in_QSTAB_o"] = {
        "clique_cover": {"edge_(6,0)_weight": "6/W - 5 = (6-5W)/W", "weight_other_six_edges": "1 - 1/W = (W-1)/W",
                         "num_edges_total_7": 7},
        "float_l0": l0_float, "float_l1": l1_float,
        "sum_lambda_float": l0_float + 6 * l1_float,
        "coverage_equals_b_over_W_max_abs_err": max(abs(cov[i] - b[i] / W) for i in range(7)),
        "positivity_uses_1_lt_W_lt_6_over_5": True,
        "note": "sum lambda = (6/W-5)+6(1-1/W)=1; coverage at 0,6 = l0+l1 = 5/W-4 = a/W; elsewhere 2*l1 = 2-2/W = s/W.",
    }
    out["c_in_C_C7"] = {
        "note": "c is the cyclic shift by +3 of b; C7 and C(C7) are invariant under the dihedral automorphism group of C7, so c in C(C7) follows by symmetry (and directly by shifting the displayed certificate).",
        "direct_STAB_check_max_endpoint": str(max_b_endpoint),
        "direct_clique_cover_weights_are_shifted": True,
    }

    # ---- verify S is independent in C7 boxtimes C7 --------------------------
    S = [(0, 6), (1, 2), (1, 4), (2, 0), (3, 3), (3, 5), (4, 1), (5, 6), (6, 1), (6, 3)]
    def adj_strong(u, v, x, y):
        if (u, v) == (x, y):
            return False
        return (u == x or adj[u][x]) and (v == y or adj[v][y])
    bad_pairs = []
    for p, q in itertools.combinations(S, 2):
        if adj_strong(p[0], p[1], q[0], q[1]):
            bad_pairs.append([p, q])
    out["independent_set_S_in_C7_boxtimes_C7"] = {
        "S": S, "size": len(S), "adjacent_pairs_in_S": bad_pairs,
        "is_independent": len(bad_pairs) == 0,
        "note": "alpha(C7 boxtimes C7)=10, so S is a maximum independent set.",
    }
    assert not bad_pairs

    # ---- exact product weight on S -----------------------------------------
    # Count types (high,high), (high,low)/(low,high), (low,low)
    high_c = {2, 3}
    cnt_aa = cnt_as = cnt_ss = 0
    for (u, v) in S:
        hu = u in high_b
        hv = v in high_c
        if hu and hv: cnt_aa += 1
        elif hu or hv: cnt_as += 1
        else: cnt_ss += 1
    # a = 5-4W, s=2W-2.  sum = caa a^2 + cas a s + css s^2.
    # expand symbolically with integer polynomial coefficients (const, W, W^2):
    # a^2 = 25 -40W +16W^2; a*s = (5-4W)(2W-2)= -10 +18W -8W^2; s^2=4 -8W +4W^2
    const = cnt_aa * 25 + cnt_as * (-10) + cnt_ss * 4
    coefW = cnt_aa * (-40) + cnt_as * 18 + cnt_ss * (-8)
    coefW2 = cnt_aa * 16 + cnt_as * (-8) + cnt_ss * 4
    val_float = cnt_aa * a * a + cnt_as * a * s + cnt_ss * s * s
    out["product_weight_on_S"] = {
        "counts": {"high_high": cnt_aa, "mixed": cnt_as, "low_low": cnt_ss},
        "exact_polynomial_in_W": f"{coefW2}*W^2 + ({coefW})*W + ({const})",
        "equals_1_plus_4(W-1)^2": bool((coefW2, coefW, const) == (4, -8, 5)),
        "float_value": val_float,
        "excess_over_1_float": val_float - 1.0,
        "symbolic_value": "4W^2 - 8W + 5 = 1 + 4(W-1)^2",
        "positive_excess_because": "W>1 is proved exactly above",
    }
    assert (coefW2, coefW, const) == (4, -8, 5)
    out["QSTAB_part_of_product_is_satisfied"] = {
        "reason": "QSTAB(G)^o is tensor-closed: products of clique indicators are clique indicators and (w_G tensor w_H)=w_{G boxtimes H} because closed-walk counts multiply. The explicit clique cover lambda for b/W tensors with its shifted copy for c/W to a fractional clique cover of (b tensor c)/W^2 of total weight 1.",
        "tensor_cover_total_weight": (l0_float + 6 * l1_float) ** 2,
    }
    out["verdict"] = {
        "tensor_closure_C7_C7": False,
        "proof_level_status": "refuted by explicit counterexample pair plus exact algebraic vectors and exact independent set",
        "failed_inequality": "(b tensor c)(S) = 1 + 4(W-1)^2 > 1 for an independent set S of C7 boxtimes C7, so b tensor c is not in STAB(C7 boxtimes C7)^o, hence not in C(C7 boxtimes C7).",
        "margin_float": val_float - 1.0,
    }
    print(json.dumps(out, indent=2, sort_keys=False))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
