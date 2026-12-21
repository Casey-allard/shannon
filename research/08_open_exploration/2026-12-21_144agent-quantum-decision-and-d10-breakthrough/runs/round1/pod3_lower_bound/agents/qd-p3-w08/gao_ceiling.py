#!/usr/bin/env python3
"""Gao-profile ceiling analysis for the d=10 two-layer family and outer trees.

Profile of a Gao gadget in C7^boxtimes d (Tandon Def.2, verified by prior
w07/w02): (a,t,s,o,h,v) = (|I|, t, |X|, |X0|, |XH|, |XV|).

Gao binary product profile update (Lemma 1):
  a12 = (a1-t1)(a2-t2) + t1 s2 + s1 t2
  t12 = t1 o2 + o1 t2
  s12 = s1 s2
  o12 = o1 o2 + (h1+v1)(h2+v2)
  h12 = h1 o2 + o1 v2
  v12 = v1 o2 + o1 h2

Numeric constraints derived directly from the paper definitions:
  * a, s, t, o, h, v are nonnegative integers; s = o+h+v; t <= a.
  * I, X, P^H, P^V, X0, XH, XV and the following unions are independent sets
    in C7^boxtimes d (all are disjoint unions of independent sets with all
    cross pairs non-confusable; see derivation in README):
        a, s,
        o+t   = |X0 union P^H|,   also |X0 union P^V|,
        h+t   = |XH union P^V|,
        v+t   = |XV union P^H|,
        o+h+t = |(X0 union XH) union P^V|,
        o+v+t = |(X0 union XV) union P^H|.
    Hence each <= alpha(C7^boxtimes d).
  * With A = floor(theta(C7)^d) (certified upper bound on alpha):
        a <= A, s <= A, h+t <= A, v+t <= A, o+t <= A, o+h+t <= A, o+v+t <= A.
    These imply t <= floor(A/2) and the maxima a=A, s=A are simultaneously
    feasible in profile arithmetic for every t <= floor(A/2).

We distinguish:
  (C) certified ceiling using only A = floor(theta(C7)^d) and the profile
      constraints above;
  (R) record-size ceiling using the best known independent-set sizes
      a,s <= record(d) (NOT an upper bound theorem; labelled heuristic) plus
      observed private-neighbour counts as caps on t (also not a theorem).
"""
from __future__ import annotations
import json
import itertools
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs"
PRIOR_CAMP = HERE.parents[5] / "2026-12-21_144agent-lower-and-quantum-breakthrough"
PRIOR_W07 = PRIOR_CAMP / "runs/round1/pod3_blowup/agents/lq-p3-w07"
SIB_W02 = HERE.parent / "qd-p3-w02"
SEED_BASE = HERE.parents[3] / "seeds"

THRESHOLD_D10 = 135093
SEED_D10 = 134705


def gao_profile(L, R):
    aL, tL, sL, oL, hL, vL = L
    aR, tR, sR, oR, hR, vR = R
    return (
        (aL - tL) * (aR - tR) + tL * sR + sL * tR,
        tL * oR + oL * tR,
        sL * sR,
        oL * oR + (hL + vL) * (hR + vR),
        hL * oR + oL * vR,
        vL * oR + oL * hR,
    )


def known_profiles():
    out = {}
    with open(PRIOR_W07 / "gadget.json") as f:
        g = json.load(f)
    p = g["profile"]
    out["w07_seed_d5"] = {
        "profile": [p["a"], p["t"], p["s"], p["o"], p["h"], p["v"]],
        "source": "prior lq-p3-w07 gadget.json (verified)"}
    with open(SIB_W02 / "out" / "s01_gadgets.json") as f:
        g2 = json.load(f)
    for name in ("canonical_PS", "w07_seed"):
        if name in g2:
            out["PS_" + name if name == "canonical_PS" else name + "_w02"] = {
                "profile": list(g2[name]["profile"]),
                "source": "sibling qd-p3-w02 s01_gadgets.json (verified)"}
    return out


def max_a_two_layer(a1_max, s1_max, t1_max, a2_max, s2_max, t2_max):
    """Max of (a1-t1)(a2-t2)+t1 s2+s1 t2 over boxes.
    Monotone in a_i, s_i (when t_j>=0, a_j>=t_j), so a_i,s_i at maxima."""
    best = None
    for t1 in range(t1_max + 1):
        for t2 in range(t2_max + 1):
            val = ((a1_max - t1) * (a2_max - t2) + t1 * s2_max
                   + s1_max * t2)
            if best is None or val > best[0]:
                best = (val, t1, t2)
    return {"M": best[0], "t1": best[1], "t2": best[2]}


def ceil_profile(d, A):
    """Certified profile-arithmetic ceiling for two d/2+d/2? For d=5 pair."""
    pass


def main():
    OUT.mkdir(exist_ok=True)
    res = {}

    # ---------------- 1. verify profile formula on concrete gadgets ---------
    kp = known_profiles()
    res["known_profiles"] = kp
    names = list(kp.keys())
    pairs = {}
    for n1, n2 in itertools.product(names, names):
        p = gao_profile(kp[n1]["profile"], kp[n2]["profile"])
        pairs[f"{n1} x {n2}"] = {"profile": list(p), "M": p[0],
                                  "beats_d10_threshold": p[0] >= THRESHOLD_D10}
    res["two_layer_known_gadgets"] = pairs
    best_known = max(pairs.items(), key=lambda kv: kv[1]["M"])
    res["best_known_two_layer"] = {"pair": best_known[0],
                                   "M": best_known[1]["M"],
                                   "shortfall_to_135093": THRESHOLD_D10 - best_known[1]["M"]}
    print("known two-layer pairs:")
    for k, v in pairs.items():
        print(" ", k, "->", tuple(v["profile"]), "M =", v["M"])
    print("best known two-layer M =", best_known[1]["M"])

    # ---------------- 2. certified profile-arithmetic ceilings --------------
    A5_cert = 401       # floor(theta(C7)^5)
    A5_cond = 367       # conditional on no d=5 baseline beat (alpha<=367)
    res["two_layer_d5d5_ceilings"] = {}
    for label, A in (("certified_A401", A5_cert), ("conditional_A367", A5_cond)):
        tmax = A // 2
        m = max_a_two_layer(A, A, tmax, A, A, tmax)
        res["two_layer_d5d5_ceilings"][label] = {
            "A": A, "t_max_by_numeric_constraints": tmax, **m,
            "formula_check": f"A^2 + tmax^2 = {A*A + tmax*tmax}",
            "exceeds_threshold": m["M"] >= THRESHOLD_D10,
        }
        print(label, "profile ceiling:", m)

    # t threshold table conditional on a1=s1=a2=s2=367
    cap_table = []
    for T in range(0, 31):
        M = 367 * 367 + T * T
        cap_table.append({"t_cap_each": T, "max_M_if_a_s_le_367": M,
                          "beats_or_equals_135093": M >= THRESHOLD_D10})
    res["t_cap_table_A367"] = cap_table
    assert 367 * 367 + 20 * 20 == 135089 < THRESHOLD_D10
    assert 367 * 367 + 21 * 21 == 135130 >= THRESHOLD_D10
    res["necessary_condition_a_s_le_367"] = {
        "formula": "M <= 367^2 + t1*t2 = 134689 + t1*t2",
        "need_t1_times_t2_at_least": 404,
        "exact": "134689 + 404 = 135093 = threshold; 367^2+20^2=135089<135093<135130=367^2+21^2",
        "minimum_max_t_for_symmetric_caps": 21,
    }

    # General product condition for one t <= 8 (canonical PS):
    res["asymmetric_requirement_if_one_t_is_8"] = {
        "need_other_t_at_least": -(-404 // 8),
        "because": "t1*t2>=404 with t1=8 requires t2>=51",
    }

    # ---------------- 3. all two-layer dimension splits d1+d2=10 ------------
    # record sizes (lower bounds achieved by known codes, NOT upper bounds)
    rec = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143,
           9: 39636, 10: 134705}
    # certified upper bounds A_d = floor(theta^d)
    import z7exact as Z
    A = {d: Z.theta_power_bound(d)["floor"] for d in range(1, 11)}
    # observed private-neighbour counts (caps on t only for the exhibited code;
    # NOT a theorem for all codes of that size)
    priv_obs = {1: 2, 2: 4, 3: 4, 4: 6, 5: 8, 6: 219, 7: 1261, 8: 2194}
    splits = []
    for d1 in range(1, 6):
        d2 = 10 - d1
        # certified ceiling using A_d and tmax=floor(A_d/2)
        mcert = max_a_two_layer(A[d1], A[d1], A[d1] // 2,
                                A[d2], A[d2], A[d2] // 2)
        entry = {"split": [d1, d2],
                 "certified_A": [A[d1], A[d2]],
                 "certified_ceiling_M": mcert["M"],
                 "certified_above_threshold": mcert["M"] >= THRESHOLD_D10,
                 "pure_record_product": rec[d1] * rec[d2]}
        if d1 in priv_obs and d2 in priv_obs:
            mrec = max_a_two_layer(rec[d1], rec[d1], priv_obs[d1],
                                   rec[d2], rec[d2], priv_obs[d2])
            entry["record_size_observed_priv_cap_ceiling_M"] = mrec["M"]
            entry["record_cap_above_threshold"] = mrec["M"] >= THRESHOLD_D10
        else:
            entry["record_size_observed_priv_cap_ceiling_M"] = None
            entry["record_cap_above_threshold"] = None
        splits.append(entry)
    res["two_layer_splits"] = splits
    print("two-layer splits:")
    for e in splits:
        print(" ", e["split"], "pure_record_product", e["pure_record_product"],
              "cert", e["certified_ceiling_M"],
              "record_cap", e["record_size_observed_priv_cap_ceiling_M"])

    # ---------------- 4. outer tree shapes of total dimension 10 -----------
    # All partitions of 10 into >=2 leaf dimensions.  For each partition and
    # each binary tree/parenthesisation we compute an upper bound on the a
    # coordinate using leaf caps (a<=rec(d), t<=priv_obs(d)) via
    #   a12 <= a1*a2 + t1*t2 ;  t12 <= t1*a2 + a1*t2  (using o,s <= a)
    # This is a valid upper bound *within the gadget universe with those caps*.
    def partitions(n, maxp=None):
        if maxp is None or maxp > n:
            maxp = n
        if n == 0:
            yield []
            return
        for k in range(maxp, 0, -1):
            for rest in partitions(n - k, k):
                yield [k] + rest

    def tree_bound(leaf_caps):
        """leaf_caps: list of (A_cap, T_cap). Returns (max a_bound, max t_bound)
        over all parenthesised ordered products of the leaves. Uses only
        a <= A, t <= T and o,h,v <= s <= a for each profile."""
        if len(leaf_caps) == 1:
            A, T = leaf_caps[0]
            return {A}, {T}
        As, Ts = set(), set()
        n = len(leaf_caps)
        # split into nonempty left/right subsets (ordered partitions)
        idx = list(range(n))
        for r in range(1, n):
            for left in itertools.combinations(idx, r):
                right = tuple(i for i in idx if i not in left)
                for A1 in tree_bound([leaf_caps[i] for i in left])[0]:
                    pass
        return As, Ts

    # Simpler exact recursive maximisation over ordered trees (leaves are
    # labelled by dimension); memoise on multiset.
    from functools import lru_cache
    @lru_cache(maxsize=None)
    def best_pair(multiset):
        """multiset: sorted tuple of leaf dimensions.
        Returns (max_a_bound, max_t_bound) over all ordered binary trees."""
        if len(multiset) == 1:
            d = multiset[0]
            if d in priv_obs:
                return (rec[d], priv_obs[d])
            return (rec[d], rec[d])  # no private cap known -> trivial t<=a
        best_a = 0
        best_t = 0
        n = len(multiset)
        for r in range(1, n):
            # choose r leaves for left (distinct subsets of indices)
            for left_idx in itertools.combinations(range(n), r):
                left = tuple(multiset[i] for i in left_idx)
                right = tuple(multiset[i] for i in range(n) if i not in left_idx)
                A1, T1 = best_pair(tuple(sorted(left)))
                A2, T2 = best_pair(tuple(sorted(right)))
                best_a = max(best_a, A1 * A2 + T1 * T2)
                best_t = max(best_t, T1 * A2 + A1 * T2)
        return (best_a, best_t)

    trees = []
    for part in partitions(10):
        if len(part) < 2:
            continue
        key = tuple(sorted(part))
        A_b, T_b = best_pair(key)
        trees.append({
            "leaf_dimensions": list(key),
            "pure_product_record": __import__("math").prod(rec[d] for d in key),
            "upper_bound_a_with_record_and_priv_caps": A_b,
            "all_leaves_have_observed_priv_caps": all(d in priv_obs for d in key),
            "definitely_below_threshold": A_b < THRESHOLD_D10,
        })
    res["outer_tree_shapes"] = trees
    definitely_below = [t for t in trees if t["definitely_below_threshold"]]
    res["outer_tree_summary"] = {
        "n_partitions": len(trees),
        "n_definitely_below_threshold": len(definitely_below),
        "max_upper_bound_a": max(t["upper_bound_a_with_record_and_priv_caps"] for t in trees),
        "shapes_not_definitely_below": [
            {"leaf_dimensions": t["leaf_dimensions"],
             "upper_bound_a": t["upper_bound_a_with_record_and_priv_caps"],
             "leaves_missing_priv_cap": [d for d in t["leaf_dimensions"] if d not in priv_obs]}
            for t in trees if not t["definitely_below_threshold"]],
    }
    print("outer tree shapes:", res["outer_tree_summary"])

    (OUT / "gao_ceiling.json").write_text(json.dumps(res, indent=1))
    print("wrote", OUT / "gao_ceiling.json")


if __name__ == "__main__":
    main()
