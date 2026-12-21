#!/usr/bin/env python3
"""Exact Gao binary-product / multi-factor calculations for d=12 from the
extracted gadget profiles, plus endpoint-disjoint private-pair upper bounds.

Gao profile product (Tandon Lemma 1, as used by prior lq-p3-w07):
  p=(a,t,s,o,h,v), q=(A,T,S,O,H,V)
  a' = (a-t)(A-T) + t S + s T
  t' = t O + o T
  s' = s S
  o' = o O + (h+v)(H+V)
  h' = h O + o V
  v' = v O + o H
For fixed a,t,s the size a' only depends on a,t,s of the two gadgets.

Upper bound used when only the private-pair census is available:
  s_i <= a_i and t_i <= (number of distinct private-pair centres of factor i)
  => a12 <= a1*a2 + t1*t2  (for a binary product),
  and for iterated products we propagate conservative states
  a_out <= a1*a2+t1*t2, t_out <= t1*a2+a1*t2, s_out <= a1*a2.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_products.py
"""
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from z7common import AGENT_DIR, baseline_compare, threshold

KEYS = ("a", "t", "s", "o", "h", "v")


def P(tup):
    return dict(zip(KEYS, tup))


def gao_prod(p, q):
    a, t, s, o, h, v = (p[k] for k in KEYS)
    A, T, S, O, H, V = (q[k] for k in KEYS)
    r = {
        "a": (a - t) * (A - T) + t * S + s * T,
        "t": t * O + o * T,
        "s": s * S,
        "o": o * O + (h + v) * (H + V),
        "h": h * O + o * V,
        "v": v * O + o * H,
    }
    assert r["o"] + r["h"] + r["v"] == r["s"], (r, p, q)
    return r


def gao_many(profiles):
    r = profiles[0]
    for p in profiles[1:]:
        r = gao_prod(r, p)
    return r


def main():
    with open(AGENT_DIR / "gao_extract_results.json") as f:
        gx = json.load(f)
    with open(AGENT_DIR / "small_gadgets_results.json") as f:
        sg = json.load(f)
    with open(AGENT_DIR / "factors_manifest.json") as f:
        fm = json.load(f)
    M = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143,
         9: 39636, 10: 134705, 11: 411040}
    # exact endpoint-disjoint private-pair bounds: max number of pairs with
    # distinct centres (upper bound on selected t)
    t_bound = {
        1: 2, 2: 4, 3: 4, 4: 6, 5: 7, 6: 234, 7: 1257, 8: 1866,
        9: 42, 10: 2792, 11: 1638,
    }
    # extracted profile representatives
    prof = {}
    prof["1"] = P(sg["gadgets"]["1"]["profile_tuple"])
    prof["3"] = P(sg["gadgets"]["3"]["profile_tuple"])
    prof["4"] = P(gx["gadgets"]["4"]["profile_tuple"])
    prof["5_seed"] = P(gx["gadgets"]["5"]["profile_tuple"])
    prof["5_canonical"] = P(gx["gadgets"]["canonical_ps_d5"]["profile_tuple"])
    prof["6"] = P(gx["gadgets"]["6"]["profile_tuple"])
    prof["7"] = P(gx["gadgets"]["7"]["profile_tuple"])
    prof["8"] = P(gx["gadgets"]["8"]["profile_tuple"])
    prof["10_canonical"] = gao_prod(prof["5_canonical"], prof["5_canonical"])
    prof["10_seed"] = gao_prod(prof["5_seed"], prof["5_seed"])
    # d2: no fully verified non-degenerate gadget written before wrap-up;
    # use the trivial t=0 profile for actual lower candidates, and the exact
    # census bound t<=4, s<=10 for upper bounds.
    prof["2_trivial"] = P((10, 0, 10, 10, 0, 0))

    # verify canonical d10 arithmetic matches known 134753 / seed 134705
    assert prof["10_canonical"]["a"] == 134753
    assert prof["10_seed"]["a"] == 134705

    res = {"agent": "qd-p3-w16", "pod": "pod3_lower_bound",
           "profile_representatives": {k: [v[x] for x in KEYS] for k, v in prof.items()},
           "t_upper_bounds_from_distinct_private_centres": t_bound,
           "binary_partitions_of_12": [],
           "multi_factor_partitions_of_12": []}

    # binary partitions using actual profile when available; for missing factors
    # report exact upper bound a1*a2+t1*t2 (s_i<=a_i).
    pairs = [(1, 11), (2, 10), (3, 9), (4, 8), (5, 7), (6, 6)]
    for d1, d2 in pairs:
        ub = M[d1] * M[d2] + t_bound[d1] * t_bound[d2]
        row = {"partition": [d1, d2], "pure_product": M[d1] * M[d2],
               "upper_bound_gao_M": ub, "upper_bound_beats_baseline": ub > threshold(12) - 1}
        # actual for d4+d8, d5+d7, d6+d6
        if (d1, d2) == (4, 8):
            pr = gao_prod(prof["4"], prof["8"])
            row["actual_extracted_Gao_M"] = pr["a"]
            row["actual_profile"] = [pr[k] for k in KEYS]
        if (d1, d2) == (5, 7):
            pr = gao_prod(prof["5_canonical"], prof["7"])
            row["actual_extracted_Gao_M"] = pr["a"]
            row["actual_profile"] = [pr[k] for k in KEYS]
            pr2 = gao_prod(prof["5_seed"], prof["7"])
            row["actual_extracted_seed_d5_Gao_M"] = pr2["a"]
        if (d1, d2) == (6, 6):
            pr = gao_prod(prof["6"], prof["6"])
            row["actual_extracted_Gao_M"] = pr["a"]
            row["actual_profile"] = [pr[k] for k in KEYS]
        if (d1, d2) == (2, 10):
            # exact upper bound using canonical d10 actual profile, t2<=4,s2<=10
            p10 = prof["10_canonical"]
            ub_actual = (p10["a"] - p10["t"]) * (10 - 4) + p10["t"] * 10 + p10["s"] * 4
            row["upper_bound_using_canonical_d10_profile"] = ub_actual
        res["binary_partitions_of_12"].append(row)

    # multi-factor partitions (irreducible known factors summing to 12)
    def multisets(dims, n=12, start=0):
        if n == 0:
            yield ()
            return
        for i in range(start, len(dims)):
            d = dims[i]
            if d > n:
                break
            for rest in multisets(dims, n - d, i):
                yield (d,) + rest

    for part in sorted(set(multisets([1, 2, 3, 4, 5, 6, 7, 8, 10], 12))):
        # actual where all factors have a nontrivial extracted profile
        def get_prof(d):
            if d in (1, 3, 4, 6, 7, 8):
                return prof[str(d)]
            if d == 5:
                return prof["5_canonical"]
            if d == 2:
                return prof["2_trivial"]
            return None
        actual = None
        if all(get_prof(d) is not None for d in part):
            actual = gao_many([get_prof(d) for d in part])["a"]
        # conservative iterated upper bound on a (using a_i, t_i bounds)
        state = None
        for d in part:
            if state is None:
                state = {"a": M[d], "t": t_bound[d], "s": M[d]}
            else:
                ai, ti = M[d], t_bound[d]
                # a_out <= a1*a2 + t1*t2 ; t_out <= t1*a2 + a1*t2 ; s_out <= a1*a2
                state = {"a": state["a"] * ai + state["t"] * ti,
                         "t": state["t"] * ai + state["a"] * ti,
                         "s": state["a"] * ai}
        ub = state["a"]
        pure = 1
        for d in part:
            pure *= M[d]
        res["multi_factor_partitions_of_12"].append({
            "factors": list(part), "pure_product": pure,
            "actual_extracted_Gao_M": actual,
            "iterated_upper_bound_M": ub,
            "iterated_upper_bound_beats_baseline": ub > threshold(12) - 1,
        })

    # Binary-partition upper bounds are rigorous (only s_i <= a_i used and
    # t_i <= exact distinct-centre census counts).  The iterated bound for
    # arbitrary multi-factor trees is loose (it treats t_max and s=a as
    # simultaneously attainable) and is reported only as a diagnostic; the
    # actual extracted multi-factor sizes are the meaningful finite values.
    binary_upper = []
    for r in res["binary_partitions_of_12"]:
        ub = r["upper_bound_gao_M"]
        if "upper_bound_using_canonical_d10_profile" in r:
            ub = max(ub, r["upper_bound_using_canonical_d10_profile"])
        binary_upper.append((ub, "binary " + "+".join(map(str, r["partition"])),
                             r.get("actual_extracted_Gao_M")))
    binary_upper.sort(reverse=True)
    actual_rows = []
    for r in res["multi_factor_partitions_of_12"]:
        if r["actual_extracted_Gao_M"] is not None:
            actual_rows.append((r["actual_extracted_Gao_M"], "+".join(map(str, r["factors"])), r))
    for r in res["binary_partitions_of_12"]:
        if "actual_extracted_Gao_M" in r:
            actual_rows.append((r["actual_extracted_Gao_M"], "+".join(map(str, r["partition"])), r))
    actual_rows.sort(key=lambda x: x[0], reverse=True)
    res["top_rows"] = [{"kind": "rigorous_binary_upper", "M": u, "label": l, "actual_M": a}
                       for u, l, a in binary_upper] + \
                      [{"kind": "actual_extracted_Gao", "M": m, "label": l}
                       for m, l, r in actual_rows[:20]]
    res["best_binary_upper_bound"] = binary_upper[0][0]
    res["best_binary_upper_bound_beats_baseline"] = binary_upper[0][0] > threshold(12) - 1
    res["best_actual_extracted_Gao_M"] = actual_rows[0][0]
    res["best_actual_extracted_Gao_row"] = actual_rows[0][2]
    res["threshold_d12"] = threshold(12)
    res["exact_baseline_comparison_best_binary_upper"] = baseline_compare(binary_upper[0][0], 12)
    res["exact_baseline_comparison_best_actual"] = baseline_compare(actual_rows[0][0], 12)
    res["note_multi_factor_upper"] = ("iterated_upper_bound_M in multi_factor_partitions is a loose "
        "diagnostic (allows t=t_max and s=a simultaneously and compounds them); it is not used "
        "as a proof. Only the binary-partition upper bounds and actual extracted sizes are used.")
    with open(AGENT_DIR / "gao_products_results.json", "w") as f:
        json.dump(res, f, indent=1)

    print("threshold d12 =", threshold(12))
    print("best rigorous binary Gao upper bound =", res["best_binary_upper_bound"],
          "beats baseline:", res["best_binary_upper_bound_beats_baseline"])
    print("best actual extracted Gao M =", res["best_actual_extracted_Gao_M"],
          res["best_actual_extracted_Gao_row"])
    print("top rows:")
    for r in res["top_rows"]:
        print(" ", r)
    print("canonical d10 profile:", [prof["10_canonical"][k] for k in KEYS])
    print("binary partition details:")
    for r in res["binary_partitions_of_12"]:
        print(" ", r)


if __name__ == "__main__":
    main()
