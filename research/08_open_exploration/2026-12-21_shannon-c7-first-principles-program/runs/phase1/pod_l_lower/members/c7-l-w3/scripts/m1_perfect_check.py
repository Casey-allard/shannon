#!/usr/bin/env python3
"""
m1_perfect_check.py -- cross-reference the exhaustive width-1 weighted-theta
screen with perfectness of the simple conflict graph.

A graph is perfect iff no induced odd cycle C_{2k+1} (k>=2) or its complement
(strong perfect graph theorem); for s<=7 it suffices to test induced C5, C7
and their complements on subsets.

Theorem used: for perfect G, theta_w(G)=alpha_w(G) (weighted replication of
the Lovasz theta equality theta(G)=alpha(G) for perfect G).  Hence a block
system with perfect conflict graph has
    theta_w(G_A)=alpha_w(G_A)= max size of a union of pairwise separated
    versions <= alpha(C7^m) < theta^m,
so it cannot be theta-tight.

Outputs: outputs/m1_perfect_check.json
"""
import itertools
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def is_cycle_k(adj, subset):
    k = len(subset)
    deg = []
    for i in subset:
        d = sum(1 for j in subset if j != i and adj[i][j])
        deg.append(d)
    if any(d != 2 for d in deg):
        return False
    # connected (follow from one vertex)
    seen = {subset[0]}
    stack = [subset[0]]
    ss = set(subset)
    while stack:
        u = stack.pop()
        for v in ss:
            if v != u and adj[u][v] and v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen) == k


def is_perfect(adj):
    s = len(adj)
    for k in (5, 7):
        if s < k:
            continue
        for subset in itertools.combinations(range(s), k):
            if is_cycle_k(adj, subset):
                return False, {"obstruction": "hole", "subset": list(subset)}
            # complement induced on subset
            comp = [[False] * s for _ in range(s)]
            for a, b in itertools.combinations(range(s), 2):
                comp[a][b] = comp[b][a] = not adj[a][b]
            if is_cycle_k(comp, subset):
                return False, {"obstruction": "antihole", "subset": list(subset)}
    return True, None


def alpha_w(adj, w):
    s = len(w)
    best = 0.0
    for mask in range(1 << s):
        S = [i for i in range(s) if mask >> i & 1]
        if all(not adj[i][j] for i, j in itertools.combinations(S, 2)):
            best = max(best, sum(w[i] for i in S))
    return best


def main():
    with open(os.path.join(OUT, "m1_theta_check.json")) as fh:
        d = json.load(fh)
    perfect, nonperfect = [], []
    for rec in d["results"]:
        adj = rec["adj"]
        ok, wit = is_perfect(adj)
        aw = alpha_w(adj, rec["weights"])
        item = {"type_index": rec["type_index"], "s": rec["s"], "weights": rec["weights"],
                "theta_w_upper": rec["theta_w_upper"], "theta_w_lower": rec["theta_w_lower"],
                "alpha_w": aw, "perfect": ok, "obstruction": wit}
        (perfect if ok else nonperfect).append(item)
    out = {
        "theta": d["theta"],
        "num_types": d["num_types"],
        "num_perfect": len(perfect),
        "num_nonperfect": len(nonperfect),
        "perfect_max_theta_w": max(x["theta_w_upper"] for x in perfect),
        "perfect_max_alpha_w": max(x["alpha_w"] for x in perfect),
        "perfect_all_theta_w_eq_alpha_w": all(
            abs(x["theta_w_upper"] - x["alpha_w"]) < 5e-3 for x in perfect),
        "perfect_all_strictly_below_theta": all(
            x["theta_w_upper"] < d["theta"] - 1e-4 for x in perfect),
        "nonperfect_max_theta_w": max(x["theta_w_upper"] for x in nonperfect),
        "nonperfect_types": nonperfect,
        "perfect_types_summary": [
            {"s": x["s"], "weights": x["weights"], "theta_w": x["theta_w_upper"],
             "alpha_w": x["alpha_w"]} for x in perfect],
        "note": ("Perfect conflict graphs are not theta-tight (theta_w=alpha_w<=alpha_m<theta^m). "
                 "The non-perfect width-1 types are those containing an induced odd hole/antihole; "
                 "the unique one attaining theta_w=theta is the full singleton block system "
                 "(conflict graph C7), which is universal with R_1=Theta(C7)."),
    }
    with open(os.path.join(OUT, "m1_perfect_check.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k not in ("nonperfect_types", "perfect_types_summary")}, indent=2))
    print("nonperfect types:")
    for x in nonperfect:
        print(x["s"], x["weights"], x["theta_w_upper"], x["obstruction"])


if __name__ == "__main__":
    main()
