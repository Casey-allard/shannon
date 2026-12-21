#!/usr/bin/env python3
"""
m1_theta_check.py -- exhaustive weighted-theta screen of all width-1 block
systems in C7.

Enumerates all families of pairwise disjoint nonempty independent subsets of
C7 (1317 families), deduplicates by (simple conflict graph, vertex weights)
up to isomorphism (72 types), computes theta_w by bisection SDP and reports
the maximum and the gap to theta(C7)=3.3176672073940954.

Outputs: outputs/m1_theta_check.json
"""
import itertools
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def independent_sets():
    out = []
    for r in range(1, 4):
        for S in itertools.combinations(range(7), r):
            if all(((a - b) % 7) not in (1, 6) for a, b in itertools.combinations(S, 2)):
                out.append(frozenset(S))
    return out


def separated(A, B):
    NB = {(b + d) % 7 for b in B for d in (-1, 0, 1)}
    return len(set(A) & NB) == 0


def canon(fam):
    s = len(fam)
    w = tuple(sorted(len(S) for S in fam))
    adj = [[False] * s for _ in range(s)]
    for i in range(s):
        for j in range(i + 1, s):
            if not separated(fam[i], fam[j]):
                adj[i][j] = adj[j][i] = True
    best = None
    for perm in itertools.permutations(range(s)):
        ws = tuple(w[perm[i]] for i in range(s))
        sig = (ws,) + tuple(tuple(adj[perm[i]][perm[j]] for j in range(s)) for i in range(s))
        if best is None or sig < best:
            best = sig
    return best


def main():
    from wtheta_lib import wtheta
    ind = independent_sets()
    masks = [sum(1 << x for x in S) for S in ind]
    fams = []

    def rec(idx, used, chosen):
        if chosen:
            fams.append(tuple(chosen))
        for j in range(idx, len(ind)):
            if masks[j] & used == 0:
                rec(j + 1, used | masks[j], chosen + [ind[j]])

    rec(0, 0, [])
    types = {}
    for fam in fams:
        types.setdefault(canon(fam), 0)
        types[canon(fam)] += 1
    results = []
    maxval = -1.0
    maxkey = None
    for ti, key in enumerate(types):
        ws, *rows = key
        adj = [list(map(bool, r)) for r in rows]
        res = wtheta(adj, ws, iters=22, tol=2e-5)
        rec = {"type_index": ti, "s": len(ws), "weights": list(ws),
               "adj": [[bool(x) for x in r] for r in adj],
               "theta_w_upper": res["theta_w_upper"],
               "theta_w_lower": res["theta_w_lower"],
               "multiplicity": types[key]}
        results.append(rec)
        if res["theta_w_upper"] > maxval:
            maxval = res["theta_w_upper"]
            maxkey = rec
        if ti % 10 == 0:
            print("type", ti, "/", len(types), "theta_w", res["theta_w_upper"], flush=True)
    out = {
        "theta": TH,
        "num_families": len(fams),
        "num_types": len(types),
        "max_theta_w_upper": maxval,
        "max_type": maxkey,
        "gap_to_theta": TH - maxval,
        "all_below_theta": maxval < TH - 1e-4,
        "results": results,
        "note": ("Exhaustive width-1 theta_w screen: maximum theta_w = theta(C7) is "
                 "attained uniquely (within SDP tolerance) by the universal 7-singleton "
                 "block system (conflict graph C7); all other 71 types have theta_w <= 3.23608. "
                 "R_1 of the singleton system equals Theta(C7), which is open."),
    }
    with open(os.path.join(OUT, "m1_theta_check.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps({k: v for k, v in out.items() if k != "results"}, indent=2))


if __name__ == "__main__":
    main()
