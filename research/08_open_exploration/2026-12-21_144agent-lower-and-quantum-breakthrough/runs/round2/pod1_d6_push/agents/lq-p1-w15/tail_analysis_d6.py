#!/usr/bin/env python3
"""Exact 5D-prefix / 1D-tail decomposition of the d=6 M=1120 start witness.

Prefix = coordinates 1..5, tail = coordinate 0 (coordinate 0 is the unique
unbalanced 1D fiber).  T_p is the set of tail values at prefix p; every T_p
is an independent set in C7.
"""
import json
import os
from collections import Counter, defaultdict
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
START = os.path.normpath(os.path.join(HERE, "..", "..", "START_d6_M1120.json"))
SEEDS = os.path.normpath(os.path.join(
    HERE, "..", "..", "..", "..", "..", "seeds"))
D5SEED = os.path.join(SEEDS, "d5_M367.txt")


def cyc(a, b):
    return min(abs(a - b), 7 - abs(a - b))


def is_indep5(S):
    L = list(S)
    for i in range(len(L)):
        for j in range(i + 1, len(L)):
            p, q = L[i], L[j]
            if all(cyc(p[k], q[k]) <= 1 for k in range(5)):
                return False, (p, q)
    return True, None


def cross_close(A, B):
    n = 0
    for p in A:
        for q in B:
            if all(cyc(p[k], q[k]) <= 1 for k in range(5)):
                n += 1
    return n


def main():
    with open(START, "r", encoding="utf-8") as fh:
        obj = json.load(fh)
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    M = len(pts)
    out = {"M": M, "prefix_coords": [1, 2, 3, 4, 5], "tail_coord": 0}

    d5 = set()
    if os.path.exists(D5SEED):
        with open(D5SEED, "r", encoding="utf-8") as fh:
            for line in fh:
                s = line.strip()
                if s and not s.startswith("#"):
                    d5.add(tuple(int(t) for t in s.split()))
    out["d5_seed_size"] = len(d5)

    tails_by_pref = defaultdict(set)
    for p in pts:
        tails_by_pref[p[1:]].add(p[0])
    out["distinct_prefixes_5d"] = len(tails_by_pref)
    out["prefix_multiplicity_histogram"] = dict(sorted(
        Counter(len(v) for v in tails_by_pref.values()).items()))

    # exact tail-pattern groups
    by_pat = defaultdict(set)
    for pref, tails in tails_by_pref.items():
        by_pat[tuple(sorted(tails))].add(pref)
    pats = sorted(by_pat, key=lambda t: (-len(by_pat[t]) * len(t), -len(t)))
    out["num_exact_tail_patterns"] = len(pats)
    groups = []
    pat_info = {}
    for pat in pats:
        S = by_pat[pat]
        ok, wit = is_indep5(S)
        info = {
            "pattern": list(pat),
            "tail_size": len(pat),
            "num_prefixes": len(S),
            "product": len(pat) * len(S),
            "prefixes_independent_in_Z7^5": ok,
            "conflict_witness": None if ok else [list(wit[0]), list(wit[1])],
            "intersection_with_d5_seed": len(S & d5),
        }
        groups.append(info)
        pat_info[pat] = info
    out["groups"] = groups

    # per single tail t: S_t
    S = defaultdict(set)
    for pref, tails in tails_by_pref.items():
        for t in tails:
            S[t].add(pref)
    out["single_tail_cell_sizes"] = {str(t): len(S[t]) for t in range(7)}
    out["single_tail_cell_independent"] = {}
    out["single_tail_cell_d5_intersection"] = {}
    for t in range(7):
        ok, _ = is_indep5(S[t])
        out["single_tail_cell_independent"][str(t)] = ok
        out["single_tail_cell_d5_intersection"][str(t)] = len(S[t] & d5)

    # adjacent tail cells t,t+1: union must be independent in Z7^5
    adj = []
    for t in range(7):
        u = (t + 1) % 7
        A, B = S[t], S[u]
        U = A | B
        ok, wit = is_indep5(U)
        adj.append({
            "tails": [t, u], "sizes": [len(A), len(B)],
            "union_size": len(U), "overlap": len(A & B),
            "union_independent": ok,
            "cross_close_pairs": cross_close(A, B),
        })
    out["adjacent_tail_unions"] = adj

    # pairwise tail-pattern compatibility and incompatible union sizes
    pair_rows = []
    for i in range(len(pats)):
        for j in range(i + 1, len(pats)):
            a, b = pats[i], pats[j]
            compatible = not any(cyc(x, y) <= 1 for x in a for y in b)
            cc = cross_close(by_pat[a], by_pat[b])
            U = by_pat[a] | by_pat[b]
            pair_rows.append({
                "patterns": [list(a), list(b)],
                "tail_compatible": compatible,
                "cross_close_prefix_pairs": cc,
                "union_prefixes": len(U),
                "union_independent_in_Z7^5": cc == 0,
            })
    out["pattern_pair_checks"] = pair_rows
    out["tail_compatible_pairs"] = [
        "%s | %s" % (r["patterns"][0], r["patterns"][1])
        for r in pair_rows if r["tail_compatible"]]
    out["incompatible_unions_consistent"] = all(
        (r["cross_close_prefix_pairs"] == 0) == (not r["tail_compatible"])
        for r in pair_rows)
    big_unions = sorted(
        [r for r in pair_rows if r["union_independent_in_Z7^5"]],
        key=lambda r: -r["union_prefixes"])
    out["largest_independent_prefix_unions_from_incompatible_pairs"] = big_unions[:20]

    # maximal tail patterns of C7 (7 size-3 sets), check whether any Q_i is
    # a union of exact groups; report sizes/independence.
    qinfo = []
    for i in range(7):
        Mi = {i, (i + 2) % 7, (i + 4) % 7}
        Q = {p for p, T in tails_by_pref.items() if T <= Mi}
        ok, _ = is_indep5(Q)
        qinfo.append({"M": sorted(Mi), "Q_size": len(Q), "Q_independent": ok})
    out["maximal_tail_family_Q"] = qinfo

    # close-degree statistics on prefix set
    close_pairs = 0
    for i in range(len(pats)):
        for j in range(i + 1, len(pats)):
            pass
    out["pair_rows_count"] = len(pair_rows)

    print(json.dumps(out, indent=2))
    with open(os.path.join(HERE, "tail_analysis_d6.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
