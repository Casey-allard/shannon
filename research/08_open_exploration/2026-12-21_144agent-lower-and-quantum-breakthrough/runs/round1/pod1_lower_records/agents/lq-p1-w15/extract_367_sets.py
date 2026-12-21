#!/usr/bin/env python3
"""Extract and verify the four 367-element Z_7^5 independent sets hidden in
the d=7 M=3686 seed as unions of per-tail-cell prefix sets."""
import json
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds"))


def load(name, d):
    pts = []
    with open(os.path.join(SEEDS, name), "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(t) for t in s.split()))
    return pts


def cyc(a, b):
    return min(abs(a - b), 7 - abs(a - b))


def is_indep5(S):
    L = list(S)
    for i in range(len(L)):
        p = L[i]
        for j in range(i + 1, len(L)):
            q = L[j]
            if all(cyc(p[k], q[k]) <= 1 for k in range(5)):
                return False, (p, q)
    return True, None


def translate(S, t):
    return set(tuple((p[k] + t[k]) % 7 for k in range(5)) for p in S)


def main():
    pts = load("d7_M3686.txt", 7)
    d5 = set(load("d5_M367.txt", 5))
    tails_by_pref = defaultdict(list)
    for p in pts:
        tails_by_pref[p[:5]].append((p[5], p[6]))
    by_pattern = defaultdict(set)
    for pref, tails in tails_by_pref.items():
        by_pattern[tuple(sorted(tails))].add(pref)
    pats = sorted(by_pattern, key=lambda t: (-(len(by_pattern[t]) * len(t)), -len(t)))
    P = [by_pattern[t] for t in pats]
    out = {
        "M7_seed": len(pts),
        "group_labels": [
            {"label": "P%d" % i, "tail_size": len(t), "num_prefixes": len(P[i]),
             "pattern": [list(x) for x in t]} for i, t in enumerate(pats)
        ],
    }
    assert [len(x) for x in P] == [327, 315, 32, 20, 5, 3, 5, 3]
    X = {
        "X1": P[1] | P[2] | P[3],
        "X2": P[0] | P[2] | P[5] | P[6],
        "X3": P[0] | P[2] | P[4] | P[5],
        "X4": P[0] | P[2] | P[4] | P[7],
    }
    sets = {}
    for name, S in X.items():
        ok, wit = is_indep5(S)
        # translation equivalence to d5 seed
        s0 = next(iter(d5))
        trans_eq = None
        for q in S:
            t = tuple((q[k] - s0[k]) % 7 for k in range(5))
            if translate(d5, t) == S:
                trans_eq = list(t)
                break
        sets[name] = {
            "size": len(S),
            "independent_in_Z7^5": ok,
            "conflict_witness": None if ok else [list(wit[0]), list(wit[1])],
            "intersection_with_d5_seed": len(S & d5),
            "is_translate_of_d5_seed": trans_eq is not None,
            "translation": trans_eq,
        }
    out["sets"] = sets
    names = list(X)
    inter = {}
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            inter["%s∩%s" % (names[i], names[j])] = len(X[names[i]] & X[names[j]])
    out["pairwise_intersections"] = inter
    out["all_four_size_367_and_independent"] = all(
        v["size"] == 367 and v["independent_in_Z7^5"] for v in sets.values())
    print(json.dumps(out, indent=2))
    with open(os.path.join(HERE, "extract_367_sets.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)


if __name__ == "__main__":
    main()
