#!/usr/bin/env python3
"""Exact audit of the 9 first-half fiber rectangles of witness d10 M=134753.

The witness `witness_d10_M134753_canonicalPS.json` (sha256 661c3bf2...1e94)
is a discrete Z_7^10 code of size 134,753.  Group its points by the first five
coordinates (the "first-half fiber").  Exactly nine distinct fibers occur.
For each distinct fiber F, all first-half keys sharing F form a set X, and
their points are exactly the Cartesian rectangle X x F in Z_7^5 x Z_7^5.
Thus the witness partitions into exactly nine disjoint product rectangles.

This script verifies, with exact integer arithmetic only:
  * witness format / sha256 / M / coordinate range / distinctness;
  * recovery of exactly 9 distinct nonempty fibers and their X classes;
  * X classes partition the 710 distinct first-half keys and are disjoint;
  * union_i X_i x F_i equals the witness point set exactly (134,753 points);
  * sum_i |X_i| * |F_i| = 134,753;
  * every factor X_i and F_i is an independent set in Z_7^5;
  * for every i<j, at least one side (X_i|X_j or F_i|F_j) is
    cross-independent in Z_7^5, so the product rectangles are cross-free;
  * 134,753 < 135,093 (does not beat the d=10 certified-baseline threshold).

The Lean primary module `qd-p5-w12.lean` is a generic cyclic-boundary /
bucket-coverage library (Round-1 library extended for d=10 prefix keys and
warp coverage); this Python file is the concrete exact structural audit of
the nine witness fiber rectangles, not a Lean kernel certificate of M=134753.
"""
import hashlib
import json
from collections import defaultdict
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
WITNESS = (HERE.parents[3] / "round1" / "pod3_lower_bound" / "agents" /
           "qd-p3-w02" / "witness_d10_M134753_canonicalPS.json")
EXPECTED_SHA = "661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94"
EXPECTED_M = 134753
THRESHOLD_D10 = 135093
D = 10
HALF = 5


def cyc(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return d if d <= 7 - d else 7 - d


def conflict5(x, y) -> bool:
    return all(cyc(a, b) < 2 for a, b in zip(x, y))


def independent(S):
    S = list(S)
    for i in range(len(S)):
        xi = S[i]
        for j in range(i + 1, len(S)):
            if conflict5(xi, S[j]):
                return False
    return True


def cross_independent(A, B) -> bool:
    for a in A:
        for b in B:
            if conflict5(a, b):
                return False
    return True


def main():
    raw = WITNESS.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    assert sha == EXPECTED_SHA, (sha, EXPECTED_SHA)
    w = json.loads(raw)
    assert w["d"] == D and w["claimed_M"] == EXPECTED_M
    pts = [tuple(p) for p in w["points"]]
    assert len(pts) == EXPECTED_M
    assert all(len(p) == D and all(isinstance(c, int) and 0 <= c < 7 for c in p) for p in pts)
    ptset = set(pts)
    assert len(ptset) == EXPECTED_M, "duplicate points"

    # First-half fibers: x -> F_x.
    fibers = defaultdict(set)
    for p in pts:
        fibers[p[:HALF]].add(p[HALF:])
    assert len(fibers) == 710
    # Group keys x by their exact fiber F_x.  A fiber class is X c = {x : F_x = F}.
    by_fiber = defaultdict(list)
    for x, F in fibers.items():
        by_fiber[frozenset(F)].append(x)
    classes = sorted(by_fiber.items(), key=lambda kv: (-len(kv[0]), -len(kv[1]), sorted(kv[0])))
    assert len(classes) == 9, len(classes)

    report_classes = []
    union_pts = set()
    for cid, (F, X) in enumerate(classes):
        F = sorted(F)
        X = sorted(X)
        assert len(set(F)) == len(F) and len(set(X)) == len(X)
        assert independent(X), f"X_{cid} not independent"
        assert independent(F), f"F_{cid} not independent"
        for x in X:
            for y in F:
                union_pts.add(x + y)
        report_classes.append({
            "class_id": cid,
            "X_size": len(X),
            "F_size": len(F),
            "product": len(X) * len(F),
            "X_independent": True,
            "F_independent": True,
            "X": [list(x) for x in X],
            "F": [list(y) for y in F],
        })
    assert union_pts == ptset, "9-rectangle union differs from witness"
    weight = sum(c["product"] for c in report_classes)
    assert weight == EXPECTED_M
    assert sum(c["X_size"] for c in report_classes) == 710
    # X classes are disjoint (by construction as groups of distinct keys); confirm.
    all_x = []
    for c in report_classes:
        all_x.extend(tuple(x) for x in c["X"])
    assert len(all_x) == len(set(all_x)) == 710
    # The 9 fiber sets themselves are distinct (by construction); record overlaps.
    Fsets = [set(tuple(y) for y in c["F"]) for c in report_classes]
    overlap_matrix = [[len(Fsets[i] & Fsets[j]) for j in range(9)] for i in range(9)]

    # Pairwise rectangle cross-free: for i<j at least one side is cross-independent.
    pair_table = []
    for i, j in combinations(range(9), 2):
        Xi = [tuple(x) for x in report_classes[i]["X"]]
        Xj = [tuple(x) for x in report_classes[j]["X"]]
        Fi = [tuple(y) for y in report_classes[i]["F"]]
        Fj = [tuple(y) for y in report_classes[j]["F"]]
        x_sep = cross_independent(Xi, Xj)
        f_sep = cross_independent(Fi, Fj)
        assert x_sep or f_sep, (i, j)
        pair_table.append({
            "i": i, "j": j,
            "X_cross_independent": x_sep,
            "F_cross_independent": f_sep,
            "separated_by": "X" if x_sep and not f_sep else ("F" if f_sep and not x_sep else "both"),
        })
    # Also confirm rectangles disjoint directly (X_i disjoint suffices).
    assert all(set(map(tuple, report_classes[i]["X"])).isdisjoint(
        set(map(tuple, report_classes[j]["X"]))) for i, j in combinations(range(9), 2))

    audit = {
        "witness_path": str(WITNESS),
        "witness_sha256": sha,
        "d": D,
        "M": EXPECTED_M,
        "first_half_prefix_length": HALF,
        "distinct_first_half_keys": len(fibers),
        "distinct_fiber_sets": len(classes),
        "classes": [
            {k: c[k] for k in ("class_id", "X_size", "F_size", "product",
                               "X_independent", "F_independent")}
            for c in report_classes
        ],
        "weight_sum": weight,
        "union_equals_witness_exactly": True,
        "factor_overlap_matrix_F": overlap_matrix,
        "pair_separation_table": pair_table,
        "all_pairs_separated": True,
        "beats_d10_baseline_threshold": EXPECTED_M >= THRESHOLD_D10,
        "d10_threshold": THRESHOLD_D10,
        "shortfall": THRESHOLD_D10 - EXPECTED_M,
        "root_M": EXPECTED_M ** (1.0 / D),
        "scope": "exact Python structural audit only; not a Lean kernel certificate of M=134753",
    }
    (HERE / "fiber9_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    (HERE / "fiber9_data.json").write_text(json.dumps({
        "witness_sha256": sha, "M": EXPECTED_M, "prefix_length": HALF,
        "classes": report_classes,
    }, indent=2) + "\n", encoding="utf-8")
    lines = [
        f"witness sha256 {sha}",
        f"d={D} M={EXPECTED_M} distinct points={len(ptset)}",
        f"distinct first-half keys={len(fibers)} distinct fiber sets={len(classes)}",
        "class table (id |X| |F| product):",
    ]
    for c in report_classes:
        lines.append(f"  {c['class_id']}: |X|={c['X_size']} |F|={c['F_size']} product={c['product']}")
    lines += [
        f"weight sum = {weight} (equals M: {weight == EXPECTED_M})",
        "union_i X_i x F_i == witness: True",
        "all 9 X factors independent: True; all 9 F factors independent: True",
        f"all {len(pair_table)} unordered rectangle pairs cross-free on at least one side: True",
        "separated by X only: %d, F only: %d, both: %d" % (
            sum(1 for p in pair_table if p["separated_by"] == "X"),
            sum(1 for p in pair_table if p["separated_by"] == "F"),
            sum(1 for p in pair_table if p["separated_by"] == "both")),
        f"threshold d10={THRESHOLD_D10}; M<threshold: {EXPECTED_M < THRESHOLD_D10}; shortfall={THRESHOLD_D10 - EXPECTED_M}",
        "scope: exact Python structural audit only; no Lean kernel certificate of the witness is claimed in this file",
        "RESULT: VERIFIED (9 fiber rectangles)",
    ]
    txt = "\n".join(lines) + "\n"
    (HERE / "fiber9_audit.log").write_text(txt, encoding="utf-8")
    print(txt, end="")


if __name__ == "__main__":
    main()
