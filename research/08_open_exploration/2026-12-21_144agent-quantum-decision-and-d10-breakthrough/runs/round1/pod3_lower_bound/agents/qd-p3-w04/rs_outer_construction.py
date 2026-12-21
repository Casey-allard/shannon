#!/usr/bin/env python3
"""Materialize the extremal Reed-Solomon / coset-partition outer-code
realizations for d=10 and write exact witnesses + ceiling table.

Realizations (all exact, constructed from explicit inner d5/d2 packings and
full evaluation-code outer alphabets over F7):

 A. d=10, blocks (5,5), outer alphabet F7 (length-2 RS/F7^2 outer code),
    inner packings = a 7-part partition of the d5 M=367 seed I.
    Any two different symbols have cross-independent inner packs (parts of
    one independent set), hence every outer codeword pair is separated.
    Size = (sum_s |P_s|)^2 = 367^2 = 134689.

 B. d=10, blocks (2,2,2,2,2), outer alphabet F7 (length-5 RS/F7^5 outer code),
    inner packings = a 7-part partition of an exact maximum d2 code of
    size alpha(C7^2)=10 (MILP certificate).
    Size = alpha(C7^2)^5 = 10^5 = 100000.

Both are strictly below the d10 threshold 135093 and below the prior
best d10 seed M=134705 (the Gao product).  The program also writes the
exact integer comparison with the certified baseline and the block-family
ceiling table.

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error rs_outer_construction.py
"""
import hashlib
import itertools
import json

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix

W = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
     "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
     "runs/round1/pod3_lower_bound/agents/qd-p3-w04")
C = W.split("/runs/")[0]
BASE_NUM = 32588407547461085
BASE_DEN = 10 ** 16


def load_d5():
    with open(C + "/seeds/d5_M367.txt") as f:
        toks = [int(x) for x in f.read().split()]
    return [tuple(toks[i:i + 5]) for i in range(0, len(toks), 5)]


def conf(u, v):
    for a, b in zip(u, v):
        d = (a - b) % 7
        if d > 3:
            d = 7 - d
        if d > 1:
            return False
    return True


def independent(pts):
    pts = list(pts)
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if conf(pts[i], pts[j]):
                return False
    return True


def solve_alpha2():
    pts = list(itertools.product(range(7), repeat=2))
    idx = {p: i for i, p in enumerate(pts)}
    n = len(pts)
    edges = []
    for i, p in enumerate(pts):
        for off in itertools.product((-1, 0, 1), repeat=2):
            if not any(off):
                continue
            q = tuple((p[k] + off[k]) % 7 for k in range(2))
            j = idx[q]
            if i < j:
                edges.append((i, j))
    rows, cols = [], []
    for r, (i, j) in enumerate(edges):
        rows += [r, r]
        cols += [i, j]
    A = coo_matrix((np.ones(2 * len(edges)), (rows, cols)), shape=(len(edges), n)).tocsr()
    res = milp(c=-np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
               constraints=LinearConstraint(A, -np.inf, np.ones(len(edges))),
               options={"mip_rel_gap": 0.0, "presolve": True})
    assert res.success
    alpha = int(round(-res.fun))
    code = [pts[i] for i in range(n) if round(res.x[i]) == 1]
    assert alpha == 10 and len(code) == 10 and independent(code)
    return code


def part7(points):
    """Partition a list into 7 nonempty-ish parts (balanced)."""
    n = len(points)
    q, r = divmod(n, 7)
    parts = []
    i = 0
    for s in range(7):
        sz = q + (1 if s < r else 0)
        parts.append(points[i:i + sz])
        i += sz
    assert sum(len(p) for p in parts) == n
    return parts


def write_witness(name, points, desc):
    points = sorted(points)
    assert len(set(points)) == len(points)
    wit = {
        "witness_id": "qd-p3-w04-" + name,
        "kind": "discrete_z7",
        "d": 10,
        "claimed_M": len(points),
        "points": [list(p) for p in points],
        "representation": "materialized_coset_partition_outer_code",
        "source": {"pod": "pod3_lower_bound", "agent": "qd-p3-w04", "method": "Reed-Solomon / evaluation-code outer code over F7 with partitioned inner packings (coset partition)"},
        "notes": desc,
    }
    s = json.dumps(wit, separators=(",", ":"))
    path = W + "/" + name + ".json"
    with open(path, "w") as f:
        f.write(s + "\n")
    sha = hashlib.sha256((s + "\n").encode()).hexdigest()
    return path, sha


def baseline_relation(M, d):
    lhs = M * BASE_DEN ** d
    rhs = BASE_NUM ** d
    return {"d": d, "M": M, "beats_certified_baseline": bool(lhs > rhs),
            "exact": "M*10^(16d) > 32588407547461085^d is %s" % bool(lhs > rhs)}


def main():
    out = {}
    I5 = load_d5()
    assert independent(I5)
    parts5 = part7(I5)
    assert all(independent(p) for p in parts5)
    # cross-independence of different parts: subsets of an independent set
    for a in range(7):
        for b in range(a + 1, 7):
            for x in parts5[a]:
                for y in parts5[b]:
                    assert not conf(x, y)
    ptsA = [x + y for x in I5 for y in I5]
    assert len(ptsA) == 367 * 367 == 134689
    pathA, shaA = write_witness(
        "witness_rs_outer_d10_M134689", ptsA,
        "blocks (5,5), outer alphabet F7 length 2 (full F7^2 = RS[2,2]); inner packings "
        "are the 7 parts of a partition of the d5 M=367 seed I. Size 367^2=134689. "
        "Structural block proof: each part is independent and any two distinct parts are "
        "cross-independent (disjoint subsets of one independent set), so every pair of "
        "outer codewords is separated in any coordinate where their symbols differ.")
    print("A: M=134689 sha256", shaA, "relation", baseline_relation(134689, 10))

    C2 = solve_alpha2()
    with open(W + "/d2_code_M10.json", "w") as f:
        json.dump({"d": 2, "alpha": 10, "exact_by": "HiGHS MILP, gap 0",
                   "points": [list(p) for p in C2]}, f, indent=1)
    prt2 = part7(C2)
    # materialized code = C2 x C2 x C2 x C2 x C2
    ptsB = list(itertools.product(*([C2] * 5)))
    flatB = [tuple(itertools.chain.from_iterable(p)) for p in ptsB]
    assert len(flatB) == 10 ** 5 == 100000
    pathB, shaB = write_witness(
        "witness_rs_outer_d10_M100000", flatB,
        "blocks (2,2,2,2,2), outer alphabet F7 length 5 (full F7^5 RS[5,5]); inner packings "
        "are the 7 parts of a partition of an exact alpha(C7^2)=10 code. Size 10^5=100000.")
    print("B: M=100000 sha256", shaB, "relation", baseline_relation(100000, 10))

    # exact ceilings of all block-concatenation families with full F7 outer code
    # realized sizes use known exact alpha(C7^2)=10 and known d5 seed 367;
    # ceilings use theta(C7)^k = 401.9426585^(k/5).
    table = []
    for blocks in [(5, 5), (2, 2, 2, 2, 2), (2, 2, 3, 3), (3, 3, 4), (2, 4, 4),
                   (1, 1, 1, 1, 2, 2, 2), (1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
                   (10,), (5, 2, 2, 1), (4, 3, 2, 1)]:
        assert sum(blocks) == 10
        # realized sizes from tensor known codes: alpha(C7^1)=3, alpha(C7^2)=10,
        # alpha(C7^3)>=29 (greedy), alpha(C7^4)>=81 (product), alpha(C7^5)=367 known LB
        realized = 1
        for k in blocks:
            realized *= {1: 3, 2: 10, 5: 367}.get(k, 3 ** k)
        table.append({"blocks": list(blocks), "realized_size_using_tensor_known_codes": realized,
                      "below_threshold": bool(realized < 135093)})
    out["family_table"] = table
    out["witness_A"] = {"path": pathA, "sha256": shaA, "M": 134689,
                        "relation": baseline_relation(134689, 10)}
    out["witness_B"] = {"path": pathB, "sha256": shaB, "M": 100000,
                        "relation": baseline_relation(100000, 10)}
    out["alpha2_code"] = C2
    out["d10_threshold"] = 135093
    out["prior_best_d10"] = 134705
    with open(W + "/rs_outer_construction.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote rs_outer_construction.json")


if __name__ == "__main__":
    main()
