#!/usr/bin/env python3
"""Recover the exact 9 row-class factor sets (R_i) and 9 row fibers (F_i)
from the verified d=10 M=134753 witness, and verify the 9-rectangle decomposition."""
import hashlib
import json
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
CAMP = HERE.parents[4]
WIT = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
WIT_SHA = "661c3bf2aa8f9778f7ba12f23062024c9a1447252c9565c0ab3e25d5d1921e94"
RC_SIZES = [32, 327, 3, 5, 5, 3, 290, 26, 19]
F_SIZES = [367, 359, 348, 341, 26, 19, 8, 8, 8]

def cyc(a, b, n=7):
    d = (a - b) % n
    return min(d, n - d)

def conflict(x, y):
    return all(cyc(a, b) < 2 for a, b in zip(x, y))

def encsort(x):
    return 2401 * x[0] + 343 * x[1] + 49 * x[2] + 7 * x[3] + x[4]

def main():
    raw = WIT.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    assert sha == WIT_SHA, sha
    pts = [tuple(p) for p in json.loads(raw)["points"]]
    assert len(pts) == len(set(pts)) == 134753
    rows = defaultdict(set)
    for pt in pts:
        rows[pt[:5]].add(pt[5:])
    byG = defaultdict(list)
    for x, G in rows.items():
        byG[frozenset(G)].append(x)
    pairs = [(len(xs), len(G)) for G, xs in byG.items()]
    want = list(zip(RC_SIZES, F_SIZES))
    assert sorted(pairs) == sorted(want), (pairs, want)
    classes = []
    for rc, fsz in want:
        cand = [(xs, G) for G, xs in byG.items() if len(xs) == rc and len(G) == fsz]
        assert len(cand) == 1, (rc, fsz, len(cand))
        xs, G = cand[0]
        R = [list(x) for x in sorted(xs, key=encsort)]
        F = [list(y) for y in sorted(G, key=encsort)]
        classes.append({"RC": len(R), "F": len(F), "R": R, "F": F})
    # exact 9-rectangle reconstruction
    recon = set()
    for c in classes:
        for x in c["R"]:
            for y in c["F"]:
                recon.add(tuple(x) + tuple(y))
    assert recon == set(pts)
    # packing / cross-free matrix
    def crossfree(A, B):
        return not any(conflict(a, b) for a in A for b in B)
    R = [c["R"] for c in classes]
    F = [c["F"] for c in classes]
    for i in range(9):
        for A in (R[i], F[i]):
            assert all(not conflict(a, b) for k, a in enumerate(A) for b in A[k + 1:]), i
    matR = [[crossfree(R[i], R[j]) for j in range(9)] for i in range(9)]
    matF = [[crossfree(F[i], F[j]) for j in range(9)] for i in range(9)]
    for i in range(9):
        for j in range(i + 1, 9):
            assert matR[i][j] ^ matF[i][j], (i, j)
    out = {"witness": str(WIT.relative_to(CAMP)), "witness_sha256": sha,
           "M": len(pts), "RC_sizes": RC_SIZES, "F_sizes": F_SIZES,
           "classes": classes}
    (HERE / "factor_sets.json").write_text(json.dumps(out, separators=(",", ":")) + "\n", encoding="utf-8")
    stats = {"witness_sha256": sha, "M": len(pts), "num_rectangles": 9,
             "RC_sizes": RC_SIZES, "F_sizes": F_SIZES,
             "sum_RC": sum(RC_SIZES), "sum_F": sum(F_SIZES),
             "sum_products": sum(a * b for a, b in zip(RC_SIZES, F_SIZES)),
             "R_crossfree_matrix": [[int(v) for v in row] for row in matR],
             "F_crossfree_matrix": [[int(v) for v in row] for row in matF],
             "separator_coordinate": [["" if i == j else ("R" if matR[i][j] else "F") for j in range(9)] for i in range(9)],
             "pairs_R": sum(1 for i in range(9) for j in range(i + 1, 9) if matR[i][j]),
             "pairs_F": sum(1 for i in range(9) for j in range(i + 1, 9) if matF[i][j]),
             "factor_sets_sha256": hashlib.sha256((HERE / "factor_sets.json").read_bytes()).hexdigest()}
    (HERE / "factor_stats.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in stats.items() if "matrix" not in k}, indent=2))

if __name__ == "__main__":
    main()
