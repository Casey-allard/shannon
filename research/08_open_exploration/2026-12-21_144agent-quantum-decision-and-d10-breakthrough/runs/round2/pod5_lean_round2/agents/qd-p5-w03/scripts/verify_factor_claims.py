#!/usr/bin/env python3
"""Independent exact check (no Lean) that:
  * the 18 factor sets R_i, F_i are Z7^5 packings;
  * for every i<j exactly one of R_i/R_j or F_i/F_j is cross-free;
  * the witness is the disjoint union of the nine rectangles R_i x F_i.
Writes factor_claims_verified.json."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
CAMP = HERE.parents[4]
WIT = CAMP / "runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"

def cyc(a, b, n=7):
    d = (a - b) % n
    return min(d, n - d)

def conflict(x, y):
    return all(cyc(a, b) < 2 for a, b in zip(x, y))

def main():
    fs = json.loads((HERE / "factor_sets.json").read_text())
    R = [[tuple(p) for p in c["R"]] for c in fs["classes"]]
    F = [[tuple(p) for p in c["F"]] for c in fs["classes"]]
    assert [len(x) for x in R] == [32, 327, 3, 5, 5, 3, 290, 26, 19]
    assert [len(x) for x in F] == [367, 359, 348, 341, 26, 19, 8, 8, 8]
    pack_ok = {}
    for name, sets in (("R", R), ("F", F)):
        for i, S in enumerate(sets):
            ok = len(set(S)) == len(S) and not any(
                conflict(a, b) for k, a in enumerate(S) for b in S[k + 1:])
            pack_ok["%s%d" % (name, i)] = ok
            assert ok, (name, i)
    crossR = [[not any(conflict(a, b) for a in R[i] for b in R[j]) for j in range(9)] for i in range(9)]
    crossF = [[not any(conflict(a, b) for a in F[i] for b in F[j]) for j in range(9)] for i in range(9)]
    separators = []
    for i in range(9):
        for j in range(i + 1, 9):
            assert crossR[i][j] ^ crossF[i][j], (i, j)
            separators.append({"i": i, "j": j, "coordinate": "R" if crossR[i][j] else "F"})
    # all 134753 witness points are exactly the disjoint union of the 9 rectangles
    wit = json.loads(WIT.read_text())
    W = set(map(tuple, wit["points"]))
    recon = set()
    for i in range(9):
        for x in R[i]:
            for y in F[i]:
                recon.add(x + y)
    assert recon == W and len(recon) == 134753
    out = {"witness_sha256": hashlib.sha256(WIT.read_bytes()).hexdigest(),
           "M": len(W), "packing_ok": pack_ok, "separators": separators,
           "pairs_R": sum(1 for s in separators if s["coordinate"] == "R"),
           "pairs_F": sum(1 for s in separators if s["coordinate"] == "F"),
           "all_ok": True}
    (HERE / "factor_claims_verified.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps({k: v for k, v in out.items() if k not in ("packing_ok", "separators")}, indent=2))

if __name__ == "__main__":
    main()
