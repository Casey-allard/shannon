#!/usr/bin/env python3
"""s03: materialize the canonical-PS Gao binary product d=10 M=134753 witness.

Blocks (first coordinate x, second coordinate y):
  B1xB2, R1xX2^0, PH1xX2^H, PV1xX2^V, X1^0xR2, X1^HxP2^V, X1^VxP2^H
with the canonical 8-private-pair Polak-Schrijver gadget of profile
(367,8,367,322,26,19).  Exact block-lemma independence certificate.
"""
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G

OUT = G.ROOT / "out"


def main():
    g = G.load_canonical_gadget()
    I, R, PH, PV = g["I"], g["R"], g["PH"], g["PV"]
    X0, XH, XV = g["X0"], g["XH"], g["XV"]
    SR = set(R)
    B = [x for x in I if x not in SR]
    blocks = [
        ("B1xB2", B, B),
        ("R1xX2_0", R, X0),
        ("PH1xX2_H", PH, XH),
        ("PV1xX2_V", PV, XV),
        ("X1_0xR2", X0, R),
        ("X1_HxP2_V", XH, PV),
        ("X1_VxP2_H", XV, PH),
    ]
    # exact independence certificate (factor independence + pairwise separation)
    for name, A, C in blocks:
        assert G.is_independent(A, 5), name
        assert G.is_independent(C, 5), name
    pair_ok = []
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            ni, Ai, Ci = blocks[i]
            nj, Aj, Cj = blocks[j]
            ok1 = G.cross_conflicts(Ai, Aj, 5) == 0
            ok2 = G.cross_conflicts(Ci, Cj, 5) == 0 if not ok1 else None
            assert ok1 or ok2, (ni, nj)
            pair_ok.append({"b1": ni, "b2": nj, "sep_first": bool(ok1),
                            "sep_second": bool(ok2) if ok2 is not None else False})
    # materialize
    pts = []
    for name, A, C in blocks:
        for a in A:
            for c in C:
                pts.append(tuple(a) + tuple(c))
    assert len(pts) == len(set(pts)) == 134753, (len(pts), len(set(pts)))
    pts.sort()
    print("materialized", len(pts), "distinct points")
    wit = {
        "witness_id": "qd-p3-w02-discrete-d10-M134753-canonicalPS-gao-v1",
        "kind": "discrete_z7",
        "d": 10,
        "claimed_M": 134753,
        "points": [list(p) for p in pts],
        "representation": "materialized_product_blocks",
        "source": {
            "pod": "pod3_lower_bound",
            "agent": "qd-p3-w02",
            "method": "Gao binary product of two copies of the canonical Polak-Schrijver 8-private-pair d=5 gadget (profile (367,8,367,322,26,19)), strong base profile",
            "gadget_profile": [367, 8, 367, 322, 26, 19],
            "blocks": [{"name": n, "first": len(A), "second": len(C), "size": len(A) * len(C)}
                       for n, A, C in blocks],
        },
        "notes": ("Exact block-lemma proof: each block is a Cartesian product of independent sets "
                  "and every pair of blocks is cross-independent in at least one coordinate "
                  "(all 21 pairs checked exactly in s03_materialize_canonical.py). "
                  "M=134753 = 367^2 + 8^2; below certified baseline; d=10 threshold is 135093."),
    }
    fn = G.ROOT / "witness_d10_M134753_canonicalPS.json"
    raw = json.dumps(wit, separators=(",", ":"))
    fn.write_text(raw + "\n")
    sha = hashlib.sha256((raw + "\n").encode()).hexdigest()
    rep = {
        "witness_file": fn.name,
        "witness_id": wit["witness_id"],
        "sha256": sha,
        "d": 10,
        "M": 134753,
        "blocks": [{"name": n, "first": len(A), "second": len(C), "size": len(A) * len(C)}
                   for n, A, C in blocks],
        "block_pair_separations": pair_ok,
        "profile_result": [134753, 5152, 134689, 105709, 14490, 14490],
        "beats_seed_134705": True,
        "improvement_over_seed": 134753 - 134705,
        "improvement_over_pure_367_sq": 134753 - 134689,
        "threshold_d10": 135093,
        "shortfall_to_threshold": 135093 - 134753,
        "beats_baseline": bool(134753 * 10 ** 160 > 32588407547461085 ** 10),
    }
    (OUT / "s03_materialize.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("sha256:", sha)
    print("shortfall to threshold:", 135093 - 134753, "beats_baseline:", rep["beats_baseline"])


if __name__ == "__main__":
    main()
