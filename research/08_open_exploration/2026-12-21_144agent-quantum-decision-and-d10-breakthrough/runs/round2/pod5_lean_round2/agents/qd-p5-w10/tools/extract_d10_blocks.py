#!/opt/homebrew/opt/python@3.15/bin/python3
"""Extract exact two-half Cartesian rectangle factors for d10 M=134753.

The qd-p3-w02 witness is the binary Gao product of two copies of the canonical
Polak-Schrijver d=5 gadget.  Factor sets from input_w09_base_data.json:
  I (367), R (8, centers), PH (8), PV (8), X0 (322), XH (26), XV (19)
and B = I \\ R (359).  Seven rectangles in Z7^5 x Z7^5:
  B x B, R x X0, PH x XH, PV x XV, X0 x R, XH x PV, XV x PH.
This script verifies exactly:
  * the witness equals the disjoint/sorted union of these rectangles;
  * each factor list is an independent set in Z7^5;
  * every pair of rectangles is cross-independent in at least one half.
Writes the compact factor lists to blocks_d10_M134753.json.
"""
import hashlib, json, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

def cyc(a, b):
    x = (a - b) % 7
    return min(x, 7 - x)

def conf(p, q):
    return all(cyc(a, b) < 2 for a, b in zip(p, q))

def is_independent(rows):
    n = len(rows)
    for i in range(n):
        for j in range(i + 1, n):
            if conf(rows[i], rows[j]):
                return False
    return len(set(rows)) == n

def cross_conflicts(A, B):
    return sum(1 for a in A for b in B if conf(a, b))

def main():
    base = json.loads((ROOT / "inputs" / "input_w09_base_data.json").read_text())
    T = lambda xs: [tuple(int(v) for v in row) for row in xs]
    I = T(base["canonical_PS_I5"])
    R = T(base["R5_centers"])
    PH = T(base["PH5"])
    PV = T(base["PV5"])
    X0 = T(base["X05"])
    XH = T(base["XH5"])
    XV = T(base["XV5"])
    SR = set(R)
    B = [x for x in I if x not in SR]
    raw_blocks = [
        ("B1xB2", B, B),
        ("R1xX02", R, X0),
        ("PH1xX2H", PH, XH),
        ("PV1xX2V", PV, XV),
        ("X01xR2", X0, R),
        ("X1HxP2V", XH, PV),
        ("X1VxP2H", XV, PH),
    ]
    blocks = [{"name": n, "first": A, "second": C} for n, A, C in raw_blocks]
    # exact factor independence
    for b in blocks:
        assert is_independent(b["first"]), b["name"] + " first"
        assert is_independent(b["second"]), b["name"] + " second"
    # pairwise separations
    sep = []
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            a, c = blocks[i], blocks[j]
            ok1 = cross_conflicts(a["first"], c["first"]) == 0
            ok2 = cross_conflicts(a["second"], c["second"]) == 0
            assert ok1 or ok2, (a["name"], c["name"])
            sep.append({"b1": a["name"], "b2": c["name"], "sep_first": ok1, "sep_second": ok2})
    # materialize union and compare with witness exactly
    pts = []
    for b in blocks:
        for a in b["first"]:
            for c in b["second"]:
                pts.append(a + c)
    assert len(pts) == len(set(pts)), "rectangles overlap"
    witness_path = ROOT / "witness_d10_M134753.json"
    wraw = witness_path.read_bytes()
    wit = json.loads(wraw)
    wpts = [tuple(int(x) for x in row) for row in wit["points"]]
    assert len(wpts) == len(set(wpts))
    assert sorted(pts) == sorted(wpts), "union does not equal witness"
    out = {
        "witness": "witness_d10_M134753.json",
        "witness_sha256": hashlib.sha256(wraw).hexdigest(),
        "d": 10,
        "half_dimensions": [5, 5],
        "M": len(pts),
        "blocks": [
            {"name": b["name"], "first_size": len(b["first"]), "second_size": len(b["second"]),
             "size": len(b["first"]) * len(b["second"]),
             "first": [list(r) for r in b["first"]],
             "second": [list(r) for r in b["second"]]}
            for b in blocks
        ],
        "block_pair_separations": sep,
        "factor_independent": True,
        "witness_equals_union": True,
        "sum_block_sizes": sum(len(b["first"]) * len(b["second"]) for b in blocks),
    }
    with open(ROOT / "blocks_d10_M134753.json", "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    summary = {
        "witness_sha256": out["witness_sha256"], "M": out["M"],
        "blocks": [{"name": b["name"], "first": b["first_size"], "second": b["second_size"],
                    "size": b["size"]} for b in out["blocks"]],
        "separations": len(sep), "factor_independent": True,
        "witness_equals_union": True,
    }
    print(json.dumps(summary, indent=1))

if __name__ == "__main__":
    main()
