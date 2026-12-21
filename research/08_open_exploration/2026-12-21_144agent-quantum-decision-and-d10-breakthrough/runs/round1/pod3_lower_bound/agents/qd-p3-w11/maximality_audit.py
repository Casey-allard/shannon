#!/usr/bin/env python3
"""Exact whole-space single-point-addability (maximality) audit for d=10
Z7^5 x Z7^5 witnesses using the coset-bitset representation.

For each coset x in Z7^5 let R[x] = union_{y in Y_x} N5(y), where Y_x is the
fiber of the witness.  A point (x,y) is single-point-addable iff
    y not in U_x := union_{x' in N5(x)} R[x'].
So |addable| = sum_x (16807 - popcount(U_x)).  All integer bitset operations.
"""
import argparse, json, sys, time, hashlib
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import coset_bitset_checker as cbc

AG = Path(__file__).resolve().parent
N5 = cbc.N5


def addable_analysis(points, compute=True):
    res, (xk, yk, fiber_sizes, Y, R, n5) = cbc.check_independent(points)
    out = {"independence": res}
    if not compute:
        return out
    pc = cbc._popcount_table()
    total = 0
    max_add = 0
    cosets = []
    t0 = time.time()
    for x in range(N5):
        nbx = n5[x].astype(np.int64)
        Ux = np.bitwise_or.reduce(R[nbx], axis=0)
        forb = int(pc[Ux.view(np.uint8)].sum())
        add = N5 - forb
        if add > 0:
            total += add
            max_add = max(max_add, add)
            cosets.append([x, int(add)])
    out.update({"total_single_point_addable": int(total),
                "cosets_with_addable": len(cosets),
                "max_addable_in_one_coset": int(max_add),
                "addable_top_cosets": sorted(cosets, key=lambda p: -p[1])[:20],
                "seconds": round(time.time() - t0, 2)})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", action="append", required=True)
    ap.add_argument("--tag", action="append", default=None)
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()
    report = {"witnesses": []}
    for i, wpath in enumerate(args.witness):
        tag = args.tag[i] if args.tag and i < len(args.tag) else Path(wpath).stem
        with open(wpath, "rb") as fh:
            raw = fh.read()
        w = json.loads(raw)
        t0 = time.time()
        an = addable_analysis(w["points"])
        rec = {"tag": tag, "path": wpath, "sha256": hashlib.sha256(raw).hexdigest(),
               "d": w.get("d"), "claimed_M": w.get("claimed_M"),
               "len_points": len(w["points"]), **an,
               "seconds_total": round(time.time() - t0, 2)}
        print(json.dumps({k: v for k, v in rec.items() if k != "addable_top_cosets"}, indent=1))
        if rec.get("addable_top_cosets"):
            print("top addable cosets:", rec["addable_top_cosets"][:3])
        report["witnesses"].append(rec)
    if args.json_out:
        with open(args.json_out, "w") as fh:
            json.dump(report, fh, indent=1)


if __name__ == "__main__":
    main()
