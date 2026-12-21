#!/usr/bin/env python3
"""Stage 02: exact enumeration of all pure Cartesian strong products in d=11
over the available atoms d=1..10, and materialization of the best pure-product
witness.

The strong-product block lemma gives: if A subset Z7^a, B subset Z7^b are
independent in C7^boxtimes a and C7^boxtimes b, then A x B (coordinate
concatenation) is independent in C7^boxtimes(a+b) of size |A||B|.  Hence every
integer partition of 11 into available block dimensions gives a valid pure
product.  We enumerate all of them with exact Python integers.
"""
import sys, json, itertools
from decimal import Decimal, getcontext
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

getcontext().prec = 60


def partitions(n, maxpart=None):
    if maxpart is None or maxpart > n:
        maxpart = n
    if n == 0:
        yield []
        return
    for first in range(maxpart, 0, -1):
        for rest in partitions(n - first, first):
            yield [first] + rest


def root_decimal(M, d, digits=30):
    # Decimal power with high precision; display only (exact checks are integer)
    getcontext().prec = digits + 15
    return str((Decimal(M) ** (Decimal(1) / Decimal(d))))

def main():
    atoms = json.loads((C.HERE / "atoms.json").read_text())["atoms"]
    M = {int(d): int(atoms[d]["M"]) for d in atoms}
    print("available atoms:", M)
    rows = []
    for part in partitions(11):
        if any(p not in M for p in part):
            continue
        prod = 1
        for p in part:
            prod *= M[p]
        rows.append({"partition": sorted(part, reverse=True), "M": prod,
                     "beats_baseline": C.beats_baseline(prod, 11),
                     "exact_gap": str(C.baseline_gap(prod, 11)),
                     "root": root_decimal(prod, 11, 30)[:32]})
    rows.sort(key=lambda r: (-r["M"], -len(r["partition"])))
    threshold = 440246
    for r in rows:
        print(f"{str(r['partition']):32s} M={r['M']:>9d} root={r['root'][:14]} beat={r['beats_baseline']} gap_to_threshold={r['M']-threshold}")
    best = rows[0]
    print("BEST PURE d11:", best)
    out = {
        "agent": "qd-p3-w15",
        "atoms_M": M,
        "d": 11,
        "d11_threshold_to_beat_baseline": threshold,
        "baseline": "3.2588407547461085",
        "num_partitions_evaluated": len(rows),
        "best": best,
        "all_partitions": rows,
    }
    with open(C.HERE / "pure_products.json", "w") as f:
        json.dump(out, f, indent=1)

    # materialize the best pure product: block d=6 first, then block d=5
    assert best["partition"] == [6, 5]
    ptsall = json.loads((C.HERE / "atoms_points.json").read_text())
    A = [tuple(p) for p in ptsall["6"]]
    B = [tuple(p) for p in ptsall["5"]]
    assert len(A) == 1120 and len(B) == 367
    points = [a + b for a in A for b in B]
    assert len(points) == len(set(points)) == 411040 == best["M"]
    wit = {
        "witness_id": "qd-p3-w15-pure-product-d11-M411040-v1",
        "kind": "discrete_z7",
        "d": 11,
        "claimed_M": 411040,
        "points": [list(p) for p in points],
        "representation": "materialized_pure_cartesian_product",
        "source": {
            "pod": "pod3_lower_bound",
            "agent": "qd-p3-w15",
            "method": "pure Cartesian strong product of verified atoms d6 M1120 (seed) and d5 M367 (seed); partition 6+5",
        },
        "notes": "411040 = 1120*367, best pure product over atoms d1..d10. Below certified baseline B=3.2588407547461085. Exact independence follows from block lemma; independently verified by checks/verify_lower_and_quantum.py.",
    }
    wit_path = C.HERE / "witness_best_pure_d11_M411040.json"
    # compact serialization to limit file size
    wit_path.write_text(json.dumps(wit, separators=(",", ":")) + "\n")
    print("wrote", wit_path.name, "sha256", C.sha256_file(wit_path), "points_sha", C.sha256_points(points))


if __name__ == "__main__":
    main()
