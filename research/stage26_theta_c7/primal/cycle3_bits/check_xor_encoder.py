"""Exact conflict count for binary parity projections and heptagon lookup tables."""

import argparse
import json
from pathlib import Path


def compile_coordinate(messages, masks, table):
    if any(type(mask) is not int or not 0 <= mask < messages for mask in masks):
        raise ValueError("Parity masks must be integers within the payload width.")
    if len(table) != 1 << len(masks) or any(type(x) is not int or not 0 <= x < 7 for x in table):
        raise ValueError("Each table must specify one heptagon letter per local input.")
    buckets = [0] * len(table)
    projections = []
    for m in range(messages):
        z = sum(((m & mask).bit_count() % 2) << i for i, mask in enumerate(masks))
        projections.append(z)
        buckets[z] |= 1 << m
    bad = []
    for u in range(len(table)):
        possible = 0
        for z, bucket in enumerate(buckets):
            if (table[z] - table[z ^ u]) % 7 in (0, 1, 6):
                possible |= bucket
        bad.append(possible)
    return projections, bad


def count_conflicts(spec):
    k = spec["bits"]
    if type(k) is not int or k < 0 or not spec["coordinates"]:
        raise ValueError("Supply a nonnegative integer bit count and at least one coordinate.")
    size = 1 << k
    coords = [compile_coordinate(size, c["masks"], c["table"]) for c in spec["coordinates"]]
    full_mask = (1 << size) - 1
    ordered = 0
    witness = None
    for delta in range(1, size):
        candidates = full_mask
        for projections, bad in coords:
            candidates &= bad[projections[delta]]
            if not candidates:
                break
        ordered += candidates.bit_count()
        if candidates and witness is None:
            m = (candidates & -candidates).bit_length() - 1
            witness = (m, m ^ delta)
    assert ordered % 2 == 0
    return {"messages": size, "physical_uses": len(coords),
            "confusable_unordered_pairs": ordered // 2, "first_pair": witness}


def self_check():
    square = [[0, 1, 2, 2, 3, 4, 5, 6], [0, 4, 6, 1, 3, 5, 2, 4]]
    spec = {"bits": 3, "coordinates": [{"masks": [1, 2, 4], "table": row} for row in square]}
    assert count_conflicts(spec)["confusable_unordered_pairs"] == 0
    for coordinate in spec["coordinates"]:
        coordinate["table"][7] = coordinate["table"][0]
    # Compare the operator with direct physical pair enumeration after the edit.
    direct = sum(all((c["table"][a] - c["table"][b]) % 7 in (0, 1, 6)
                     for c in spec["coordinates"]) for a in range(8) for b in range(a))
    result = count_conflicts(spec)
    assert direct > 0 and result["confusable_unordered_pairs"] == direct
    print("Valid encoder and deliberately colliding encoder agree with direct pair checks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", nargs="?", type=Path, help="JSON encoder description")
    args = parser.parse_args()
    if args.spec:
        result = count_conflicts(json.loads(args.spec.read_text()))
        print(json.dumps(result, indent=2))
        raise SystemExit(int(result["confusable_unordered_pairs"] > 0))
    else:
        self_check()
