#!/usr/bin/env python3
"""Measure naive and prefix-bucket candidate-pair counts for the d5 M=367 seed."""
import json
import math
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
CAMP = HERE.parents[4]
rows = [tuple(map(int, l.split())) for l in (CAMP / "seeds" / "d5_M367.txt").read_text().splitlines() if l.strip()]
assert len(rows) == 367 and len(set(rows)) == 367

def cyc(a, b, n=7):
    d = (a - b) % n
    return min(d, n - d)

def conflict_at_prefix(k, x, y):
    return all(cyc(a, b) < 2 for a, b in zip(x[:k], y[:k]))

n = len(rows)
total_pairs = n * (n - 1) // 2
cand = {}
for k in (1, 2, 3, 4, 5):
    cand[k] = sum(1 for i in range(n) for j in range(i + 1, n) if conflict_at_prefix(k, rows[i], rows[j]))
buckets = {}
for k in (1, 2, 3, 4):
    c = defaultdict(int)
    for r in rows:
        c[r[:k]] += 1
    buckets[k] = {
        "nonempty": len(c),
        "max_bucket": max(c.values()),
        "within_bucket_pairs": sum(v * (v - 1) // 2 for v in c.values()),
    }
out = {
    "seed": "seeds/d5_M367.txt",
    "M": n,
    "naive_pairs": total_pairs,
    "conflicting_pairs": cand[5],
    "candidate_pairs_by_prefix": {str(k): cand[k] for k in (1, 2, 3, 4, 5)},
    "prefix_buckets": {str(k): buckets[k] for k in (1, 2, 3, 4)},
    "bitset_checker_pair_tests": 0,
    "bitset_checker_ops": {
        "points": n,
        "ball_bits_per_point": 3 ** 5,
        "bit_mask_words_approx": math.ceil(7 ** 5 / 64),
        "foldl_steps": n,
    },
    "note": "The O(M) bitset checker in qd-p5-w03.lean never enumerates pairs: it builds a 7^5-bit conflict ball per point and intersects the union of all non-self balls with the 367-bit point-set mask.",
}
(HERE / "candidate_stats.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
print(json.dumps(out, indent=2))
