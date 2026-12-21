#!/usr/bin/env python3
"""Deterministic audit: the embedded d5 bucket data in qd-p5-w02.lean equals seeds/d5_M367.txt,
is conflict-free in the canonical cyclic-L_infinity metric on Z_7^5, and report bucket statistics."""
from pathlib import Path
import hashlib, json, re, sys

here = Path(__file__).resolve().parent
campaign = here.parents[4]
seed_path = campaign / "seeds" / "d5_M367.txt"
seed_bytes = seed_path.read_bytes()
seed_sha = hashlib.sha256(seed_bytes).hexdigest()
seed_pts = [tuple(map(int, line.split())) for line in seed_bytes.decode().splitlines() if line.strip()]
assert len(seed_pts) == 367 and len(set(seed_pts)) == 367

src = (here / "qd-p5-w02.lean").read_text(encoding="utf-8")
start = src.index("def d5_M367_buckets : List (Key × List Pt) := [")
end = src.index("]\n\ndef d5_M367_pts", start)
block = src[start:end]
body = block.split(":= [", 1)[1]
# parse bucket entries: ((a,b), [(...), ...])
entries = re.findall(r"\(\((\d),(\d)\), \[(.*?)\]\)", body, flags=re.S)
buckets = {}
for a, b, ps in entries:
    pts = [tuple(map(int, t)) for t in re.findall(r"\((\d),(\d),(\d),(\d),(\d)\)", ps)]
    buckets[(int(a), int(b))] = pts
flat = []
for k in sorted(buckets):
    flat.extend(buckets[k])

assert len(buckets) == 49
assert all(k == p[:2] for k, ps in buckets.items() for p in ps)
assert sorted(flat) == sorted(seed_pts), "embedded points differ from seed"
assert len(flat) == 367
assert len(set(flat)) == 367

def cyc(a, b):
    d = (a - b) % 7
    return min(d, 7 - d)

def conflict(x, y):
    return all(cyc(a, b) < 2 for a, b in zip(x, y))

conflicts = [(i, j) for i in range(367) for j in range(i + 1, 367) if conflict(flat[i], flat[j])]
assert not conflicts, conflicts[:5]

within = sum(len(ps) * (len(ps) - 1) // 2 for ps in buckets.values())
keys = sorted(buckets)
compat_pairs = 0
cross = 0
for i in range(len(keys)):
    for j in range(i + 1, len(keys)):
        if all(cyc(keys[i][t], keys[j][t]) < 2 for t in range(2)):
            compat_pairs += 1
            cross += len(buckets[keys[i]]) * len(buckets[keys[j]])
total = 367 * 366 // 2
report = {
    "seed_path": "seeds/d5_M367.txt",
    "seed_sha256": seed_sha,
    "embedded_points": len(flat),
    "seed_points": len(seed_pts),
    "embedded_equals_seed_as_multiset": True,
    "embedded_equals_seed_sequence": flat == seed_pts,
    "prefix_k": 2,
    "buckets": len(buckets),
    "bucket_size_histogram": {str(k): sum(1 for ps in buckets.values() if len(ps) == k) for k in sorted({len(ps) for ps in buckets.values()})},
    "within_bucket_candidate_pairs": within,
    "compatible_bucket_pairs": compat_pairs,
    "cross_bucket_candidate_pairs": cross,
    "total_candidate_pairs": within + cross,
    "naive_unordered_pairs": total,
    "candidate_fraction": round((within + cross) / total, 6),
    "conflicting_distinct_pairs": len(conflicts),
    "status": "PASS",
}
print(json.dumps(report, indent=2))
