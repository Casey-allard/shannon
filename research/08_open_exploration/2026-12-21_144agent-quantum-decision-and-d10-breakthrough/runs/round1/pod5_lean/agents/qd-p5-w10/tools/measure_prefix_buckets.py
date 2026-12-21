#!/opt/homebrew/opt/python@3.15/bin/python3
"""Measure exact prefix-bucket candidate-pair counts for a discrete_z7 seed.

For each prefix length k = 1..d:
  * nonempty prefix buckets, max bucket size
  * within-bucket unordered pairs (same k-prefix)
  * close cross-bucket pairs (distinct buckets whose k-prefixes are cyclic-close
    in every coordinate), and their point-pair product count
  * candidate point pairs = within + cross
  * conflicts = candidate pairs whose suffix is also cyclic-close in every
    remaining coordinate (must be 0 for a valid witness; checked for k <= 5 and
    the witness is assumed/validated by the shared verifier at full depth)
  * estimated kernel digit comparisons:
        within * (d-k) + close_cross * (d-k)  (leaf suffix comparisons)
      + sum over t=1..k of close_bucket_pairs(t) * (1 key-digit comparison)
    reported as two components.

Uses only stdlib; deterministic; prints a JSON table.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path


def load_points(path: Path):
    raw = path.read_bytes()
    text = raw.decode()
    if path.suffix.lower() == ".json":
        obj = json.loads(text)
        pts = obj["points"] if isinstance(obj, dict) else obj
        d = obj.get("d") if isinstance(obj, dict) else None
        points = [tuple(int(x) for x in row) for row in pts]
        d = int(d) if d is not None else len(points[0])
    else:
        points = []
        for line in text.splitlines():
            s = line.strip()
            if s and not s.startswith("#"):
                points.append(tuple(int(x) for x in s.split()))
        d = len(points[0])
    return points, d, hashlib.sha256(raw).hexdigest()


def cyc(a, b):
    diff = (a - b) % 7
    return min(diff, 7 - diff)


def close_tuple(a, b):
    return all(cyc(x, y) < 2 for x, y in zip(a, b))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--witness", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    points, d, sha = load_points(Path(args.witness))
    M = len(points)
    rows = []
    for k in range(1, d + 1):
        buckets = defaultdict(list)
        for pt in points:
            buckets[pt[:k]].append(pt[k:])
        keys = sorted(buckets.keys())
        keyset = set(keys)
        within = sum(len(v) * (len(v) - 1) // 2 for v in buckets.values())
        close_pairs = []
        if k < d:
            for key in keys:
                for deltas in itertools.product((-1, 0, 1), repeat=k):
                    nk = tuple((key[i] + deltas[i]) % 7 for i in range(k))
                    if nk != key and nk > key and nk in keyset:
                        close_pairs.append((key, nk))
        cross = sum(len(buckets[a]) * len(buckets[b]) for a, b in close_pairs)
        conflicts = None
        if k <= 5:
            conflicts = 0
            for vs in buckets.values():
                n = len(vs)
                for i in range(n):
                    for j in range(i + 1, n):
                        if close_tuple(vs[i], vs[j]):
                            conflicts += 1
            for ka, kb in close_pairs:
                for sa in buckets[ka]:
                    for sb in buckets[kb]:
                        if close_tuple(sa, sb):
                            conflicts += 1
            assert conflicts == 0, (k, conflicts)
        rows.append({
            "prefix_k": k,
            "nonempty_buckets": len(keys),
            "max_bucket_size": max(len(v) for v in buckets.values()),
            "within_bucket_pairs": within,
            "close_bucket_pairs": len(close_pairs),
            "cross_bucket_pairs": cross,
            "candidate_pairs": within + cross,
            "conflicts_checked": conflicts is not None,
            "conflicts": conflicts,
            "suffix_digits_per_candidate": d - k,
            "leaf_digit_comparisons": (within + cross) * (d - k),
            "key_digit_comparisons_flat_B2": (len(keys) * (len(keys) - 1) // 2) * k,
            "key_digit_comparisons_trie": 0,  # filled below from close_bucket_pairs sums
        })
    # trie key comparisons per level = sum_{t=1..k} close_bucket_pairs(t)
    for row in rows:
        k = row["prefix_k"]
        row["key_digit_comparisons_trie"] = sum(x["close_bucket_pairs"] for x in rows[:k])
    out = {
        "witness": str(args.witness),
        "witness_sha256": sha,
        "d": d,
        "M": M,
        "unique_points": len(set(points)),
        "table": rows,
    }
    with open(args.out, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    for r in rows:
        print(f"k={r['prefix_k']}: buckets={r['nonempty_buckets']} max={r['max_bucket_size']} "
              f"within={r['within_bucket_pairs']} cross={r['cross_bucket_pairs']} "
              f"pairs={r['candidate_pairs']} close_buckets={r['close_bucket_pairs']} "
              f"conflicts={r['conflicts']}")


if __name__ == "__main__":
    main()
