#!/usr/bin/env python3
"""Round-2 Step 3: exhaustive exchange census |R|=4 from d6 M1120 base.

Cases (every R of size 4 with alpha(P(R))>=5 contains a signature of size>=2):
  A: R is a 4-signature (9442 masks);
  B: R contains a 3-signature: S3 union {x} (vectorized over x);
  C: R = S2 union {x,y} for every 2-signature S2 (vectorized x,y screening
     using pool-size lower bound from signatures of size <=2; any R that is
     itself a 3- or 4-signature is covered by A/B; if R has a 3-signature
     subset then B covers it, and its true pool is a superset of the
     size<=2 part, so screening can only add candidates).
All candidate R with |P(R)|>=5 are solved exactly by bitset B&B.

Outputs: results_exchange_r4_d6.json
"""
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import d6lib

HERE = Path(__file__).resolve().parent
M = 1120


def main():
    t0 = time.time()
    pts_seed = d6lib.load_base_points()
    groups = d6lib.build_groups(5)
    byk = defaultdict(list)
    for mask, lst in groups.items():
        byk[mask.bit_count()].append((mask, len(lst)))
    n1 = np.zeros(M, dtype=np.int32)
    n2 = np.zeros((M, M), dtype=np.int32)
    n3cnt = {}
    n4cnt = {}
    masks2, masks3, masks4 = [], [], []
    n3by = defaultdict(list)
    for mask, cnt in byk[1]:
        n1[mask.bit_length() - 1] = cnt
    for mask, cnt in byk[2]:
        a, b = d6lib.bits_to_idx(mask)
        n2[a, b] = n2[b, a] = cnt
        masks2.append(mask)
    for mask, cnt in byk[3]:
        a, b, c = d6lib.bits_to_idx(mask)
        n3cnt[mask] = cnt
        n3by[(a, b)].append((c, cnt))
        n3by[(a, c)].append((b, cnt))
        n3by[(b, c)].append((a, cnt))
        masks3.append(mask)
    for mask, cnt in byk[4]:
        n4cnt[mask] = cnt
        masks4.append(mask)
    print("masks", len(masks2), len(masks3), len(masks4), flush=True)

    def __len_groups_mask(mask):
        return len(groups[mask]) if mask in groups else 0

    def alpha_pool_for_R(R):
        pool = d6lib.pool_for_mask(R, groups)
        pts = [d6lib.decode(v) for v in pool]
        al, chosen = d6lib.max_indep_bnb(pts) if pts else (0, [])
        return al, chosen, pool

    candidates = set()
    counts = {}

    # ---- Case A: R is a 4-signature ----
    tA = time.time()
    for mask in masks4:
        a, b, c, d = d6lib.bits_to_idx(mask)
        sz = int(n1[a] + n1[b] + n1[c] + n1[d])
        pairs = ((a, b), (a, c), (a, d), (b, c), (b, d), (c, d))
        triples = ((a, b, c), (a, b, d), (a, c, d), (b, c, d))
        for p, q in pairs:
            sz += int(n2[p, q])
        for p, q, r in triples:
            m3 = (1 << p) | (1 << q) | (1 << r)
            sz += n3cnt.get(m3, 0)
        sz += n4cnt.get(mask, 0)
        if sz >= 5:
            candidates.add(mask)
    counts["A_num_4sig"] = len(masks4)
    counts["A_seconds"] = round(time.time() - tA, 3)
    print("A done candidates", len(candidates), counts, flush=True)

    # ---- Case B: R contains a 3-signature ----
    tB = time.time()
    arr = np.arange(M, dtype=np.int64)
    for mask in masks3:
        a, b, c = d6lib.bits_to_idx(mask)
        base = int(n1[a] + n1[b] + n1[c] + n2[a, b] + n2[a, c] + n2[b, c] + n3cnt[mask])
        total = (base + n1[arr] + n2[a, arr] + n2[b, arr] + n2[c, arr]).astype(np.int32)
        for pair, target in (((a, b), "ab"), ((a, c), "ac"), ((b, c), "bc")):
            for x, cnt in n3by.get(pair, []):
                total[x] += cnt
        bad = np.zeros(M, dtype=bool)
        bad[a] = bad[b] = bad[c] = True
        good = np.nonzero((total >= 5) & (~bad))[0]
        for x in good:
            candidates.add(mask | (1 << int(x)))
    counts["B_num_S3x"] = len(masks3) * (M - 3)
    counts["B_seconds"] = round(time.time() - tB, 3)
    print("B done candidates", len(candidates), counts, flush=True)

    # ---- Case C: R = S2 union {x,y} ----
    tC = time.time()
    iu = np.triu_indices(M - 2, k=1)
    qual_total = 0
    for mask in masks2:
        a, b = d6lib.bits_to_idx(mask)
        ar = np.array([x for x in range(M) if x != a and x != b], dtype=np.int64)
        base = int(n1[a] + n1[b] + n2[a, b])
        cx = n1[ar] + n2[a, ar] + n2[b, ar]
        mat = (base + cx[:, None] + cx[None, :] + n2[np.ix_(ar, ar)]).astype(np.int32)
        vals = mat[iu]
        good = np.nonzero(vals >= 5)[0]
        qual_total += len(good)
        for gi in good:
            x = int(ar[iu[0][gi]])
            y = int(ar[iu[1][gi]])
            candidates.add(mask | (1 << x) | (1 << y))
    counts["C_num_pairs_screened"] = len(masks2) * (M - 2) * (M - 3) // 2
    counts["C_qual_pairs_multiplicity"] = int(qual_total)
    counts["C_seconds"] = round(time.time() - tC, 3)
    print("C done candidates", len(candidates), counts, flush=True)

    # ---- exact alpha on every candidate R ----
    tD = time.time()
    max_gain = -10
    gains = Counter()
    pool_sizes = Counter()
    examples = []
    for i, R in enumerate(candidates):
        pool = d6lib.pool_for_mask(R, groups)
        pool_sizes[len(pool)] += 1
        pts = [d6lib.decode(v) for v in pool]
        al, chosen = d6lib.max_indep_bnb(pts) if pts else (0, [])
        gain = al - 4
        gains[gain] += 1
        if gain > max_gain:
            max_gain = gain
        if gain > 0:
            ex = {"R": d6lib.bits_to_idx(R), "gain": int(gain),
                  "added": [list(p) for p in chosen]}
            if len(examples) < 50:
                examples.append(ex)
        if (i + 1) % 100000 == 0:
            print(f"  alpha progress {i+1}/{len(candidates)} t={time.time()-tD:.1f}s", flush=True)
    counts["D_alpha_seconds"] = round(time.time() - tD, 3)
    results = {
        "d": 6, "base_M": M,
        "candidate_R_with_pool_ge_5": len(candidates),
        "counts": counts,
        "pool_size_hist_candidates": {str(k): int(v) for k, v in sorted(pool_sizes.items())},
        "gain_hist_candidates": {str(k): int(v) for k, v in sorted(gains.items())},
        "max_gain": int(max_gain),
        "num_gain_gt0": len(examples) if len(examples) < 50 else int(sum(1 for g in gains if g > 0)),
        "examples": examples[:50],
        "num_candidate_alpha_evals": len(candidates),
        "elapsed_s": round(time.time() - t0, 3),
    }
    (HERE / "results_exchange_r4_d6.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps({k: v for k, v in results.items() if k != "examples"}, indent=2), flush=True)


if __name__ == "__main__":
    main()
