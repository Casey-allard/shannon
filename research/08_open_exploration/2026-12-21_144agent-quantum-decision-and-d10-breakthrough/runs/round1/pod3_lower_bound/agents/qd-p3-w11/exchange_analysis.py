#!/usr/bin/env python3
"""Exhaustive small-exchange analysis of the d=10 M=134705 seed.

Every non-seed point q defines its blocker set S(q) = N(q) cap I (seed points
that conflict with q); f(q)=|S(q)|.  Removing R subset I makes q addable iff
S(q) subset R.  A k-swap is R of size k plus an independent set of newly
addable cavities of size > k.

This script computes S(q) exactly from the block model for all q with f(q)<=2
(139,598 f=1 points incl. seed, 157,048 f=2 points) and exhaustively checks
whether any 1-swap or 2-swap strictly increases the size.
"""
import json, sys, time
from pathlib import Path
from collections import defaultdict
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import block_model as bm

AG = Path(__file__).resolve().parent
CACHE = AG / "_cache"
N5, N10 = bm.N5, bm.N10


def main():
    t0 = time.time()
    m = bm.BlockModel(with_f=False)
    f = np.load(CACHE / "f_base_int16.npy")
    m._f = f
    seed = np.load(CACHE / "seed_keys.npy")
    seed_sorted = np.sort(seed)
    n5 = m.n5
    g, h = m.g, m.h
    dig5 = bm.digits5(np.arange(N5, dtype=np.int64)).astype(np.int16)  # (16807,5)

    # hits[i][z] = keys of A_i points within N5(z)
    def hits_for(points):
        member = np.zeros(N5, dtype=bool)
        member[bm.keys5(points)] = True
        hits = [None] * N5
        for z in range(N5):
            nb = n5[z]
            hits[z] = nb[member[nb]]
        return hits

    t1 = time.time()
    hitA = [hits_for(A) for A, C in m.blocks]
    hitC = [hits_for(C) for A, C in m.blocks]
    print("hits built", round(time.time() - t1, 2), "s", flush=True)

    def S_of_key(key):
        x, y = divmod(int(key), N5)
        out = []
        for i in range(7):
            if g[i][x] and h[i][y]:
                for a in hitA[i][x]:
                    aa = int(a) * N5
                    for c in hitC[i][y]:
                        out.append(aa + int(c))
        return out

    fflat = f.ravel()

    # ---------- f=1 cavities ----------
    idx1 = np.flatnonzero(fflat == 1)
    pos = np.searchsorted(seed_sorted, idx1)
    is_seed = (pos < len(seed_sorted)) & (seed_sorted[np.minimum(pos, len(seed_sorted) - 1)] == idx1)
    cav1 = idx1[~is_seed]
    print("f=1 total", len(idx1), "seed", int(is_seed.sum()), "non-seed cavities", len(cav1), flush=True)
    t1 = time.time()
    f1 = defaultdict(list)
    for q in cav1:
        S = S_of_key(q)
        assert len(S) == 1, (q, S)
        f1[int(S[0])].append(int(q))
    print("f=1 grouped", round(time.time() - t1, 2), "s; distinct blockers", len(f1), flush=True)
    counts = sorted((len(v) for v in f1.values()), reverse=True)
    print("f=1 per-blocker multiplicity: max", counts[0] if counts else 0,
          "hist", {k: counts.count(k) for k in sorted(set(counts))}, flush=True)
    # save mapping summary
    f1_summary = {str(k): len(v) for k, v in f1.items()}

    def keys_conflict(k1, k2):
        x1, y1 = divmod(int(k1), N5)
        x2, y2 = divmod(int(k2), N5)
        d = (dig5[x1] - dig5[x2]) % 7
        if not np.all((d <= 1) | (d >= 6)):
            return False
        d = (dig5[y1] - dig5[y2]) % 7
        return bool(np.all((d <= 1) | (d >= 6)))

    def max_independent(keys):
        """Exact max independent set size of a small confusability graph."""
        ks = list(dict.fromkeys(int(k) for k in keys))
        n = len(ks)
        if n == 0:
            return 0, []
        adj = [0] * n
        for i in range(n):
            for j in range(i + 1, n):
                if keys_conflict(ks[i], ks[j]):
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        best = [0, 0]

        def rec(cand, chosen, size):
            if size + bin(cand).count("1") <= best[0]:
                return
            if cand == 0:
                if size > best[0]:
                    best[0] = size
                    best[1] = chosen
                return
            # branch on first vertex
            v = (cand & -cand).bit_length() - 1
            rec(cand & ~(1 << v) & ~adj[v], chosen | (1 << v), size + 1)
            rec(cand & ~(1 << v), chosen, size)

        rec((1 << n) - 1, 0, 0)
        sel = [ks[i] for i in range(n) if (best[1] >> i) & 1]
        return best[0], sel

    # exhaustive 1-swaps
    swaps1_best = 0
    swaps1_gain = []
    for p, cavs in f1.items():
        if len(cavs) >= 2:
            sz, sel = max_independent(cavs)
            swaps1_best = max(swaps1_best, sz)
            if sz >= 2:
                swaps1_gain.append({"removed": int(p), "cavities": [int(x) for x in cavs], "independent_size": sz, "selected": sel})
    print("1-swap: blockers with >=2 cavities", sum(1 for v in f1.values() if len(v) >= 2),
          "max independent cavities", swaps1_best, "improving", len(swaps1_gain), flush=True)

    # ---------- f=2 cavities ----------
    idx2 = np.flatnonzero(fflat == 2)
    print("f=2 total", len(idx2), flush=True)
    t1 = time.time()
    f2 = defaultdict(list)
    for q in idx2:
        S = S_of_key(q)
        assert len(S) == 2, (q, S)
        a, b = sorted(S)
        f2[(a, b)].append(int(q))
    print("f=2 grouped", round(time.time() - t1, 2), "s; distinct pairs", len(f2), flush=True)
    mcounts = sorted((len(v) for v in f2.values()), reverse=True)
    print("f=2 per-pair multiplicity: max", mcounts[0], "hist(top)",
          {k: mcounts.count(k) for k in sorted(set(mcounts))[:12]}, flush=True)

    # candidate 2-swaps: pair (a,b) opens f1[a], f1[b] (with S={a} or {b}) and f2[(a,b)]
    # A 2-swap can only gain if total cavities >=3.  Collect candidate pairs.
    cand_pairs = set()
    for (a, b), cavs in f2.items():
        if len(cavs) + len(f1.get(a, ())) + len(f1.get(b, ())) >= 3:
            cand_pairs.add((a, b))
    # pairs of two f=1 blockers
    f1keys = sorted(f1.keys())
    for i in range(len(f1keys)):
        a = f1keys[i]
        ca = len(f1[a])
        if ca >= 3:
            cand_pairs.add((a, a))
        for j in range(i + 1, len(f1keys)):
            b = f1keys[j]
            if ca + len(f1[b]) >= 3:
                cand_pairs.add((a, b))
    print("candidate 2-swaps to evaluate", len(cand_pairs), flush=True)
    t1 = time.time()
    swaps2_best = 0
    swaps2_gain = []
    evaluated = 0
    for a, b in sorted(cand_pairs):
        cavs = list(f1.get(a, [])) + ([] if b == a else list(f1.get(b, []))) + list(f2.get((a, b), []))
        cavs = list(dict.fromkeys(cavs))
        sz, sel = max_independent(cavs)
        evaluated += 1
        swaps2_best = max(swaps2_best, sz)
        if sz >= 3:
            swaps2_gain.append({"removed": [int(a), int(b)], "n_cavities": len(cavs), "independent_size": sz, "selected": sel})
    print("2-swap evaluated", evaluated, "in", round(time.time() - t1, 2), "s; max independent cavities", swaps2_best,
          "improving (>=3)", len(swaps2_gain), flush=True)
    # Also test every f2 pair with multiplicity >=3 directly already included; report max mult
    results = {
        "seed_M": 134705,
        "f_histogram": {"f_eq_0": int((fflat == 0).sum()), "f_eq_1": int((fflat == 1).sum()),
                        "f_eq_2": int((fflat == 2).sum()), "max": int(f.max())},
        "f1_non_seed_cavities": int(len(cav1)),
        "f1_distinct_blockers": len(f1),
        "f1_blocker_multiplicity_hist": {str(k): counts.count(k) for k in sorted(set(counts))},
        "f1_blocker_multiplicity_max": counts[0] if counts else 0,
        "f1_per_blocker_counts": f1_summary,
        "one_swap_best_independent_cavities": int(swaps1_best),
        "one_swap_improving_count": len(swaps1_gain),
        "one_swap_improving_examples": swaps1_gain[:20],
        "f2_distinct_blocker_pairs": len(f2),
        "f2_pair_multiplicity_max": mcounts[0],
        "f2_pair_multiplicity_hist": {str(k): mcounts.count(k) for k in sorted(set(mcounts))},
        "two_swap_candidates_evaluated": evaluated,
        "two_swap_best_independent_cavities": int(swaps2_best),
        "two_swap_improving_count": len(swaps2_gain),
        "two_swap_improving_examples": swaps2_gain[:20],
        "seconds": round(time.time() - t0, 2),
        "verdict": ("SEED IS 1-OPT AND 2-OPT: no 1-swap or 2-swap strictly increases M"
                    if not swaps1_gain and not swaps2_gain else "IMPROVING SWAP FOUND"),
    }
    with open(AG / "exchange_analysis.json", "w") as fh:
        json.dump(results, fh, indent=1)
    print(json.dumps({k: v for k, v in results.items() if k not in
                      ("f1_per_blocker_counts", "f2_pair_multiplicity_hist", "f1_blocker_multiplicity_hist")}, indent=1))


if __name__ == "__main__":
    main()
