#!/usr/bin/env python3
"""Step 3: exhaustive exchange enumeration for removal sets R with |R| = 4.

Every R of size 4 with alpha(G[P(R)]) >= 5 must contain at least one conflict
signature of size 2, 3 or 4 (only 7 size-1 signatures, and they are disjoint
single vertices).  Cases:
  A: R is exactly a 4-signature;
  B: R contains a 3-signature: R = S3 union {x};
  C: R contains no 3- or 4-signature: R = S2 union {x,y}.
We generate every possible R in these families, filter by |P(R)| >= 5, and
compute alpha(G[P(R)]) exactly by branch-and-bound.

Outputs: results_exchange_4.json
"""
import itertools
import json
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"
D = 5
N = 7 ** D
M = 367
OFFSETS = list(itertools.product((-1, 0, 1), repeat=D))


def encode(pt):
    idx = 0
    for x in pt:
        idx = idx * 7 + x
    return idx


def decode(idx):
    out = [0] * D
    for i in range(D - 1, -1, -1):
        out[i] = idx % 7
        idx //= 7
    return tuple(out)


def load_seed():
    pts = []
    for line in SEED.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        pts.append(tuple(int(x) for x in line.split()))
    return pts


def cyclic_dist(a, b):
    d = abs(a - b) % 7
    return min(d, 7 - d)


def conflict(p, q):
    for a, b in zip(p, q):
        d = abs(a - b) % 7
        if d > 1 and d < 6:
            return False
    return True


def bits_to_idx(mask):
    out = []
    while mask:
        b = mask & -mask
        out.append(b.bit_length() - 1)
        mask ^= b
    return out


def main():
    t0 = time.time()
    seed = load_seed()
    assert len(seed) == M
    seed_set = set(encode(p) for p in seed)
    sig = [0] * N
    for i, p in enumerate(seed):
        bit = 1 << i
        for off in OFFSETS:
            q = tuple((p[k] + off[k]) % 7 for k in range(D))
            sig[encode(q)] |= bit

    groups = defaultdict(list)
    for v in range(N):
        if v in seed_set:
            continue
        s = sig[v]
        if s.bit_count() <= 4:
            groups[s].append(v)
    groups = dict(groups)
    print("group stats by size:", Counter(m.bit_count() for m in groups), flush=True)
    print("vertex counts by size:", Counter(m.bit_count() for m in groups for _ in groups[m]), flush=True)

    n1 = np.zeros(M, dtype=np.int32)
    n2 = np.zeros((M, M), dtype=np.int32)
    n3 = np.zeros((M, M, M), dtype=np.int32)
    masks_by_size = {1: [], 2: [], 3: [], 4: []}
    for mask, lst in groups.items():
        k = mask.bit_count()
        masks_by_size[k].append(mask)
        ix = bits_to_idx(mask)
        c = len(lst)
        if k == 1:
            n1[ix[0]] = c
        elif k == 2:
            a, b = ix
            n2[a, b] = n2[b, a] = c
        elif k == 3:
            a, b, c_ = ix
            for p, q, r in itertools.permutations((a, b, c_)):
                n3[p, q, r] = c
        # k==4 looked up in dict
    n4dict = {mask: len(groups[mask]) for mask in masks_by_size[4]}
    print("n3 value distribution", Counter(n3[n3 > 0].tolist()), "n2", Counter(n2[n2 > 0].tolist()),
          "n1", Counter(n1[n1 > 0].tolist()), "n4", Counter(n4dict.values()), flush=True)

    pts = [None] * N
    for v in range(N):
        pts[v] = decode(v)

    alpha_cache = {}

    def alpha_pool(pool):
        n = len(pool)
        if n == 0:
            return 0, []
        adj = [0] * n
        for i in range(n):
            pi = pts[pool[i]]
            for j in range(i + 1, n):
                if conflict(pi, pts[pool[j]]):
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        # maximum independent set by branch-and-bound with greedy coloring UB
        best_size = 0
        best_mask = 0
        # initial greedy clique cover bound via greedy MIS solution lower bound
        # compute a quick greedy independent set to seed best
        def greedy(P):
            cnt = 0
            while P:
                # choose min-degree within P
                tmp = P
                bv = -1
                bd = 10 ** 9
                while tmp:
                    b = tmp & -tmp
                    u = b.bit_length() - 1
                    d = (adj[u] & P).bit_count()
                    if d < bd:
                        bd = d
                        bv = u
                    tmp ^= b
                cnt += 1
                P &= ~adj[bv] & ~(1 << bv)
            return cnt
        best_size = greedy((1 << n) - 1)

        def color_bound(P):
            """Greedy coloring of complement? Use clique cover in complement = coloring
            of conflict graph gives upper bound on independent set (independent set
            has at most one vertex per clique).  Here build a clique cover of the
            induced conflict graph greedily: each clique supports <=1 independent vertex."""
            cnt = 0
            rem = P
            while rem:
                # build a maximal clique in rem greedily starting from max degree vertex
                tmp = rem
                bv = -1
                bd = -1
                while tmp:
                    b = tmp & -tmp
                    u = b.bit_length() - 1
                    d = (adj[u] & rem).bit_count()
                    if d > bd:
                        bd = d
                        bv = u
                    tmp ^= b
                # clique = vertices in rem adjacent to all chosen
                clq = 1 << bv
                cand = adj[bv] & rem
                while cand:
                    b = cand & -cand
                    u = b.bit_length() - 1
                    clq |= 1 << u
                    cand &= adj[u]
                rem &= ~clq
                cnt += 1
            return cnt

        def expand(P, size, mask):
            nonlocal best_size, best_mask
            pc = P.bit_count()
            if size + pc <= best_size:
                return
            if P == 0:
                if size > best_size:
                    best_size = size
                    best_mask = mask
                return
            if size + color_bound(P) <= best_size:
                return
            # branch on max-degree vertex in P
            tmp = P
            v = -1
            maxd = -1
            while tmp:
                b = tmp & -tmp
                u = b.bit_length() - 1
                d = (adj[u] & P).bit_count()
                if d > maxd:
                    maxd = d
                    v = u
                tmp ^= b
            expand(P & ~adj[v] & ~(1 << v), size + 1, mask | (1 << v))
            expand(P & ~(1 << v), size, mask)

        expand((1 << n) - 1, 0, 0)
        sol = [pool[i] for i in range(n) if (best_mask >> i) & 1]
        # verify solution independent
        for i in range(len(sol)):
            for j in range(i + 1, len(sol)):
                assert not conflict(pts[sol[i]], pts[sol[j]])
        return best_size, sol

    def pool_for_mask(mask):
        p = []
        m = mask
        while True:
            if m in groups:
                p.extend(groups[m])
            if m == 0:
                break
            m = (m - 1) & mask
        return p

    t1 = time.time()
    candidates = set()  # masks R (int) of size 4 with pool size >=5

    # ---- Case A: R is a 4-signature ----
    count_A = 0
    for mask in masks_by_size[4]:
        ix = bits_to_idx(mask)
        a, b, c, d = ix
        sz = (n1[a] + n1[b] + n1[c] + n1[d]
              + n2[a, b] + n2[a, c] + n2[a, d] + n2[b, c] + n2[b, d] + n2[c, d]
              + n3[a, b, c] + n3[a, b, d] + n3[a, c, d] + n3[b, c, d]
              + n4dict.get(mask, 0))
        count_A += 1
        if sz >= 5:
            candidates.add(mask)
    print("Case A done", count_A, "candidates", len(candidates), "t", round(time.time() - t1, 2), flush=True)

    # ---- Case B: R contains a 3-signature ----
    tB = time.time()
    count_B = 0
    for mask in masks_by_size[3]:
        ix = bits_to_idx(mask)
        a, b, c = ix
        base = (n1[a] + n1[b] + n1[c]
                + n2[a, b] + n2[a, c] + n2[b, c]
                + n3[a, b, c])
        for x in range(M):
            if x == a or x == b or x == c:
                continue
            R = mask | (1 << x)
            sz = (base + n1[x] + n2[a, x] + n2[b, x] + n2[c, x]
                  + n3[a, b, x] + n3[a, c, x] + n3[b, c, x]
                  + n4dict.get(R, 0))
            count_B += 1
            if sz >= 5:
                candidates.add(R)
    print("Case B done", count_B, "candidates", len(candidates), "t", round(time.time() - tB, 2), flush=True)

    # ---- Case C: R contains no 3/4 signature, R = S2 union {x,y} ----
    tC = time.time()
    count_C = 0
    qual_pairs = 0
    for mask in masks_by_size[2]:
        a, b = bits_to_idx(mask)
        arr = np.array([x for x in range(M) if x != a and x != b], dtype=np.int64)
        base = int(n1[a] + n1[b] + n2[a, b])
        cx = n1[arr] + n2[a, arr] + n2[b, arr]  # int arrays
        # n3 contributions
        t_ab = n3[a, b, arr].astype(np.int32)
        n3mat = n3[np.ix_(arr, arr)] if False else None
        # n3[a, arr, arr] and n3[b, arr, arr]: fancy indexing gives (365,365)
        n3a = n3[a][np.ix_(arr, arr)]
        n3b = n3[b][np.ix_(arr, arr)]
        total = (base + cx[:, None] + cx[None, :] + n2[np.ix_(arr, arr)]
                 + t_ab[:, None] + t_ab[None, :] + n3a + n3b)
        # upper triangle, excluding diagonal (x==y)
        iu = np.triu_indices(len(arr), k=1)
        vals = total[iu]
        good = np.nonzero(vals >= 5)[0]
        qual_pairs += len(good)
        for gi in good:
            x = int(arr[iu[0][gi]])
            y = int(arr[iu[1][gi]])
            R = mask | (1 << x) | (1 << y)
            candidates.add(R)
        count_C += len(arr) * (len(arr) - 1) // 2
    print("Case C done", count_C, "qual_pairs", qual_pairs, "candidates", len(candidates),
          "t", round(time.time() - tC, 2), flush=True)

    # ---- exact alpha on every candidate R ----
    t2 = time.time()
    R_results = []
    max_gain = -10
    gains = Counter()
    pool_sizes = Counter()
    best_examples = []
    for R in candidates:
        pool = pool_for_mask(R)
        al, sol = alpha_pool(pool)
        gain = al - 4
        gains[gain] += 1
        pool_sizes[len(pool)] += 1
        if gain > max_gain:
            max_gain = gain
        if gain > 0:
            best_examples.append({"R": bits_to_idx(R), "gain": gain,
                                  "added": [list(decode(v)) for v in sol]})
    results = {
        "d": D, "seed_M": M,
        "cases": {"A_4signature": count_A, "B_contains_3signature": count_B,
                  "C_2signature_plus_two": count_C},
        "candidate_R_with_pool_ge_5": len(candidates),
        "pool_size_hist_candidates": {str(k): int(v) for k, v in sorted(pool_sizes.items())},
        "gain_hist_candidates": {str(k): int(v) for k, v in sorted(gains.items())},
        "max_gain": max_gain,
        "num_gain_gt0": len(best_examples),
        "examples": best_examples[:30],
        "elapsed_s": round(time.time() - t0, 3),
    }
    (HERE / "results_exchange_4.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2), flush=True)


if __name__ == "__main__":
    main()
