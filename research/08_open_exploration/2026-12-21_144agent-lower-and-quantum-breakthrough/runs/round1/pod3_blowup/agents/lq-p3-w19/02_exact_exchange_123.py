#!/usr/bin/env python3
r"""Step 2: exhaustive exchange enumeration for removal sets R with |R| <= 3.

For each R subset of the M=367 seed vertices, let
  P(R) = {v in Z7^5 \ I : N_I(v) subseteq R}
be the outside vertices that become addable after deleting R.  Any net-gaining
exchange (remove R, add A) with A outside I satisfies A independent in C7^5
and A subseteq P(R); the gain is |A|-|R|.  We enumerate every R of size 1,2,3
and compute alpha(G[P(R)]) exactly by branch-and-bound.

Outputs: results_exchange_123.json
"""
import itertools
import json
import time
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"
D = 5
N = 7 ** D
M = 367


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
    return all(cyclic_dist(a, b) <= 1 for a, b in zip(p, q))


OFFSETS = list(itertools.product((-1, 0, 1), repeat=D))


def main():
    t0 = time.time()
    seed = load_seed()
    assert len(seed) == M and len(set(seed)) == M
    seed_pts = [list(p) for p in seed]
    seed_idx = [encode(p) for p in seed]
    seed_set = set(seed_idx)

    # signatures
    sig = [0] * N
    for i, p in enumerate(seed):
        bit = 1 << i
        for off in OFFSETS:
            q = tuple((p[k] + off[k]) % 7 for k in range(D))
            sig[encode(q)] |= bit

    # groups: mask -> list of outside vertices
    groups = defaultdict(list)
    for v in range(N):
        if v in seed_set:
            continue
        s = sig[v]
        if s.bit_count() <= 3:
            groups[s].append(v)
    groups = dict(groups)
    # count tables for fast triple filter
    n1 = [0] * M
    n2 = [[0] * M for _ in range(M)]
    n3 = {}
    for mask, lst in groups.items():
        k = mask.bit_count()
        if k == 1:
            a = mask.bit_length() - 1
            n1[a] = len(lst)
        elif k == 2:
            a = (mask & -mask).bit_length() - 1
            b = (mask ^ (1 << a)).bit_length() - 1
            n2[a][b] = len(lst)
        elif k == 3:
            idxs = []
            mm = mask
            while mm:
                b = mm & -mm
                idxs.append(b.bit_length() - 1)
                mm ^= b
            a, b, c = idxs
            n3[(a, b, c)] = len(lst)
    print("groups sizes: n1", sum(1 for x in n1 if x), "n2", sum(1 for r in n2 for x in r if x),
          "n3", len(n3), "groups", len(groups), flush=True)

    # coordinate tuples of outside vertices
    pts = [None] * N
    for v in range(N):
        pts[v] = decode(v)

    cache = {}

    def alpha_pool(pool):
        """Exact alpha of induced conflict graph on pool (list of vertex ids)."""
        n = len(pool)
        if n == 0:
            return 0, []
        # adjacency bitsets over local indices
        adj = [0] * n
        for i in range(n):
            pi = pts[pool[i]]
            for j in range(i + 1, n):
                if conflict(pi, pts[pool[j]]):
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        best_size = 0
        best_mask = 0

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
            # greedy clique-cover (coloring) bound on P in complement graph?
            # simple branching: pick vertex with max degree in P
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
            # include v
            expand(P & ~adj[v] & ~(1 << v), size + 1, mask | (1 << v))
            # exclude v
            expand(P & ~(1 << v), size, mask)

        expand((1 << n) - 1, 0, 0)
        sol = [pool[i] for i in range(n) if (best_mask >> i) & 1]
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

    results = {"d": D, "seed_M": M, "N": N,
               "definition": "P(R)=outside vertices with conflict signature subset of R; exact alpha via B&B",
               "by_r": {}}
    global_best_gain = 0
    best_exports = []

    # ---- r = 1 ----
    stats = {"r": 1, "num_R": M, "pool_size_hist": {}, "checked": 0,
             "max_gain": -1, "num_gain_gt0": 0, "examples": []}
    for a in range(M):
        pool = pool_for_mask(1 << a)
        key = len(pool)
        stats["pool_size_hist"][str(key)] = stats["pool_size_hist"].get(str(key), 0) + 1
        stats["checked"] += 1
        if len(pool) > 1:
            al, sol = alpha_pool(pool)
            gain = al - 1
            if gain > stats["max_gain"]:
                stats["max_gain"] = gain
            if gain > 0:
                stats["num_gain_gt0"] += 1
                best_exports.append({"r": 1, "R": [a], "gain": gain,
                                     "added": [list(decode(v)) for v in sol]})
        else:
            al = len(pool)
            stats["max_gain"] = max(stats["max_gain"], al - 1)
    stats["elapsed_s"] = round(time.time() - t0, 3)
    results["by_r"]["1"] = stats
    print("r=1 done", stats, flush=True)

    # ---- r = 2 ----
    t1 = time.time()
    stats = {"r": 2, "num_R": M * (M - 1) // 2, "pool_size_hist": {}, "checked": 0,
             "max_gain": -1, "num_gain_gt0": 0, "num_pool_gt2": 0, "examples": []}
    for a in range(M):
        for b in range(a + 1, M):
            pool = groups.get((1 << a) | (1 << b), [])
            p1a = groups.get(1 << a)
            p1b = groups.get(1 << b)
            n = len(pool) + (len(p1a) if p1a else 0) + (len(p1b) if p1b else 0)
            stats["pool_size_hist"][str(n)] = stats["pool_size_hist"].get(str(n), 0) + 1
            stats["checked"] += 1
            if n > 2:
                stats["num_pool_gt2"] += 1
                full = list(pool)
                if p1a:
                    full.extend(p1a)
                if p1b:
                    full.extend(p1b)
                al, sol = alpha_pool(full)
                gain = al - 2
                if gain > stats["max_gain"]:
                    stats["max_gain"] = gain
                if gain > 0:
                    stats["num_gain_gt0"] += 1
                    if len(stats["examples"]) < 20:
                        stats["examples"].append({"R": [a, b], "gain": gain,
                                                  "added": [list(decode(v)) for v in sol]})
                    best_exports.append({"r": 2, "R": [a, b], "gain": gain,
                                         "added": [list(decode(v)) for v in sol]})
            else:
                stats["max_gain"] = max(stats["max_gain"], n - 2)
    stats["elapsed_s"] = round(time.time() - t1, 3)
    results["by_r"]["2"] = stats
    print("r=2 done", {k: stats[k] for k in ["r", "num_R", "max_gain", "num_gain_gt0", "num_pool_gt2", "elapsed_s"]}, flush=True)
    print("hist2", stats["pool_size_hist"], flush=True)

    # ---- r = 3 ----
    # iterate triples, prefilter with pool size, only solve non-trivial pools
    t2 = time.time()
    stats = {"r": 3, "num_R": M * (M - 1) * (M - 2) // 6, "checked": 0,
             "max_gain": -1, "num_gain_gt0": 0, "num_pool_gt3": 0,
             "pool_size_hist": {}, "examples": [], "max_pool_size": 0}
    # precompute list of submasks for pair/triple? direct lookup
    g = groups
    n2l = n2
    n1l = n1
    n3d = n3
    candidates_checked = 0
    for a in range(M):
        ba = 1 << a
        n1a = n1l[a]
        n2a = n2l[a]
        for b in range(a + 1, M):
            bab = ba | (1 << b)
            n1b = n1l[b]
            n2b = n2l[b]
            n2ab = n2a[b]
            for c in range(b + 1, M):
                n = n1a + n1b + n1l[c] + n2ab + n2b[c] + n2a[c] + n3d.get((a, b, c), 0)
                hist = stats["pool_size_hist"]
                # count key as string only for n>=4; keep compact for many zeros
                if n > 3:
                    stats["num_pool_gt3"] += 1
                    if n > stats["max_pool_size"]:
                        stats["max_pool_size"] = n
                    # build full pool
                    full = []
                    lst = g.get(ba)
                    if lst:
                        full.extend(lst)
                    lst = g.get(1 << b)
                    if lst:
                        full.extend(lst)
                    lst = g.get(1 << c)
                    if lst:
                        full.extend(lst)
                    lst = g.get(ba | (1 << b))
                    if lst:
                        full.extend(lst)
                    lst = g.get(ba | (1 << c))
                    if lst:
                        full.extend(lst)
                    lst = g.get((1 << b) | (1 << c))
                    if lst:
                        full.extend(lst)
                    lst = g.get(bab | (1 << c))
                    if lst:
                        full.extend(lst)
                    al, sol = alpha_pool(full)
                    gain = al - 3
                    if gain > stats["max_gain"]:
                        stats["max_gain"] = gain
                    if gain > 0:
                        stats["num_gain_gt0"] += 1
                        ex = {"R": [a, b, c], "gain": gain,
                              "added": [list(decode(v)) for v in sol]}
                        if len(stats["examples"]) < 20:
                            stats["examples"].append(ex)
                        best_exports.append({"r": 3, "R": [a, b, c], "gain": gain,
                                             "added": [list(decode(v)) for v in sol]})
                else:
                    stats["max_gain"] = max(stats["max_gain"], n - 3)
                stats["checked"] += 1
    stats["elapsed_s"] = round(time.time() - t2, 3)
    stats["pool_size_gt3_range"] = {"min": None}
    results["by_r"]["3"] = stats
    print("r=3 done", {k: stats[k] for k in ["r", "num_R", "checked", "max_gain", "num_gain_gt0", "num_pool_gt3", "max_pool_size", "elapsed_s"]}, flush=True)
    print("examples r3", stats["examples"][:5], flush=True)

    results["exhaustive_1_2_3"] = True
    results["max_gain_over_r_le_3"] = max(results["by_r"][str(r)]["max_gain"] for r in (1, 2, 3))
    results["any_gain_gt0"] = any(results["by_r"][str(r)]["num_gain_gt0"] > 0 for r in (1, 2, 3))
    results["best_exports"] = best_exports[:100]
    results["total_elapsed_s"] = round(time.time() - t0, 3)
    (HERE / "results_exchange_123.json").write_text(json.dumps(results, indent=2) + "\n")
    print("total", results["total_elapsed_s"], "maxgain", results["max_gain_over_r_le_3"],
          "any", results["any_gain_gt0"], flush=True)


if __name__ == "__main__":
    main()
