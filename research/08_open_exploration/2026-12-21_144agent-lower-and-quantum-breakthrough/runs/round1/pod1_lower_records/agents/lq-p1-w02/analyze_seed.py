"""Analyze the read-only M=367 d=5 seed: independence, coverage, private
neighborhoods and exact 1-for-k exchange opportunities."""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d5lib as L

SEED = os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt")
SEED = os.path.abspath(SEED)


def direct_conflicts(pts):
    """Independent direct cyclic-coordinate conflict check (no bitmasks)."""
    bad = []
    m = len(pts)
    for i in range(m):
        a = pts[i]
        for j in range(i + 1, m):
            b = pts[j]
            ok = False
            for k in range(L.D):
                diff = abs(a[k] - b[k])
                diff = min(diff, L.BASE - diff)
                if diff >= 2:
                    ok = True
                    break
            if not ok:
                bad.append((i, j))
    return bad


def exact_mis_small(vertices, adj_masks):
    """Exact maximum independent set size on a small induced subgraph.

    vertices: list of local indices 0..n-1, adj_masks[i] bitmask of neighbours
    (excluding self) within the set. Simple branch and bound with greedy
    clique-cover-free upper bound (max degree ordering). Returns (size, chosen)
    for n <= ~40.
    """
    n = len(vertices)
    best = {"size": 0, "set": []}

    def popcount(x):
        return x.bit_count()

    # branch on a vertex: include it or exclude it, with greedy coloring bound
    # (maximum independent set = max clique in complement); use simple
    # greedy clique cover of remaining candidates as upper bound.
    def greedy_color_ub2(cand_mask):
        # Standard greedy colouring where a colour class is an independent set.
        unb = cand_mask
        colours = 0
        order = []
        m = cand_mask
        while m:
            v = (m & -m).bit_length() - 1
            order.append(v)
            m &= m - 1
        while unb:
            colours += 1
            avail = unb
            while avail:
                v = (avail & -avail).bit_length() - 1
                avail &= ~(1 << v)
                unb &= ~(1 << v)
                avail &= ~adj_masks[v]
        return colours

    def rec(cand_mask, chosen):
        if not cand_mask:
            if len(chosen) > best["size"]:
                best["size"] = len(chosen)
                best["set"] = list(chosen)
            return
        if len(chosen) + popcount(cand_mask) <= best["size"]:
            return
        # upper bound by greedy colouring
        if len(chosen) + greedy_color_ub2(cand_mask) <= best["size"]:
            return
        # branch on lowest-index vertex
        v = (cand_mask & -cand_mask).bit_length() - 1
        # include v
        chosen.append(v)
        rec(cand_mask & ~((1 << v) | adj_masks[v]), chosen)
        chosen.pop()
        # exclude v
        rec(cand_mask & ~(1 << v), chosen)

    rec((1 << n) - 1, [])
    return best["size"], best["set"]


def main():
    t0 = time.time()
    pts = L.load_points_txt(SEED)
    pts = sorted(pts)
    ids = L.points_to_ids(pts)
    M = len(pts)
    print(f"seed={SEED}")
    print(f"M={M} distinct={len(set(ids))==M}")
    bad = direct_conflicts(pts)
    print(f"direct pairwise conflicts: {len(bad)}")
    assert len(bad) == 0, bad[:5]

    # build ball table and counts
    t1 = time.time()
    balls = L.build_ball_table()
    print(f"ball table built in {time.time()-t1:.2f}s shape={balls.shape}")
    cnt = np.zeros(L.N, dtype=np.int16)
    for v in ids:
        cnt[balls[v]] += 1
    counts = np.bincount(cnt.astype(np.int64), minlength=30)
    free = np.flatnonzero(cnt == 0)
    print(f"max count={int(cnt.max())}, free vertices (cnt==0)={len(free)}")
    print("count histogram (multiplicity: #vertices):")
    print({int(i): int(c) for i, c in enumerate(counts) if c})

    # per-selected-point private coverage: vertices covered by exactly that point
    # cnt==1 vertices; find their unique selected point via lookup table owner
    owner = np.full(L.N, -1, dtype=np.int32)
    for p in ids:
        owner[balls[p]] = p
    ones = np.flatnonzero(cnt == 1)
    private_counts = {}
    for v in ones:
        owner_v = int(owner[v])
        private_counts[owner_v] = private_counts.get(owner_v, 0) + 1
    priv = np.array([private_counts.get(p, 0) for p in ids])
    print(f"private neighborhood (cnt==1) sizes: min={priv.min()} med={np.median(priv)} mean={priv.mean():.2f} max={priv.max()}")
    print("private size histogram:", {int(k): int(v) for k, v in enumerate(np.bincount(priv)) if v})

    # slice statistics per coordinate
    coords = np.array(pts)
    slice_stats = []
    for k in range(L.D):
        hist = np.bincount(coords[:, k], minlength=7).tolist()
        slice_stats.append(hist)
    print("per-coordinate slice histograms:")
    for k, h in enumerate(slice_stats):
        print(f"  coord {k}: {h} min={min(h)} max={max(h)}")

    # exact 1-for-k exchange test for each selected point
    # F_p = {v : v in N(p), v != p, cnt[v]==1}
    ball_set = [set(int(x) for x in balls[p]) for p in ids]
    id_to_pos = {p: i for i, p in enumerate(ids)}
    best_ex = 0
    ex_results = []
    for p in ids:
        F = [v for v in balls[p] if int(cnt[v]) == 1 and v != p]
        if not F:
            ex_results.append((p, 0, len(F)))
            continue
        # adjacency masks within F
        Fset = set(F)
        n = len(F)
        adj = [0] * n
        # compute via ball membership: u adjacent v iff u in N(v)
        for i in range(n):
            bv = set(int(x) for x in balls[F[i]])
            mask = 0
            for j in range(n):
                if i != j and F[j] in bv:
                    mask |= 1 << j
            adj[i] = mask
        size, chosen = exact_mis_small(F, adj)
        ex_results.append((p, size, len(F)))
        if size > best_ex:
            best_ex = size
    print(f"exact max independent set inside single-point private neighborhoods: max={best_ex}")
    from collections import Counter
    print("1-for-k exchange possible sizes histogram:", dict(Counter(s for _, s, _ in ex_results)))
    for p, s, l in ex_results:
        if s >= 2:
            print(f"  point {L.decode(p)} id={p} private_free={l} exact_mis={s} -> IMPROVEMENT {M-1+s}")
            break

    out = {
        "seed": SEED,
        "seed_sha256": L.sha256_file(SEED),
        "M": M,
        "conflicts_direct": len(bad),
        "max_coverage_count": int(cnt.max()),
        "free_vertices_cnt0": int(len(free)),
        "coverage_histogram": {int(i): int(c) for i, c in enumerate(counts) if c},
        "private_size_min": int(priv.min()),
        "private_size_mean": float(priv.mean()),
        "private_size_median": float(np.median(priv)),
        "private_size_max": int(priv.max()),
        "private_size_histogram": {int(k): int(v) for k, v in enumerate(np.bincount(priv)) if v},
        "per_coordinate_slice_histograms": slice_stats,
        "exact_single_point_exchange_max": int(best_ex),
        "exact_single_point_exchange_histogram": dict(Counter(int(s) for _, s, _ in ex_results)),
        "elapsed_sec": time.time() - t0,
    }
    with open(os.path.join(HERE, "outputs", "seed_analysis.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(f"elapsed {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
