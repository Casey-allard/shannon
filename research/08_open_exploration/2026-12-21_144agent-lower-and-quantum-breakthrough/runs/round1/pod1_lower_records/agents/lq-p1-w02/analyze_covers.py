"""Enumerate cover sets cover(v) = {selected points whose ball contains v} of the
M=367 seed and quantify freed sets F_R = {v : cover(v) subset R} for R=cover(v).
This reveals exact small 'closed' LNS destroy candidates."""
import json
import os
import sys
import time
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import d5lib as L

SEED = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", "seeds", "d5_M367.txt"))


def main():
    t0 = time.time()
    pts = sorted(L.load_points_txt(SEED))
    ids = L.points_to_ids(pts)
    balls = L.build_ball_table()
    # covers[v] = list of selected point ids whose ball contains v
    covers = [[] for _ in range(L.N)]
    for p in ids:
        for v in balls[p]:
            covers[int(v)].append(p)
    sizes = np.array([len(c) for c in covers])
    print("cover size distribution:", {int(k): int(v) for k, v in enumerate(np.bincount(sizes)) if v})

    # group vertices by exact cover set
    by_cover = defaultdict(list)
    for v in range(L.N):
        by_cover[frozenset(covers[v])].append(v)
    distinct = list(by_cover.keys())
    dsize = Counter(len(c) for c in distinct)
    print("distinct cover sets:", len(distinct), "by size:", dict(sorted(dsize.items())))
    # number of distinct cover sets of size c that have extra vertices (group size>1)
    # and number of vertices per group
    gs = Counter(len(vs) for vs in by_cover.values())
    print("group size histogram (how many vertices share one cover set):", dict(sorted(gs.items())[:20]))

    # for R a cover set of size c, extras covered: count vertices grouped by cover
    # subset of R. Only cover sets that are subsets of R matter. Look up by
    # enumerating all subsets of R when c small.
    sel_cover = {frozenset([p]): [p] for p in ids}  # selected points themselves

    # Build mapping from frozenset -> count for fast subset lookup
    count_by_cover = {c: len(vs) for c, vs in by_cover.items()}
    # all cover sets are keys (including singletons of selected points)

    # iterate over cover sets R of size 2..12 (plus singletons)
    results = []
    for R in distinct:
        c = len(R)
        if c > 12:
            continue
        Rl = list(R)
        # enumerate subsets of R (bit masks)
        extras = 0
        # for each subset S, count_by_cover.get(S)
        # iterate masks 1..(1<<c)-1; identify vertices via frozensets
        sub_counts = []
        for mask in range(1, 1 << c):
            S = frozenset(Rl[i] for i in range(c) if mask >> i & 1)
            cntv = count_by_cover.get(S, 0)
            if cntv:
                extras += cntv
                sub_counts.append((S, cntv))
        # note extras includes the c selected singletons and all extras vertices
        free_size = extras  # all vertices whose cover subset R
        # outside vertices with cover size>=2 count
        results.append((c, R, free_size - c))

    # Distribution of extra (non-selected) freed vertices by |R|
    by_c = defaultdict(Counter)
    for c, R, ex in results:
        by_c[c][ex] += 1
    print("\nFor each distinct cover set R (|R|=c), number of non-selected vertices freed:")
    for c in sorted(by_c):
        tot = sum(by_c[c].values())
        mx = max(by_c[c])
        print(f"  c={c}: n={tot} extra_hist_top={sorted(by_c[c].items(), key=lambda kv:-kv[1])[:10]} max_extra={mx}")
    # candidate R with many extras -> promising LNS
    results.sort(key=lambda x: -(x[2] / x[0]))
    print("\nTop cover sets by extras/c:")
    for c, R, ex in results[:15]:
        print(f"  c={c} extra={ex} ratio={ex/c:.2f} R={[L.decode(p) for p in sorted(R)][:3]}...")
    out = {
        "cover_size_histogram": {int(k): int(v) for k, v in enumerate(np.bincount(sizes)) if v},
        "distinct_cover_sets": len(distinct),
        "distinct_cover_sets_by_size": dict(sorted(dsize.items())),
        "group_size_histogram": {int(k): int(v) for k, v in sorted(gs.items())[:50]},
        "free_extras_by_cover_size": {
            str(c): {"count_cover_sets": sum(by_c[c].values()), "max_extra": max(by_c[c]), "hist": {int(k): int(v) for k, v in sorted(by_c[c].items())}}
            for c in sorted(by_c)
        },
        "elapsed_sec": time.time() - t0,
    }
    with open(os.path.join(HERE, "outputs", "cover_analysis.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(f"elapsed {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
