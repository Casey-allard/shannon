"""Exact LNS over single-cover-set destroy moves on the M=367 seed.

For every distinct cover set R = cover(v) (|R| <= 12) the destroy move removes
all selected points in R.  The freed pool is F_R = {v : cover(v) subset R}.
We compute the exact maximum independent set of the conflict subgraph induced
by F_R with a bitset branch-and-bound max-clique solver on the complement.
Any MIS(F_R) > |R| yields a strictly larger independent set (368+).
"""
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


def max_clique_bitset(adj, n, node_limit=None):
    """Exact maximum clique in graph with adjacency bitmasks adj[0..n-1].
    Returns (size, list_of_vertex_indices, nodes)."""
    best = [0, 0]  # size, bitmask
    nodes = [0]
    aborted = [False]

    def color_sort(P):
        order = []
        bounds = []
        colour = 0
        rem = P
        while rem:
            colour += 1
            avail = rem
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                avail &= ~lsb
                avail &= ~adj[v]
                rem &= ~lsb
                order.append((v, colour))
        return order

    def expand(P, size, cur):
        if aborted[0]:
            return
        nodes[0] += 1
        if node_limit is not None and nodes[0] > node_limit:
            aborted[0] = True
            return
        order = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            v, colour = order[idx]
            if size + colour <= best[0]:
                return
            bit = 1 << v
            newP = P & adj[v]
            if newP:
                expand(newP, size + 1, cur | bit)
            else:
                if size + 1 > best[0]:
                    best[0] = size + 1
                    best[1] = cur | bit
            P &= ~bit
            if aborted[0]:
                return

    expand((1 << n) - 1, 0, 0)
    choice = [i for i in range(n) if best[1] >> i & 1]
    return best[0], choice, nodes[0], aborted[0]


def solve_freed(F, balls):
    """Freed vertices F list; conflict adjacency: v in ball[u]."""
    n = len(F)
    idx = {v: i for i, v in enumerate(F)}
    conflict = [0] * n
    for i, v in enumerate(F):
        bv = balls[v]
        mask = 0
        for u in bv:
            j = idx.get(int(u))
            if j is not None and j != i:
                mask |= 1 << j
        conflict[i] = mask
    full = (1 << n) - 1
    adjH = [full & ~conflict[i] & ~(1 << i) for i in range(n)]
    size, choice, nodes, aborted = max_clique_bitset(adjH, n)
    return size, [F[i] for i in choice], nodes, aborted


def main():
    t0 = time.time()
    pts = sorted(L.load_points_txt(SEED))
    ids = L.points_to_ids(pts)
    balls = L.build_ball_table()
    covers = [[] for _ in range(L.N)]
    for p in ids:
        for v in balls[p]:
            covers[int(v)].append(p)
    by_cover = defaultdict(list)
    for v in range(L.N):
        by_cover[frozenset(covers[v])].append(v)
    count_by_cover = {c: len(vs) for c, vs in by_cover.items()}

    results = []
    node_budget = 400000
    aborted_list = []
    improve = []
    t_start_loop = time.time()
    done = 0
    for R, vs in by_cover.items():
        c = len(R)
        if c > 12:
            continue
        Rl = list(R)
        Rset = set(Rl)
        # freed = union of all vertices whose cover set is a subset of R
        F = []
        for mask in range(1, 1 << c):
            S = frozenset(Rl[i] for i in range(c) if mask >> i & 1)
            vlist = by_cover.get(S)
            if vlist:
                F.extend(vlist)
        if len(F) <= c:
            results.append((c, c, len(F), 0, False))
            continue
        size, choice, nodes, aborted = solve_freed(F, balls)
        results.append((c, size, len(F), nodes, aborted))
        if aborted:
            aborted_list.append((c, len(F)))
        if size > c:
            improve.append((c, size, R, choice))
        done += 1
        if done % 2000 == 0:
            print(f"  progress {done} elapsed {time.time()-t_start_loop:.1f}s", flush=True)
    print(f"solved {done} cover-set destroy moves in {time.time()-t_start_loop:.1f}s; aborted(with node budget {node_budget})={len(aborted_list)}")
    # stats
    from collections import defaultdict as dd
    dist = dd(Counter)
    for c, size, nf, nodes, ab in results:
        dist[c][size - c] += 1
    print("MIS(F_R) - |R| distribution by |R|:")
    for c in sorted(dist):
        print(f"  c={c}: {dict(sorted(dist[c].items()))}")
    print(f"improving cover sets found: {len(improve)}")
    for c, size, R, choice in improve[:10]:
        print(f"  c={c} -> MIS={size} R={[L.decode(p) for p in sorted(R)]}")
    out = {
        "n_destroy_moves": done,
        "node_budget": node_budget,
        "aborted_count": len(aborted_list),
        "aborted_examples": aborted_list[:20],
        "mis_minus_c_by_c": {str(c): {str(k): int(v) for k, v in sorted(dist[c].items())} for c in sorted(dist)},
        "improving_count": len(improve),
        "improving": [
            {"c": c, "mis": size, "R_ids": sorted(int(x) for x in R), "choice_ids": [int(x) for x in choice]}
            for c, size, R, choice in improve[:50]
        ],
        "elapsed_sec": time.time() - t0,
    }
    with open(os.path.join(HERE, "outputs", "lns_exact_covers.json"), "w") as f:
        json.dump(out, f, indent=1)
    if improve:
        # Save the best improved solution found (largest size)
        c, size, R, choice = max(improve, key=lambda x: x[1])
        chosen = set(ids) - set(R)
        chosen |= set(choice)
        pts_new = sorted(L.decode(v) for v in chosen)
        print(f"BEST IMPROVED M={len(pts_new)}")
        L.save_witness(
            os.path.join(HERE, "witness_d5_M%d_v1.json" % len(pts_new)),
            pts_new,
            "lq-p1-w02-d5-M%d-cover-lns-v1" % len(pts_new),
            "exact single-cover-set LNS from M=367 seed (public private exact MIS)",
            "Destroy R=cover(v), exact MIS of freed pool F_R by bitset max-clique branch and bound.",
        )
        with open(os.path.join(HERE, "outputs", "best_from_covers.json"), "w") as f:
            json.dump({"M": len(pts_new), "c": c, "mis": size, "R_ids": sorted(int(x) for x in R)}, f, indent=1)
    print(f"elapsed {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
