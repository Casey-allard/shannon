#!/usr/bin/env python3
"""Build the coupled cavity conflict+shared-blocker graph for the pool of all
outside cells with blocker count <=2 (161,941 candidates), compute connected
components, and report sizes / edge counts.  Also saves the pool and edges
(if not too large) for the exact MILP stage.
"""
import itertools
import json
import time
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

AGENT_DIR = Path(__file__).resolve().parent
CAMPAIGN = AGENT_DIR.parents[4]
SEED = CAMPAIGN / "seeds" / "d10_M134705.json"

D5 = list(itertools.product((-1, 0, 1), repeat=5))


def enc5(p):
    return ((((p[0] * 7 + p[1]) * 7 + p[2]) * 7 + p[3]) * 7 + p[4])


DEC5 = []
for i in range(16807):
    p = [0] * 5
    x = i
    for k in range(4, -1, -1):
        p[k] = x % 7
        x //= 7
    DEC5.append(tuple(p))


def main():
    t0 = time.time()
    w = json.loads(SEED.read_text())
    seedpts = [tuple(p) for p in w["points"]]
    seed_index = {p: i for i, p in enumerate(seedpts)}
    an = json.loads((AGENT_DIR / "analyze3_out.json").read_text())
    pool = []  # (cid, (blockers...))
    for z, bl in an["c1_list"]:
        z = tuple(z)
        pool.append((enc5(z[:5]) * 16807 + enc5(z[5:]), (seed_index[tuple(bl[0])],)))
    for z, bl in an["c2_list"]:
        z = tuple(z)
        pool.append((enc5(z[:5]) * 16807 + enc5(z[5:]),
                     tuple(sorted((seed_index[tuple(bl[0])], seed_index[tuple(bl[1])])))))
    Np = len(pool)
    print("pool size", Np, "seconds", round(time.time() - t0, 2))

    cids = [p[0] for p in pool]
    # row structure
    rows = defaultdict(list)  # u -> list of (v, pool_idx)
    for i, cid in enumerate(cids):
        u, v = divmod(cid, 16807)
        rows[u].append((v, i))
    row_bits = {}
    for u, lst in rows.items():
        b = 0
        for v, i in lst:
            b |= 1 << v
        row_bits[u] = b
    print("nonempty rows", len(rows), "seconds", round(time.time() - t0, 2))

    # neighbor index lists for 5D
    nbs = {}
    def nb_of(u):
        r = nbs.get(u)
        if r is None:
            p = DEC5[u]
            r = [enc5(tuple((p[k] + dl[k]) % 7 for k in range(5))) for dl in D5]
            nbs[u] = r
        return r
    nb_mask_cache = {}
    def nbmask(v):
        r = nb_mask_cache.get(v)
        if r is None:
            p = DEC5[v]
            b = 0
            for dl in D5:
                b |= 1 << enc5(tuple((p[k] + dl[k]) % 7 for k in range(5)))
            nb_mask_cache[v] = b
            r = b
        return r

    # union-find
    parent = list(range(Np))
    rank = [0] * Np
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    def union(a, b):
        ra, rb = find(a), find(b)
        if ra == rb:
            return
        if rank[ra] < rank[rb]:
            ra, rb = rb, ra
        parent[rb] = ra
        if rank[ra] == rank[rb]:
            rank[ra] += 1

    edges = []
    n_edges = 0
    n_conf_edges = 0
    for u, lst in rows.items():
        mapv = {v: i for v, i in lst}
        for u2 in nb_of(u):
            rb = row_bits.get(u2)
            if rb is None:
                continue
            for v, i in lst:
                B = rb & nbmask(v)
                while B:
                    lsb = B & -B
                    v2 = lsb.bit_length() - 1
                    B ^= lsb
                    j = mapv.get(v2) if u2 == u else None
                    if u2 == u:
                        if j is None or j <= i:
                            continue
                        edges.append((i, j))
                        n_conf_edges += 1
                        union(i, j)
                    else:
                        # need lookup j in row u2
                        pass
        # cross-row handled below in separate pass for clarity
        if (len(edges) & 0xFFFFF) == 0 and time.time() - t0 > 20:
            pass
    print("same-row conflicts", n_conf_edges, "seconds", round(time.time() - t0, 2))

    # cross-row conflicts: for ordered row pairs (u,u2) with u2 in nb(u), u<u2
    row_map = {u: {v: i for v, i in lst} for u, lst in rows.items()}
    n_cross = 0
    for u, lst in rows.items():
        nbu = nb_of(u)
        for u2 in nbu:
            if u2 <= u:
                continue
            lst2 = rows.get(u2)
            if lst2 is None:
                continue
            # compare rows
            rb2 = row_bits[u2]
            m2 = row_map[u2]
            for v, i in lst:
                B = rb2 & nbmask(v)
                while B:
                    lsb = B & -B
                    v2 = lsb.bit_length() - 1
                    B ^= lsb
                    j = m2[v2]
                    edges.append((i, j))
                    n_cross += 1
                    union(i, j)
    print("cross-row conflicts", n_cross, "total", len(edges), "seconds", round(time.time() - t0, 2))

    # shared-blocker edges
    by_s = defaultdict(list)
    for i, (cid, bl) in enumerate(pool):
        for s in bl:
            by_s[s].append(i)
    n_share = 0
    for s, lst in by_s.items():
        for k in range(1, len(lst)):
            union(lst[0], lst[k])
            n_share += 1
    print("blocker-sharing unions", n_share, "distinct blocker seed points", len(by_s),
          "seconds", round(time.time() - t0, 2))

    comp = defaultdict(list)
    for i in range(Np):
        comp[find(i)].append(i)
    sizes = Counter(len(v) for v in comp.values())
    print("components:", len(comp), "size histogram (top 30):", sorted(sizes.items())[:30])
    print("largest component sizes:", sorted((len(v) for v in comp.values()), reverse=True)[:20])
    # expose component sizes for MILP stage
    big = sorted(comp.values(), key=len, reverse=True)
    out = {
        "pool_size": Np,
        "conflict_edges": len(edges),
        "blocker_sharing_unions": n_share,
        "n_components": len(comp),
        "component_size_histogram": {str(k): v for k, v in sorted(sizes.items())},
        "largest_sizes": [len(v) for v in big[:50]],
    }
    (AGENT_DIR / "cavity_components_summary.json").write_text(json.dumps(out, indent=1))
    # save only moderate components for exact MILP (<= 4000 nodes)
    np.savez(AGENT_DIR / "cavity_pool_c2.npz",
             cids=np.array(cids, dtype=np.int32),
             blockers=np.array([list((b + (-1, -1))[:2]) for _, b in pool], dtype=np.int32),
             bcount=np.array([len(b) for _, b in pool], dtype=np.int8))
    # save component id per pool cell and edges
    comp_id = np.zeros(Np, dtype=np.int32)
    for ci, lst in enumerate(big):
        comp_id[lst] = ci
    np.savez(AGENT_DIR / "cavity_graph_c2.npz",
             comp_id=comp_id,
             comp_sizes=np.array([len(v) for v in big], dtype=np.int32),
             edge_i=np.array([e[0] for e in edges], dtype=np.int32),
             edge_j=np.array([e[1] for e in edges], dtype=np.int32))
    print("wrote cavity_components_summary.json, cavity_pool_c2.npz, cavity_graph_c2.npz",
          "seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
