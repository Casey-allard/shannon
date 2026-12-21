#!/usr/bin/env python3
"""Exact maximum independent set in Cayley graph on F7^3 via bitset max-clique
(Tomita-style coloring bound) on the complement graph.  Pure Python big-int bitsets."""
from __future__ import annotations
import time
import numpy as np
from quotient_lib import DIFF_TABLE

FULL = (1 << 343) - 1

def build_comp_adj(F):
    """Complement adjacency bitsets: v adjacent u in comp iff u!=v and v-u not in F."""
    Fset = set(int(x) for x in F)
    adj = [0] * 343
    for v in range(343):
        # neighbors in MIS-graph = v - f for f in F  (F symmetric)
        forb = 0
        for f in F:
            forb |= 1 << int(DIFF_TABLE[v, f])
        # also exclude self
        adj[v] = FULL & ~forb & ~(1 << v)
    return adj

def max_clique(adj, n=343, time_limit=None):
    """Return (best_size, best_vertices) maximum clique in graph given by adj bitsets."""
    best = [0, []]
    t0 = time.time()
    nodes = [0]

    def expand(Rsize, Rlist, P):
        nodes[0] += 1
        if time_limit is not None and (nodes[0] & 1023) == 0 and time.time() - t0 > time_limit:
            raise TimeoutError
        # greedy coloring of P (independent sets in graph)
        order = []
        bounds = []
        color = 0
        uncolored = P
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                vb = avail & -avail
                v = vb.bit_length() - 1
                uncolored ^= vb
                avail ^= vb
                avail &= ~adj[v]
                order.append(v)
                bounds.append(color)
        # process reverse order
        for i in range(len(order) - 1, -1, -1):
            if Rsize + bounds[i] <= best[0]:
                return
            v = order[i]
            vb = 1 << v
            if not (P & vb):
                continue
            Pnew = P & adj[v]
            if Pnew:
                expand(Rsize + 1, Rlist + [v], Pnew)
            else:
                if Rsize + 1 > best[0]:
                    best[0] = Rsize + 1
                    best[1] = Rlist + [v]
            P ^= vb

    expand(0, [], FULL)
    return best[0], best[1], nodes[0], time.time() - t0

def exact_alpha(F, time_limit=None):
    adj = build_comp_adj(F)
    size, verts, nodes, secs = max_clique(adj, time_limit=time_limit)
    return {"alpha": int(size), "sel": [int(v) for v in verts], "nodes": int(nodes), "seconds": secs}

if __name__ == "__main__":
    # test on one sampled promising H: (0,2) vals [0,1,5,3,4], |F|=122, known alpha=7
    from quotient_lib import build_rows, compute_F_full, is_independent, greedy
    r1, r2, K = build_rows(0, 2, [0, 1, 5, 3, 4])
    F = compute_F_full(r1, r2, K, 0, 2)
    print("F size", len(F))
    r = exact_alpha(F)
    print("exact_alpha", r["alpha"], "nodes", r["nodes"], "secs", round(r["seconds"], 3), "indep", is_independent(r["sel"], F))
