#!/usr/bin/env python3
"""Exact maximum clique (Tomita-style bitset branch & bound with greedy coloring)
for small quotient graphs.  α(Cayley(G,F)) = ω(graph with differences in G\\(F∪0)).
"""
from __future__ import annotations

import sys
import time


def build_adj_from_forbidden(N, F_idx):
    """Graph on G with edges {x,y} iff x-y not in F (and x!=y). Returns adj bitmasks."""
    Fset = set(int(x) for x in F_idx)
    # represent group elements as ints 0..N-1 (N=7^m); differences coordwise mod 7
    # decode digits
    m = 0
    t = N
    while t > 1:
        t //= 7
        m += 1
    digs = []
    for x in range(N):
        a = []
        for _ in range(m):
            a.append(x % 7)
            x //= 7
        digs.append(a)
    p7 = [7 ** j for j in range(m)]
    adj = [0] * N
    for x in range(N):
        dx = digs[x]
        mask = 0
        for y in range(N):
            if x == y:
                continue
            diff = 0
            dy = digs[y]
            for j in range(m):
                diff += ((dx[j] - dy[j]) % 7) * p7[j]
            if diff not in Fset:
                mask |= (1 << y)
        adj[x] = mask
    return adj


def max_clique(adj, verbose=False):
    N = len(adj)
    best = [0, 0]  # size, mask
    order_edges = sorted(range(N), key=lambda v: -adj[v].bit_count())

    def expand(Rsize, Rmask, P):
        if P == 0:
            if Rsize > best[0]:
                best[0] = Rsize
                best[1] = Rmask
                if verbose:
                    print(f"  clique {Rsize}", flush=True)
            return
        # greedy coloring of P
        order = []
        bounds = []
        uncolored = P
        color = 0
        while uncolored:
            color += 1
            Q = uncolored
            while Q:
                vbit = Q & -Q
                v = vbit.bit_length() - 1
                Q &= ~vbit
                Q &= ~adj[v]
                uncolored &= ~vbit
                order.append(v)
                bounds.append(color)
        for i in range(len(order) - 1, -1, -1):
            if Rsize + bounds[i] <= best[0]:
                return
            v = order[i]
            vbit = 1 << v
            expand(Rsize + 1, Rmask | vbit, P & adj[v])
            P &= ~vbit

    # initial greedy clique to seed best
    P = (1 << N) - 1
    # order initial P by degeneracy order maybe
    expand(0, 0, P)
    return best[0], best[1]


def max_independent_set_exact(N, F_idx, verbose=False):
    adj = build_adj_from_forbidden(N, F_idx)
    size, mask = max_clique(adj, verbose=verbose)
    verts = [v for v in range(N) if (mask >> v) & 1]
    return size, verts
