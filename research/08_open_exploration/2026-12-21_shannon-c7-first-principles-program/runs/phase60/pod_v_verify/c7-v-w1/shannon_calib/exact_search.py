"""Exact maximum-clique / maximum-independent-set branch and bound.

Pure integer bitmask algorithm (Tomita-style greedy-colouring bound).  It
returns an optimal vertex set plus search statistics; the optimum follows from
exhaustive branch-and-bound over all cliques, with no solver approximation.
"""
from __future__ import annotations

from .graphs import Graph


def _max_clique_adj(adj):
    n = len(adj)
    best_size = 0
    best_set = []
    nodes = 0

    def color_sort(P):
        """Greedy colouring of induced subgraph on P -> order, colour bounds."""
        order = []
        bounds = []
        color = 0
        uncolored = P
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                bounds.append(color)
                uncolored &= ~b
                avail &= ~b
                avail &= ~adj[v]  # same colour class must be independent
        return order, bounds

    def expand(R, P):
        nonlocal best_size, best_set, nodes
        nodes += 1
        if P == 0:
            if len(R) > best_size:
                best_size = len(R)
                best_set = R[:]
            return
        order, bounds = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            if len(R) + bounds[idx] <= best_size:
                return
            v = order[idx]
            if (P >> v) & 1:
                R.append(v)
                expand(R, P & adj[v])
                R.pop()
                P &= ~(1 << v)

    expand([], (1 << n) - 1)
    return best_size, sorted(best_set), nodes


def max_clique(G: Graph):
    size, witness, nodes = _max_clique_adj(G.adj)
    return {"omega": size, "witness": witness, "nodes": nodes}


def max_independent_set(G: Graph, target=None):
    n = G.n
    full = (1 << n) - 1
    comp_adj = [full & ~(G.adj[i] | (1 << i)) for i in range(n)]
    size, witness, nodes = _max_clique_adj(comp_adj)
    chk = G.verify_independent(witness)
    assert chk["ok"] and chk["size"] == size
    if target is not None:
        assert size == target, (G.name, size, target)
    return {"alpha": size, "witness": witness, "nodes": nodes}


def alpha(G: Graph, target=None) -> int:
    return max_independent_set(G, target=target)["alpha"]


def omega(G: Graph, target=None) -> int:
    res = max_clique(G)
    if target is not None:
        assert res["omega"] == target
    return res["omega"]
