#!/usr/bin/env python3
"""Exact bitset maximum-clique / maximum-independent-set solver.

Given Python-int adjacency masks (without self loops), max_clique returns a
maximum clique by branch-and-bound with greedy sequential-coloring bounds
(Tomita-style).  For the conflict graph one can pass the complement adjacency
computed locally.  No floating point, no heuristics decide the optimum.
"""
from __future__ import annotations


def greedy_clique(adj: list[int], n: int) -> tuple[int, int]:
    """A deterministic greedy clique used only as an initial lower bound."""
    best_mask = 0
    best = 0
    for start in range(n):
        mask = 1 << start
        size = 1
        avail = adj[start]
        while avail:
            b = avail & -avail
            v = b.bit_length() - 1
            mask |= b
            size += 1
            avail = (avail & adj[v]) & ~mask
        if size > best:
            best = size
            best_mask = mask
    return best, best_mask


def max_clique(adj: list[int], n: int | None = None) -> tuple[int, int]:
    """Return (omega, mask) for the graph on n vertices with adj bitmasks."""
    if n is None:
        n = len(adj)
    best, best_mask = greedy_clique(adj, n)
    full = (1 << n) - 1
    nodes = 0

    def color_sort(P: int) -> tuple[list[int], list[int]]:
        order: list[int] = []
        bounds: list[int] = []
        color = 0
        uncolored = P
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                vb = avail & -avail
                v = vb.bit_length() - 1
                order.append(v)
                bounds.append(color)
                uncolored ^= vb
                avail &= ~vb
                avail &= ~adj[v]
        return order, bounds

    def expand(P: int, size: int, chosen: int) -> None:
        nonlocal best, best_mask, nodes
        nodes += 1
        order, bounds = color_sort(P)
        for i in range(len(order) - 1, -1, -1):
            if size + bounds[i] <= best:
                return
            v = order[i]
            vb = 1 << v
            if not (P & vb):
                continue
            newP = P & adj[v]
            if newP:
                expand(newP, size + 1, chosen | vb)
            elif size + 1 > best:
                best = size + 1
                best_mask = chosen | vb
            P ^= vb

    expand(full, 0, 0)
    return best, best_mask


def max_independent_set(conflict_adj: list[int], n: int | None = None) -> tuple[int, int]:
    """Maximum independent set via maximum clique in the complement."""
    if n is None:
        n = len(conflict_adj)
    full = (1 << n) - 1
    comp = [((full ^ (1 << i)) & ~conflict_adj[i]) for i in range(n)]
    return max_clique(comp, n)


def mask_to_vertices(mask: int) -> list[int]:
    out = []
    while mask:
        b = mask & -mask
        out.append(b.bit_length() - 1)
        mask ^= b
    return out


if __name__ == "__main__":
    # Deterministic exact self-check on all graphs of order <=5 and random larger ones.
    import itertools
    import random

    def brute(adj, n):
        best = 0
        for mask in range(1 << n):
            ok = True
            mm = mask
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                if mm & ~adj[v]:
                    ok = False
                    break
            if ok and mask.bit_count() > best:
                best = mask.bit_count()
        return best

    checked = 0
    for n in range(1, 6):
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for bits in range(1 << len(edges)):
            adj = [0] * n
            for k, (i, j) in enumerate(edges):
                if (bits >> k) & 1:
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
            got, _ = max_clique(adj, n)
            exp = brute(adj, n)
            assert got == exp, (n, bits, got, exp)
            checked += 1
    rng = random.Random(20261221)
    for n in range(6, 17):
        for _ in range(20):
            p = rng.random()
            adj = [0] * n
            for i in range(n):
                for j in range(i + 1, n):
                    if rng.random() < p:
                        adj[i] |= 1 << j
                        adj[j] |= 1 << i
            got, mask = max_clique(adj, n)
            exp = brute(adj, n)
            assert got == exp and mask.bit_count() == got
            checked += 1
    print(f"mis_bitset self-test PASS: {checked} exact graph checks")
