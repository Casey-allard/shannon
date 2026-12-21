#!/usr/bin/env python3
"""Exact bitset maximum-clique solver (Tomita-style coloring bounds).

Self-contained port of the Round-1 lq-p3-w20 solver.  Optionally accepts a
node budget and reports whether the result is exact (if not, the best clique
found is a lower bound and the color bound at termination is not certified
here; callers must check exact=True before claiming exact optimality).
"""
from __future__ import annotations


def greedy_clique(adj: list[int], n: int) -> tuple[int, int]:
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


def max_clique(adj: list[int], n: int | None = None, max_nodes: int | None = None) -> tuple[int, int, bool, int]:
    """Return (omega_best, mask, exact_flag, nodes) for graph on n vertices.

    If max_nodes is hit, exact_flag is False; omega_best is then the best clique
    found (a valid lower bound), not an exact optimum.
    """
    if n is None:
        n = len(adj)
    best, best_mask = greedy_clique(adj, n)
    full = (1 << n) - 1
    nodes = 0
    aborted = False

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
        nonlocal best, best_mask, nodes, aborted
        if aborted:
            return
        nodes += 1
        if max_nodes is not None and nodes > max_nodes:
            aborted = True
            return
        order, bounds = color_sort(P)
        for i in range(len(order) - 1, -1, -1):
            if aborted:
                return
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
    return best, best_mask, (not aborted), nodes


def mask_to_vertices(mask: int) -> list[int]:
    out = []
    while mask:
        b = mask & -mask
        out.append(b.bit_length() - 1)
        mask ^= b
    return out


def self_test() -> int:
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
    rng = random.Random(314159)
    for n in range(1, 7):
        for _ in range(80):
            p = rng.random()
            adj = [0] * n
            for i in range(n):
                for j in range(i + 1, n):
                    if rng.random() < p:
                        adj[i] |= 1 << j
                        adj[j] |= 1 << i
            got, mask, exact, nodes = max_clique(adj, n)
            exp = brute(adj, n)
            assert exact and got == exp and mask.bit_count() == got
            checked += 1
    return checked


if __name__ == "__main__":
    print(f"mis_bitset self-test PASS: {self_test()} exact random graph checks")
