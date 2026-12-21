#!/usr/bin/env python3
"""Exact maximum independent set search in k=2 quotient Cayley graphs.

For a valid k=2 subspace H <= F7^5 with quotient map A: F7^5 -> F7^3
(kernel H), F = A(B\\{0}) subset F7^3\\{0}.  The quotient graph G has vertex
set F7^3 (343 vertices), x~y iff x-y in F.  Any independent set S lifts to
the H-coset union A^{-1}(S), an independent set of C7^5 of size 49*|S|.

This script builds G exactly and computes alpha(G) = max clique of the
compatibility graph (complement) with bitset branch-and-bound + greedy
coloring bound.  Exact integer arithmetic.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
BOX = [x for x in itertools.product((0, 1, 6), repeat=5) if any(x)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b)) % 7


def idx(v):
    return (v[0] * 7 + v[1]) * 7 + v[2]


def build_graph(A):
    """A: 3x5 quotient map. Returns F list and adjacency bitmasks."""
    F = set()
    for b in BOX:
        q = (dot(A[0], b), dot(A[1], b), dot(A[2], b))
        if q != (0, 0, 0):
            F.add(q)
    F = sorted(F)
    n = 343
    adj = [0] * n
    vec = [(i // 49, (i // 7) % 7, i % 7) for i in range(n)]
    for i, v in enumerate(vec):
        m = 0
        for f in F:
            w = ((v[0] + f[0]) % 7, (v[1] + f[1]) % 7, (v[2] + f[2]) % 7)
            m |= 1 << idx(w)
        adj[i] = m
    return F, adj


def alpha_exact(adj, cutoff=0):
    """Return (alpha, one_max_independent_set list)."""
    n = len(adj)
    ALL = (1 << n) - 1
    comp = [0] * n
    for v in range(n):
        # non-neighbours excluding v itself; note F symmetric so adj symmetric
        comp[v] = ALL & ~adj[v] & ~(1 << v)
    best_size = 0
    best_set = []
    cur = []
    nodes = 0

    def color_sort(P):
        order = []
        bounds = []
        color = 0
        rem = P
        while rem:
            color += 1
            avail = rem
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                rem &= ~lsb
                avail &= ~lsb
                avail &= ~comp[v]
                order.append(v)
                bounds.append(color)
        return order, bounds

    def expand(P, size):
        nonlocal best_size, best_set, nodes
        nodes += 1
        if not P:
            if size > best_size:
                best_size = size
                best_set = cur[:]
            return
        order, bounds = color_sort(P)
        for i in range(len(order) - 1, -1, -1):
            if size + bounds[i] <= best_size:
                return
            v = order[i]
            bit = 1 << v
            if not (P & bit):
                continue
            cur.append(v)
            expand(P & comp[v], size + 1)
            cur.pop()
            P &= ~bit
            if best_size >= cutoff:
                return

    expand(ALL, 0)
    return best_size, best_set, nodes


def main():
    data = json.loads((HERE / "k2_quotients.json").read_text())
    valid = data["valid_H"]
    mode = sys.argv[1] if len(sys.argv) > 1 else "sample"
    if mode == "sample":
        # pick a spread of F sizes
        sizes = [122, 134, 154, 174, 190, 210, 228]
        for target in sizes:
            ex = next(v for v in valid if v["F_size"] == target)
            A = ex["A"]
            t0 = time.time()
            F, adj = build_graph(A)
            assert len(F) == target
            a, S, nodes = alpha_exact(adj, cutoff=9)
            print(f"F_size={target} |F|={len(F)} alpha={a} nodes={nodes} time={time.time()-t0:.2f}s S={S}")
    elif mode == "top":
        # test all smallest-F and largest-F graphs
        lo = int(sys.argv[2]) if len(sys.argv) > 2 else 122
        hi = int(sys.argv[3]) if len(sys.argv) > 3 else lo
        sel = [v for v in valid if lo <= v["F_size"] <= hi]
        print("selected", len(sel), "F size range", lo, hi, flush=True)
        best = 0
        hist = {}
        t0 = time.time()
        for i, ex in enumerate(sel):
            A = ex["A"]
            F, adj = build_graph(A)
            a, S, nodes = alpha_exact(adj, cutoff=9)
            hist[str(a)] = hist.get(str(a), 0) + 1
            if a > best:
                best = a
            if i % 10 == 0 or a >= 8:
                print(f"i={i} F={ex['F_size']} alpha={a} best={best} hist={hist} nodes={nodes} elapsed={time.time()-t0:.1f}s", flush=True)
            if a >= 8:
                print("FOUND_ALPHA_GE_8", json.dumps({"A": A, "F_size": ex["F_size"], "alpha": a, "S": S}), flush=True)
                (HERE / "k2_alpha_candidate_ge8.json").write_text(json.dumps({"A": A, "F_size": ex["F_size"], "alpha": a, "S": S}))
                break
        print("DONE best", best, "hist", hist, "elapsed", time.time() - t0)


if __name__ == "__main__":
    main()
