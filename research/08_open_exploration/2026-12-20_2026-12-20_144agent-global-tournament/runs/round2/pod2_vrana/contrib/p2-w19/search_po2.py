#!/usr/bin/env python3
"""Search for PO-2 strong-product submultiplicativity counterexamples:
q(G box H) < q(G) q(H)  <=>  phi(G box H) > phi(G) phi(H)."""
from __future__ import annotations
import itertools, math, time
from fractions import Fraction
import numpy as np
from explore_po2 import (cycle, complement, path, petersen, strong_product,
                         q_exact, q_numeric, M_exact)


def all_unlabeled_graphs(n):
    """All labelled graphs on n vertices reduced to one representative per
    isomorphism class (brute force canonical form; n <= 5)."""
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    m = len(pairs)
    perms = list(itertools.permutations(range(n)))
    seen = {}
    # canonical edge-set bitmask: min over perms of adjacency image
    def canon(A):
        best = None
        for p in perms:
            # edge 0-1 etc in permuted labels: build tuple of (A[p[i],p[j]])
            bits = 0; k = 0
            for i in range(n):
                for j in range(i + 1, n):
                    if A[p[i], p[j]]:
                        bits |= 1 << k
                    k += 1
            if best is None or bits < best:
                best = bits
        return best
    for mask in range(1 << m):
        A = np.zeros((n, n), dtype=bool)
        for k, (i, j) in enumerate(pairs):
            if mask >> k & 1:
                A[i, j] = A[j, i] = True
        c = canon(A)
        if c not in seen:
            seen[c] = A.copy()
    return list(seen.values())


def q_fast(A, starts=48, iters=4000):
    return q_numeric(A, n_starts=starts, iters=iters, seed=424242)[0]


if __name__ == "__main__":
    graphs = {}
    for n in (1, 2, 3, 4, 5):
        gs = all_unlabeled_graphs(n)
        graphs[n] = gs
        print(f"n={n}: {len(gs)} unlabeled graphs", flush=True)
    # exact q for all n<=5 graphs
    t0 = time.time()
    qvals = {}
    for n in (1, 2, 3, 4, 5):
        for idx, A in enumerate(graphs[n]):
            key = (n, idx)
            if len(q_exact_support_only := []):
                pass
            from explore_po2 import q_exact
            val, x, tag, S = q_exact(A)
            qvals[key] = (val, x, S, A)
        print(f"n={n}: exact q computed ({time.time()-t0:.1f}s)", flush=True)
    # pairwise product tests for all n1,n2 <= 5 (skip both n=5 with n=5? include)
    violations = []
    best_ratio = []
    t0 = time.time()
    for n1 in (1, 2, 3, 4, 5):
        for n2 in range(n1, 6):
            if n1 * n2 > 25:
                continue
            for i1, A1 in enumerate(graphs[n1]):
                q1, x1, S1, _ = qvals[(n1, i1)]
                for i2, A2 in enumerate(graphs[n2]):
                    if n1 == n2 and i2 < i1:
                        continue
                    q2, x2, S2, _ = qvals[(n2, i2)]
                    Ah = strong_product(A1, A2)
                    qh = q_fast(Ah, starts=24, iters=2000)
                    prod = float(q1) * float(q2)
                    ratio = qh / prod if prod != 0 else 0
                    best_ratio.append((ratio, n1, i1, n2, i2, qh, float(q1), float(q2)))
                    if qh < prod - 1e-7:
                        violations.append((n1, i1, n2, i2, qh, float(q1), float(q2), ratio))
            print(f"tested pairs n1={n1}, n2<={n2} ({time.time()-t0:.1f}s), violations {len(violations)}", flush=True)
    best_ratio.sort()
    print("LOWEST q(GxH)/(qG qH) ratios:")
    for r in best_ratio[:20]:
        print("  ", r)
    print("VIOLATIONS:", violations[:20])
