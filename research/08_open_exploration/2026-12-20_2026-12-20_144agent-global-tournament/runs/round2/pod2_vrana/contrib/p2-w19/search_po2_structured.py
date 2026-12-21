#!/usr/bin/env python3
"""Structured + random PO-2 submultiplicativity search beyond n<=5."""
from __future__ import annotations
import math, time
from fractions import Fraction
import numpy as np
from explore_po2 import cycle, complement, path, petersen, strong_product, q_exact, q_numeric


def complete(n):
    A = np.ones((n, n), dtype=bool); np.fill_diagonal(A, False); return A


def complete_bipartite(a, b):
    A = np.zeros((a + b, a + b), dtype=bool); A[:a, a:] = True; A[a:, :a] = True; return A


def prism(n):
    # C_n x K2 = two cycles + matching
    A1 = cycle(n); A2 = cycle(n); B = np.zeros((2 * n, 2 * n), dtype=bool)
    B[:n, :n] = A1; B[n:, n:] = A2
    for i in range(n): B[i, n + i] = B[n + i, i] = True
    return B


def wheel(n):
    # hub 0 + cycle on n-1 rim
    A = np.zeros((n, n), dtype=bool)
    for i in range(1, n):
        j = 1 + (i - 1 + 1) % (n - 1)
        A[i, j] = A[j, i] = True
        A[0, i] = A[i, 0] = True
    return A


def random_graph(n, p, seed):
    rng = np.random.default_rng(seed)
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in range(i + 1, n):
            if rng.random() < p: A[i, j] = A[j, i] = True
    return A


def build_family():
    fam = {}
    for n in range(3, 11):
        fam[f"C{n}"] = cycle(n)
    for n in range(2, 9):
        fam[f"P{n}"] = path(n)
    for n in range(2, 7):
        fam[f"K{n}"] = complete(n)
    fam["K23"] = complete_bipartite(2, 3)
    fam["K33"] = complete_bipartite(3, 3)
    fam["K24"] = complete_bipartite(2, 4)
    fam["Pet"] = petersen()
    fam["prism5"] = prism(5)
    fam["prism6"] = prism(6)
    fam["prism7"] = prism(7)
    for n in (5, 6, 7):
        fam[f"W{n}"] = wheel(n)
    for seed in range(12):
        fam[f"R6_{seed}"] = random_graph(6, 0.35, 100 + seed)
    for seed in range(12):
        fam[f"R7_{seed}"] = random_graph(7, 0.4, 200 + seed)
    for seed in range(8):
        fam[f"R7s_{seed}"] = random_graph(7, 0.25, 300 + seed)
    # complements of cycles / selected
    for n in (5, 6, 7, 8):
        fam[f"Cbar{n}"] = complement(cycle(n))
    return fam


if __name__ == "__main__":
    fam = build_family()
    print("graphs:", len(fam), flush=True)
    # restrict exact q enumeration to n<=7 (for n>7 use numeric)
    qs = {}
    t0 = time.time()
    for name, A in fam.items():
        n = len(A)
        if n <= 7:
            val, x, tag, S = q_exact(A)
            qs[name] = val
        else:
            qv, xv = q_numeric(A, n_starts=64, iters=5000, seed=7)
            qs[name] = qv
        print("q", name, len(A), float(qs[name]), f"({time.time()-t0:.1f}s)", flush=True)
    names = list(fam)
    # test pairs: all with small list (n<=5) and all pairs among a focused set
    focus = [n for n in names if n in ("C5", "C7", "Cbar7", "P3", "P4", "P5", "P6", "C6", "C8", "C9",
                                        "Pet", "prism5", "W6", "Cbar6", "Cbar7", "Cbar8",
                                        "R6_0", "R6_1", "R6_2", "R7_0", "R7_1", "R7_2",
                                        "R7s_0", "R7s_1")]
    all_names = [n for n in names if len(fam[n]) <= 7]
    violations = []
    worst = []
    t0 = time.time()
    tested = 0
    for i, a in enumerate(all_names):
        for b in all_names[i:]:
            A, B = fam[a], fam[b]
            if len(A) * len(B) > 49:
                continue
            prod = float(qs[a]) * float(qs[b])
            if prod == 0:
                continue
            qh = float(q_numeric(strong_product(A, B), n_starts=16, iters=2500, seed=11)[0])
            tested += 1
            ratio = qh / prod
            worst.append((ratio, a, b, qh, float(qs[a]), float(qs[b])))
            if qh < prod - 1e-7:
                violations.append((a, b, qh, float(qs[a]), float(qs[b]), ratio))
                print("VIOLATION", violations[-1], flush=True)
        if i % 10 == 0:
            print(f"i={i}/{len(all_names)} tested={tested} ({time.time()-t0:.1f}s)", flush=True)
    worst.sort()
    print("tested", tested, "violations", len(violations))
    for w in worst[:25]:
        print("worst", w)
