"""Seat beta b4.  Inspect the 7-vertex asymmetric graph from b3 (G(7,1/2) seed 2): adjacency, automorphisms,
optimal point y, and algebraic identification of theta and y (PSLQ, low degree)."""
import itertools, sys, warnings
import numpy as np, cvxpy as cp, mpmath as mp
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b3_excess_formula import th_prob

for seed in (2, 100):
    r2 = np.random.default_rng(seed); n = 7
    U = np.triu((r2.random((n, n)) < 0.5).astype(int), 1); A = U + U.T
    th, Y, st = th_prob(A)
    x = np.diag(Y)[1:]
    print("seed", seed, "edges", [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]])
    print("  degrees", A.sum(0), "theta", repr(th))
    print("  y =", np.round(x, 9))
    auts = [p for p in itertools.permutations(range(n)) if all(A[p[i], p[j]] == A[i, j] for i in range(n) for j in range(n))]
    print("  |Aut| =", len(auts))
    mp.mp.dps = 15
    for deg in range(1, 7):
        rel = mp.pslq([mp.mpf(th) ** i for i in range(deg + 1)], tol=1e-8, maxcoeff=200, maxsteps=10**5)
        if rel:
            print("  minpoly(theta) candidate deg", deg, rel, "roots", np.round(np.roots(rel[::-1]), 6)); break
    # induced subgraph on the support / heavy vertices
    sup = [i for i in range(n) if x[i] > 1e-6]
    print("  support", sup, "induced edges", [(i, j) for i in sup for j in sup if i < j and A[i, j]])
