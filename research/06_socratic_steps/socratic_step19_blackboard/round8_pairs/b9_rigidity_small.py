"""Seat beta b9. Rigidity check (invariant rank of the optimal X under Aut) for the Theta(3,3,2) graph and
Theta(3,3,2)+chord, and the invariant part of the linear-formula excess space of their squares."""
import itertools, sys
import numpy as np
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/round8_pairs")
from b3_excess_formula import th_prob
from b8_linear_formula import from_edges

def auts(A):
    n = A.shape[0]
    return [p for p in itertools.permutations(range(n)) if all(A[p[i], p[j]] == A[i, j] for i in range(n) for j in range(n))]

for name, E in (("Theta332", [(0, 2), (0, 3), (1, 2), (1, 4), (2, 5), (3, 6), (4, 6), (5, 6)]),
                ("Theta332+chord", [(0, 1), (0, 3), (0, 6), (1, 4), (1, 5), (2, 4), (2, 5), (2, 6), (3, 5)])):
    A = from_edges(7, E); n = 7
    th, Y, st = th_prob(A); X = Y[1:, 1:]
    G = auts(A)
    P = np.zeros((n, n))
    for p in G:
        M = np.zeros((n, n)); M[list(p), range(n)] = 1; P += M
    P /= len(G)
    ev = np.linalg.eigvalsh(X); evi = np.linalg.eigvalsh(P @ X @ P)
    print(name, "|Aut|", len(G), "rank X", int((ev > 1e-6).sum()), "invariant rank", int((evi > 1e-6).sum()),
          "eig(PXP)", np.round(evi[-4:], 8), "y", np.round(np.diag(Y)[1:], 6))
