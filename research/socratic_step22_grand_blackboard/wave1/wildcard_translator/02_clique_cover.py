"""02_clique_cover.py -- clique-cover evaluations of one-shot F_{p,lam} (Haemers upper bounds).

A clique partition C1..Ck of G gives the all-ones block-diagonal integral fitting matrix
(rank k, all Smith factors 1), so F_{p,lam}(G) <= k for every p, lam, and H(G) <= k.
We compute the minimum clique cover number of C5^2 and C7^2 exactly (ILP) to exhibit
strict non-multiplicativity F(G^2) < F(G)^2 of the one-shot Smith-Haemers functional.
"""
import itertools, json, os
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)

def cycle_adj(n):
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i+1)%n] = A[i, (i-1)%n] = 1
    return A

def strong_adj(A):
    n = A.shape[0]
    S = np.zeros((n*n, n*n), dtype=int)
    for i in range(n):
        for j in range(n):
            for i2 in range(n):
                for j2 in range(n):
                    if (i,j)==(i2,j2): continue
                    if (i==i2 or A[i,i2]) and (j==j2 or A[j,j2]):
                        S[i*n+j, i2*n+j2] = 1
    return S

def maximal_cliques(n):
    """Maximal cliques of C_n ⊠ C_n: all 2x2 blocks (C_n has clique number 2)."""
    blocks = []
    for a in range(n):
        for b in range(n):
            blocks.append(sorted([ (a%n)*n + (b%n), (a%n)*n + ((b+1)%n),
                                  ((a+1)%n)*n + (b%n), ((a+1)%n)*n + ((b+1)%n) ]))
    blocks = sorted(set(tuple(b) for b in blocks))
    return blocks

def min_cover(n):
    blocks = maximal_cliques(n)
    N = n*n
    m = len(blocks)
    A = lil_matrix((N, m))
    for j, b in enumerate(blocks):
        for v in b:
            A[v, j] = 1
    c = np.ones(m)
    res = milp(c=c, constraints=LinearConstraint(A.tocsr(), lb=np.ones(N), ub=np.inf),
               integrality=np.ones(m), bounds=Bounds(0, 1))
    assert res.success
    chosen = [blocks[j] for j in range(m) if res.x[j] > 0.5]
    return int(round(res.fun)), chosen

out = {}
for n in (5, 7):
    val, chosen = min_cover(n)
    out["C%d_sq_clique_cover" % n] = val
    out["C%d_sq_clique_cover_blocks" % n] = chosen
    print("C%d^2 clique cover number =" % n, val, " vs F(C%d)^2 = %d" % (n, (4 if n==7 else 3)**2))

with open(os.path.join(OUT, "02_clique_cover.json"), "w") as fh:
    json.dump(out, fh, indent=1)
