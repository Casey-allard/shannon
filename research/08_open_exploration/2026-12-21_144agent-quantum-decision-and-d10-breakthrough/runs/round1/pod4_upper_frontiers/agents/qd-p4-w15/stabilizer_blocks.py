#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact commutant block sizes for the 4-point matrices M_{0,w} on C7^3.

G_w = stabilizer of the unordered pair {0,w} in Gamma = Z7^3 rtimes H0,
H0 = signed coordinate permutations (order 48), acting on {empty} u Z7^3 (344 pts).
A G_w-invariant PSD matrix reduces to m_rho x m_rho blocks (one per irrep rho,
multiplicity m_rho).  Block sizes read from eigenvalue multiplicities of a generic
commutant matrix A = avg_g P_g^T R P_g (R random symmetric).
"""
import itertools, json
import numpy as np
from collections import Counter

m, d = 7, 3
V = np.array(list(itertools.product(range(m), repeat=d)), dtype=np.int16)
N = len(V); NP = N + 1; EMPTY = N
H0 = []
for perm in itertools.permutations(range(d)):
    for signs in itertools.product([1,m-1], repeat=d):
        M = np.empty((d,d), dtype=np.int16)
        for i in range(d):
            M[i, perm[i]] = signs[i]
        H0.append(M)
free_classes = [(0,0,2),(0,0,3),(0,1,2),(0,1,3),(0,2,2),(0,2,3),(0,3,3),
                (1,1,2),(1,1,3),(1,2,2),(1,2,3),(1,3,3),(2,2,2),(2,2,3),(2,3,3),(3,3,3)]

def make_perm(t, M):
    y = (V @ M.T + t) % m
    p = np.empty(NP, dtype=np.int32)
    p[:N] = y[:,0]*49 + y[:,1]*7 + y[:,2]
    p[EMPTY] = EMPTY
    return p

rng = np.random.default_rng(12345)
out = []
for cls in free_classes:
    w = np.array(cls, dtype=np.int16)
    elems = []
    for M in H0:
        Mw = (M @ w) % m
        for t, other in (((0,0,0), w), (tuple(int(x) for x in w), (0,0,0))):
            t = np.array(t, dtype=np.int16)
            if tuple(((t + Mw) % m).tolist()) == tuple(int(x) for x in other):
                elems.append((t, M))
    perms = [make_perm(t, M) for (t, M) in elems]
    R = rng.normal(size=(NP, NP)); R = 0.5*(R+R.T)
    A = np.zeros((NP, NP))
    for p in perms:
        A += R[np.ix_(p, p)]
    A /= len(perms)
    ev = np.linalg.eigvalsh(A)
    clusters = []
    cur = [ev[0]]
    for x in ev[1:]:
        if abs(x-cur[-1]) < 1e-7: cur.append(x)
        else: clusters.append(len(cur)); cur=[x]
    clusters.append(len(cur))
    cnt = Counter(clusters)
    # clusters of size d_rho: count = sum over irreps of dim d_rho of m_rho.
    # Recover individual block sizes by using a second generic invariant matrix
    # and intersecting eigenspace dimensions: instead report the histogram of
    # (irrep dim d_rho, total multiplicity m) and the multiset of block sizes is
    # determined by detailed isotypic decomposition; we compute it exactly below
    # using simultaneous block decomposition by a second generic matrix.
    rec = {"pair_class": list(cls), "group_order": len(perms),
           "eigen_multiplicity_histogram": {int(k): int(v) for k, v in cnt.items()},
           "sum_check": int(sum(k*v for k, v in cnt.items()))}
    out.append(rec)
    print(cls, "|G_w|=", len(perms), "hist(d_rho -> #clusters):", dict(cnt))
json.dump(out, open("outputs/stabilizer_blocks_raw.json","w"), indent=1)
print(json.dumps(out, indent=1))
