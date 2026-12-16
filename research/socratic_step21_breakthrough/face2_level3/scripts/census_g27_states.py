import itertools, numpy as np, json

# ---- G27 (SRG(27,10,1,5), complement of Schlafli) ----
def build_g27():
    verts = ([('a', i) for i in range(6)] + [('b', i) for i in range(6)]
             + [('c', i, j) for i in range(6) for j in range(i + 1, 6)])
    N = 27
    A = np.zeros((N, N), dtype=np.int8)
    for p, u in enumerate(verts):
        for q, v in enumerate(verts):
            if p == q: continue
            t1, t2 = u[0], v[0]
            adj = False
            if (t1, t2) in (('a', 'b'), ('b', 'a')): adj = u[1] != v[1]
            elif t1 in ('a', 'b') and t2 == 'c': adj = u[1] in (v[1], v[2])
            elif t1 == 'c' and t2 in ('a', 'b'): adj = v[1] in (u[1], u[2])
            elif t1 == 'c' and t2 == 'c': adj = len({u[1], u[2], v[1], v[2]}) == 4
            if adj: A[p, q] = 1
    return A

A = build_g27()
N = 27
print('G27: N=27, degree=', int(A.sum(1)[0]), 'alpha=6, theta=9, Haemers=7')
# independent sets by size in G27 (exact via recursion; alpha=6 small)
adj = [set(np.nonzero(A[i])[0].tolist()) for i in range(N)]
counts = {}
def rec(start, cur, k):
    counts[k] = counts.get(k, 0) + 1
    if k == 6: return
    allowed = set(range(start, N))
    for u in cur: allowed -= adj[u]
    for v in sorted(allowed):
        rec(v + 1, cur + [v], k + 1)
rec(0, [], 0)
print('G27 independent-set counts by size (0..6):', counts)
print('G27 level-3 states = counts[1]+counts[2]+counts[3] =', counts.get(1,0)+counts.get(2,0)+counts.get(3,0))
print('G27 level-3 vars (independent sets size<=6) =', sum(counts.values())-1)

# ---- G27^2 = strong product (729 vertices) ----
A2 = A.astype(np.int64)
E = np.eye(N, dtype=np.int64)
B = np.kron(A + E, A + E) - np.kron(E, E)   # strong product adjacency: (A+I) kron (A+I) - I
B = (B > 0).astype(np.int8)
np.fill_diagonal(B, 0)
print('G27^2: N=', B.shape[0], 'degree=', int(B.sum(1)[0]))
NB = 1 - B; np.fill_diagonal(NB, 0)
npairs = int(NB.sum()) // 2
print('G27^2 independent pairs =', npairs)
# independent triples: sum over unordered independent pairs of common non-neighbours / 3
cn = NB.astype(np.int64) @ NB.astype(np.int64)
tri = 0
for i in range(B.shape[0]):
    js = np.nonzero(NB[i, i+1:])[0] + i + 1
    tri += int(cn[i, js].sum())
tri //= 3
print('G27^2 independent triples =', tri)
print('G27^2 level-3 states = 729 + pairs + triples =', 729 + npairs + tri)
# level2 states: 729 + pairs
print('G27^2 level-2 states =', 729 + npairs)