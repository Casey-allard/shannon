import sys, math, numpy as np
sys.path.insert(0, ".")
from c7_patgraph_theta import load
lev, A, L = load(sys.argv[1])
T = float(sys.argv[2])
w = np.array([T ** l / math.factorial(l) for l in lev])
n = len(lev)
Nc = A | np.eye(n, dtype=bool)
alive = np.ones(n, bool)
changed = True
while changed:
    changed = False
    for u in range(n):
        if not alive[u]:
            continue
        for v in range(n):
            if v == u or not alive[v]:
                continue
            # v dominates u: N[v] subset N[u] (within alive) and w_v >= w_u ; tie-break by index
            if w[v] >= w[u] - 1e-15 and not np.any(Nc[v] & ~Nc[u] & alive):
                if w[v] > w[u] + 1e-15 or v < u or np.any(Nc[u] & ~Nc[v] & alive):
                    alive[u] = False; changed = True; break
print("alive", alive.sum(), "of", n, "by level", {l: int(alive[lev == l].sum()) for l in range(L + 1)})
np.save(sys.argv[3], np.nonzero(alive)[0])
