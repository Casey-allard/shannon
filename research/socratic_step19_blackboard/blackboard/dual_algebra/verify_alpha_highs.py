"""Independent (zero shared code) check of alpha(C_7^p x C_5^q) via HiGHS MILP
with plain edge constraints (no clique cuts), for the small exact cases."""
import itertools, sys, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
def alpha(mods):
    V = list(itertools.product(*[range(m) for m in mods]))
    ix = {v: i for i, v in enumerate(V)}
    E = []
    for v in V:
        for d in itertools.product((-1, 0, 1), repeat=len(mods)):
            if any(d):
                u = tuple((a + b) % m for a, b, m in zip(v, d, mods))
                if ix[v] < ix[u]:
                    E.append((ix[v], ix[u]))
    E = sorted(set(E))
    A = lil_matrix((len(E), len(V)))
    for r, (i, j) in enumerate(E):
        A[r, i] = 1; A[r, j] = 1
    res = milp(-np.ones(len(V)), constraints=LinearConstraint(A.tocsr(), -np.inf, 1),
               integrality=np.ones(len(V)), bounds=Bounds(0, 1), options={"time_limit": 600})
    return res.status, -res.fun, -res.mip_dual_bound if hasattr(res, "mip_dual_bound") and res.mip_dual_bound is not None else None
for mods in [(7, 5), (7, 5, 5), (7, 7, 5)]:
    print(mods, alpha(mods), flush=True)
