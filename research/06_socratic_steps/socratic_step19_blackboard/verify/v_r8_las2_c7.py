"""Las2(C7) (Lasserre level 2, stable set), both signed and nonnegative variants.
Moment matrix indexed by subsets of size <= 2; y_S = 0 if S contains an edge; y_empty = 1.
Two solvers (CLARABEL, SCS). Decides the base step n=1 -> 2 of Conjecture M: Las2(C7^2) >= theta*Las2(C7)."""
import itertools, math
import numpy as np
import cvxpy as cp

n = 7
V = range(n)
edges = {frozenset((i, (i + 1) % n)) for i in V}
def indep(S):
    return not any(frozenset(p) in edges for p in itertools.combinations(S, 2))

rows = [frozenset()] + [frozenset([v]) for v in V] + [frozenset(p) for p in itertools.combinations(V, 2)]
sets = sorted({a | b for a in rows for b in rows if len(a | b) <= 4 and indep(a | b)}, key=lambda s: (len(s), sorted(s)))
idx = {s: k for k, s in enumerate(sets)}
theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))

def solve(nonneg, solver):
    y = cp.Variable(len(sets))
    R = len(rows)
    M = []
    for a in rows:
        row = []
        for b in rows:
            u = a | b
            row.append(y[idx[u]] if (len(u) <= 4 and indep(u)) else cp.Constant(0.0))
        M.append(row)
    M = cp.bmat(M)
    cons = [y[idx[frozenset()]] == 1, (M + M.T) / 2 >> 0]
    if nonneg:
        cons.append(y >= 0)
    prob = cp.Problem(cp.Maximize(sum(y[idx[frozenset([v])]] for v in V)), cons)
    prob.solve(solver=solver)
    return prob.value

for nonneg in (False, True):
    vals = [solve(nonneg, s) for s in (cp.CLARABEL, cp.SCS)]
    tag = "Las2+" if nonneg else "Las2 (signed)"
    print(f"{tag}(C7): CLARABEL={vals[0]:.6f}  SCS={vals[1]:.6f}")
print(f"theta={theta:.6f}; base step needs Las2(C7) <= Las2(C7^2)/theta: signed 10.016679/theta={10.016679/theta:.6f}, plus 10.008623/theta={10.008623/theta:.6f}")
