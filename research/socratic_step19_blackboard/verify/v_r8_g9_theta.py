"""Lead's independent check of Seat beta's gadget G9: theta(G9) = 1 + theta(C7)?
G9 = C7 with vertex 0 replaced by a path 0-u-v whose ends (0 and v) are both joined to 1 and 6."""
import math, itertools, cvxpy as cp, numpy as np
V = [0, 'u', 'v', 1, 2, 3, 4, 5, 6]; ix = {v: k for k, v in enumerate(V)}
E = [(1,2),(2,3),(3,4),(4,5),(5,6),(0,'u'),('u','v'),(0,1),(0,6),('v',1),('v',6)]
n = len(V); assert len(E) == 11
th7 = 7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
for solver in (cp.CLARABEL, cp.SCS):
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[ix[a], ix[b]] == 0 for a, b in E]
    p = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    p.solve(solver=solver, **({"eps": 1e-9, "max_iters": 200000} if solver == cp.SCS else {}))
    print(f"{solver}: theta(G9) = {p.value:.8f}   1 + theta(C7) = {1+th7:.8f}   diff = {p.value-1-th7:.2e}")
# alpha(G9) by brute force
adj = {frozenset((ix[a], ix[b])) for a, b in E}
alpha = max(len(S) for r in range(n+1) for S in itertools.combinations(range(n), r)
            if not any(frozenset(q) in adj for q in itertools.combinations(S, 2)))
print("alpha(G9) =", alpha)
