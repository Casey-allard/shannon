"""Rigorous-ish upper bound on cap(t): weighted Lovasz theta of Q^s minus the forbidden single-pair vertices.
(dual-feasibility not re-certified; CLARABEL interior point, report value)  usage: p11_theta_cap.py t0 t1 ..."""
import sys, itertools, math
import numpy as np, cvxpy as cp
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_p")
from hlib import *
t = [None if a == "-" else int(a) for a in sys.argv[1:]]; s = len(t)
AD = {1, 4}; VH = {2, 3}
keep = []
for v in itertools.product(range(5), repeat=s):
    nb = [k for k in range(s) if v[k] != 0]
    bad = False
    if len(nb) == 2:
        k1, k2 = nb
        for j, a in ((k1, k2), (k2, k1)):
            if v[j] in VH and v[a] in AD and t[j] != a:
                bad = True
    if not bad:
        keep.append(v)
n = len(keep); w = np.array([math.prod(WQ[a] for a in v) for v in keep], float); sw = np.sqrt(w)
edges = [(i, j) for i in range(n) for j in range(i + 1, n) if all(CONF[a][b] for a, b in zip(keep[i], keep[j]))]
X = cp.Variable((n, n), symmetric=True)
cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i, j in edges]
pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(sw, sw), X))), cons)
pr.solve(solver="CLARABEL")
print("t =", sys.argv[1:], "vertices", n, "theta", pr.value, "root", pr.value ** (1 / s), flush=True)
