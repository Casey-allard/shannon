"""Lead check of R3 theorist: f_theta(K)=theta_w(C5[K,1,1,1,K])-(K+1) -> 3-2sqrt2,
and alpha_w of C5[6,1,1,1,6]^m for m=2,3 (cube root vs square root)."""
import itertools, numpy as np, cvxpy as cp
from ortools.sat.python import cp_model
adj = lambda a, b: a != b and (a - b) % 5 in (1, 4)
def theta_w(w):
    n = 5; X = cp.Variable((n, n), PSD=True); s = np.sqrt(np.outer(w, w))
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(s, X))),
                    [cp.trace(X) == 1] + [X[i, j] == 0 for i in range(n) for j in range(n) if adj(i, j)])
    return pr.solve(solver=cp.CLARABEL)
def alpha_w(w, m):
    V = list(itertools.product(range(5), repeat=m)); W = [int(np.prod([w[c] for c in v])) for v in V]
    md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in V]
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            if all(a == b or adj(a, b) for a, b in zip(V[i], V[j])): md.Add(x[i] + x[j] <= 1)
    md.Maximize(sum(a * b for a, b in zip(W, x)))
    s = cp_model.CpSolver(); s.parameters.num_workers = 8; s.parameters.max_time_in_seconds = 600
    st = s.Solve(md); return int(s.ObjectiveValue()), st == cp_model.OPTIMAL
for K in (2, 6, 10, 100, 1000, 10000):
    print("K", K, "f_theta %.6f" % (theta_w([K, 1, 1, 1, K]) - (K + 1)))
print("3-2sqrt2 = %.6f" % (3 - 2 * 2 ** 0.5))
w = [6, 1, 1, 1, 6]
for m in (2, 3):
    a, o = alpha_w(w, m); print("C5[6,1,1,1,6] m", m, "alpha_w", a, "opt", o, "root %.4f" % a ** (1 / m))
print("theta_w %.4f" % theta_w(w))
