"""Lead check of Theorem D2 numbers: weighted pentagon P* = C5[359,19,8,8,348]
(order B-A-V-H-D around the cycle; D blob = D(26) + N(322)).
theta_w via CVXPY/CLARABEL and SCS (two solvers), exact alpha_w of P*^m (m<=3) via CP-SAT."""
import itertools, numpy as np, cvxpy as cp
from ortools.sat.python import cp_model
w = [359, 19, 8, 8, 348]
adj = lambda a, b: a != b and (a - b) % 5 in (1, 4)
def theta_w(w):
    n = len(w); X = cp.Variable((n, n), PSD=True); s = np.sqrt(np.outer(w, w))
    cons = [cp.trace(X) == 1] + [X[i, j] == 0 for i in range(n) for j in range(n) if adj(i, j)]
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(s, X))), cons)
    return pr.solve(solver=cp.CLARABEL), pr.solve(solver=cp.SCS, eps=1e-9)
def alpha_w(m):
    V = list(itertools.product(range(5), repeat=m))
    W = [int(np.prod([w[c] for c in v])) for v in V]
    md = cp_model.CpModel(); x = [md.NewBoolVar("") for _ in V]
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            if all(a == b or adj(a, b) for a, b in zip(V[i], V[j])): md.Add(x[i] + x[j] <= 1)
    md.Maximize(sum(Wi * xi for Wi, xi in zip(W, x)))
    s = cp_model.CpSolver(); s.parameters.num_workers = 8; s.parameters.max_time_in_seconds = 1200
    st = s.Solve(md)
    return int(s.ObjectiveValue()), int(s.BestObjectiveBound()), st == cp_model.OPTIMAL
t = theta_w(w); print("theta_w(P*) CLARABEL %.7f SCS %.7f" % t, "rate^(1/5) %.9f" % t[0] ** 0.2)
for m in (1, 2, 3):
    a, b, opt = alpha_w(m); print("m", m, "alpha_w", a, "bound", b, "opt", opt, "rate %.6f" % a ** (1 / m), "frac of theta %.6f" % (a ** (1 / m) / t[0]))
print("target 367.549380 / theta =", 367.549380 / t[0])
