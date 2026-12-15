"""r3 c09: weighted theta of a weighted 5-cycle and its induced letter distribution (Marton-type)."""
import sys, numpy as np, cvxpy as cp
w = np.array([float(t) for t in (sys.argv[1] if len(sys.argv) > 1 else "359,19,8,8,348").split(",")])
n = 5; s = np.sqrt(w)
X = cp.Variable((n, n), PSD=True)
cons = [cp.trace(X) == 1] + [X[i, (i + 1) % n] == 0 for i in range(n)]
prob = cp.Problem(cp.Maximize(s @ X @ s), cons); prob.solve(solver=cp.CLARABEL)
Xv = X.value; th = prob.value
p = s * (Xv @ s) / th
print("theta_w", th, "type p", np.round(p, 6), "sum", p.sum())
H = -sum(pi * np.log(pi) for pi in p if pi > 1e-12)
print("sum p log w", float(p @ np.log(w)), "H(p)", H, "log theta - sum p log w", np.log(th) - float(p @ np.log(w)))
