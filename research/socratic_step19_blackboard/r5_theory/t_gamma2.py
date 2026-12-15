"""Seat T: second-order corner coefficient of the zone ceiling.  theta(G(T)) = 1 + c1 T + a2 T^2 + O(T^3) where
levels >= 3 only enter at O(T^3) (monotonicity + subadditivity: adding vertices of total weight w changes theta by
<= w).  (1/T) log theta(G(T)) = c1 + (a2 - c1^2/2) T + O(T^2) =: c_theta - gamma2 T + ...
Graph: one-zone plain pattern graph, levels <= 2, all-length relation (t_colour_code.build, s=1); Poisson weights
1, T, T^2/2.  Also the same for blocked s=2 (weights (T/2)^l/l!) to compare first/second order."""
import sys, math
import numpy as np, cvxpy as cp
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_colour_code import build

def theta(w, A):
    n = len(w); r = np.sqrt(w)
    X = cp.Variable((n, n), symmetric=True)
    iu = np.argwhere(np.triu(A, 1))
    cons = [X >> 0, cp.trace(X) == 1, X[iu[:, 0], iu[:, 1]] == 0]
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(r, r), X))), cons); p.solve(solver=cp.CLARABEL)
    return p.value

c1 = 4 - 2 * math.sqrt(2)
lv, A, names = build(1, 2)
Ts = [0.005, 0.01, 0.02, 0.04]
vals = []
for T in Ts:
    w = np.array([T ** l / math.factorial(l) for l in lv])
    th = theta(w, A)
    vals.append(th)
    print(f"plain T={T}: (theta-1)/T = {(th-1)/T:.7f}; (theta-1-c1 T)/T^2 = {(th-1-c1*T)/T**2:.5f}; (1/T)log theta = {math.log(th)/T:.7f}", flush=True)
a2 = np.polyfit(Ts, [(v - 1 - c1 * T) / T ** 2 for v, T in zip(vals, Ts)], 1)[1]
print(f"plain: a2 ~ {a2:.5f}; c1^2/2 = {c1**2/2:.5f}; gamma2 = c1^2/2 - a2 ~ {c1**2/2 - a2:.5f}")
