"""Closed-form pattern-code rates for P_K = C5[K,1,1,1,K] vs f_theta(K).
Code Pi_5 (patterns B|a|D, D|h|B, D|v|B|v|D, D|v|D|h|B|v|B, B|v|B|a|D|v|B|a|D,
D|v|D|v|B|v|D|h|B, plus one V-only all-B pattern at every level >= 5):
  alpha_w(P_K^m) >= (K+1)^m - K^m + m K^(m-1) + C(m,4) K^(m-4).
Code Pi_1 (tournament + V-words): (K+1)^m - K^m + m K^(m-1).
Poisson limit c(T) = log(e^T - 1 + T + T^4/24)/T.
"""
import math
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize_scalar


def theta_w(w):
    X = cp.Variable((5, 5), PSD=True)
    r = np.sqrt(np.array(w, float))
    cons = [cp.trace(X) == 1] + [X[i, (i + 1) % 5] == 0 for i in range(5)]
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(r, r), X))), cons)
    p.solve(solver=cp.CLARABEL)
    return p.value


def best_rate(K, extra4=True, mmax=None):
    best = (0, 0)
    for m in range(1, mmax or max(12, 6 * K)):
        a = (K + 1) ** m - K ** m + m * K ** (m - 1) + (math.comb(m, 4) * K ** (m - 4) if (extra4 and m >= 4) else 0)
        r = math.exp(math.log(a) / m)
        if r > best[0]:
            best = (r, m)
    return best


if __name__ == "__main__":
    for name, f in [("Pi_1", lambda T: math.log(math.exp(T) - 1 + T) / T),
                    ("Pi_5", lambda T: math.log(math.exp(T) - 1 + T + T ** 4 / 24) / T)]:
        res = minimize_scalar(lambda T: -f(T), bounds=(0.3, 6), method="bounded", options={"xatol": 1e-10})
        print(f"{name}: Poisson c = {-res.fun:.6f} at T = {res.x:.4f}   (theta: 4-2sqrt2 = {4 - 2 * math.sqrt(2):.6f})")
    print("K  f_theta(K)  Pi_1 excess(m)  Pi_5 excess(m)  share of f_theta")
    for K in [2, 3, 6, 10, 20, 50, 100, 300]:
        ft = theta_w([K, 1, 1, 1, K]) - (K + 1)
        r1, m1 = best_rate(K, False)
        r5, m5 = best_rate(K, True)
        print(f"{K:4d} {ft:.6f}  {r1 - K - 1:.6f}({m1})  {r5 - K - 1:.6f}({m5})  {(r5 - K - 1) / ft:.3f}")
