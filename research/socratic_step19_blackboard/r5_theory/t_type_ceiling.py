"""Seat T: Marton type-restricted ceiling.  log theta(G,P) = min_u [log theta_u(G) - sum P log u] (Legendre dual of
Marton's log theta_w = max_P [sum P log w + log theta(G,P)]).  Codes whose letter type is P have rate at most
exp(sum P log w + log theta(G,P)) asymptotically [Marton: C(G,P) <= log theta(G,P)].  Applied to a code's type."""
import sys, math
import numpy as np, cvxpy as cp
from scipy.optimize import minimize
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from t_verify_words import base

def theta(u, N):
    k = len(u); r = np.sqrt(u)
    X = cp.Variable((k, k), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, j] == 0 for i in range(k) for j in range(i + 1, k) if N[i, j]]
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(r, r), X))), cons); p.solve(solver=cp.CLARABEL)
    return p.value

def type_ceiling(bname, P):
    let, w, N = base(bname)
    P = np.array(P, float); P = P / P.sum()
    f = lambda z: math.log(theta(np.exp(z), N)) - float(P @ z)
    z0 = np.log(np.array(w, float))
    res = minimize(f, z0, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-9, fatol=1e-12))
    logthP = res.fun
    return math.exp(float(P @ np.log(np.array(w, float))) + logthP), math.exp(logthP)

if __name__ == "__main__":
    bname = sys.argv[1]
    for arg in sys.argv[2:]:
        P = [float(x) for x in arg.split(",")]
        c, thP = type_ceiling(bname, P)
        print(f"type {arg}: ceiling for codes of this type = {c:.6f}  (theta(G,P) = {thP:.6f})")
