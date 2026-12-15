"""Seat T: weighted theta of C5[K,1,1,1,K] and of P*: optimal primal X, entrywise sign, Marton type.
theta_w = max sum_ij r_i r_j X_ij, tr X = 1, X_ij = 0 on edges (cyclic B,A,V,H,D), X psd, r = sqrt(w).
Type: p_i = r_i (X r)_i / theta  (= w_i d log theta / d w_i).
"""
import numpy as np, cvxpy as cp

def solve(w):
    r = np.sqrt(np.array(w, float)); n = 5
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, (i + 1) % 5] == 0 for i in range(5)]
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(r, r), X))), cons)
    p.solve(solver=cp.CLARABEL)
    Xv = X.value
    th = p.value
    typ = r * (Xv @ r) / th
    return th, Xv, typ

for K in [2, 6, 10, 100, 1000, 10000]:
    th, X, typ = solve([K, 1, 1, 1, K])
    neg = X.min()
    print(f"K={K:6d} theta={th:.9f} f=theta-(K+1)={th-K-1:.9f} minX={neg:.3e} type(B,A,V,H,D)={np.round(typ,6)} "
          f"K*light={K*(typ[1]+typ[2]+typ[3]):.6f} light-subtype={np.round(typ[1:4]/typ[1:4].sum(),6)}")
th, X, typ = solve([359, 19, 8, 8, 348])
print(f"P*: theta={th:.9f} minX={X.min():.3e} type={np.round(typ,6)}")
print(np.round(X / X.max(), 6))
print("4-2sqrt2 =", 4 - 2 * np.sqrt(2))
