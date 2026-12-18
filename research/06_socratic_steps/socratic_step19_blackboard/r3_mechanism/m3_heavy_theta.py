"""r3 m3: theta_w(C5;[K,1,1,1,K]) - (K+1) for growing K (CLARABEL and SCS) vs 3-2sqrt2."""
import numpy as np, cvxpy as cp
def th(w, solver):
    n = 5; B = cp.Variable((n, n), symmetric=True); s = np.sqrt(np.array(w, float))
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(s, s), B))),
                   [B >> 0, cp.trace(B) == 1] + [B[i, (i + 1) % 5] == 0 for i in range(5)])
    p.solve(solver=solver); return p.value
for K in [1, 2, 3, 6, 10, 30, 100, 1000, 10000]:
    a, b = th([K, 1, 1, 1, K], "CLARABEL"), th([K, 1, 1, 1, K], "SCS")
    print(f"K={K:6d} f_theta={a-(K+1):.6f} (SCS {b-(K+1):.6f})  3-2sqrt2={3-2*np.sqrt(2):.6f}")
