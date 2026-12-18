"""Seat C diagnostic (NUMERICAL, not a certificate): Lovasz theta of the top-K (by weight) induced subgraph of the
zone graph S_m (levels <= L, incl. tails), to see how much room a top-K restricted 2-zone search has.
theta_w(G) = max sum_ij sqrt(w_i w_j) X_ij, tr X = 1, X_ij = 0 on edges, X psd.  rate cap = theta^(1/m)."""
import sys, math, pickle, numpy as np, cvxpy as cp
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from s5_hier import level1
L, m = int(sys.argv[1]), int(sys.argv[2]); Ks = [int(x) for x in sys.argv[3].split(",")]
G = level1(L, m)
fw = np.array([float(x) for x in G["w"]]); o = np.argsort(-fw)
B = fw[o[0]]
for K in Ks:
    idx = o[:K]
    w = fw[idx] / B
    A = G["F"][np.ix_(idx, idx)].copy(); np.fill_diagonal(A, False)
    n = len(idx); s = np.sqrt(w)
    X = cp.Variable((n, n), PSD=True)
    cons = [cp.trace(X) == 1] + [X[i, j] == 0 for i, j in np.argwhere(np.triu(A, 1))]
    pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(s, s), X))), cons)
    pr.solve(solver=cp.CLARABEL)
    th = pr.value
    print(f"L={L} m={m} K={K}: theta_rel={th:.8f}  rate cap {math.exp((math.log(th) + math.log(B)) / m):.6f}", flush=True)
