"""Seat C diagnostic (NUMERICAL): theta-SDP marginals c_i = s_i sum_j s_j X_ij on the top-K subgraph of S_m."""
import sys, math, numpy as np, cvxpy as cp
sys.path.insert(0, "/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/r5_constructor")
from s5_hier import level1
L, m, K = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
G = level1(L, m)
fw = np.array([float(x) for x in G["w"]]); o = np.argsort(-fw); B = fw[o[0]]
idx = o[:K]; w = fw[idx] / B; s = np.sqrt(w); n = K
A = G["F"][np.ix_(idx, idx)].copy(); np.fill_diagonal(A, False)
X = cp.Variable((n, n), PSD=True)
cons = [cp.trace(X) == 1] + [X[i, j] == 0 for i, j in np.argwhere(np.triu(A, 1))]
pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(s, s), X))), cons); pr.solve(solver=cp.CLARABEL)
Xv = X.value; th = pr.value
c = s * (Xv @ s)
S1 = set(G["S1"])
print(f"theta_rel={th:.6f}")
for r, i in enumerate(idx):
    print(f"{r:3d} {G['labels'][i][0]:22s} w={w[r]:.5f} theta-share={c[r]:.5f} ratio={c[r]/w[r]:.3f} {'S1' if i in S1 else ''}")
import json
with open(f"thshare_L{L}_m{m}_K{K}.json", "w") as fh:
    json.dump({"theta_rel": th, "share": {G["labels"][i][0]: float(c[r]) for r, i in enumerate(idx)}}, fh)
