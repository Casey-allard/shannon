"""Seat T: cheap LOWER bounds on the zone ceiling c(m) = theta(G_m)^(1/m) for P* and H6:
theta(G_m) >= theta of any induced subgraph.  Induced pentagon: Bbar - B|a|D - B|v|B - D|h|B - Dbar (P*).
(Bbar = all-B zone, Dbar = all-D zone.)  Non-adjacency checks are first-principles (see r5_theory.md)."""
import numpy as np, cvxpy as cp
from math import comb

def h(vals, n):
    dp = [1] + [0] * n
    for v in vals:
        for k in range(1, n + 1):
            dp[k] += v * dp[k - 1]
    return dp[n]

def theta5(w):
    r = np.sqrt(np.array(w, float) / max(w))
    X = cp.Variable((5, 5), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1] + [X[i, (i + 1) % 5] == 0 for i in range(5)]
    p = cp.Problem(cp.Maximize(cp.sum(cp.multiply(np.outer(r, r), X))), cons); p.solve(solver=cp.CLARABEL)
    return p.value * max(w)

TARGET = 3.2588407547461085 ** 5
print("target", TARGET)
for m in list(range(1, 13)) + [14, 16, 20, 24, 32]:
    wB, wD = 359 ** m, 348 ** m
    wa = 19 * h([359, 348], m - 1)          # B|a|D
    wv = 8 * m * 359 ** (m - 1)             # B|v|B
    wh = 8 * h([348, 359], m - 1)           # D|h|B
    th = theta5([wB, wa, wv, wh, wD])
    print(f"m={m:2d}  pentagon LB on c(m): {th ** (1/m):.6f}  {'ABOVE' if th ** (1/m) > TARGET else 'below'} target")
