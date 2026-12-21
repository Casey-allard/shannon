"""Independent check of lambda(C5,P)=min_{x in TH(C5)} -sum P_i log x_i
via the Gram/orthonormal-representation SDP (handle 0 + 5 vertex vectors).

TH(C5): G (6x6) PSD, G00=1, G_{i+1,i+1}=1, G_{i+1,j+1}=0 for nonedges (distance 2),
x_i = G_{0,i+1}^2 (sign of handle inner products fixed nonnegative wlog).
Minimize -sum P_i log x_i = -2 sum P_i log y_i.

Pinned: CUDA_VISIBLE_DEVICES="" python3.15 -B -W error.
"""
import json
import math
import os

import cvxpy as cp
import numpy as np

OUT = os.path.join(os.path.dirname(__file__), "..", "outputs", "lead_lambda_c5.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)

nonedges = [(i, j) for i in range(5) for j in range(i + 1, 5) if (j - i) % 5 not in (1, 4)]
P_star = np.array([0.7009033385, 0.0131837240, 0.0102275579, 0.0084503708, 0.2672350087])

res = {}
for name, P in (("uniform", np.ones(5) / 5.0), ("Pstar", P_star)):
    G = cp.Variable((6, 6), PSD=True)
    cons = (
        [G[0, 0] == 1]
        + [G[i + 1, i + 1] == 1 for i in range(5)]
        + [G[i + 1, j + 1] == 0 for i, j in nonedges]
        + [G[0, i + 1] >= 1e-9 for i in range(5)]
    )
    obj = -2.0 * sum(P[i] * cp.log(G[0, i + 1]) for i in range(5))
    prob = cp.Problem(cp.Minimize(obj), cons)
    prob.solve(solver=cp.CLARABEL)
    y = np.array([G.value[0, i + 1] for i in range(5)], dtype=float)
    x = y * y
    lam = float(-np.sum(P * np.log(x)))
    res[name] = {
        "status": prob.status,
        "lambda": lam,
        "x_on_theta_body": x.tolist(),
        "residual_PSD_min_eig": float(np.linalg.eigvalsh(G.value)[0]),
    }

res["log_sqrt5"] = math.log(math.sqrt(5.0))
res["record_lambda_Pstar"] = 0.141752247105
assert abs(res["uniform"]["lambda"] - res["log_sqrt5"]) < 1e-7
assert abs(res["Pstar"]["lambda"] - res["record_lambda_Pstar"]) < 1e-7
with open(OUT, "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps(res, indent=2))
