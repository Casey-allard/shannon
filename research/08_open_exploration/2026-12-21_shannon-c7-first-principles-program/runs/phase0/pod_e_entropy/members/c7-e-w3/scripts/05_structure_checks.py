#!/usr/bin/env python3
"""Track M (c7-e-w3): independent structural checks for the README claims.

  * d=2 discrete convexity follows from the recorded non-DNN bound 10.4341959791
    (threshold sqrt(10)*vartheta = 10.4913848938).
  * DNN tightness identity <X_Lov,L>=<X_Lov,Q>=1 (theta SDP solved with CLARABEL),
    and hence <X_Lov^{ox d}, M_{d,k}> = 1 for several (d,k).
  * alpha_6 thresholds implied by discrete convexity at d=6:
    >= 1111.73 (trivial Psi_{6,4}<=vartheta^6) and >= 1120.57 (K2-cover
    Psi_{6,4}<=1323), both > Lean record 1109.
  * convexity flags of the d<=6 lower-bound proxies from output 02.
"""
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
REC = {}

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

# 1) d=2 convexity
thr = math.sqrt(10.0) * TH
REC["d2_convexity"] = dict(threshold=thr, recorded_upper_2_1=10.434195979101121,
                           holds=10.434195979101121 < thr)
assert REC["d2_convexity"]["holds"]

# 2) DNN tightness
import numpy as np

q = 7
A = np.zeros((q, q))
for i in range(q):
    A[i, (i + 1) % q] = 1
    A[i, (i - 1) % q] = 1
L = np.eye(q) + U1 * A
Q = np.eye(q) + A
import cvxpy as cp

X = cp.Variable((q, q), symmetric=True)
cons = [X >> 0, cp.trace(X) == 1]
for i in range(q):
    for j in range(i + 1, q):
        if A[i, j] == 1:
            cons.append(X[i, j] == 0)
prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
prob.solve(solver="CLARABEL")
Xv = X.value
REC["theta_sdp"] = prob.value
REC["X_min_eig"] = float(np.linalg.eigvalsh(Xv).min())
REC["X_L"] = float(np.sum(L * Xv))
REC["X_Q"] = float(np.sum(Q * Xv))
assert abs(prob.value - TH) < 1e-6 and REC["X_min_eig"] > -1e-7
assert abs(REC["X_L"] - 1) < 1e-6 and abs(REC["X_Q"] - 1) < 1e-6
# <X_Lov^{ox d}, M_{d,k}> = (X_L)^(d-k) * (X_Q)^k ~ 1
dnn = {}
for d in range(1, 5):
    for k in range(d + 1):
        val = (REC["X_L"] ** (d - k)) * (REC["X_Q"] ** k)
        dnn[f"({d},{k})"] = val
        assert abs(val - 1) < 1e-4
REC["dnn_identity_values"] = dnn

# 3) alpha_6 thresholds from (L)
psi65 = 367.0 * TH
a_triv = psi65 ** 2 / (TH ** 6)
a_k2 = psi65 ** 2 / 1323.0
REC["alpha6_thresholds"] = dict(psi65_lower=psi65, trivial_ub=TH ** 6, k2_ub=1323.0,
                                alpha6_needed_trivial=a_triv, alpha6_needed_k2=a_k2,
                                lean_record=1109)
assert a_triv > 1109 and a_k2 > 1109
# best local proxy threshold
psi64 = 1221.590780813
REC["alpha6_thresholds"]["proxy_needed"] = psi65 ** 2 / psi64

# 4) convexity flags from output 02 (if present)
p02 = os.path.join(OUT, "02_c7_mixed_lab.json")
if os.path.exists(p02):
    with open(p02) as f:
        j = json.load(f)
    REC["proxy_convexity"] = {d: j["convexity_proxy"][d]["convex"] for d in j["convexity_proxy"]}
    assert all(REC["proxy_convexity"][str(d)] for d in [2, 3, 4, 5])
    assert not REC["proxy_convexity"]["6"]

with open(os.path.join(OUT, "05_structure_checks.json"), "w") as f:
    json.dump(REC, f, indent=1)
print(json.dumps({k: REC[k] for k in ["d2_convexity", "theta_sdp", "X_L", "X_Q", "alpha6_thresholds", "proxy_convexity"] if k in REC}, indent=1))
print("structure checks OK")
