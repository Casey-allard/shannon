#!/usr/bin/env python3
"""Phase 1 (c7-e-w3): exhaustive n=1, s=3/5 first-order KKT support scan.

Shows TRMI(1/8) and EOH(9/20,1/2) hold at all n=1 first-order KKT points
(including saddles); at n=3 S62/S65 are local KKT where EOH fails and TRMI holds.
Outputs outputs/03_n1_kkt_scan.json.
"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
S = 0.6
W = np.eye(7) + S * np.array([[0, 1, 0, 0, 0, 0, 1],
                              [1, 0, 1, 0, 0, 0, 0],
                              [0, 1, 0, 1, 0, 0, 0],
                              [0, 0, 1, 0, 1, 0, 0],
                              [0, 0, 0, 1, 0, 1, 0],
                              [0, 0, 0, 0, 1, 0, 1],
                              [1, 0, 0, 0, 0, 1, 0]], float)
A = W - np.eye(7)

res = []
for mask in range(1, 128):
    supp = [i for i in range(7) if (mask >> i) & 1]
    k = len(supp)
    WS = W[np.ix_(supp, supp)]
    try:
        sol = np.linalg.solve(
            np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
            np.r_[np.zeros(k), 1.0])
    except np.linalg.LinAlgError:
        continue
    pS, m = sol[:k], sol[k]
    if np.min(pS) < -1e-10 or m <= 0:
        continue
    p = np.zeros(7)
    p[supp] = pS
    g = W @ p
    if np.min(g - m) < -1e-9:
        continue
    # local second-order tangent eigenvalue
    U = np.linalg.svd(np.ones((1, k)))[2][1:].T
    eig_tan = float(np.linalg.eigvalsh(U.T @ WS @ U).min()) if k > 1 else float("inf")
    c = float(np.sum(p * p))
    qx = c / m
    eta = 1.0 - qx
    Ea = float(np.sum(p[:, None] * p[None, :] * A) / m)
    Lam = Ea  # n=1
    H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
    Delta = H + math.log(m)
    Iq = Lam * math.log(S) - math.log(m)
    trmi = Delta / Iq if Iq > 0 else float("inf")
    eoh = Delta / math.sqrt(Lam) if Lam > 0 else float("inf")
    res.append(dict(mask=mask, support=sorted(supp), support_size=k, m=m,
                    min_weight=float(np.min(pS)), eig_tan_min=eig_tan,
                    second_order_local=bool(eig_tan >= -1e-9),
                    Delta=Delta, Lambda=Lam, Iq=Iq, qx=qx,
                    TRMI_ratio=trmi, EOH_ratio=eoh,
                    TRMI_1_8_holds=trmi >= 0.125, EOH_holds=eoh >= 0.45))

out = dict(
    n=1, s=S, num_first_order_KKT=len(res),
    num_second_order_local=sum(1 for r in res if r["second_order_local"]),
    min_TRMI_ratio=min(r["TRMI_ratio"] for r in res),
    min_TRMI_ratio_second_order=min(r["TRMI_ratio"] for r in res if r["second_order_local"]),
    min_EOH_ratio=min(r["EOH_ratio"] for r in res),
    all_KKT_TRMI_hold=all(r["TRMI_1_8_holds"] for r in res),
    all_KKT_EOH_hold=all(r["EOH_holds"] for r in res),
    points=res,
)
with open(OUT / "03_n1_kkt_scan.json", "w") as f:
    json.dump(out, f, indent=1)
print("n=1 s=3/5 KKT points:", out["num_first_order_KKT"], "second-order local:", out["num_second_order_local"],
      "min TRMI ratio:", out["min_TRMI_ratio"], "min EOH ratio:", out["min_EOH_ratio"],
      "all TRMI:", out["all_KKT_TRMI_hold"], "all EOH:", out["all_KKT_EOH_hold"])
