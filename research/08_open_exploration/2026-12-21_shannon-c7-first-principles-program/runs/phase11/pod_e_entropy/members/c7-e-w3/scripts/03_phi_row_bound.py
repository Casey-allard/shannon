#!/usr/bin/env python3
"""Phase 11 (c7-e-w3): test the stronger row-symbol bound phi_s.

Each row K_x has diagonal r_x=p_x/m and off-diagonal atoms K_xy<=s (a>=1).
Minimising entropy of a distribution with one atom r and all other atoms <=s
gives phi_s(r)=h_bin(r) if r>=1-s, else -r ln r - s ln s -(1-r-s)ln(1-r-s)
(because 1-r<=1<2s on the window s>1/2, at most two off atoms are needed).
Then H(Y|X)>=sum p_x phi_s(r_x)>=sum p_x h_bin(r_x).
We test Psi(p)=sum p_x phi_s(r_x)-n Lambda ln(1/s).
Results: phi_s revives uniform n=2,n=3 and sparse candidates, but uniform
n=4 at u1 gives Psi=-0.394651 (and HxH n6 Psi=-0.213077); so Psi>=c n is
still false on global minimizers. Outputs outputs/03_phi_row_bound.json.
"""
import ast
import json
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
sys.path.insert(0, str(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/scripts"))
from entropy_lib import tensor_W, features

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)


def hbin(t):
    if t <= 0 or t >= 1:
        return 0.0
    return -t * math.log(t) - (1 - t) * math.log(1 - t)


def phi(r, s):
    if r >= 1 - s:
        return hbin(r)
    rem = 1 - r - s
    return -r * math.log(r) - s * math.log(s) - rem * math.log(rem)


rows = []
# uniform u1 n=1..8
w = 1 + 2 * U1
Lam_u = 2 * U1 / w
for n in range(1, 9):
    r = w ** (-n)
    target = n * Lam_u * math.log(1 / U1)
    ph = phi(r, U1)
    rows.append(dict(name=f"uniform_n{n}_u1", n=n, s=U1, r=r, phi=ph, hbin=hbin(r),
                     target=target, Psi=ph - target, c=(ph - target) / n))
# H u1
rH = TH ** 3 / 49.0
targetH = 3 * 0.25474932103706677 * math.log(1 / U1)
rows.append(dict(name="H_n3_u1", n=3, s=U1, r=rH, phi=phi(rH, U1), hbin=hbin(rH),
                 target=targetH, Psi=phi(rH, U1) - targetH, c=(phi(rH, U1) - targetH) / 3))
# HxH n6
rHH = rH * rH
targetHH = 6 * 0.25474932103706677 * math.log(1 / U1)
rows.append(dict(name="HxH_n6_u1", n=6, s=U1, r=rHH, phi=phi(rHH, U1), hbin=hbin(rHH),
                 target=targetHH, Psi=phi(rHH, U1) - targetHH, c=(phi(rHH, U1) - targetHH) / 6))

# nonuniform points
LOW = CAMPAIGN.parents[0] / "2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"
tree = ast.parse(LOW.read_text())
vals = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id in ("S62", "S65", "S87", "N87"):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
pstar = np.zeros(343)
for i, ni in zip(vals["S87"], vals["N87"]):
    pstar[i] = ni / 623985576.0
pS = {}
W3 = tensor_W(0.6, 3)
for nm in ["S62", "S65"]:
    supp = vals[nm]; k = len(supp); WS = W3[np.ix_(supp, supp)]
    sol = np.linalg.solve(np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
                          np.r_[np.zeros(k), 1.0])
    p = np.zeros(343); p[supp] = sol[:k]; pS[nm] = p
Hidx = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                 if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
pH = np.zeros(343); pH[Hidx] = 1 / 49.0
for nm, p, s in [("H_s.6", pH, 0.6), ("S62", pS["S62"], 0.6), ("S65", pS["S65"], 0.6),
                 ("pstar", pstar, 0.6)]:
    n = 3
    f = features(p, s, n)
    m = f["m"]; r = p / m
    # p uniform on H for H_s.6; others p arrays
    mask = p > 0
    phis = np.array([phi(x, s) for x in r[mask]])
    ph = float(np.sum(p[mask] * phis))
    target = n * f["Lambda"] * math.log(1 / s)
    rows.append(dict(name=nm, n=n, s=s, r_min=float(r.min()), r_max=float(r.max()),
                     phi=ph, hbin=float(np.sum(p[mask] * np.array([hbin(x) for x in r[mask]]))),
                     target=target, Psi=ph - target, c=(ph - target) / n))
for r in rows:
    print(r["name"], "phi", round(r["phi"], 6), "target", round(r["target"], 6),
          "Psi", round(r["Psi"], 6), "c", round(r["c"], 6))
out = dict(phi_formula="phi_s(r)=h_bin(r) if r>=1-s else -rln r -sln s -(1-r-s)ln(1-r-s)",
           rows=rows,
           verdict="phi_s strengthens M_bin and revives uniform n2,n3; uniform n4 u1 Psi=-0.394651<0 and HxH n6 Psi=-0.213077<0 => Psi>=c n still false on global minimizers")
with open(OUT / "03_phi_row_bound.json", "w") as f:
    json.dump(out, f, indent=1)
