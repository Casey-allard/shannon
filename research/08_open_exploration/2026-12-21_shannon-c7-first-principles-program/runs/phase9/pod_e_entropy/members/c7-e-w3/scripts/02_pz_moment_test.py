#!/usr/bin/env python3
"""Phase 9 (c7-e-w3): second-moment / Paley-Zygmund collision bound test.

Let a=#{i:X_i~Y_i} under q.  mu=E_q[a]=n Lambda_n, E2=E_q[a^2]=Vara+mu^2.
Since a is a nonnegative integer and a>=1 on {a>=1},
  q_x=Pr_q[a=0] <= 1 - mu^2/E2 = Vara/(Vara+mu^2)     (Paley-Zygmund).
The trivial a^2<=n a gives E2<=n mu and recovers q_x<=1-Lambda=1-E_q[a]/n.
We test the sharper empirical PZ bound against the sufficient targets
  q_x <= m_n^{1/16}                 [(17/16)L_n route]
  q_x <= exp(L_n-(2/3)n ln7)        [strong H2 floor route]
on all phase-0 window rows with Vara, plus S62/S65/H via phase-0 helpers.
Outputs outputs/02_pz_moment_test.json.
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
W1 = CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1"
sys.path.insert(0, str(W1 / "scripts"))
from entropy_lib import tensor_W, features

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
FLOOR = (2.0 / 3.0) * math.log(7.0)

with open(W1 / "outputs/inequality_tests.json") as f:
    d = json.load(f)

rows = []
for r in d["rows"]:
    if not r.get("in_window", False):
        continue
    n = r["n"]
    Lam = r["Lambda"]
    mu = n * Lam
    E2 = r["Vara"] + mu * mu
    if E2 <= 0:
        pz = None
    else:
        pz = 1.0 - mu * mu / E2
    m = r["m"]
    L = -math.log(m)
    target17 = m ** (1.0 / 16.0)
    target23 = math.exp(L - FLOOR * n)
    rows.append(dict(name=f"phase0_n{n}_s{r['s']:.4f}_{r['source'][:12]}", n=n, s=r["s"],
                     m=m, Lambda=Lam, mu=mu, E2=E2, Vara=r["Vara"], qx=r["qx"],
                     PZ_bound=pz, trivial_bound=1.0 - Lam,
                     target17=target17, target23=target23,
                     PZ_le_target17=bool(pz is not None and pz <= target17 + 1e-12),
                     trivial_le_target17=bool(1.0 - Lam <= target17 + 1e-12),
                     PZ_le_target23=bool(pz is not None and pz <= target23 + 1e-12),
                     note="phase0 candidate row"))

# add exact S62, S65, and H (at u1 and s=.6) via direct feature computation
LOW = CAMPAIGN.parents[0] / "2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"
tree = ast.parse(LOW.read_text())
vals = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id in ("S62", "S65"):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
W3 = tensor_W(0.6, 3)
extra_ps = {}
for nm in ["S62", "S65"]:
    supp = vals[nm]
    k = len(supp)
    WS = W3[np.ix_(supp, supp)]
    sol = np.linalg.solve(np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
                          np.r_[np.zeros(k), 1.0])
    p = np.zeros(343)
    p[supp] = sol[:k]
    extra_ps[nm] = p
H = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
              if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
pH = np.zeros(343)
pH[H] = 1.0 / 49.0
for nm, p, s in [("S62", extra_ps["S62"], 0.6), ("S65", extra_ps["S65"], 0.6),
                 ("H_u1", pH, U1), ("H_s.6", pH, 0.6)]:
    f = features(p, s, 3)
    n = 3
    Lam = f["Lambda"]
    mu = n * Lam
    E2 = f["Vara"] + mu * mu
    pz = 1.0 - mu * mu / E2
    m = f["m"]
    L = -math.log(m)
    target17 = m ** (1.0 / 16.0)
    target23 = math.exp(L - FLOOR * n)
    rows.append(dict(name=nm, n=n, s=s, m=m, Lambda=Lam, mu=mu, E2=E2, Vara=f["Vara"],
                     qx=f["qx"], PZ_bound=pz, trivial_bound=1.0 - Lam,
                     target17=target17, target23=target23,
                     PZ_le_target17=bool(pz <= target17 + 1e-12),
                     trivial_le_target17=bool(1.0 - Lam <= target17 + 1e-12),
                     PZ_le_target23=bool(pz <= target23 + 1e-12),
                     note="exact S62/S65 local KKT or H hyperplane"))

summary = dict(
    n_rows=len(rows),
    n_PZ_le_target17=sum(r["PZ_le_target17"] for r in rows),
    n_trivial_le_target17=sum(r["trivial_le_target17"] for r in rows),
    n_PZ_le_target23=sum(r["PZ_le_target23"] for r in rows),
    failures_PZ17=[r["name"] for r in rows if not r["PZ_le_target17"]],
    failures_trivial17=[r["name"] for r in rows if not r["trivial_le_target17"]],
    failures_PZ23=[r["name"] for r in rows if not r["PZ_le_target23"]],
    sufficient_lemma="E_q[a^2] <= mu^2/(1-m_n^{1/16}) would imply q_x<=m_n^{1/16} and hence H2>=(17/16)L_n, TRMI(1/16)",
    rows=rows,
)
with open(OUT / "02_pz_moment_test.json", "w") as f:
    json.dump(summary, f, indent=1)

print("rows", len(rows), "PZ<=target17", summary["n_PZ_le_target17"], "trivial<=target17", summary["n_trivial_le_target17"], "PZ<=target23", summary["n_PZ_le_target23"])
print("failures PZ17:", summary["failures_PZ17"])
print("failures trivial17:", summary["failures_trivial17"])
print("name                           mu      E2      qx      PZ      trivial target17 target23")
for r in rows:
    if r["name"] in ("H_u1", "H_s.6", "S62", "S65") or not r["trivial_le_target17"]:
        print("%-28s %.4f %.4f %.5f %.5f %.5f %.5f %.5f" % (
            r["name"], r["mu"], r["E2"], r["qx"], r["PZ_bound"], r["trivial_bound"], r["target17"], r["target23"]))
