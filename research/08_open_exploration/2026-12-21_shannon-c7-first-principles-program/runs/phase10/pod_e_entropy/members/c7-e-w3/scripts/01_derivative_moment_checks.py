#!/usr/bin/env python3
"""Phase 10 (c7-e-w3): derivative/moment structure of a under q.

For fixed p, m_p(s)=p^T W_s^{ox n}p=sum_a c_a s^a with c_a>=0,
c_a=sum_{x,y:a(x,y)=a}p_xp_y.  Under q, the a-distribution is
w_a=c_a s^a/m_p(s); q_x=w_0=c_0/m; E_q[a]=s m_p'/m; E_q[a^2]=E_q[a]+s^2 m_p''/m.
We record w_a, E[a], E[a^2], Var and compare PZ bound 1-mu^2/E2 with q_x.
H hyperplane has a in {0,3} (two-point extremal), giving PZ equality q_x=1-Lambda.
Outputs outputs/01_derivative_moment_checks.json.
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
from entropy_lib import tensor_W, adj_count_matrix

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
LOW = CAMPAIGN.parents[0] / "2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"

# points
su = U1
den = 5.0 - su - su * su
a = 1.0 / den; b = (1.0 - su) / den; c = (1.0 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
row = [r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]
p2 = np.array(row["p"], dtype=float); p2 /= p2.sum()
Hidx = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                 if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
pH = np.zeros(343); pH[Hidx] = 1.0 / 49.0
tree = ast.parse(LOW.read_text())
vals = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        if node.targets[0].id in ("S62", "S65", "S87", "N87"):
            vals[node.targets[0].id] = ast.literal_eval(node.value)
pstar = np.zeros(343)
for i, ni in zip(vals["S87"], vals["N87"]):
    pstar[i] = ni / 623985576.0
W3 = tensor_W(0.6, 3)


def support_point(supp):
    k = len(supp)
    WS = W3[np.ix_(supp, supp)]
    sol = np.linalg.solve(np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
                          np.r_[np.zeros(k), 1.0])
    p = np.zeros(343); p[supp] = sol[:k]
    return p


pS62 = support_point(vals["S62"])
pS65 = support_point(vals["S65"])

cases = [("p1_n1", p1, U1, 1), ("p2_n2", p2, U1, 2), ("H_n3_u1", pH, U1, 3),
         ("H_n3_s.6", pH, 0.6, 3), ("S62", pS62, 0.6, 3), ("S65", pS65, 0.6, 3),
         ("pstar", pstar, 0.6, 3)]

rows = []
for nm, p, s, n in cases:
    W = tensor_W(s, n)
    A = adj_count_matrix(n).astype(float)
    m = float(p @ (W @ p))
    c_a = np.zeros(n + 1)
    # sum p_x p_y over pairs with a value
    for aval in range(n + 1):
        mask = (A == aval) & (W > 0)
        c_a[aval] = float(np.sum(np.outer(p, p)[mask]))
    # check polynomial
    m_poly = sum(c_a[aval] * s ** aval for aval in range(n + 1))
    w = np.array([c_a[aval] * s ** aval / m for aval in range(n + 1)])
    Ea = float(np.dot(np.arange(n + 1), w))
    Ea2 = float(np.dot(np.arange(n + 1) ** 2, w))
    qx_poly = w[0]
    qx = float((p @ p) / m)
    PZ = 1.0 - Ea * Ea / Ea2 if Ea2 > 0 else None
    rows.append(dict(name=nm, n=n, s=s, m=m, m_poly=m_poly, poly_residual=abs(m - m_poly),
                     c_a=[float(x) for x in c_a], w_a=[float(x) for x in w],
                     support_a=[int(i) for i in range(n + 1) if w[i] > 1e-12],
                     Ea=Ea, Ea2=Ea2, Var=Ea2 - Ea * Ea,
                     qx=qx, qx_from_w0=qx_poly, qx_residual=abs(qx - qx_poly),
                     Lambda=Ea / n, PZ_bound=PZ,
                     PZ_minus_qx=(PZ - qx) if PZ is not None else None,
                     PZ_equality=bool(PZ is not None and abs(PZ - qx) < 1e-10)))
    print(nm, "a-support", rows[-1]["support_a"], "w", [round(float(x), 6) for x in w],
          "Ea %.4f Ea2 %.4f qx %.5f PZ %.5f res %.1e" % (Ea, Ea2, qx, PZ, rows[-1]["poly_residual"]))

out = dict(identities=dict(m_poly="m_p(s)=sum_a c_a s^a, c_a>=0",
                           w_a="w_a=c_a s^a/m_p(s), q_x=w_0=c_0/m",
                           Ea="E_q[a]=s m_p'/m",
                           Ea2="E_q[a^2]=s m_p'/m + s^2 m_p''/m = E[a]+s^2 m_p''/m"),
           rows=rows, H_offdiag_only_a_n="H hyperplane q distribution has a in {0,n} at both u1 and s=.6; w_0=qx=1-Lambda, PZ equality")
with open(OUT / "01_derivative_moment_checks.json", "w") as f:
    json.dump(out, f, indent=1)
