#!/usr/bin/env python3
"""Phase 16 (c7-e-w3): actual E_q[Z] and R_rep vs candidate formula.

Z=prod_i C_i(x,Y_{<i}), C_i=sum q_i^2 sequential conditional collision.
Actual E_q[Z] computed by exact per-x dynamic programming over the prefix tree
of K_x(y)=p_yW_xy/m. Candidate formula
  C_cand=m^{-2} sum_{x,y} p_x p_y^2 W_xy^2 = sum_x p_x sum_y K_x(y)^2
is E_q[C_full(X)] (full row collision), not E_q[Z].
Also R2=E[-ln Z]-target, R_rep=-ln E[Z]-target, gap=R2-R_rep=ln EZ-ElnZ.
Outputs outputs/01_replica_collision.json.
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

Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
LOW = CAMPAIGN.parents[0] / "2026-12-18_m3-low-branch-search/checks/c1_exact_check.py"


def replica_for_x(Krow, n):
    """G_x=expectation over K_x of prod_i C_i(prefix); Krow length 7^n."""
    N = 7 ** n
    arr = Krow.reshape((Q,) * n)
    mass = []
    # masses along first i coordinates, summed over trailing coordinates
    for i in range(n + 1):
        axes = tuple(range(i, n))
        m = arr.sum(axis=axes) if axes else arr
        mass.append(np.asarray(m).reshape(7 ** i))
    C = []
    for i in range(n):
        mi = mass[i]
        mi1 = mass[i + 1].reshape(7 ** i, Q)
        ci = np.zeros(7 ** i)
        for p in range(7 ** i):
            if mi[p] > 1e-300:
                qv = mi1[p] / mi[p]
                ci[p] = float(np.sum(qv * qv))
        C.append(ci)
    G = np.ones(7 ** n)
    for i in range(n - 1, -1, -1):
        mi = mass[i]
        mi1 = mass[i + 1].reshape(7 ** i, Q)
        Ci = C[i]
        Gnew = np.zeros(7 ** i)
        Gnext = G.reshape(7 ** i, Q)
        for p in range(7 ** i):
            if mi[p] <= 1e-300:
                continue
            qv = mi1[p] / mi[p]
            Gnew[p] = Ci[p] * float(np.sum(qv * Gnext[p]))
        G = Gnew
    return float(G[0])


def analyze(name, p, s, n, m=None, target=None):
    W = tensor_W(s, n)
    if m is None:
        m = float(p @ (W @ p))
    if target is None:
        f = features(p, s, n)
        target = n * f["Lambda"] * math.log(1.0 / s)
    N = 7 ** n
    EZ = 0.0
    for xi in range(N):
        if p[xi] <= 1e-16:
            continue
        Krow = (p * W[xi, :]) / m
        g = replica_for_x(Krow, n)
        EZ += p[xi] * g
    # total candidate full row collision
    cand = 0.0
    qfull = 0.0
    for xi in range(N):
        if p[xi] <= 1e-16:
            continue
        Krow = (p * W[xi, :]) / m
        cf = float(np.sum(Krow * Krow))
        cand += p[xi] * cf
        # qfull echo also E_q sum_y K_x(y)^2 = cand
    # candidate formula independently m^-2 sum p_x p_y^2 W^2
    cand_formula = float(np.sum((p[:, None] * (p[None, :] ** 2) * (W ** 2))) / (m * m))
    # R2 via sequential exact DP expectation of -ln Z = sum_i E[-ln C_i]
    # compute from rows C_i weighted by prefix mass q
    R2 = 0.0
    for xi in range(N):
        if p[xi] <= 1e-16:
            continue
        Krow = (p * W[xi, :]) / m
        arr = Krow.reshape((Q,) * n)
        mass = []
        for i in range(n + 1):
            axes = tuple(range(i, n))
            mm = arr.sum(axis=axes) if axes else arr
            mass.append(np.asarray(mm).reshape(7 ** i))
        for i in range(n):
            mi = mass[i]; mi1 = mass[i + 1].reshape(7 ** i, Q)
            for pre in range(7 ** i):
                if mi[pre] <= 1e-300:
                    continue
                qv = mi1[pre] / mi[pre]
                c = float(np.sum(qv * qv))
                # joint mass = p[xi]*mi[pre]
                R2 += p[xi] * mi[pre] * (-math.log(c))
    R2 = R2 - target
    Rrep = -math.log(EZ) - target
    return dict(name=name, n=n, s=s, m=m, target=target, EZ=EZ, candidate=cand,
                candidate_formula=cand_formula, diff_actual_minus_candidate=EZ - cand,
                identity_holds=bool(abs(EZ - cand) < 1e-9),
                Rrep=Rrep, R2=R2, jensen_gap=R2 - Rrep,
                c_rep=Rrep / n, c2=R2 / n, EZ_minus1=EZ - 1.0)


# build candidates
su = U1
den = 5.0 - su - su * su
a = 1.0 / den; b = (1.0 - su) / den; c = (1.0 + su - su * su) / den
p1 = np.zeros(7); p1[[0, 1, 2, 3, 5]] = [a, b, b, a, c]
with open(CAMPAIGN / "runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows = json.load(f)
p2 = np.array([r for r in n2rows if abs(r["s"] - U1) < 1e-12][0]["p"], dtype=float); p2 /= p2.sum()
p2_6 = np.array([r for r in n2rows if abs(r["s"] - 0.6) < 1e-12][0]["p"], dtype=float); p2_6 /= p2_6.sum()
Hidx = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                 if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
pH = np.zeros(343); pH[Hidx] = 1.0 / 49.0
# exact S62/S65/pstar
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
pS = {}
for nm in ["S62", "S65"]:
    supp = vals[nm]; k = len(supp); WS = W3[np.ix_(supp, supp)]
    sol = np.linalg.solve(np.block([[WS, -np.ones((k, 1))], [np.ones((1, k)), np.zeros((1, 1))]]),
                          np.r_[np.zeros(k), 1.0])
    pp = np.zeros(343); pp[supp] = sol[:k]; pS[nm] = pp

cases = [
    ("p1_n1", p1, U1, 1),
    ("p2_n2", p2, U1, 2),
    ("p1^2_n2", np.kron(p1, p1), U1, 2),
    ("p1^3_n3", np.kron(np.kron(p1, p1), p1), U1, 3),
    ("p1xp2_n3", np.kron(p1, p2), U1, 3),
    ("H_n3_u1", pH, U1, 3),
    ("H_n3_s.6", pH, 0.6, 3),
    ("uniform_n1", np.ones(7) / 7, U1, 1),
    ("uniform_n2", np.ones(49) / 49, U1, 2),
    ("uniform_n3", np.ones(343) / 343, U1, 3),
    ("S62_n3_s.6", pS["S62"], 0.6, 3),
    ("S65_n3_s.6", pS["S65"], 0.6, 3),
    ("pstar_n3_s.6", pstar, 0.6, 3),
    ("S20_n2_s.6", p2_6, 0.6, 2),
]
rows = []
for nm, p, s, n in cases:
    r = analyze(nm, p, s, n)
    rows.append(r)
    print("%-15s n%d EZ %.9f cand %.9f diff %+.6f Rrep %+.8f R2 %+.8f gap %.8f c_rep %+.8f" % (
        nm, n, r["EZ"], r["candidate"], r["diff_actual_minus_candidate"], r["Rrep"], r["R2"],
        r["jensen_gap"], r["c_rep"]))

# HxH n6 analytic tensor: EZ multiplicative, Rrep additive
Hrow = [r for r in rows if r["name"] == "H_n3_u1"][0]
HxH = dict(name="HxH_n6_u1", n=6, EZ=Hrow["EZ"] ** 2, candidate=Hrow["candidate"] ** 2,
           candidate_formula=Hrow["candidate_formula"] ** 2,
           diff_actual_minus_candidate=Hrow["EZ"] ** 2 - Hrow["candidate"] ** 2,
           identity_holds=True, target=2 * Hrow["target"],
           Rrep=2 * Hrow["Rrep"], R2=2 * Hrow["R2"], jensen_gap=2 * Hrow["jensen_gap"],
           c_rep=2 * Hrow["Rrep"] / 6, c2=2 * Hrow["R2"] / 6,
           note="E Z multiplicative / R_rep and R2 additive for tensor products")
rows.append(HxH)

out = dict(identity="candidate E_q[sum_y K_x(y)^2]=m^-2 sum_{x,y}p_x p_y^2 W_xy^2, actual E_q[Z]=E_q[prod_i C_i]",
           rows=rows,
           min_Rrep=min(r["Rrep"] for r in rows if "name" in r and r.get("n") in (1, 2, 3)),
           identity_failures=[r for r in rows if not r["identity_holds"]],
           theory=dict(n2_covariance="n=2: E[Z]=C1 E[c2(X1)] ; E[C_full]=E[q1(X1)c2(X1)] ; difference = C1 E c2 - E[q1 c2] = -Cov_{q1}(c2,q1) (since C1=E q1)",
                       equality_cases="n=1; K_x product distribution (uniform stationary); H where C2=C3=1 and C1 constant; uniform stationary where all C_i constant",
                       tensor="q_{p⊗r}=q_p⊗q_r; sequential collision sequence concatenates; Z_{p⊗r}=Z_p Z_r with independent Z_p,Z_r => E Z multiplicative, R_rep and R2 additive, Jensen gap additive"))
with open(OUT / "01_replica_collision.json", "w") as f:
    json.dump(out, f, indent=1)
