#!/usr/bin/env python3
"""Phase 4 (c7-e-w3): sharp universal moment-LP upper bound on D_{3/2}.

For p in Delta(V_n), s in (0,1], let Z=W_s^{ox n}(X,Y) under p x p,
c=Pr[X=Y]=sum p_x^2 = m q_x, and on {a>=1}, Q_a=Pr[Z=s^a] (so Z=s^a, a=1..n).
Then:
  m   = E[Z]   = c + sum_{a>=1} s^a Q_a,
  n Lambda m = E[Z a] = sum_{a>=1} a s^a Q_a,
  E15 = E[Z^{3/2}] = c + sum_{a>=1} s^{3a/2} Q_a.
With U=m(1-q_x)=sum_{a>=1}s^aQ_a and mean mu=n Lambda/(1-q_x) in [1,n],
the maximum of the convex function a -> s^{a/2} under the two constraints is at
a in {1,n}: theta=(mu-1)/(n-1) in [0,1] and
  E15 <= m * F_n,  F_n = q_x + (1-q_x)[(1-theta) s^{1/2} + theta s^{n/2}]   (n>=2),
  E15 = m [q_x+(1-q_x)s^{1/2}]                                               (n=1).
Therefore D_{3/2}=2 ln(E15/m^{3/2}) <= B_LP := L_n + 2 ln F_n,  L_n=-ln m.
Sufficient condition for RENYI(3/2): 8 n Delta_n >= B_LP.
This script verifies the formula against scipy linprog and tests it on all exact
points (phase-2 spectral JSON + phase-4 RENYI probe JSON).
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
P2 = CAMPAIGN / "runs/phase2/pod_e_entropy/members/c7-e-w3/outputs/01_spectral_probe.json"
P4 = OUT / "01_renyi_probe.json"

with open(P2) as f:
    p2 = {r["name"]: r for r in json.load(f)["records"]}
with open(P4) as f:
    p4 = {r["name"]: r for r in json.load(f)["records"]}

rows = {}
for nm, r in p2.items():
    if nm not in p4:
        continue
    d = r["d"]; s = r["s"]; m = r["m"]; qx = r["qx"]; Lam = r["Lambda"]
    H = r["H"]; L = r["L"]; nd = r["nDelta"]; eta = 1.0 - qx
    if d == 1:
        formula_theta = None
        F = qx + eta * math.sqrt(s)
    else:
        mu = d * Lam / eta if eta > 1e-15 else 1.0
        theta = min(1.0, max(0.0, (mu - 1.0) / (d - 1.0)))
        formula_theta = theta
        F = qx + eta * ((1.0 - theta) * math.sqrt(s) + theta * s ** (d / 2.0))
    B = L + 2.0 * math.log(F)
    # independent LP check for non-crystal (eta>0)
    lp_E = None
    if eta > 1e-15 and d >= 1:
        c = m * qx
        a = np.arange(1, d + 1, dtype=float)
        Aeq = np.vstack([s ** a, a * s ** a])
        beq = np.array([m - c, d * Lam * m])
        res = linprog(c=-(s ** (1.5 * a)), A_eq=Aeq, b_eq=beq,
                      bounds=[(0, None)] * d, method="highs")
        if res.success:
            lp_E = c - res.fun
    rows[nm] = dict(
        d=d, s=s, m=m, qx=qx, Lambda=Lam, eta=eta, theta=formula_theta,
        F_n=F, chord_factor=qx + eta * math.sqrt(s),
        E15_actual=p4[nm]["E15"], E15_LP_bound=m * F,
        LP_linprog_E=c + (-res.fun) if (eta > 1e-15 and 'res' in dir() and res.success) else None,
        B_LP=B, D15_actual=p4[nm]["D15"], D2=p4[nm]["D2"], nDelta=nd,
        margin_8nDelta_minus_B_LP=8.0 * nd - B,
        RENYI15_ratio=p4[nm]["ratio_RENYI15"],
        LP_criterion_holds=bool(8.0 * nd >= B - 1e-14),
        entrywise_bound_tightness=(p4[nm]["E15"] / (m * F)),
        corollary_F_ge_s_pow_nLambda_half=bool(F >= s ** (d * Lam / 2.0) - 1e-12),
        F_minus_s_pow_nLambda_half=F - s ** (d * Lam / 2.0),
    )

# linprog independent check (only keep where computed)
for nm, r in rows.items():
    if r["eta"] > 1e-15:
        d = r["d"]; s = r["s"]; m = r["m"]; qx = r["qx"]; Lam = r["Lambda"]; c = m * qx
        a = np.arange(1, d + 1, dtype=float)
        Aeq = np.vstack([s ** a, a * s ** a])
        beq = np.array([m - c, d * Lam * m])
        res = linprog(c=-(s ** (1.5 * a)), A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * d, method="highs")
        r["LP_linprog_E"] = float(c - res.fun) if res.success else None
        r["LP_formula_minus_linprog"] = float(m * r["F_n"] - (c - res.fun)) if res.success else None

with open(OUT / "02_renyi_lp_bound.json", "w") as f:
    json.dump(rows, f, indent=1)

print("name                 d s    E15_actual  LPbound     rel_diff   D15_actual B_LP      margin8n-B")
for nm, r in rows.items():
    rel = (r["E15_actual"] - r["E15_LP_bound"]) / r["E15_actual"]
    print("%-20s %d %.2f %.8f %.8f %+.2e %.6f %.6f %+.6f" % (
        nm, r["d"], r["s"], r["E15_actual"], r["E15_LP_bound"], rel,
        r["D15_actual"], r["B_LP"], r["margin_8nDelta_minus_B_LP"]))
noncryst = [r for nm, r in rows.items() if "crystal" not in nm and "s1.000" not in nm and nm != "n2_n2_s_1_code"]
print("min margin 8nDelta-B_LP among non-crystal:", min(r["margin_8nDelta_minus_B_LP"] for r in noncryst))
print("LP criterion violations among non-crystal:", [nm for nm, r in rows.items() if "crystal" not in nm and nm != "n1_s1.000" and nm != "n2_n2_s_1_code" and not r["LP_criterion_holds"]])
print("LP criterion holds on S62?", rows["n3_S62_localKKT"]["LP_criterion_holds"], " margin", rows["n3_S62_localKKT"]["margin_8nDelta_minus_B_LP"])
max_formula_err = max([abs(r["LP_formula_minus_linprog"]) for r in rows.values() if "LP_formula_minus_linprog" in r and r["LP_formula_minus_linprog"] is not None] or [0.0])
print("max |m*F_n - linprog E15| =", max_formula_err)
print("corollary F_n >= s^{n Lambda/2} holds on all rows:", all(r["corollary_F_ge_s_pow_nLambda_half"] for r in rows.values()), " min gap", min(r["F_minus_s_pow_nLambda_half"] for r in rows.values()))
