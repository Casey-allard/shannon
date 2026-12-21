#!/usr/bin/env python3
"""Phase 20 CORRECTED (c7-e-w3): finite-DAG Bellman root equivalence at c_H.

Uses corrected nonproduct mixture values from Pod V audit:
  C_full=.199885639488, target=1.206808258269, R_full=.403201620267,
  R_full/6=.0672002700445 > c_H=.02708373702955269.
Earlier phase-20 c_cap=.0191498313 and mixture root 1.04875 were from a
double-counted p_y and are RETRACTED. Target c=c_H; H/HxH saturate root1.
Outputs outputs/01_potential_equivalence.json.
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
C_H = 0.02708373702955269

with open(CAMPAIGN / "runs/phase16/pod_e_entropy/members/c7-e-w3/outputs/01_replica_collision.json") as f:
    p16 = json.load(f)
rows = []
for r in p16["rows"]:
    n = r["n"]
    if n not in (3, 6):
        continue
    Rrep = r["Rrep"] if r.get("Rrep") is not None else r["R2"]
    Rfull = -math.log(r["candidate"]) - r["target"]
    rows.append(dict(name=r["name"], n=n, R_rep=Rrep, R_full=Rfull,
                     root_A_CH=math.exp(-Rrep + n * C_H),
                     root_B_CH=math.exp(-Rfull + n * C_H)))

# corrected mixture values (Pod V audit)
C_full_mix = 0.199885639488
target_mix = 1.206808258269
R_full_mix = -math.log(C_full_mix) - target_mix
print("R_full recomputed from corrected C_full,target", R_full_mix)
# use Pod V stated rounded .403201620267 for reporting; recompute consistency
R_full_mix_v = 0.403201620267
mixrow = dict(name="nonproduct_mix_0.8HxH+0.2H2xH2", n=6, R_full=R_full_mix_v,
              R_rep=None, C_full=C_full_mix, target=target_mix,
              R_full_per_n=R_full_mix_v / 6.0,
              root_B_CH=math.exp(-R_full_mix_v + 6 * C_H),
              note="CORRECTED after Pod V audit: earlier C_full=.26668,R_full=.114899,c_cap=.0191498 and root1.04875 were double-counted p_y and are retracted; mixture root at c_H=.7862<1, not an obstruction.")
rows.append(mixrow)
out = dict(c_H=C_H, c_cap=None, c_cap_status="RETRACTED (invalid double-counted mixture); use c_H",
           rows=rows,
           mixture_corrected=mixrow,
           theory=dict(
               finite_DAG="V_rho(u)=rho^{-(n-i)}W(u), W harmonic (TW=W, terminal1) gives TV=rho^3 V, terminal V=1, root V=W(root)/rho^n: E[Z]/rho^n (A) or C_full/rho^n (B). Root=exp(-R+cn). Minimum possible root over nonnegative super-solutions terminal>=1 is Eproduct/rho^n; normalized certificate iff R>=cn. Equivalence valid at c=c_H.",
               H_saturation="H n3 and HxH n6 have root=1 at c_H=.027083737; H R_full=.08125121,n3 => R_full/n=c_H; HxH=.16250242,n6 same per-n. V=1 saturates every 3-window for H/HxH (C sequence [.58784718,1,1] repeated; window product .58784718=rho^3(c_H)). H remains tightest known per-coordinate R_full point; others per-n >c_H (mixture .06720027>c_H).",
               mixture="Corrected mixture 0.8HxH+0.2H2xH2: C_full=.199885639488, target=1.206808258269, R_full=.403201620267, per-n .0672002700445>c_H. Root_B at c_H=exp(-.403201620267+6*.027083737)=.7862<1; NOT an obstruction. Earlier c_cap=.0191498313 and root1.04875 retracted.",
               linear_indicator="Full indicator basis includes exact backward V_rho; no no-linear-indicator theorem. V=1 fails at p1^4/p1^6 intermediate prefixes (future x=5 triple C=1, M=1>rho^3(p1)=.609673 ratio1.64022); H/HxH pass/saturate. Csuf=W_B harmonic eigenvalue1; scaled Csuf/rho^{n-i} exact equality potential. No p-independent low-degree V found. Mixture V=1 invalid double-count data retracted; no claim of mixture V=1 failure.",
               obstruction="No mixture cap obstruction; no counterexample. Missing lemma: prove C_full<=e^{-target-c_H n} (or E Z bound) directly; Bellman LP with arbitrary V equivalent to target, no independent certificate."))
with open(OUT / "01_potential_equivalence.json", "w") as f:
    json.dump(out, f, indent=1)
for r in rows:
    print("%-32s n%d Rrep %s Rfull %.8f rootA_CH %.6f rootB_CH %.6f" % (
        r["name"], r["n"], ("%.8f" % r["R_rep"]) if r.get("R_rep") is not None else "NA",
        r["R_full"], r["root_A_CH"] if r.get("root_A_CH") is not None else float("nan"), r["root_B_CH"]))
print("mixture R_full", mixrow["R_full"], "per_n", mixrow["R_full_per_n"], "root_B_CH", mixrow["root_B_CH"])
