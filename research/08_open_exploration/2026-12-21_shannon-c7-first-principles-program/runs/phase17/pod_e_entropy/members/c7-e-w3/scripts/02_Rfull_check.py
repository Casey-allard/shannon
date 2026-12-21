#!/usr/bin/env python3
"""Phase 17 addendum: R_full=-ln E_q[C_full(X)]-target vs R2 and per-x Jensen.

C_full(X)=sum_y K_X(y)^2; E_q[C_full]=m^-2 sum p_x p_y^2 W_xy^2 (phase-16 candidate).
R_full<=R2 is not a universal entropy inequality for arbitrary joint P(y|x)
(explicit 4-state counterexample below). For q from p,W it held on all tested
candidates and random p on V2; per-x inequality fails at some x.
Outputs outputs/02_Rfull_check.json.
"""
import json, math
from pathlib import Path
import numpy as np
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
CAMPAIGN = HERE.parents[5]
with open(CAMPAIGN / "runs/phase16/pod_e_entropy/members/c7-e-w3/outputs/01_replica_collision.json") as f:
    p16 = json.load(f)
rows = []
for r in p16["rows"]:
    Cbar = r["candidate"]
    Rfull = -math.log(Cbar) - r["target"]
    rows.append(dict(name=r["name"], n=r["n"], C_full_mean=Cbar,
                     R_full=Rfull, R2=r["R2"], R_full_le_R2=bool(Rfull <= r["R2"] + 1e-9),
                     diff_R2_minus_Rfull=r["R2"] - Rfull,
                     R_rep=r.get("Rrep"), R_full_minus_Rrep=(Rfull - r["Rrep"]) if r.get("Rrep") is not None else None))
    print("%-16s Cbar %.9f Rfull %+.8f R2 %+.8f Rfull<=R2 %s diff %.8f" % (
        r["name"], Cbar, Rfull, r["R2"], rows[-1]["R_full_le_R2"], rows[-1]["diff_R2_minus_Rfull"]))

# per-x Jensen failure counts for p2 and some n3 points: compare E_Kx[-ln Z_x] vs -ln C_full(x)
# compute C1,c2 formula for n=2 only; p2 and S20 are n=2.
u1 = 1/(2*math.cos(math.pi/7))
def mat(s):
    M=np.zeros((7,7))
    for i in range(7):
        M[i,i]=1; M[i,(i+1)%7]=s; M[i,(i-1)%7]=s
    return M
W2=np.kron(mat(u1),mat(u1))
with open(CAMPAIGN/"runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json") as f:
    n2rows=json.load(f)
p2=np.array([r for r in n2rows if abs(r["s"]-u1)<1e-12][0]["p"],dtype=float); p2/=p2.sum()
p2_6=np.array([r for r in n2rows if abs(r["s"]-0.6)<1e-12][0]["p"],dtype=float); p2_6/=p2_6.sum()

def perx(p):
    m=float(p@(W2@p)); fails=0; total=0; E=0.0; Cbar=0.0
    for x in range(49):
        if p[x]<=1e-15: continue
        K=(p*W2[x,:]/m).reshape(7,7)
        q1=K.sum(axis=1); A=(K*K).sum(axis=1); C1=float(np.sum(q1*q1)); cf=float(np.sum(A))
        val=-math.log(C1)
        for y1 in range(7):
            if q1[y1]>1e-15:
                c2=A[y1]/(q1[y1]**2)
                if c2>0: val-=q1[y1]*math.log(c2)
        total+=1
        if val < -math.log(cf)-1e-9: fails+=1
        E+=p[x]*val; Cbar+=p[x]*cf
    return dict(n_x=total,n_fail_x=fails,E_neglnZ=E,E_full_collision=Cbar,
                R2=E,Rfull=-math.log(Cbar),diff=E+math.log(Cbar))
perx_rows={"p2_n2":perx(p2),"S20_n2_s.6":perx(p2_6)}

# explicit arbitrary joint counterexample to universal R_full<=R2 (not of q-form)
# q1=(.9,.05,.05); q2 collision .9 at y1=0, .5 at y1=1,2
q1=np.array([.9,.05,.05]); c2=np.array([.9,.5,.5]); C1=float(np.sum(q1*q1)); CP=float(np.sum(q1*q1*c2))
ElnZ=math.log(C1)+float(np.sum(q1*np.log(c2)))
counter=dict(q1=q1.tolist(),c2=c2.tolist(),C1=C1,E_lnZ=ElnZ,ln_CP=math.log(CP),
             difference_ElnZ_minus_lnCP=ElnZ-math.log(CP), fails=bool(ElnZ<math.log(CP)))
print("perx",perx_rows)
print("counter",counter)

out=dict(rows=rows,per_x_n2=perx_rows,universal_counterexample=counter,
         note="R_full=-ln E_q[C_full]-target; per-x Jensen E_Kx[-lnZ] >= -ln C_full(x) fails at some x (p2); aggregate R_full<=R2 held all tested q and random p V2, but is not a universal entropy inequality for arbitrary joint P (explicit 4-state counterexample).")
with open(OUT/"02_Rfull_check.json","w") as f:
    json.dump(out,f,indent=1)
