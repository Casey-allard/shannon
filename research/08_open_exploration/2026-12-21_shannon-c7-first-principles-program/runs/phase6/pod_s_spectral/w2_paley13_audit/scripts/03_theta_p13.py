#!/usr/bin/env python3
"""theta(Paley13)=sqrt13 verification (SDP two solvers + theorem)."""
import json, math, sys
from pathlib import Path
import cvxpy as cp
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
P=np.zeros((13,13),dtype=int)
res=sorted({x*x%13 for x in range(1,13)})
for i in range(13):
    for j in range(i+1,13):
        if (j-i)%13 in res: P[i,j]=P[j,i]=1
out={"residues":res,"sqrt13":math.sqrt(13),"sdp":{}}
for solver in ["CLARABEL","SCS"]:
    X=cp.Variable((13,13),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]
    for i,j in np.argwhere(np.triu(P,1)>0): cons.append(X[i,j]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    val=prob.solve(solver=solver)
    out["sdp"][solver]={"value":float(val),"status":str(prob.status)}
    print(solver,val,prob.status)
out["theorem"]='Paley(13) is vertex-transitive and self-complementary (multiplication by a nonsquare); Lovasz identity theta(G)theta(Gbar)=|V(G)| for vertex-transitive G gives theta(P13)^2=13, theta=sqrt13; theta multiplicative under strong product => theta(P13^2)=13.'
out["C_lower_from_alpha_only_with_theta_upper_rho2_using_3.01"]=13/(3.01**2)
json.dump(out,open(OUT/"03_theta_p13.json","w"),indent=2)
print(json.dumps(out,indent=2))
