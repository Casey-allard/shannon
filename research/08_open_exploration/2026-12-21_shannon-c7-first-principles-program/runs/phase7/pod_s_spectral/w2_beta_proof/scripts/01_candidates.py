#!/usr/bin/env python3
"""Verify TRMI ratios and structural inequalities on known global minimizers/candidates."""
import json, math
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
u1=1/(2*math.cos(math.pi/7)); th=7/(1+2*u1); lth=math.log(th)
def mat(s):
    M=np.zeros((7,7))
    for i in range(7): M[i,i]=1.0; M[i,(i+1)%7]=s; M[i,(i-1)%7]=s
    return M
def tensor3(s):
    W=np.array([[1.0]])
    for _ in range(3): W=np.kron(W,mat(s))
    return W
def Amat():
    A1=mat(1.0)-np.eye(7); A=np.zeros((343,343))
    for ax in range(3):
        term=np.array([[1.0]])
        for j in range(3): term=np.kron(term, A1 if j==ax else np.ones((7,7)))
        A+=term
    return A
def stats(p,s,W,A):
    m=float(p@W@p); Hent=float(-np.sum(p[p>0]*np.log(p[p>0])))
    L=-math.log(m); nd=Hent-L
    Lam=float(p@((W*A)@p))/m/3.0
    Iq=3*Lam*math.log(s)-math.log(m)
    qx=float(p@p/m)
    return dict(s=s,m=m,H=Hent,L=L,nDelta=nd,Delta=nd/3,Lambda=Lam,Iq=Iq,qx=qx,pmax=float(p.max()),ratio=nd/Iq if Iq>0 else None)
out={"u1":u1,"theta":th,"ln7":math.log(7),"ln_theta":lth,
     "uniform_code_lower_bound_ratio":((2/3)*math.log(7)-lth)/lth}
# hyperplane counterexample n=3 at u1 and s=.6
Hset=[x0*49+x1*7+x2 for x0 in range(7) for x1 in range(7) for x2 in range(7) if (x0+2*x1+3*x2)%7==0]
p=np.zeros(343); p[Hset]=1/49
A=Amat()
out["p_H_u1"]=stats(p,u1,tensor3(u1),A)
out["p_H_s0.6"]=stats(p,0.6,tensor3(0.6),A)
# p* n=3 s=.6 from Phase0 record
d=json.load(open(HERE.parents[4]/"runs/phase0/pod_e_entropy/members/c7-e-w4/outputs/n3_pstar_exact.json"))
Hstar=d['H']; mstar=d['m_float']; Lstar=-math.log(mstar); nds=Hstar-Lstar
out["pstar_s0.6_recorded"]={"H":Hstar,"m":mstar,"L":Lstar,"nDelta":nds,"Iq":d['I'],"ratio":nds/d['I'],"H_minus_L_over_L":nds/Lstar}
# uniform 1D reference (n=1 uniform p on Z7)
p1=np.ones(7)/7; W1=mat(u1); A1=mat(1.0)-np.eye(7)
out["uniform_n1_u1"]=stats(p1,u1,W1,A1)
# checks
out["inequality_checks"]={}
for nm in ["p_H_u1","p_H_s0.6","uniform_n1_u1"]:
    r=out[nm]
    out["inequality_checks"][nm]={
        "H_ge_L":r["H"]>=r["L"]-1e-12,
        "Iq_le_L":r["Iq"]<=r["L"]+1e-12,
        "Iq_le_H":r["Iq"]<=r["H"]+1e-12,
        "pmax_le_m":r["pmax"]<=r["m"]+1e-12,
        "nDelta_ge_0":r["nDelta"]>=-1e-12,
    }
out["checks"]={
    "p_H_u1_ratio_gt_1_16":out["p_H_u1"]["ratio"]>1/16,
    "p_H_u1_ratio_lt_1_8":out["p_H_u1"]["ratio"]<1/8,
    "p_H_s06_ratio_gt_1_16":out["p_H_s0.6"]["ratio"]>1/16,
    "pstar_ratio_gt_1_16":out["pstar_s0.6_recorded"]["ratio"]>1/16,
    "uniform_code_bound_gt_1_16":out["uniform_code_lower_bound_ratio"]>1/16,
}
json.dump(out,open(OUT/"01_candidates.json","w"),indent=2)
print(json.dumps(out,indent=1))
