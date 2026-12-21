#!/usr/bin/env python3
"""Exact-rational Fraction interval Krawczyk audit of E77_9, using our reproduced
xstar saved in outputs/E77_9_w3reseed_xstar.json and w3's free/fixed split.
Exact interval helpers are the audited Fraction implementations from w1
(krawczyk_general.py); pivot/preconditioner can differ."""
import sys, os, json, time
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(os.path.join(HERE,"..","outputs"))
ROOT=os.path.normpath(os.path.join(HERE,"..","..","..","..","..",".."))
sys.path.insert(0, HERE)
import numpy as np
W1=os.path.join(ROOT,"runs","phase4","pod_t_tensor","agents","c7-t-w1","scripts")
sys.path.insert(0,W1)
import krawczyk_general as KG
xs=json.load(open(os.path.join(OUT,"E77_9_w3reseed_xstar.json")))
xstar=xs["x"]; O=[tuple(t) for t in xs["support"]]
T=np.zeros((7,7,7))
for v in range(7): T[v,v,v]=1
for t in O: T[t]=1
supp=[(i,j,k,int(round(T[i,j,k]))) for i in range(7) for j in range(7) for k in range(7) if T[i,j,k]!=0]
with open(os.path.join(ROOT,"runs","phase4","pod_t_tensor","agents","c7-t-w3","outputs","p4_krawczyk_general.json")) as f:
    rec=json.load(f)["E77_9_rank(7, 7, 7)_sz33"]
free=rec["free_vars"]; fixed=rec["fixed_vars"]
assert len(free)==64 and len(fixed)==20 and sorted(free+fixed)==list(range(84))
xc=[Fraction(float(v)) for v in xstar]  # exact binary rationals
# exact Jacobian at xc and rank mod primes
Jex=KG.jac_frac(xc,supp,list(range(84)))
P=[1000003,1000033]
rk=[KG.rank_mod_rows(KG.frac_m(Jex,p),p)[0] for p in P]
Jsel=KG.jac_frac(xc,supp,free)
Jnp=np.array([[float(Jsel[i][j]) for j in range(64)] for i in range(64)])
Y=np.linalg.inv(Jnp)
G0=[a-Fraction(b) for a,b in zip(KG.phi_frac(xc,supp),[1 if (i==j==k) else 0 for i in range(4) for j in range(4) for k in range(4)])]
res={"xstar_source":"outputs/E77_9_w3reseed_xstar.json","T_nnz":len(supp),"support_size":len(O),
     "exact_rank_full_J_mod_p":rk,"max_abs_F_xc_float":float(max(abs(v) for v in G0)),
     "nonzero_F_components":sum(1 for v in G0 if v!=0),"trials":[]}
verdict=None
for yden in [10**7,10**9,10**6]:
    Yrat=[[Fraction(float(Y[i][j])).limit_denominator(yden) for j in range(64)] for i in range(64)]
    ry=[KG.rank_mod_rows(KG.frac_m(Yrat,p),p)[0] for p in P]
    if min(ry)<64: continue
    zvec=[]
    for i in range(64):
        s=Fraction(0)
        for j in range(64): s+=Yrat[i][j]*G0[j]
        zvec.append(s)
    Yiv=[[(Yrat[i][j],Yrat[i][j]) for j in range(64)] for i in range(64)]
    Iiv=[[(Fraction(1),Fraction(1)) if i==j else (Fraction(0),Fraction(0)) for j in range(64)] for i in range(64)]
    for r in [Fraction(1,10**10),Fraction(1,10**9),Fraction(1,10**8),Fraction(1,10**7),Fraction(1,10**6),Fraction(1,10**5)]:
        xiv=[(v,v) for v in xc]
        for c in free: xiv[c]=(xc[c]-r,xc[c]+r)
        Jiv=KG.jac_interval(xiv,supp,free)
        YJ=KG.iv_matmul(Yiv,Jiv)
        Mmat=[[KG.iv_sub(Iiv[i][j],YJ[i][j]) for j in range(64)] for i in range(64)]
        dx=[(-r,r) for _ in range(64)]
        Mdx=KG.iv_matvec(Mmat,dx)
        Kiv=[(xc[free[i]]-zvec[i]+Mdx[i][0], xc[free[i]]-zvec[i]+Mdx[i][1]) for i in range(64)]
        included=all(Kiv[i][0]>xc[free[i]]-r and Kiv[i][1]<xc[free[i]]+r for i in range(64))
        margins=[min(Kiv[i][0]-(xc[free[i]]-r),(xc[free[i]]+r)-Kiv[i][1]) for i in range(64)]
        tr={"Y_den_limit":yden,"Y_rank_mod_p":ry,"radius":str(r),"included":bool(included),
            "min_margin_exact":str(min(margins)),"min_margin_float":float(min(margins))}
        res["trials"].append(tr)
        print("den",yden,"r",r,"included",included,"margin",float(min(margins)),flush=True)
        if included:
            verdict="ACCEPT: exact-rational Krawczyk inclusion for all 64 equations (64x64 square subsystem, 20 fixed vars)"; break
    if verdict: break
res["verdict"]=verdict if verdict else "REJECT"
json.dump(res,open(os.path.join(OUT,"exact_audit_E77_9.json"),"w"),indent=1)
print("VERDICT",res["verdict"])
