#!/usr/bin/env python3
"""Exact-rational Fraction interval audit of w3 Phase-5 Krawczyk64 for E77_17."""
import sys, os, json
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(os.path.join(HERE,"..","outputs"))
ROOT=os.path.normpath(os.path.join(HERE,"..","..","..","..","..",".."))
sys.path.insert(0,HERE)
import numpy as np
W1=os.path.join(ROOT,"runs","phase4","pod_t_tensor","agents","c7-t-w1","scripts"); sys.path.insert(0,W1)
import krawczyk_general as KG
with open(os.path.join(ROOT,"runs","phase2","pod_t_tensor","agents","c7-t-w4","outputs","escape77_milp.json")) as f:
    e77=json.load(f)
O=[tuple(t) for t in e77["supports"][17]["O"]]
T=np.zeros((7,7,7))
for v in range(7): T[v,v,v]=1
for t in O: T[t]=1
supp=[(i,j,k,int(round(T[i,j,k]))) for i in range(7) for j in range(7) for k in range(7) if T[i,j,k]!=0]
with open(os.path.join(ROOT,"runs","phase5","pod_t_tensor","agents","c7-t-w3","outputs","p5_search.json")) as f:
    rec=json.load(f)["krawczyk64_new"]["E77_17_rank(7, 7, 7)_sz32"]
xstar=rec["xstar_maps_flat_float_84"]; free=rec["free_vars"]; fixed=rec["fixed_vars"]
assert len(xstar)==84 and len(free)==64 and len(fixed)==20 and sorted(free+fixed)==list(range(84))
xc=[Fraction(float(v)) for v in xstar]
Jex=KG.jac_frac(xc,supp,list(range(84)))
P=[1000003,1000033]
rk=[KG.rank_mod_rows(KG.frac_m(Jex,p),p)[0] for p in P]
Jsel=KG.jac_frac(xc,supp,free)
Jnp=np.array([[float(Jsel[i][j]) for j in range(64)] for i in range(64)])
Y=np.linalg.inv(Jnp)
G0=[a-Fraction(b) for a,b in zip(KG.phi_frac(xc,supp),[1 if (i==j==k) else 0 for i in range(4) for j in range(4) for k in range(4)])]
res={"candidate":"E77_17","support_index":17,"T_nnz":len(supp),"support_size":len(O),
     "w3_radius":rec.get("radius"),"w3_min_margin":rec.get("min_margin"),
     "exact_rank_full_J_mod_p":rk,"Jsel_cond_float":float(np.linalg.cond(Jnp)),
     "max_abs_F_xc":float(max(abs(v) for v in G0)),"trials":[]}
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
    for r in [Fraction(1,10**8),Fraction(1,10**9),Fraction(1,10**10),Fraction(1,10**7),Fraction(1,10**6),Fraction(1,10**5)]:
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
        tr={"Y_den_limit":yden,"Y_rank_mod_p":ry,"radius":str(r),"included":bool(included),"min_margin_exact":str(min(margins)),"min_margin_float":float(min(margins))}
        res["trials"].append(tr); print('den',yden,'r',r,'included',included,'margin',float(min(margins)),flush=True)
        if included: verdict="ACCEPT: exact-rational Krawczyk inclusion all 64 equations (64x64, 20 fixed vars)"; break
    if verdict: break
res["verdict"]=verdict if verdict else "REJECT"
json.dump(res,open(os.path.join(OUT,"exact_audit_E77_17.json"),"w"),indent=1)
print("VERDICT",res["verdict"])
