#!/usr/bin/env python3
"""Phase 5 w1: exact-rational Fraction interval Krawczyk64 audit for rank-64
numeric points produced by our own search (search_remaining.json).
Usage: python krawczyk_own.py E77_2 [more names]
Outputs ../outputs/krawczyk_own_<name>.json
"""
import sys, os, json, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
from scipy.optimize import least_squares
import krawczyk_general as KG
import search_remaining as SR
P = [1000003, 1000033]

def get_candidate(name):
    for nm, O in SR.load_candidates():
        if nm == name:
            T = SR.build_T(O); supp = SR.support(T)
            return T, supp
    raise KeyError(name)

def audit(name):
    t0=time.time()
    with open(os.path.join(HERE,"..","outputs","search_remaining.json")) as fh:
        data=json.load(fh)
    rec=data["candidates"][name]
    out={"candidate":name,"search_max_numeric_rank":rec.get("max_numeric_rank"),"input_residual":rec.get("best_residual_at_max")}
    if rec.get("max_numeric_rank")!=64 or "best_x" not in rec:
        out["verdict"]="NO_RANK64_POINT_IN_SEARCH_RECORD"; _save(name,out); return
    T,supp=get_candidate(name)
    xstar=np.array(rec["best_x"],dtype=float)
    # refine numerically
    sol=least_squares(lambda x: SR.residual(x,T),xstar,jac=lambda x: SR.jacobian(x,T,supp),
                      method='trf',max_nfev=300,ftol=1e-15,xtol=1e-15,gtol=1e-15)
    res=float(np.linalg.norm(sol.fun)); out["refined_residual"]=res
    xstar=sol.x
    xc=[Fraction(float(v)) for v in xstar]
    Jex=KG.jac_frac(xc,supp,list(range(84)))
    rk1=KG.rank_mod_rows(KG.frac_m(Jex,P[0]),P[0])[0]
    rk2=KG.rank_mod_rows(KG.frac_m(Jex,P[1]),P[1])[0]
    out["exact_rank_full_J_at_centers_mod_p"]=[rk1,rk2]
    # pivots from exact mod-p rank
    rrpiv=KG.rank_mod_rows(KG.frac_m(Jex,P[0]),P[0])
    pivcols=rrpiv[1]
    if len(pivcols)<64:
        # try choosing via rank with P1 returns pivcols possibly >64 if rank>64 impossible (max64 rows); should be 64
        out["verdict"]="REJECT: exact rank at center <64; no square 64 subsystem"; _save(name,out); return
    free=sorted(pivcols[:64]); fixed=[c for c in range(84) if c not in free]
    out["free_vars"]=free; out["fixed_vars"]=fixed
    Jsel=KG.jac_frac(xc,supp,free)
    Jsel_np=np.array([[float(Jsel[i][j]) for j in range(64)] for i in range(64)])
    out["Jsel_float_cond"]=float(np.linalg.cond(Jsel_np))
    G0=[a-Fraction(b) for a,b in zip(KG.phi_frac(xc,supp),[1 if (i==j==k) else 0 for i in range(4) for j in range(4) for k in range(4)])]
    out["max_abs_G_center_float"]=float(max(abs(v) for v in G0))
    Ynp=np.linalg.inv(Jsel_np)
    verdict=None; trials=[]
    for yden in [10**7,10**9,10**6]:
        Yrat=[[Fraction(float(Ynp[i][j])).limit_denominator(yden) for j in range(64)] for i in range(64)]
        ry1=KG.rank_mod_rows(KG.frac_m(Yrat,P[0]),P[0])[0]; ry2=KG.rank_mod_rows(KG.frac_m(Yrat,P[1]),P[1])[0]
        if ry1<64 or ry2<64: continue
        zvec=[]
        for i in range(64):
            ssum=Fraction(0)
            for j in range(64): ssum+=Yrat[i][j]*G0[j]
            zvec.append(ssum)
        Yiv=[[(Yrat[i][j],Yrat[i][j]) for j in range(64)] for i in range(64)]
        Iiv=[[(Fraction(1),Fraction(1)) if i==j else (Fraction(0),Fraction(0)) for j in range(64)] for i in range(64)]
        for r in [Fraction(1,10**10),Fraction(1,10**9),Fraction(1,10**8),Fraction(1,10**7),Fraction(1,10**6),Fraction(1,10**5),Fraction(1,10**4),Fraction(1,1000)]:
            xiv=[(v,v) for v in xc]
            for c in free: xiv[c]=(xc[c]-r,xc[c]+r)
            Jiv=KG.jac_interval(xiv,supp,free)
            YJ=KG.iv_matmul(Yiv,Jiv)
            Mmat=[[KG.iv_sub(Iiv[i][j],YJ[i][j]) for j in range(64)] for i in range(64)]
            dx=[(-r,r) for _ in range(64)]
            Mdx=KG.iv_matvec(Mmat,dx)
            Kiv=[]
            for i in range(64):
                base=xc[free[i]]-zvec[i]
                Kiv.append((base+Mdx[i][0],base+Mdx[i][1]))
            included=all(Kiv[i][0]>xc[free[i]]-r and Kiv[i][1]<xc[free[i]]+r for i in range(64))
            margins=[min(Kiv[i][0]-(xc[free[i]]-r),(xc[free[i]]+r)-Kiv[i][1]) for i in range(64)]
            maxw=max(Kiv[i][1]-Kiv[i][0] for i in range(64))
            tr={"Y_den_limit":yden,"Y_rank_mod_p":[ry1,ry2],"radius":str(r),"included":bool(included),
                "min_margin_float":float(min(margins)),"min_margin_exact":str(min(margins)),"max_K_width_float":float(maxw)}
            trials.append(tr)
            print(name,"den",yden,"r",r,"incl",included,"margin",float(min(margins)),flush=True)
            if included:
                verdict="ACCEPT: exact-rational Krawczyk inclusion on all 64 equations, full 64x64 square subsystem"; break
        if verdict: break
    out["trials"]=trials
    out["verdict"]=verdict if verdict else "REJECT: exact-rational Krawczyk inclusion failed in tested radii/preconditioners"
    out["elapsed_s"]=time.time()-t0
    _save(name,out)
    print("VERDICT",name,out["verdict"],flush=True)

def _save(name,out):
    os.makedirs(os.path.join(HERE,"..","outputs"),exist_ok=True)
    with open(os.path.join(HERE,"..","outputs","krawczyk_own_%s.json"%name),"w") as fh: json.dump(out,fh,indent=1)

if __name__=="__main__":
    for nm in sys.argv[1:]: audit(nm)
