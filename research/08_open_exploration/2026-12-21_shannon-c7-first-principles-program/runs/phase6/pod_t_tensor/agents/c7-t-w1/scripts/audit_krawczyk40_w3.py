#!/usr/bin/env python3
"""Phase 6 w1: exact-rational Fraction-interval audit of w3 symmetric Krawczyk40
certificates (c7-t-w3/outputs/p6_krawczyk40_all.json), 56 symmetric vars, 40
distinct swap-symmetric equations, 16 fixed vars.
Usage: python audit_krawczyk40_w3.py E77_0 E77_10 E77_11
Outputs ../outputs/audit_krawczyk40_w3_<name>.json
"""
import sys, os, json, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction
import numpy as np
import krawczyk_general as KG
import sym_krawczyk40 as S
P = [1000003, 1000033]
W3 = os.path.abspath(os.path.join(HERE, "..", "..", "c7-t-w3"))

def audit(name):
    t0=time.time()
    T,swap,supp = S.get_candidate(name)
    rows40 = S.sym_rows(swap)
    with open(os.path.join(W3,"outputs","p6_krawczyk40_all.json")) as fh: data=json.load(fh)
    rec=data["families"][name]
    out={"candidate":name,"swap":list(swap),"rows40":rows40,"w3_selected_rows":rec.get("selected_rows")}
    out["selected_rows_match"]= rec.get("selected_rows")==rows40
    out["w3_reported"]={k:rec.get(k) for k in ["seed_used","best_sym_residual","max_sym_rank_found","radius","krawczyk40_inclusion","min_margin","status"]}
    if "xstar_maps_flat_float_56" not in rec:
        out["verdict"]="REJECT: no xstar"; _save(name,out); return
    xstar=np.array(rec["xstar_maps_flat_float_56"],dtype=float)
    free=rec["free_vars"]; fixed=rec["fixed_vars"]
    assert len(free)==40 and len(fixed)==16 and sorted(free+fixed)==list(range(56))
    # exact tensor swap symmetry check
    a,b=swap; symT=True
    for i in range(7):
        for j in range(7):
            for k in range(7):
                o=[i,j,k]; o2=o[:]; o2[a],o2[b]=o2[b],o2[a]
                if T[tuple(o)]!=T[tuple(o2)]: symT=False
    out["tensor_swap_symmetric_exact"]=symT
    out["row_coverage"]={"distinct_rows":rows40,"num_distinct":40,
                         "partner_partition_all_64":all(S.partner(S.partner(r,swap),swap)==r for r in range(64)),
                         "each_row_is_distinct_or_partner":all(r in rows40 or S.partner(r,swap) in rows40 for r in range(64))}
    xc=[Fraction(float(v)) for v in xstar]
    yfull=S.expand_full(xc,swap)
    Gfull=KG.phi_frac(yfull,supp)
    G0=[Gfull[r]-Fraction(S.TARGET_FLAT[r]) for r in rows40]
    Jfull=KG.jac_frac(yfull,supp,list(range(84)))
    r=3-a-b
    Jsym=[[None]*56 for _ in range(64)]
    for row in range(64):
        for i in range(4):
            for u in range(7):
                t=i*7+u
                Jsym[row][t]=Jfull[row][a*28+t]+Jfull[row][b*28+t]
                Jsym[row][28+t]=Jfull[row][r*28+t]
    J40=[[Jsym[row][c] for c in range(56)] for row in rows40]
    rk1=S.rank_mod_rows(S.frac_m(J40,P[0]),P[0])[0]
    rk2=S.rank_mod_rows(S.frac_m(J40,P[1]),P[1])[0]
    out["exact_rank_40x56_at_centers_mod_p"]=[rk1,rk2]
    J84=[[Jfull[row][c] for c in range(84)] for row in range(64)]
    out["exact_full_64x84_rank_at_centers_mod_p"]=[S.rank_mod_rows(S.frac_m(J84,P[0]),P[0])[0],S.rank_mod_rows(S.frac_m(J84,P[1]),P[1])[0]]
    out["max_abs_G_center_float"]=float(max(abs(v) for v in G0))
    out["num_nonzero_G_center"]=sum(1 for v in G0 if v!=0)
    Jsel=[[J40[i][c] for c in free] for i in range(40)]
    Jsel_np=np.array([[float(Jsel[i][j]) for j in range(40)] for i in range(40)])
    out["Jsel_float_cond"]=float(np.linalg.cond(Jsel_np))
    Ynp=np.linalg.inv(Jsel_np)
    trials=[]; verdict=None
    for yden in [10**7,10**9,10**6]:
        Yrat=[[Fraction(float(Ynp[i][j])).limit_denominator(yden) for j in range(40)] for i in range(40)]
        ry1=S.rank_mod_rows(S.frac_m(Yrat,P[0]),P[0])[0]; ry2=S.rank_mod_rows(S.frac_m(Yrat,P[1]),P[1])[0]
        if min(ry1,ry2)<40: continue
        zvec=[]
        for i in range(40):
            ssum=Fraction(0)
            for j in range(40): ssum+=Yrat[i][j]*G0[j]
            zvec.append(ssum)
        Yiv=[[(Yrat[i][j],Yrat[i][j]) for j in range(40)] for i in range(40)]
        Iiv=[[(Fraction(1),Fraction(1)) if i==j else (Fraction(0),Fraction(0)) for j in range(40)] for i in range(40)]
        for rr in [Fraction(1,10**10),Fraction(1,10**9),Fraction(1,10**8),Fraction(1,10**7),Fraction(1,10**6)]:
            xiv=[(v,v) for v in xc]
            for c in free: xiv[c]=(xc[c]-rr,xc[c]+rr)
            yiv=S.expand_full_iv(xiv,swap)
            Jiv_full=KG.jac_interval(yiv,supp,list(range(84)))
            Jiv_sym=S.sym_jac_interval_from_full(Jiv_full,swap)
            Jiv40=[[Jiv_sym[row][c] for c in free] for row in rows40]
            YJ=KG.iv_matmul(Yiv,Jiv40)
            Mmat=[[KG.iv_sub(Iiv[i][j],YJ[i][j]) for j in range(40)] for i in range(40)]
            dx=[(-rr,rr) for _ in range(40)]; Mdx=KG.iv_matvec(Mmat,dx)
            Kiv=[]
            for i in range(40):
                base=xc[free[i]]-zvec[i]; Kiv.append((base+Mdx[i][0],base+Mdx[i][1]))
            included=all(Kiv[i][0]>xc[free[i]]-rr and Kiv[i][1]<xc[free[i]]+rr for i in range(40))
            margins=[min(Kiv[i][0]-(xc[free[i]]-rr),(xc[free[i]]+rr)-Kiv[i][1]) for i in range(40)]
            maxw=max(Kiv[i][1]-Kiv[i][0] for i in range(40))
            tr={"Y_den_limit":yden,"Y_rank_mod_p":[ry1,ry2],"radius":str(rr),"krawczyk_inclusion_40":bool(included),
                "min_margin_exact":str(min(margins)),"min_margin_float":float(min(margins)),"max_K_width_float":float(maxw)}
            trials.append(tr)
            print(name,"den",yden,"r",rr,"incl",included,"margin",float(min(margins)),flush=True)
            if included:
                verdict="ACCEPT: exact-rational Krawczyk inclusion on all 40 distinct symmetric equations (64 target rows covered by exact swap symmetry)"; break
        if verdict: break
    out["trials"]=trials
    out["verdict"]=verdict if verdict else "REJECT: exact-rational Krawczyk40 inclusion failed for tested rational preconditioners/radii"
    out["elapsed_s"]=time.time()-t0
    _save(name,out)
    print("VERDICT",name,out["verdict"],flush=True)

def _save(name,out):
    os.makedirs(os.path.join(HERE,"..","outputs"),exist_ok=True)
    with open(os.path.join(HERE,"..","outputs","audit_krawczyk40_w3_%s.json"%name),"w") as fh: json.dump(out,fh,indent=1)

if __name__=="__main__":
    for nm in sys.argv[1:]: audit(nm)
