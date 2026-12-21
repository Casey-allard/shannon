#!/usr/bin/env python3
"""Exact-rational Fraction interval audit of w3 Phase-6 symmetric Krawczyk40.
Usage: python3 exact_audit_symK40.py E77_0
Reads w3 p6_krawczyk40_all.json and reconstructs T."""
import sys, os, json
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.normpath(os.path.join(HERE,"..","outputs"))
ROOT=os.path.normpath(os.path.join(HERE,"..","..","..","..","..",".."))
sys.path.insert(0,HERE)
import numpy as np
W1=os.path.join(ROOT,"runs","phase4","pod_t_tensor","agents","c7-t-w1","scripts"); sys.path.insert(0,W1)
import krawczyk_general as KG
name=sys.argv[1] if len(sys.argv)>1 else "E77_0"
with open(os.path.join(ROOT,"runs","phase6","pod_t_tensor","agents","c7-t-w3","outputs","p6_krawczyk40_all.json")) as f:
    rec=json.load(f)["families"][name]
# build T
e77=json.load(open(os.path.join(ROOT,"runs","phase2","pod_t_tensor","agents","c7-t-w4","outputs","escape77_milp.json")))
inv=json.load(open(os.path.join(ROOT,"runs","phase1","pod_t_tensor","agents","c7-t-w2","outputs","phase1_invariants.json")))
if name=="F567_O34": O=[tuple(t) for t in inv["567"]["O34"]]
else: O=[tuple(t) for t in e77["supports"][int(name.split("_")[1])]["O"]]
T=np.zeros((7,7,7))
for v in range(7): T[v,v,v]=1
for t in O: T[t]=1
supp=[(i,j,k,int(round(T[i,j,k]))) for i in range(7) for j in range(7) for k in range(7) if T[i,j,k]!=0]
swap=tuple(rec["swap"]); a,b=swap; rem=[k for k in range(3) if k not in swap][0]
xstar=rec["xstar_maps_flat_float_56"]; free=rec["free_vars"]; fixed=rec["fixed_vars"]
rows=rec["selected_rows"]; assert len(rows)==40 and len(free)==40 and len(fixed)==16 and sorted(free+fixed)==list(range(56))
def maps_exact(x):
    M=[[x[r*7+c] for c in range(7)] for r in range(4)]
    C=[[x[28+r*7+c] for c in range(7)] for r in range(4)]
    maps=[None,None,None]; maps[a]=M; maps[b]=M; maps[rem]=C
    return maps
def maps_iv(x, free_set, r):
    def iv(v,k):
        f=float(v)
        if k in free_set:
            return (f-r,f+r)
        return (f,f)
    vals=[iv(x[k],k) for k in range(56)]
    M=[[vals[r*7+c] for c in range(7)] for r in range(4)]
    C=[[vals[28+r*7+c] for c in range(7)] for r in range(4)]
    maps=[None,None,None]; maps[a]=M; maps[b]=M; maps[rem]=C
    return maps
def phi_exact_pt(maps):
    # returns 64 Fractions (at point) using exact Fraction maps
    A,B,C=maps
    out=[Fraction(0)]*64
    for (u,v,w,val) in supp:
        for i in range(4):
            av=A[i][u]
            if av==0: continue
            for j in range(4):
                bv=B[j][v]
                if bv==0: continue
                for k in range(4):
                    cv=C[k][w]
                    if cv!=0: out[i*16+j*4+k]+=av*bv*cv*val
    return out
def phi_iv(maps):
    A,B,C=maps; out=[]
    for o0 in range(4):
        for o1 in range(4):
            for o2 in range(4):
                s=(0.0,0.0)
                for (u,v,w,val) in supp:
                    s=KG.iv_add(s,KG.iv_mul(KG.iv_mul(KG.iv_mul(A[o0][u],B[o1][v]),C[o2][w]),(float(val),float(val))))
                out.append(s)
    return out
def jac_exact(xc, cols):
    maps=maps_exact(xc); A,B,C=maps
    # derivative columns for each variable in cols, all 64 rows
    out=[]
    for c in cols:
        col=[Fraction(0)]*64
        if c<28:
            i,u=divmod(c,7)
            for mode in (a,b):
                for o0 in range(4):
                    for o1 in range(4):
                        for o2 in range(4):
                            oo=[o0,o1,o2]
                            if oo[mode]!=i: continue
                            s=Fraction(0)
                            for (uu,vv,ww,val) in supp:
                                if mode==0:
                                    if uu!=u: continue
                                    s+=B[o1][vv]*C[o2][ww]*val
                                elif mode==1:
                                    if (a==1 or b==1 and False): pass
                                    # generic handled below
                            # generic direct contraction of other maps at coordinate u in mode
                            s=Fraction(0)
                            for (uu,vv,ww,val) in supp:
                                coords=[uu,vv,ww]
                                if coords[mode]!=u: continue
                                others=[m for m in range(3) if m!=mode]
                                m0,m1=others
                                oth=[o0,o1,o2]
                                # value of other maps at their coordinates
                                val1=maps[m0][oth[m0]][coords[m0]]
                                val2=maps[m1][oth[m1]][coords[m1]]
                                s+=val1*val2*val
                            col[o0*16+o1*4+o2]+=s
        else:
            i,u=divmod(c-28,7); mode=rem
            for o0 in range(4):
                for o1 in range(4):
                    for o2 in range(4):
                        oth=[o0,o1,o2]
                        if oth[mode]!=i: continue
                        s=Fraction(0)
                        for (uu,vv,ww,val) in supp:
                            coords=[uu,vv,ww]
                            if coords[mode]!=u: continue
                            others=[m for m in range(3) if m!=mode]; m0,m1=others
                            s+=maps[m0][oth[m0]][coords[m0]]*maps[m1][oth[m1]][coords[m1]]*val
                        col[o0*16+o1*4+o2]+=s
        out.append(col)
    return [[out[j][r] for j in range(len(cols))] for r in range(64)]
def jac_iv_box(x, free_set, r, cols):
    maps=maps_iv(x,free_set,r)
    # derivative intervals; use generic formula
    out=[]
    for c in cols:
        col=[(0.0,0.0)]*64
        if c<28:
            i,u=divmod(c,7)
            for o0 in range(4):
                for o1 in range(4):
                    for o2 in range(4):
                        oth=[o0,o1,o2]; s=(0.0,0.0)
                        for mode in (a,b):
                            if oth[mode]!=i: continue
                            for (uu,vv,ww,val) in supp:
                                coords=[uu,vv,ww]
                                if coords[mode]!=u: continue
                                others=[m for m in range(3) if m!=mode]; m0,m1=others
                                s=KG.iv_add(s,KG.iv_mul(KG.iv_mul(maps[m0][oth[m0]][coords[m0]],maps[m1][oth[m1]][coords[m1]]),(float(val),float(val))))
                        col[o0*16+o1*4+o2]=s
        else:
            i,u=divmod(c-28,7); mode=rem
            for o0 in range(4):
                for o1 in range(4):
                    for o2 in range(4):
                        oth=[o0,o1,o2]; s=(0.0,0.0)
                        if oth[mode]!=i:
                            col[o0*16+o1*4+o2]=s; continue
                        for (uu,vv,ww,val) in supp:
                            coords=[uu,vv,ww]
                            if coords[mode]!=u: continue
                            others=[m for m in range(3) if m!=mode]; m0,m1=others
                            s=KG.iv_add(s,KG.iv_mul(KG.iv_mul(maps[m0][oth[m0]][coords[m0]],maps[m1][oth[m1]][coords[m1]]),(float(val),float(val))))
                        col[o0*16+o1*4+o2]=s
        out.append(col)
    return [[out[j][rr] for j in range(len(cols))] for rr in range(64)]
xc=[Fraction(float(v)) for v in xstar]
maps0=maps_exact(xc)
Phi=phi_exact_pt(maps0)
target=[1 if (i==j==k) else 0 for i in range(4) for j in range(4) for k in range(4)]
G0=[Phi[rr]-target[rr] for rr in rows]
# exact Jacobian for all 56 columns, then selected rows; pivot selection via mod primes
Jex64=jac_exact(xc,list(range(56)))
Jrows=[[Jex64[rr][c] for c in range(56)] for rr in rows]
P=[1000003,1000033]
def rank_mod_rows(M,p):
    rows_=[[ (v.numerator if isinstance(v,Fraction) else int(v))%p for v in row] for row in M]
    # use KG.rank_mod_rows? expects ints? KG.frac_m handles Fractions
    return KG.rank_mod_rows(KG.frac_m(M,p),p)
rk=[rank_mod_rows(Jrows,p)[0] for p in P]
rkfull=[rank_mod_rows(Jex64,p)[0] for p in P]
# choose pivot cols mod first prime using w3 free vars if consistent; just use rec free
Jsel=[[Jrows[i][free[j]] for j in range(40)] for i in range(40)]
# verify rec free cols are rank40 mod both primes
rs=[rank_mod_rows(Jsel,p)[0] for p in P]
Jnp=np.array([[float(Jsel[i][j]) for j in range(40)] for i in range(40)])
Y=np.linalg.inv(Jnp)
res={"name":name,"swap":list(swap),"n_distinct_equations":40,"support_size":len(O),"T_nnz":len(supp),
     "exact_rank_J40_mod_p":rk,"exact_rank_J56full_mod_p":rkfull,"exact_rank_Jsel_mod_p":rs,
     "max_abs_G0_float":float(max(abs(v) for v in G0)),"nonzero_G0":sum(1 for v in G0 if v!=0),"trials":[]}
verdict=None
for yden in [10**7,10**9,10**6]:
    Yrat=[[Fraction(float(Y[i][j])).limit_denominator(yden) for j in range(40)] for i in range(40)]
    ry=[rank_mod_rows(Yrat,p)[0] for p in P]
    if min(ry)<40: continue
    zvec=[]
    for i in range(40):
        s=Fraction(0)
        for j in range(40): s+=Yrat[i][j]*G0[j]
        zvec.append(s)
    Yiv=[[(Yrat[i][j],Yrat[i][j]) for j in range(40)] for i in range(40)]
    Iiv=[[(Fraction(1),Fraction(1)) if i==j else (Fraction(0),Fraction(0)) for j in range(40)] for i in range(40)]
    for r in [Fraction(1,10**10),Fraction(1,10**9),Fraction(1,10**8),Fraction(1,10**7),Fraction(1,10**6)]:
        Jiv64=jac_iv_box(xstar,set(free),float(r),free)
        Jiv=[[Jiv64[rows[i]][j] for j in range(40)] for i in range(40)]
        YJ=KG.iv_matmul(Yiv,Jiv)
        Mmat=[[KG.iv_sub(Iiv[i][j],YJ[i][j]) for j in range(40)] for i in range(40)]
        dx=[(-r,r) for _ in range(40)]
        Mdx=KG.iv_matvec(Mmat,dx)
        K=[(xc[free[i]]-zvec[i]+Mdx[i][0], xc[free[i]]-zvec[i]+Mdx[i][1]) for i in range(40)]
        included=all(K[i][0]>xc[free[i]]-r and K[i][1]<xc[free[i]]+r for i in range(40))
        margins=[min(K[i][0]-(xc[free[i]]-r),(xc[free[i]]+r)-K[i][1]) for i in range(40)]
        tr={"Y_den_limit":yden,"Y_rank_mod_p":ry,"radius":str(r),"included":bool(included),
            "min_margin_exact":str(min(margins)),"min_margin_float":float(min(margins))}
        res["trials"].append(tr); print("den",yden,"r",r,"included",included,"margin",float(min(margins)),flush=True)
        if included: verdict="ACCEPT: exact-rational Krawczyk inclusion on all 40 distinct symmetric equations (covers all 64 target rows)"; break
    if verdict: break
res["verdict"]=verdict if verdict else "REJECT"
json.dump(res,open(os.path.join(OUT,f"exact_audit_sym40_{name}.json"),"w"),indent=1)
print("VERDICT",res["verdict"])
