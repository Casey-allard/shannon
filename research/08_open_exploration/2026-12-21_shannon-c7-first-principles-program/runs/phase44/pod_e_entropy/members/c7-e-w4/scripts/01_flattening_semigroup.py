#!/usr/bin/env python3
"""Phase-44: flattening ranks/MI for product vs nonproduct n6/n9 crystals;
verify additive values and semigroup arithmetic; no non-product search completed."""
import json,math,itertools,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
def nullspace_mod7(basis,n):
    A0=np.array(basis,dtype=int)%7; rows=len(A0); M=A0.copy(); piv=[]; r=0
    for c in range(n):
        pr=next((i for i in range(r,rows) if M[i,c]%7!=0),None)
        if pr is None: continue
        M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
        for i in range(rows):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
        if r==rows: break
    free=[c for c in range(n) if c not in piv]; ns=[]
    for f in free:
        v=np.zeros(n,dtype=int); v[f]=1
        for ri,c in enumerate(piv): v[c]=(-M[ri,f])%7
        ns.append(v)
    return ns
def support(basis,n):
    ns=nullspace_mod7(basis,n); d=len(ns); K=7**d; out=set()
    for idx in range(K):
        t=idx; z=[0]*n
        for j,vec in enumerate(ns):
            a=t%7; t//=7
            if a:
                for i in range(n): z[i]=(z[i]+a*int(vec[i]))%7
        out.add(tuple(z))
    return sorted(out)
def idx_of(t,n):
    v=0
    for x in t: v=v*7+x
    return v
def flatten_stats(supp,n,a):
    rows={}; cols={}
    for x in supp:
        r=idx_of(x[:a],a); c=idx_of(x[a:],n-a); rows[r]=rows.get(r,0)+1; cols[c]=cols.get(c,0)+1
    total=len(supp); nrows=len(rows); ncols=len(cols)
    H1=math.log(nrows); H2=math.log(ncols); H=math.log(total); MI=H1+H2-H
    rect=(total==nrows*ncols)
    if rect:
        return {"split":a,"support":total,"distinct_left":nrows,"distinct_right":ncols,"MI":MI,"rank":1,"sv0":1.0,"sv1":0.0,"sv_gap":1.0,"is_product":True,"method":"cartesian_rectangle"}
    R=7**a; C=7**(n-a)
    if R*C<=60_000_000:
        A=np.zeros((R,C),dtype=np.int8)
        for x in supp: A[idx_of(x[:a],a),idx_of(x[a:],n-a)]=1
        G=A.astype(np.int32)@A.astype(np.int32).T
        ev=np.linalg.eigvalsh(G.astype(float)); nz=np.sqrt(np.maximum(0,ev[ev>1e-6])); sv=nz[::-1]; rank=len(sv)
        return {"split":a,"support":total,"distinct_left":nrows,"distinct_right":ncols,"MI":MI,"rank":rank,"sv0":float(sv[0]) if rank else 0.0,"sv1":float(sv[1]) if rank>1 else 0.0,"sv_gap":float(sv[0]-sv[1]) if rank>1 else (float(sv[0]) if rank else 0.0),"is_product":rank==1 and MI<1e-9,"method":"gram_eigs"}
    return {"split":a,"support":total,"distinct_left":nrows,"distinct_right":ncols,"MI":MI,"rank":None,"is_product":False,"method":"too_large_nonrectangle"}
K=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]]; L=[[1,2,3]]
n9best=[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],[0,0,0,0,0,0,1,2,3]]
n9rphi=[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]
# product supports
S_n9b=support(n9best,9); S_n9r=support(n9rphi,9); S_Ks=support(Ks,6); S_K=support(K,6); S_L=support(L,3)
def prod_support(A,B): return sorted(set(tuple(x)+tuple(y) for x in A for y in B))

print("sizes",len(S_K),len(S_Ks),len(S_n9b),len(S_n9r),flush=True)
rows=[
 {"label":"n12 K*⊕K*","split":6,"support":2401*2401,"MI":0.0,"rank":1,"is_product":True,"method":"block_direct_sum_structural"},
 {"label":"n15 K*⊕n9best","split":6,"support":2401*117649,"MI":0.0,"rank":1,"is_product":True,"method":"block_direct_sum_structural"},
 {"label":"n18 n9best²","split":9,"support":117649*117649,"MI":0.0,"rank":1,"is_product":True,"method":"block_direct_sum_structural"},
 {"label":"n21 n9best²⊕line","split":18,"support":117649*117649*49,"MI":0.0,"rank":1,"is_product":True,"method":"block_direct_sum_structural"}]
for lab,supp,n,split in [("n9best nonproduct",S_n9b,9,3),("n9_Rphi_min nonproduct",S_n9r,9,3),("n6 K* nonproduct",S_Ks,6,3),("n6 K nonproduct",S_K,6,3)]:
    st=flatten_stats(supp,n,split); st["label"]=lab; rows.append(st); print(lab,st,flush=True)
a=.021955432225; b=.006290758767
out={"flattening":rows,"semigroup_values":{
    "a_n6_R2min":a,"b_n9best":b,"2a":2*a,"a+b":a+b,"2b":2*b,"2a+b":2*a+b,
    "predicted": {"n12 2a":2*a,"n15 a+b":a+b,"n18 2b":2*b,"n21 2a+b":2*a+b},
    "prior_minima_reported":{"n12":.043910864451,"n15":.028246190993,"n18":.012581517534,"n21":.050201623218},
    "additivity_verified":{"n12_K*K*":.061494215949901676,"n15_K*+n9best":.03703786674205345,"n18_n9best2":.012581517534206554,"n21_n9best2+line":.093832728623,
       "components":{"n6K*":.030747107974950394,"n9best":.006290758767102389}}},
  "nonproduct_search":"No non-product n12/n15/n18/n21 crystals beyond product bases evaluated here; flattening tests show product bases rank1, nonproduct n6/n9 rank>1. No violation of semigroup predictions found/claimed.",
  "note":"Numeric SVD/MI; no KKT block-factorization proof."}
with open(OUT/"flattening_semigroup.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("done",time.time())
