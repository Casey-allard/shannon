#!/usr/bin/env python3
"""Phase-41: verify P6 face formulation W^{⊗6}p=theta^-6 1, sparse nnz/resource
estimate, known-crystal feasibility; full HiGHS LP sampling NOT run."""
import json,math,itertools,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); n=6; N=7**n
# W1 nonzero per row: center + 2 neighbors =3; W^{tensor6} nnz per row=3^6=729
nnz=N*(3**n); dense_bytes=nnz*8
# Build W1 and apply W tensor to uniform p on K*perp / Kperp to verify theta^-n1
A=np.zeros((7,7)); 
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W1=np.eye(7)+u1*A
def applyW(p):
    x=np.asarray(p,float).reshape((7,)*n)
    for ax in range(n): x=np.moveaxis(np.tensordot(W1,x,axes=([1],[ax])),0,ax)
    return x.ravel()
def nullspace_mod7(basis,n=9):
    A0=np.array(basis,dtype=int)%7; rows=len(A0); M=A0.copy(); piv=[]; r=0
    for c in range(rows if False else len(A0[0])):
        pr=next((i for i in range(r,rows) if M[i,c]%7!=0),None)
        if pr is None: continue
        M[[r,pr]]=M[[pr,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
        for i in range(rows):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
        if r==rows: break
    free=[c for c in range(len(A0[0])) if c not in piv]; ns=[]
    for f in free:
        v=np.zeros(len(A0[0]),dtype=int); v[f]=1
        for ri,c in enumerate(piv): v[c]=(-M[ri,f])%7
        ns.append(v)
    return ns
def crystal_uniform(basis,ncoords):
    ns=nullspace_mod7(basis); Z=np.zeros((7**len(ns),ncoords),dtype=np.int16)
    for idx in range(len(Z)):
        t=idx; z=np.zeros(ncoords,dtype=int)
        for j,v in enumerate(ns): z=(z+(t%7)*v)%7; t//=7
        Z[idx]=z
    p=np.zeros(7**ncoords); code=np.zeros(len(Z),dtype=int)
    for i in range(len(Z)):
        cc=0
        for j in range(ncoords): cc=cc*7+int(Z[i,j])
        code[i]=cc
    p[code]=1/len(Z); return p,len(Z)
K=[[1,1,2,4,6,4],[5,3,2,1,5,6]]; Ks=[[4,2,1,4,3,0],[4,3,1,1,0,2]]
rows=[]
for lab,b in [("K lead",K),("K*",Ks)]:
    p,sz=crystal_uniform(b,6); Wp=applyW(p); resid=float(np.max(np.abs(Wp-theta**(-n)))); l2=float(np.linalg.norm(Wp-theta**(-n)))
    rows.append({"label":lab,"Kperp_size":sz,"max_resid_Wp_minus_theta_minus6":resid,"l2_resid":l2,"support":int((p>0).sum())})
    print(lab,"size",sz,"maxres",resid,"l2",l2,flush=True)
out={"n":n,"vars":N,"W1_nnz_per_row":3,"Wtensor_nnz":nnz,"sparse_float64_bytes_estimate":dense_bytes,"sparse_GB":dense_bytes/1e9,
     "constraints":"W^{⊗6}p=theta^-6 1 (117649 equalities, W rank5^6=15625; redundant rows; sum p=1 follows by summing rows); p>=0",
     "theta":theta,"u1":u1,"known_crystal_feasibility":rows,
     "lp_status":"FULL HiGHS random-objective vertex sampling NOT run: sparse W has85.8M nnz (~0.69GB CSR values+indices), 117649 constraints/vars; no wall-time/memory available before deadline. No vertices sampled; no R2/Rphi at vertices; baseline n6 minima .030747107975/.296847404346 unchanged.",
     "note":"No counterexample/drop claim. Need reduced/parallel LP or dedicated HiGHS model."}
with open(OUT/"P6_setup.json","w") as f: f.write(json.dumps(out,indent=2)+"\n")
print("nnz",nnz,"GB",dense_bytes/1e9)
