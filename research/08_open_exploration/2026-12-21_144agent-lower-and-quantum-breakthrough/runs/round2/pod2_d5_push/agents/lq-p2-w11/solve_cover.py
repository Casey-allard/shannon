#!/usr/bin/env python3
"""Covering (exchange) formulation for the d5 K-exchange pool.

y_a in {0,1}: outside candidate a selected
z_i in {0,1}: seed vertex i removed
maximize  sum_a y_a - sum_i z_i
s.t.  y_a <= z_i            for i in C(a)
      y_a + y_b <= 1        for outside conflict edges (a,b)
      z_i <= sum_{a: i in C(a)} y_a     (support, optional)
"""
import json, sys, time
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.optimize import milp, linprog, LinearConstraint, Bounds

def load(K):
    d=np.load(f"pool_K{K}.npz")
    A=d["outside"]; s=d["seed"]
    conf_ptr=d["conf_ptr"]; conf_seed=d["conf_seed"]
    au=d["adj_u"]; av=d["adj_v"]
    return A,s,conf_ptr,conf_seed,au,av

def build(K, support=True, extra_rows=None):
    A,s,conf_ptr,conf_seed,au,av=load(K)
    no=len(A); ns=len(s)
    # active seeds
    active=np.unique(conf_seed)
    seeds=list(active)
    nz=len(seeds)
    sidx={int(si):j for j,si in enumerate(seeds)}
    # variable order: y[0:no], z[0:nz]
    nv=no+nz
    rows=[];cols=[];vals=[];ub=[]
    r=0
    # y_a - z_i <= 0
    for a in range(no):
        for kk in range(conf_ptr[a],conf_ptr[a+1]):
            i=int(conf_seed[kk])
            rows += [r,r]; cols += [a, no+sidx[i]]; vals += [1.0,-1.0]; ub.append(0.0); r+=1
    # y_a + y_b <=1
    for u,v in zip(au.tolist(),av.tolist()):
        rows += [r,r]; cols += [u,v]; vals += [1.0,1.0]; ub.append(1.0); r+=1
    if support:
        # z_i - sum_a y_a <=0 ; group candidates by seed
        by=dict()
        for a in range(no):
            for kk in range(conf_ptr[a],conf_ptr[a+1]):
                i=int(conf_seed[kk])
                by.setdefault(i,[]).append(a)
        for i in seeds:
            rows.append(r); cols.append(no+sidx[i]); vals.append(1.0)
            for a in by[i]:
                rows.append(r); cols.append(a); vals.append(-1.0)
            ub.append(0.0); r+=1
    if extra_rows is not None:
        for (cc,vv,bb) in extra_rows:
            for c,x in zip(cc,vv):
                rows.append(r); cols.append(c); vals.append(x)
            ub.append(bb); r+=1
    M=coo_matrix((np.array(vals),(np.array(rows),np.array(cols))),shape=(r,nv)).tocsc()
    c=np.concatenate([-np.ones(no), np.ones(nz)])
    return M,np.array(ub),c,no,nz,seeds

def lp_solve(M,ub,c,no,nz):
    # min c.x s.t. Mx<=ub, 0<=x<=1
    t0=time.time()
    res=linprog(c, A_ub=M, b_ub=ub, bounds=(0,1), method="highs")
    print("LP status",res.status,res.message,"fun",res.fun,"time",round(time.time()-t0,2),flush=True)
    x=res.x
    print("  sum y",x[:no].sum(),"sum z",x[no:].sum(),"maxy",x[:no].max(),"maxz",x[no:].max(),
          "frac y>1e-6",int(((x[:no]>1e-6)).sum()),"frac z>1e-6",int((x[no:]>1e-6).sum()),flush=True)
    return res

if __name__=="__main__":
    K=int(sys.argv[1]) if len(sys.argv)>1 else 3
    sup=(sys.argv[2]!="nosup") if len(sys.argv)>2 else True
    M,ub,c,no,nz,seeds=build(K,support=sup)
    print("K",K,"support",sup,"M",M.shape,"nz",M.nnz,"no",no,"nzvar",nz,flush=True)
    lp_solve(M,ub,c,no,nz)
