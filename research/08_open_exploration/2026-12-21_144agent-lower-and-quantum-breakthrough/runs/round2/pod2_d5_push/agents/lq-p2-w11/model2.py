#!/usr/bin/env python3
"""Covering formulation + maximal-clique cuts + subcube alpha cuts (k=1,2,3)."""
import itertools, sys, time
import numpy as np
from scipy.sparse import coo_matrix, vstack
from scipy.optimize import linprog
from model import build, load, encode, decode, D

ALPHA={1:3,2:10,3:33}

def add_subcube_rows(K, no, nz, active):
    seed,outside,au,av,conf_ptr,conf_seed=load(K)
    pos_out={int(q):i for i,q in enumerate(outside.tolist())}
    sidx={int(si):j for j,si in enumerate(active.tolist())}
    seed_pos={int(q):int(si) for si,q in enumerate(seed.tolist())}
    rows=[];cols=[];vals=[];ub=[]; r=0; nc=0
    coords=list(range(D))
    for k in [1,2,3]:
        alpha=ALPHA[k]
        for varying in itertools.combinations(coords,k):
            fixed=[c for c in coords if c not in varying]
            for fvals in itertools.product(range(7), repeat=len(fixed)):
                base=[0]*D
                for c,v in zip(fixed,fvals): base[c]=v
                o_list=[]; s_list=[]
                for vv in itertools.product(range(7), repeat=k):
                    p=base[:]
                    for c,x in zip(varying,vv): p[c]=x
                    q=encode(tuple(p))
                    j=pos_out.get(q)
                    if j is not None: o_list.append(j)
                    si=seed_pos.get(q)
                    if si is not None and int(si) in sidx: s_list.append(sidx[int(si)])
                if not o_list and not s_list: continue
                rhs=alpha-len(s_list)
                # sum_out y - sum_seed z <= rhs
                if len(o_list)+len(s_list) <= alpha: continue
                for j in o_list:
                    rows.append(r); cols.append(j); vals.append(1.0)
                for j in s_list:
                    rows.append(r); cols.append(no+j); vals.append(-1.0)
                ub.append(float(rhs)); r+=1; nc+=1
    M=coo_matrix((np.array(vals),(np.array(rows),np.array(cols))),shape=(r,no+nz)).tocsc()
    return M,np.array(ub),nc

def build2(K=3, cliques=True, subcubes=True, support=True):
    M,ub,c,no,nz,active,ncl=build(K,support=support,cliques=cliques)
    nsub=0
    if subcubes:
        Ms,ubs,nsub=add_subcube_rows(K,no,nz,active)
        from scipy.sparse import vstack
        M=vstack([M,Ms],format="csc"); ub=np.concatenate([ub,ubs])
    return M,ub,c,no,nz,active,ncl,nsub

if __name__=="__main__":
    t0=time.time(); M,ub,c,no,nz,active,ncl,nsub=build2(3)
    print("vars",no+nz,"rows",M.shape[0],"nnz",M.nnz,"clique",ncl,"subcube",nsub,"build",round(time.time()-t0,1),flush=True)
    t0=time.time()
    res=linprog(c,A_ub=M,b_ub=ub,bounds=(0,1),method="highs-ipm",options={"time_limit":300})
    print("LP",res.status,res.message,"min",res.fun,"gain_bound",-res.fun if res.fun is not None else None,"t",round(time.time()-t0,1),flush=True)
    if res.x is not None:
        x=res.x; print("sumy",x[:no].sum(),"sumz",x[no:].sum(),"maxy",x[:no].max(),"maxz",x[no:].max(),flush=True)
        np.save("lp_solution_model2.npy",x)
