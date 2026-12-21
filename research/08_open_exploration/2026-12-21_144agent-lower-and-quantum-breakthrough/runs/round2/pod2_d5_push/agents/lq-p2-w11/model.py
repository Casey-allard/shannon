#!/usr/bin/env python3
"""Strengthened covering formulation with all maximal-clique inequalities."""
import itertools, json, time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog

D=5
PAIR_OFFS=list(itertools.product((0,1),repeat=D))
ALL_OFFS=list(itertools.product((-1,0,1),repeat=D))

def encode(p):
    idx=0
    for x in p: idx=idx*7+x
    return idx

def decode(idx):
    out=[0]*D
    for i in range(D-1,-1,-1):
        out[i]=idx%7; idx//=7
    return tuple(out)

def load(K):
    d=np.load(f"pool_K{K}.npz")
    return d["seed"],d["outside"],d["adj_u"],d["adj_v"],d["conf_ptr"],d["conf_seed"]

def build(K=3, support=True, cliques=True):
    seed,outside,au,av,conf_ptr,conf_seed=load(K)
    no=len(outside); ns=len(seed)
    active=np.unique(conf_seed)
    sidx={int(si):j for j,si in enumerate(active)}
    nz=len(active); nv=no+nz
    rows=[];cols=[];vals=[];ub=[]
    r=0
    # 1 y_a - z_i <=0
    for a in range(no):
        for kk in range(conf_ptr[a],conf_ptr[a+1]):
            i=int(conf_seed[kk])
            rows += [r,r]; cols += [a,no+sidx[i]]; vals += [1.0,-1.0]; ub.append(0.0); r+=1
    # 2 outside conflict edges
    for u,v in zip(au.tolist(),av.tolist()):
        rows += [r,r]; cols += [u,v]; vals += [1.0,1.0]; ub.append(1.0); r+=1
    # 3 support
    if support:
        by={}
        for a in range(no):
            for kk in range(conf_ptr[a],conf_ptr[a+1]):
                by.setdefault(int(conf_seed[kk]),[]).append(a)
        for i in sorted(by):
            rows.append(r); cols.append(no+sidx[i]); vals.append(1.0)
            for a in by[i]:
                rows.append(r); cols.append(a); vals.append(-1.0)
            ub.append(0.0); r+=1
    ncl=0
    if cliques:
        # index maps
        pos_out={int(q):i for i,q in enumerate(outside.tolist())}
        seed_map={int(q):i for i,q in enumerate(seed.tolist())}
        seen=set()
        for a in range(7**D):
            base=decode(a)
            o_list=[]; s_list=[]
            for off in PAIR_OFFS:
                q=encode(tuple((x+o)%7 for x,o in zip(base,off)))
                j=pos_out.get(q)
                if j is not None: o_list.append(j)
                k=seed_map.get(q)
                if k is not None: s_list.append(k)
            if not o_list: continue
            if len(s_list)>1: raise RuntimeError("seed-independent clique with >1 seed")
            if s_list:
                key=(s_list[0],)+tuple(sorted(o_list))
                if key in seen: continue
                seen.add(key)
                # sum y_a - z_i <=0
                for j in o_list:
                    rows.append(r); cols.append(j); vals.append(1.0)
                rows.append(r); cols.append(no+sidx[s_list[0]]); vals.append(-1.0)
                ub.append(0.0); r+=1; ncl+=1
            elif len(o_list)>=2:
                key=tuple(sorted(o_list))
                if key in seen: continue
                seen.add(key)
                for j in o_list:
                    rows.append(r); cols.append(j); vals.append(1.0)
                ub.append(1.0); r+=1; ncl+=1
    M=coo_matrix((np.array(vals),(np.array(rows),np.array(cols))),shape=(r,nv)).tocsc()
    c=np.concatenate([-np.ones(no), np.ones(nz)])
    return M,np.array(ub),c,no,nz,active,ncl

if __name__=="__main__":
    K=int(__import__('sys').argv[1]) if len(__import__('sys').argv)>1 else 3
    t0=time.time(); M,ub,c,no,nz,active,ncl=build(K)
    print("K",K,"vars",no+nz,"y",no,"z",nz,"rows",M.shape[0],"nnz",M.nnz,"clique_rows",ncl,"build_s",round(time.time()-t0,2),flush=True)
    t0=time.time(); res=linprog(c,A_ub=M,b_ub=ub,bounds=(0,1),method="highs")
    print("LP fun",res.fun,"gain",-res.fun,"time",round(time.time()-t0,2),flush=True)
    x=res.x
    print(" sumy",x[:no].sum(),"sumz",x[no:].sum(),"maxy",x[:no].max(),"maxz",x[no:].max(),flush=True)
