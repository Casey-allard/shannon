#!/usr/bin/env python3
import os
for ev in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(ev,"1")
import itertools, math, json, time
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds, Bounds
from explore_vertices import cycle, complement, closed_walk_weight, sample_vertices, maximal_cliques

def strong_product(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool),B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M

def mwis_weight(A, weight):
    n=A.shape[0]
    edges=[]
    for i in range(n):
        for j in range(i+1,n):
            if A[i,j]: edges.append((i,j))
    if len(edges)==0:
        return float(np.max(weight)) if n else 0.0
    rows=[]; lb=[]; ub=[]
    for i,j in edges:
        row=np.zeros(n); row[i]=1; row[j]=1
        rows.append(row); lb.append(-np.inf); ub.append(1.0)
    cons=LinearConstraint(np.array(rows), np.array(lb), np.array(ub)) if rows else []
    res=milp(c=-weight, integrality=np.ones(n), bounds=Bounds(0,1), constraints=cons,
             options={'presolve':True,'time_limit':30,'mip_rel_gap':1e-12})
    if not res.success:
        raise RuntimeError(res.message)
    return float(-res.fun), res.x

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); Cb7=complement(C7)
    graphs={'C5':C5,'C7':C7,'Cbar7':Cb7}
    weights={}; vertices={}
    for name,A in graphs.items():
        w,c4,c5=closed_walk_weight(A); weights[name]=w
        verts,cl,mi=sample_vertices(A,w,ndir=1500,seed=1)
        # dedupe more finely
        uniq={}
        for v in verts:
            key=tuple(np.round(v,6))
            uniq.setdefault(key,v)
        vertices[name]=list(uniq.values())
        print(name,'num vertices',len(vertices[name]),'w0',w[0])
    # Print distinct vertex types with more precision
    for name in graphs:
        print('---',name)
        seen=set()
        for v in vertices[name]:
            key=tuple(np.round(np.sort(v),5))
            if key in seen: continue
            seen.add(key)
            print('  ',np.array2string(v,precision=10,suppress_small=True))
    pairs=[('C5','C5'),('C5','C7'),('C5','Cbar7'),('C7','C7'),('C7','Cbar7')]
    for g,h in pairs:
        G,H=graphs[g],graphs[h]; P=strong_product(G,H)
        bvs=vertices[g]; cvs=vertices[h]
        worst=(0.0,None)
        t0=time.time(); count=0
        for ib,b in enumerate(bvs):
            for ic,c in enumerate(cvs):
                wt=np.kron(b,c)
                val,x=mwis_weight(P,wt); count+=1
                if val>worst[0]:
                    worst=(val,(ib,ic,b,c,x))
        print(f"{g} x {h}: pairs={count} worst weighted independent set = {worst[0]:.12f} time {time.time()-t0:.2f}s")
        if worst[0]>1+1e-9:
            print('  VIOLATION candidate! b=',worst[1][2],'c=',worst[1][3])
            print('  x=',worst[1][4])
