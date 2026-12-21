#!/usr/bin/env python3
import numpy as np, itertools, time, json
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
from explore1 import (cycle, path, petersen, comp, sp, maximal_cliques, weights_exact_float,
                      C_vertices)

def mwis_milp(A, wt):
    n=len(wt)
    ei,ej=np.where(np.triu(A,1))
    m=len(ei)
    if m==0:
        x=np.ones(n); return float(np.sum(wt)), x
    rows=np.repeat(np.arange(m),2)
    cols=np.empty(2*m,dtype=int); cols[0::2]=ei; cols[1::2]=ej
    data=np.ones(2*m)
    M=coo_matrix((data,(rows,cols)),shape=(m,n)).tocsr()
    res=milp(c=-np.asarray(wt,float), constraints=LinearConstraint(M,-np.inf,np.ones(m)),
             integrality=np.ones(n), bounds=Bounds(0,1), options={'disp':False})
    if not res.success:
        raise RuntimeError(res.message)
    return float(-res.fun), res.x

def search_pair(A,VA,B,VB,verbose=False):
    P=sp(A,B)
    nA=A.shape[0]; nB=B.shape[0]
    best=(-1,None,None,None)
    cnt=0
    for ia,b in enumerate(VA):
        for ib,c in enumerate(VB):
            wt=np.outer(b,c).ravel()
            val,x=mwis_milp(P,wt)
            cnt+=1
            if val>best[0]:
                best=(val,b.copy(),c.copy(),x.copy())
    return best

if __name__=='__main__':
    graphs={'P3':path(3),'P4':path(4),'P5':path(5),'P6':path(6),'C4':cycle(4),'C5':cycle(5),'C7':cycle(7),'Cbar7':comp(cycle(7))}
    CV={}; W={}
    for name,A in graphs.items():
        V,w,_,_,_=C_vertices(A); CV[name]=V; W[name]=w
        print(name,'verts',len(V),'w max',w.max(),flush=True)
    pairs=[('P3','P3'),('P3','P4'),('P3','P5'),('P3','P6'),('P3','C5'),('P3','C7'),('P3','Cbar7'),
           ('P4','P4'),('P4','P5'),('P4','P6'),('P4','C5'),('P4','C7'),
           ('P5','P5'),('P5','P6'),('P5','C5'),
           ('P6','P6'),('P6','C5'),('P6','C7'),('P6','Cbar7'),
           ('C4','P4'),('C4','C5'),('C4','C7'),('C4','P6'),
           ('C5','C5'),('C5','C7'),('C5','Cbar7'),
           ('C7','C7'),('C7','Cbar7'),('Cbar7','Cbar7')]
    results={}
    for a,b in pairs:
        t0=time.time()
        val,bb,cc,x=search_pair(graphs[a],CV[a],graphs[b],CV[b])
        results[(a,b)]=(val,bb,cc,x)
        print(f"{a:6s} x {b:6s} n={graphs[a].shape[0]*graphs[b].shape[0]:2d} pairs={len(CV[a])*len(CV[b]):4d} max={val:.9f} {'*** VIOLATION ***' if val>1+1e-8 else ''} time={time.time()-t0:.1f}",flush=True)
    # save best violating found
    viol=[(k,v) for k,v in results.items() if v[0]>1+1e-8]
    print('violations:',[(k,round(v[0],9)) for k,v in viol])
    np.savez('search_results.npz', **{f'{a}__{b}__val':np.array(results[(a,b)][0]) for a,b in pairs})
    import pickle
    with open('best_vectors.pkl','wb') as f: pickle.dump(results,f)
