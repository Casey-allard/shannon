#!/usr/bin/env python3
"""Exact maximum independent set inside small allowed masks (<=64 vertices)
of the canonical d10 134753 cosets, via HiGHS MILP and branching enumeration."""
from pathlib import Path
import itertools,json,time,sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix
RD=Path(__file__).resolve().parent
N=16807
POW=np.array([7**k for k in range(5)],dtype=np.int64)
def dec(idx): return np.stack([(idx//(7**k))%7 for k in range(5)],axis=-1)
def enc(d): return (np.asarray(d,dtype=np.int64)*POW).sum(axis=-1)
z=np.load(RD/'structure_data.npz')
used=z['used']; counts=z['counts']; offs=z['fiber_offs']; flat=z['fiber_flat']
allowed=np.unpackbits(z['allowed_packed'],axis=1).astype(bool)[:,:N]
print('loaded',used.shape,allowed.shape)
allpts=dec(np.arange(N)); offs_arr=np.array(list(itertools.product((-1,0,1),repeat=5)),dtype=np.int64)
def conflict_mask(v):
    # boolean length N: points confusable with v (including v)
    return None
# For each small allowed size, solve exact MIS on allowed induced subgraph
res={'small_cosets':[],'by_fiber_size':{}}
for k in [8,19,26]:
    idxs=np.where(counts==k)[0]
    print('fiber size',k,'n',len(idxs),'allowed sizes',sorted(set(int(allowed[i].sum()) for i in idxs)))
    results=[]
    for i in idxs:
        pts=np.flatnonzero(allowed[i]); n=len(pts)
        # build conflict graph: pairwise cyclic Chebyshev <=1 in Z7^5
        coords=allpts[pts]
        # sparse edge list via digits difference
        edges=[]
        for a in range(n):
            diff=np.abs(coords[a+1:]-coords[a]); diff=np.minimum(diff,7-diff)
            bad=np.flatnonzero(np.all(diff<=1,axis=1))+a+1
            for b in bad: edges.append((a,int(b)))
        rows=[];cols=[]
        for r,(a,b) in enumerate(edges): rows += [r,r]; cols += [a,b]
        A=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(edges),n)).tocsr()
        r0=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),
                constraints=LinearConstraint(A,-np.inf,np.ones(len(edges))),
                options={'mip_rel_gap':0.0,'time_limit':60})
        val=int(round(-r0.fun)) if r0.fun is not None else None
        x=np.rint(r0.x).astype(int) if r0.x is not None else None
        chosen=[int(pts[j]) for j in range(n) if x is not None and x[j]==1]
        results.append({'coset_i':int(i),'coset':int(used[i]),'fiber_size':int(k),'allowed_size':int(n),'alpha':val,'status':int(r0.status),'chosen':chosen})
        print('  i',int(i),'c',int(used[i]),'allowed',n,'edges',len(edges),'alpha',val,'status',int(r0.status))
    res['small_cosets'].extend(results)
    res['by_fiber_size'][str(k)]={'n':len(idxs),'max_alpha':max(r['alpha'] for r in results),'gains':[r['alpha']-k for r in results if r['alpha'] is not None and r['alpha']>k]}
with open(RD/'small_allowed_exact.json','w') as f: json.dump(res,f,indent=1)
print('summary',{k:v for k,v in res['by_fiber_size'].items()})
