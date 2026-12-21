#!/usr/bin/env python3
"""Enumerate candidate inner-set columns per coset/type:
  * translations of the current fiber that fit the allowed mask;
  * for small allowed masks, enumerate independent sets of maximum size
    (or a capped list of 2000 via DFS)."""
from pathlib import Path
import itertools,json,time,sys
import numpy as np
RD=Path(__file__).resolve().parent; N=16807
POW=np.array([7**k for k in range(5)],dtype=np.int64); OFFS5=np.array(list(itertools.product((-1,0,1),repeat=5)),dtype=np.int64)
def dec(idx): return np.stack([(idx//(7**k))%7 for k in range(5)],axis=-1)
def enc(d): return (np.asarray(d,dtype=np.int64)*POW).sum(axis=-1)
z=np.load(RD/'structure_data.npz'); used=z['used']; counts=z['counts']; offs=z['fiber_offs']; flat=z['fiber_flat']; allowed=np.unpackbits(z['allowed_packed'],axis=1).astype(bool)[:,:N]
mg={}
for i in range(len(used)): mg.setdefault(allowed[i].tobytes(),[]).append(i)
types=sorted(mg.values(),key=lambda v:-len(v))

def enum_max_is_small(pts, target, cap=5000):
    """Enumerate (up to cap) independent sets of size target in graph on pts (Z7^5)."""
    coords=dec(np.asarray(pts,dtype=np.int64)); n=len(pts)
    adj=[0]*n
    for i in range(n):
        if i+1<n:
            diff=np.abs(coords[i+1:]-coords[i]); diff=np.minimum(diff,7-diff)
            bad=np.flatnonzero(np.all(diff<=1,axis=1))
            for j in bad:
                jj=i+1+int(j); adj[i]|=1<<jj; adj[jj]|=1<<i
    sols=[]
    # DFS candidates as bitmask; use branch on vertices with memo? simple combination search
    # order vertices by degree desc
    order=sorted(range(n),key=lambda i:adj[i].bit_count())
    # recursive branch with forbidden mask
    sys.setrecursionlimit(10000)
    def rec(avail, chosen, need):
        if len(sols)>=cap: return
        if need==0:
            sols.append(tuple(int(pts[i]) for i in chosen)); return
        if avail.bit_count()<need: return
        # pick least index in avail
        low=avail&-avail; v=low.bit_length()-1
        # include v
        rec(avail & ~low & ~adj[v], chosen+[v], need-1)
        # exclude v
        rec(avail & ~low, chosen, need)
    rec((1<<n)-1, [], target)
    return sols

res={'types':[]}
for ti,idxs in enumerate(types):
    i0=idxs[0]; k=int(counts[i0]); S=np.sort(flat[offs[i0]:offs[i0+1]]); M=allowed[i0]
    # translations of S fitting M
    Sdig=dec(S); fits=[]; batch=2048
    for st in range(0,N,batch):
        sh=dec(np.arange(st,min(st+batch,N)))
        idx=enc((Sdig[None,:,:]+sh[:,None,:])%7)
        hit=M[idx]
        ok=np.flatnonzero(hit.all(axis=1))
        fits.extend((st+ok).tolist())
        if len(fits)>10000: break
    info={'type':ti,'ncosets':len(idxs),'k':k,'allowed':int(M.sum()),'translate_fits':len(fits),'first_fits':fits[:10]}
    print('type',ti,'n',len(idxs),'k',k,'allowed',int(M.sum()),'translate fits',len(fits),flush=True)
    if int(M.sum())<=60:
        pts=np.flatnonzero(M)
        sols=enum_max_is_small(pts,k,cap=3000)
        info['max_is_enumerated']=len(sols); info['max_is_cap_hit']=(len(sols)>=3000)
        info['max_is_sample']=[list(s) for s in sols[:5]]
        print('  enumerated max IS',len(sols),'cap_hit',info['max_is_cap_hit'],flush=True)
    res['types'].append(info)
    with open(RD/'enumerate_columns_results.json','w') as f: json.dump(res,f,indent=1)
print('done')
