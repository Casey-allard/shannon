#!/usr/bin/env python3
"""Blocker-count analysis of points in allowed masks relative to current fiber.
For each used coset: f_S(y)=|N(y) cap S| computed by exact separable box sum.
Outside allowed points with f_S(y)=1 etc. are the raw material for k-swap LNS
and for candidate columns."""
from pathlib import Path
import json,time
import numpy as np
RD=Path(__file__).resolve().parent; N=16807
z=np.load(RD/'structure_data.npz')
used=z['used']; counts=z['counts']; offs=z['fiber_offs']; flat=z['fiber_flat']; allowed=np.unpackbits(z['allowed_packed'],axis=1).astype(bool)[:,:N]
def box_sum5(occ):
    arr=occ.reshape((7,)*5).astype(np.int32)
    for ax in range(5):
        arr=arr+np.roll(arr,1,axis=ax)+np.roll(arr,-1,axis=ax)
    return arr.reshape(-1)
mask_groups={}
for i in range(len(used)):
    key=allowed[i].tobytes(); mask_groups.setdefault(key,[]).append(i)
print('groups',len(mask_groups))
res={'groups':[]}
for gi,(key,idxs) in enumerate(sorted(mask_groups.items(),key=lambda kv:-len(kv[1]))):
    k=int(counts[idxs[0]]); sum_allowed=int(allowed[idxs[0]].sum())
    hist_rep=None; hist_variants=set(); out_counts={}
    for i in idxs:
        fib=flat[offs[i]:offs[i+1]]
        occ=np.zeros(N,dtype=np.int32); occ[fib]=1
        f=box_sum5(occ)
        ys=np.flatnonzero(allowed[i]); ys=ys[~np.isin(ys,fib)]
        cnts=f[ys]
        h={}
        for v in cnts.tolist(): h[v]=h.get(v,0)+1
        hs=tuple(sorted(h.items()))
        hist_variants.add(hs)
        if hist_rep is None: hist_rep=h
        out_counts[i]=h
    # include values for all zeros? points not in allowed irrelevant
    print('group',gi,'ncosets',len(idxs),'fsize',k,'allowed',sum_allowed,'blocker_hist_rep',dict(sorted(hist_rep.items())),'variants',len(hist_variants),flush=True)
    res['groups'].append({'group':gi,'ncosets':len(idxs),'fiber_size':k,'allowed_size':sum_allowed,
                          'blocker_hist_rep':dict(sorted(hist_rep.items())),'num_variants':len(hist_variants),
                          'coset_indices':[int(x) for x in idxs]})
with open(RD/'blocker_analysis_results.json','w') as f: json.dump(res,f,indent=1)
