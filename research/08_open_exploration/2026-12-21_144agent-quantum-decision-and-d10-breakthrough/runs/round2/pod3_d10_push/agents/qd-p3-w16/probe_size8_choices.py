#!/usr/bin/env python3
"""Probe alternative maximum independent sets for the 290 size-8 cosets of
type allowed16: check compatibility with current neighboring large fibers and
whether replacing one small fiber expands a neighbor's allowed mask."""
from pathlib import Path
import itertools,json,time
import numpy as np
RD=Path(__file__).resolve().parent; N=16807
POW=np.array([7**k for k in range(5)],dtype=np.int64)
OFFS5=np.array(list(itertools.product((-1,0,1),repeat=5)),dtype=np.int64)
def dec(idx): return np.stack([(idx//(7**k))%7 for k in range(5)],axis=-1)
def enc(d): return (np.asarray(d,dtype=np.int64)*POW).sum(axis=-1)
z=np.load(RD/'structure_data.npz')
used=z['used']; counts=z['counts']; offs=z['fiber_offs']; flat=z['fiber_flat']; allowed=np.unpackbits(z['allowed_packed'],axis=1).astype(bool)[:,:N]; Nfib=np.unpackbits(z['Nfib_packed'],axis=1).astype(bool)[:,:N]
g=np.load(RD/'coset_graph.npz'); edges=g['edges']
adj=[[] for _ in range(len(used))]
for i,j in edges: adj[int(i)].append(int(j))
# size8 allowed16 group
i8=[i for i in range(len(used)) if counts[i]==8 and allowed[i].sum()==16]
assert len(i8)==290
M=allowed[i8[0]]; pts=np.flatnonzero(M); n=len(pts); coords=dec(pts)
edges_small=[]
for a in range(n):
    if a+1<n:
        diff=np.abs(coords[a+1:]-coords[a]); diff=np.minimum(diff,7-diff)
        bad=np.flatnonzero(np.all(diff<=1,axis=1))
        for j in bad: edges_small.append((a,a+1+int(j)))
# enumerate all max IS size8
maxsets=[]
for mask in range(1<<16):
    if mask.bit_count()!=8: continue
    if any((mask>>a&1) and (mask>>b&1) for a,b in edges_small): continue
    maxsets.append(mask)
print('maxsets',len(maxsets))
# neighborhoods of each alt set as bool over inner Z7^5
Nsets=[]
for mask in maxsets:
    S=pts[[j for j in range(16) if mask>>j&1]]
    occ=np.zeros(N,dtype=bool); occ[S]=True; arr=occ.reshape((7,)*5)
    for ax in range(5): arr=arr|np.roll(arr,1,axis=ax)|np.roll(arr,-1,axis=ax)
    Nsets.append(arr.reshape(-1))
Nsets=np.array(Nsets)
cur_mask=maxsets.index(next(m for m in maxsets if set(pts[[j for j in range(16) if m>>j&1]])==set(flat[offs[i8[0]]:offs[i8[0]+1]])))
print('current maxset index',cur_mask,'N size',int(Nsets[cur_mask].sum()))
# neighbor types for these size8 cosets
from collections import Counter
print('neighbor size profiles:',Counter(tuple(sorted(int(counts[j]) for j in adj[i])) for i in i8))
# For each size8 coset i, alternatives compatible with all neighbor current fibers:
# precompute for each neighbor large L allowed_external contribution and current fiber conflict mask Nfib[L]
stats={'compatible_alt_counts':[],'max_allowed_increase':0,'increases':[]}
t0=time.time()
for idx_i,i in enumerate(i8):
    nbrs=adj[i]
    # U_other for each neighbor L: union Nfib over L's neighbors except i
    # compute compat mask for S' with current large fibers: S' must avoid Nfib[L] for all L in nbrs
    # Since Nfib[L] is neighborhood of S_L.  We'll test intersection per maxset.
    compat=[]
    for mid in range(len(maxsets)):
        ok=True
        for L in nbrs:
            if bool((Nsets[mid] & Nfib[L]).any()): # S' points inside N(S_L) -> conflict
                ok=False; break
        if ok: compat.append(mid)
    stats['compatible_alt_counts'].append(len(compat))
    # For each compatible alt, compute allowed size expansion for neighbors and max
    best_inc=0; best_info=None
    for L in nbrs:
        # U_other = OR Nfib[j] for j in adj[L] except i
        U=np.zeros(N,dtype=bool)
        for j in adj[L]:
            if j!=i: U |= Nfib[j]
        for mid in compat:
            Mnew=~(U | Nsets[mid])
            sz=int(Mnew.sum())
            cur=int(allowed[L].sum())
            inc=sz-cur
            if inc>best_inc:
                best_inc=inc; best_info={'i':int(i),'L':int(L),'alt':mid,'cur_allowed':cur,'new_allowed':sz,
                                          'alt_compatible_with_SL':True}
    if best_inc>stats['max_allowed_increase']:
        stats['max_allowed_increase']=best_inc
    if best_inc>0:
        stats['increases'].append(best_info)
    if idx_i%50==0: print('done',idx_i,'time',round(time.time()-t0,1),flush=True)
print('stats: compatible alt counts min/median/max',min(stats['compatible_alt_counts']),int(np.median(stats['compatible_alt_counts'])),max(stats['compatible_alt_counts']))
print('max_allowed_increase',stats['max_allowed_increase'],'num increases',len(stats['increases']))
print('examples',stats['increases'][:5])
with open(RD/'size8_choices_probe.json','w') as f: json.dump(stats,f,indent=1)
