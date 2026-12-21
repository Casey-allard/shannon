#!/usr/bin/env python3
"""Analyze the d=5 M=367 seed: conflict-count spectrum and local moves."""
import time, json
import numpy as np
import d5lib as L

t0=time.time()
Pts=L.load_seed()
print("seed shape",Pts.shape,"time",round(time.time()-t0,2),flush=True)
print("check_independent:",L.check_independent(Pts))
S=L.pts_to_bitset(Pts)
print("popcount",S.bit_count(),"time",round(time.time()-t0,2))
t=time.time(); cnb=L.get_cnb(); print("cnb built",round(time.time()-t,2),"total",round(time.time()-t0,2),flush=True)
t=time.time(); A=L.free_mask(S); print("free vertices (should 0):",A.bit_count(),"scan time",round(time.time()-t,4))
t=time.time(); cnt=L.conflict_counts(S); print("cnt counts",round(time.time()-t,4))
vals,cnts=np.unique(cnt,return_counts=True)
print("cnt distribution:",dict(zip(vals.tolist(),cnts.tolist())))
# 1-1 swaps: cnt[v]==1, v not in S
idx=np.flatnonzero((cnt==1)&~np.isin(np.arange(L.N),L.bits_to_np(S)))
print("vertices with cnt==1:",int((cnt==1).sum()),"not in S:",idx.size)
# find blocker group sizes for cnt==1 vertices: blocker is the unique s in S with v in cn[s]
Sidx=L.bits_to_np(S)
# For each v with cnt==1, check which s blocks: cn of s contains v
# use CNI: for each s in S, its neighborhood; count how many cnt==1 neighbors
blocked_by={}
mask1=np.zeros(L.N,dtype=bool); mask1[idx]=True
for s in Sidx:
    nb=L.CNI[s].astype(np.int64)
    c=int(mask1[nb].sum())
    if c: blocked_by[int(s)]=c
arr=np.array(list(blocked_by.values()))
print("num S points with cnt1-neighbors:",len(arr),"min/max/mean",arr.min(),arr.max(),round(arr.mean(),2))
# (1,2) augmentation test: for each s, A_s = vertices with cnt==1 blocked uniquely by s
# plus free (none). Check if A_s contains two non-adjacent vertices.
t=time.time(); found=None
for s in Sidx:
    nb=L.CNI[s].astype(np.int64)
    cand=nb[mask1[nb]]
    if cand.size>=2:
        # check pairwise non-conflict among cand: need u,w with w not in cn[u]
        for u in cand:
            cnu=L.CNI[u].astype(np.int64)
            other=np.setdiff1d(cand,cnu,assume_unique=False)
            # also exclude u itself (in cnu)
            if other.size:
                found=(int(s),int(u),int(other[0])); break
    if found: break
print("(1,2)-augment found:",found,"scan time",round(time.time()-t,2))
out={"seed_n":int(len(Pts)),"free_vertices":int(A.bit_count()),
     "cnt_distribution":{int(k):int(v) for k,v in zip(vals,cnts)},
     "cnt1_vertices":int(idx.size),"cnt1_not_in_S":int(idx.size),
     "num_blockers_with_cnt1":len(arr) if len(arr) else 0,
     "blocks_min":int(arr.min()) if len(arr) else None,"blocks_max":int(arr.max()) if len(arr) else None,
     "augment_1_2":found}
json.dump(out,open("seed_analysis.json","w"),indent=1)
