#!/usr/bin/env python3
"""Collect |F|, greedy size for every valid k=2 quotient subspace H <= F7^5."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lead_k2_quotient as K

rng = np.random.default_rng(1)
pivots = [(p1,p2) for p1 in range(5) for p2 in range(p1+1,5)]
rows = []
t0 = time.time()
for (p1,p2) in pivots:
    for p1_,p2_,npiv,r1,r2 in K.rref_subspaces(p1,p2):
        n=len(r1)
        r1e=r1[:,None,:]; r2e=r2[:,None,:]
        Y=(K.B[None,:,npiv]-K.B[None,:,[p1]]*r1e[:,:,npiv]-K.B[None,:,[p2]]*r2e[:,:,npiv])%7
        codes=K.encode3(Y)
        valid=np.all(codes[:,1:]!=0,axis=1)
        idx=np.nonzero(valid)[0]
        if len(idx)==0: continue
        codesv=codes[idx]; nv=len(idx)
        # fsize per H
        Fbool=np.zeros((nv,343),dtype=bool)
        Fbool[np.arange(nv)[:,None],codesv[:,1:]]=True
        fsize=Fbool.sum(axis=1)
        # greedy
        selected=np.zeros((nv,343),dtype=bool); forbidden=np.zeros((nv,343),dtype=bool)
        size=np.zeros(nv,dtype=np.int32); priorities=rng.random((nv,343)); rowa=np.arange(nv)
        for step in range(12):
            avail=(~forbidden)&(~selected)
            score=np.where(avail,priorities,-1.0)
            nxt=np.argmax(score,axis=1); can=avail[rowa,nxt]
            if not np.any(can): break
            sr=rowa[can]; nc=nxt[can]
            selected[sr,nc]=True; size[sr]+=1
            diffcodes=K.SUB[:,nc].T
            conflict=Fbool[sr[:,None],diffcodes]
            forbidden[sr]|=conflict
        for jj,h in enumerate(idx):
            rows.append((pivots.index((p1,p2)), int(r1[h,0]),int(r1[h,1]),int(r1[h,2]),int(r1[h,3]),int(r1[h,4]),
                         int(r2[h,0]),int(r2[h,1]),int(r2[h,2]),int(r2[h,3]),int(r2[h,4]),
                         int(fsize[jj]), int(size[jj])))
    print('done pivot',(p1,p2),'elapsed',round(time.time()-t0,1),flush=True)
arr=np.array(rows,dtype=np.int16)
np.savez_compressed(HERE/'lead_k2_all_valid.npz', arr=arr, pivots=np.array(pivots,dtype=np.int16))
print('total valid',len(arr),'time',round(time.time()-t0,1))
# quick summary
fs=arr[:,11]; gs=arr[:,12]
print('fsize min/max/mean',fs.min(),fs.max(),fs.mean())
print('greedy hist',dict(zip(*np.unique(gs,return_counts=True))))
for thr in [150,160,170,180,190,200]:
    m=fs<=thr
    if m.any(): print('fsize<=',thr,'count',int(m.sum()),'max greedy',int(gs[m].max()),'greedy hist',dict(zip(*np.unique(gs[m],return_counts=True))))
