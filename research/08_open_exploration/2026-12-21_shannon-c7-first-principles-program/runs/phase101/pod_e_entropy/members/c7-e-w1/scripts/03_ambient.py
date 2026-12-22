#!/usr/bin/env python3
"""p101-w1: map pair reps z (W pivot coords) to ambient y=z@L, verify entries in {0,+-1}.
Then search p_+(a) over ambient F7^n: hill climbing + support-k exhaustive (FFT)."""
import json, sys, time, itertools, os
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEM=HERE.parent; OUT=MEM/'outputs'
P100=Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w2/outputs")
pstar=0.526047541800843515323827385989659804076866996857
INV7=np.array([0,1,4,5,2,3,6],dtype=np.int64)
def inv_mat(B):
    d=B.shape[0]; A=np.hstack([B%7,np.eye(d,dtype=np.int64)])
    for c in range(d):
        nz=np.flatnonzero(A[c:,c]); pr=c+int(nz[0])
        if pr!=c: A[[c,pr]]=A[[pr,c]]
        A[c]=(A[c]*INV7[int(A[c,c])])%7
        for i in range(d):
            if i!=c and A[i,c]: A[i]=(A[i]-A[i,c]*A[c])%7
    return A[:,d:]
rec={}
for name in ['n21','n24new','n30new']:
    f=np.load(OUT/f'pairs_{name}.npz'); z=f['z'].astype(np.int64)%7; q=f['q']; d=int(f['d']); N=int(f['N'])
    Df=np.load(P100/f'D_{name}.npz'); Dm=Df['D'].astype(np.int64)%7; wt=Df['wt']
    n=Dm.shape[1]
    # find d independent rows of Dm
    rows=[]
    cur=np.zeros((0,n),dtype=np.int64)
    for i in range(len(Dm)):
        cand=Dm[i]
        # rank check incrementally via elimination cheap: use L.rank? use np
        M=np.vstack([cur,cand]) if len(cur) else cand[None]
        # rref quick
        A=M.copy(); ranks=0
        for c in range(n):
            nz=np.flatnonzero(A[ranks:,c])
            if len(nz)==0: continue
            pr=ranks+int(nz[0]); A[[ranks,pr]]=A[[pr,ranks]]
            A[ranks]=(A[ranks]*INV7[int(A[ranks,c])])%7
            rr=np.flatnonzero(A[ranks+1:,c])+ranks+1
            if len(rr): A[rr]=(A[rr]-A[rr,c,None]*A[ranks][None,:])%7
            ranks+=1
            if ranks==M.shape[0]: break
        if ranks>len(cur):
            rows.append(i); cur=M
            if len(rows)==d: break
    sel=np.array(rows); Zsel=Dm[sel][:, :d] if False else None
    # pivot columns: use w2 piv? piv likely first d. Verify z==Dm[:,0:d]
    piv=json.loads((OUT/'01_prep.json').read_text())['rep'][name]
    # derive piv from H_npz D
    Hf=np.load(P100/f'H_{name}.npz'); pivs=Hf['p'] # wrong; use rank piv from phase? recompute rank piv
    # recompute pivot cols of Dm
    A=Dm.copy(); ranks=0; pivcols=[]
    for c in range(n):
        nz=np.flatnonzero(A[ranks:,c])
        if len(nz)==0: continue
        pr=ranks+int(nz[0]); A[[ranks,pr]]=A[[pr,ranks]]
        A[ranks]=(A[ranks]*INV7[int(A[ranks,c])])%7
        rr=np.flatnonzero(A[ranks+1:,c])+ranks+1
        if len(rr): A[rr]=(A[rr]-A[rr,c,None]*A[ranks][None,:])%7
        pivcols.append(int(c)); ranks+=1
        if ranks==d: break
    pivcol=np.array(pivcols)
    assert len(pivcol)==d, pivcol
    Zsel=Dm[sel][:,pivcol]; Dsel=Dm[sel]
    L=(inv_mat(Zsel)@Dsel)%7
    Y=(z@L)%7
    # check all entries in {0,1,6} and weight matches wt? need map pair order to original indices - skip weight check, just check entries
    assert set(np.unique(Y).tolist()) <= {0,1,6}, np.unique(Y)
    np.savez_compressed(OUT/f'ambient_{name}.npz',Y=Y.astype(np.int8),q=q,wt=wt[:0],n=n,d=d)
    # check L rank
    print(name,'L',L.shape,'Y nonzero counts',int((Y!=0).sum()),'unique',np.unique(Y,return_counts=True)[0].tolist(),flush=True)
    rec[name]=dict(L=L.tolist(),piv=pivcols,n=n)
    del Dm, A, z, Y
(OUT/'03_L.json').write_text(json.dumps(rec))
