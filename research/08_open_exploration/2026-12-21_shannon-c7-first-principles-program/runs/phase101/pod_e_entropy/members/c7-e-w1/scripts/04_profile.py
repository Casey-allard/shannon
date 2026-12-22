#!/usr/bin/env python3
"""Greedy low-weight flag determined mass profile."""
import json,time
import numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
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
out={}
for name in ['n21','n24new','n30new']:
    f=np.load(OUT/f'pairs_{name}.npz'); z=f['z'].astype(np.int64)%7; q=f['q']; d=int(f['d']); N=int(f['N'])
    basis=[]; bidx=[]
    for i in range(N):
        v=z[i].copy()
        for b in basis:
            pc=int(np.flatnonzero(b)[0])
            if v[pc]: v=(v-int(v[pc])*b)%7
        nz=np.flatnonzero(v)
        if len(nz):
            pc=int(nz[0]); basis.append(v*int(INV7[int(v[pc])])%7); bidx.append(i)
            if len(basis)==d: break
    B=np.array(basis); Binv=inv_mat(B)
    lam=(z@Binv)%7
    depths=np.array([int(np.flatnonzero(lam[i]).max())+1 for i in range(N)])
    prof=np.array([q[depths<=k].sum() for k in range(d+1)])
    print(name,'LOWWT depthcounts',np.bincount(depths,minlength=d+1).tolist(),flush=True)
    print(name,'mass cum',np.round(prof,4).tolist(),flush=True)
    out[name]={'lowwt_bidx':[int(x) for x in bidx],'lowwt_profile':prof.tolist()}
(OUT/'04_profile.json').write_text(json.dumps(out,indent=1))
