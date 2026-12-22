#!/usr/bin/env python3
"""Export lambda tables in low-weight flag basis for D_B p_+ branch-and-bound."""
import json, numpy as np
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
pstar=0.526047541800843515323827385989659804076866996857
for name in ['n21','n24new','n30new']:
    f=np.load(OUT/f'pairs_{name}.npz'); z=f['z'].astype(np.int64)%7; wt=f['wt']; d=int(f['d']); N=int(f['N'])
    meta=json.loads((OUT/'01_prep.json').read_text())['rep'][name]
    Z=float(f['Z']); u=float(f['u'])
    theta=(1.0-1.0/Z)-pstar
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
    depth=np.array([int(np.flatnonzero(lam[i]).max())+1 for i in range(N)])
    with open(OUT/f'bib_{name}.txt','w') as fh:
        fh.write(f"{name} {d} {N} {len(bidx)}\n")
        fh.write(" ".join(str(int(x)) for x in bidx)+"\n")
        # for each depth k=1..d: rows with depth==k, list lam[0..k-1] and wt
        counts=[]
        for k in range(1,d+1):
            ids=np.flatnonzero(depth==k)
            counts.append(len(ids))
        fh.write(" ".join(str(int(x)) for x in counts)+"\n")
        for k in range(1,d+1):
            ids=np.flatnonzero(depth==k)
            for i in ids:
                fh.write(" ".join(str(int(x)) for x in lam[i,:k])+" "+str(int(wt[i]))+"\n")
    # meta
    (OUT/f'bib_{name}_meta.json').write_text(json.dumps(dict(name=name,d=d,N=N,Z=repr(Z),u=repr(u),theta=repr(theta),pstar=pstar,pivots=None,bidx=[int(x) for x in bidx],depth_counts=[int(x) for x in np.bincount(depth,minlength=d+1)],basis=B.tolist()),indent=1))
    print(name,'d',d,'N',N,'theta',theta,'depthcounts',np.bincount(depth,minlength=d+1).tolist(),flush=True)
