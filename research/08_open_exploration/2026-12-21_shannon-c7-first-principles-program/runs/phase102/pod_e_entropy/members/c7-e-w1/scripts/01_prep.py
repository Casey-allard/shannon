#!/usr/bin/env python3
"""p102-w1 prep: load Phase100 D arrays, split n24new F2 blocks, build W21 coords and
C0/Cp affine tables, verify identities, export compact binary for C++ search."""
import numpy as np, math, json
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
P=Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w2/outputs")
u=1/(2*math.cos(math.pi/7))
f=np.load(P/'D_n24new.npz'); D=f['D'].astype(np.int64); wt=f['wt'].astype(int)
f21=np.load(P/'D_n21.npz'); D21=f21['D'].astype(np.int64); wt21=f21['wt'].astype(int)
y=D[:,:3]
mask0=np.all(y==0,axis=1); maskr=np.all(y==[1,1,-1],axis=1); maskm=np.all(y==[-1,-1,1],axis=1)
assert mask0.sum()==7721 and maskr.sum()==7517 and maskm.sum()==7517
X0=D[mask0][:,3:]; Xp=D[maskr][:,3:]; Xm=D[maskm][:,3:]
w0=wt[mask0]; wr=wt[maskr]-3; wm=wt[maskm]-3
assert np.array_equal(X0,D21) and np.array_equal(w0,wt21)
sm=set(map(tuple,Xm.tolist())); assert sm==set(map(tuple,(-Xp).tolist()))
assert sorted(wm.tolist())==sorted(wr.tolist())
# RREF basis of W21
INV7=np.array([0,1,4,5,2,3,6],dtype=np.int64)
A=D21.copy()%7; r=0; piv=[]
for c in range(21):
    nz=np.flatnonzero(A[r:,c])
    if len(nz)==0: continue
    pr=r+int(nz[0]); A[[r,pr]]=A[[pr,r]]
    A[r]=(A[r]*INV7[int(A[r,c])])%7
    rr=np.flatnonzero(A[:,c]); rr=rr[rr!=r]
    if len(rr): A[rr]=(A[rr]-A[rr,c,None]*A[r][None,:])%7
    piv.append(int(c)); r+=1
    if r==13: break
B21=A[:13]; d=13; assert r==13 and np.array_equal(B21[:,piv]%7,np.eye(13,dtype=np.int64))
C0=(D21[:,piv]%7).astype(np.int8)
x0=Xp[0]; diff=(Xp-x0)%7
assert np.array_equal((C0.astype(np.int64)@B21)%7,D21%7)
assert np.array_equal((diff[:,piv].astype(np.int64)@B21)%7,diff)
Cp=(diff[:,piv]%7).astype(np.int8)
q0=(u**wt21.astype(float)); qc=(u**wr.astype(float))
Z21=float(q0.sum()); Mc=float(qc.sum())
beta=1.0/(1+2*u**3); alpha=1-beta
meta=dict(u=u,Z21=Z21,Mc=Mc,Z24=Z21*(1+2*u**3),beta=beta,alpha=alpha,
          n0=len(C0),nc=len(Cp),d=d,piv=piv,x0=[int(v) for v in x0],
          B21=B21.tolist(), wt0=wt21.tolist(), wtc=wr.tolist())
(OUT/'01_prep.json').write_text(json.dumps(meta,indent=1))
np.savez_compressed(OUT/'affine_tables.npz',C0=C0,Cp=Cp,q0=q0,qc=qc,wt0=wt21,wtc=wr,B21=B21)
# raw binary for C++
OUT.joinpath('C0.bin').write_bytes(C0.tobytes()); OUT.joinpath('Cp.bin').write_bytes(Cp.tobytes())
OUT.joinpath('q0.bin').write_bytes(q0.astype(np.float64).tobytes()); OUT.joinpath('qc.bin').write_bytes(qc.astype(np.float64).tobytes())
print('prep done', {k:meta[k] for k in ['Z21','Mc','Z24','beta','alpha','n0','nc','d']}, 'x0',x0)
