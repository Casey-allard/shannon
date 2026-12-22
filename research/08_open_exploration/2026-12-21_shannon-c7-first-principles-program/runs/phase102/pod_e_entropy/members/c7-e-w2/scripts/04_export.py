#!/usr/bin/env python3
"""Export factorized n30 evaluation data: W21 chart (pivots 0..12), D9 rows by class."""
import json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
P100=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase100/pod_e_entropy/members/c7-e-w2/outputs')
INV7={1:1,2:4,3:5,4:2,5:3,6:6}
def rref(M):
    A=np.array(M,dtype=np.int64)%7; m,n=A.shape; r=0; piv=[]
    for c in range(n):
        idx=np.flatnonzero(A[r:,c])
        if not len(idx): continue
        pr=r+int(idx[0]); A[[r,pr]]=A[[pr,r]]; A[r]=(A[r]*INV7[int(A[r,c])])%7
        rows=np.flatnonzero(A[:,c]); rows=rows[rows!=r]
        if len(rows): A[rows]=(A[rows]-A[rows,c,None]*A[r][None,:])%7
        piv.append(int(c)); r+=1
        if r==m: break
    return A[:r],piv
d30=np.load(P100/'D_n30new.npz'); D30=d30['D'].astype(np.int64)%7; wt30=d30['wt'].astype(np.int64)
d21=np.load(P100/'D_n21.npz'); D21=d21['D'].astype(np.int64)%7; wt21=d21['wt'].astype(np.int64); K21=d21['K'].astype(np.int64)%7; TS=d21['tstar'].astype(np.int64)
u=0.554958132087371191422194871006410481067288862470910089376025968205157535942905361850837894783854087302506
Z=1.0+sum(int(c)*u**int(w) for w,c in zip(*np.unique(wt30,return_counts=True)) if w>0)
pstar=0.526047541800843515323827385989659804076866996857
assert len(rref(D21)[0])==13 and rref(D21)[1]==list(range(13))
X1=np.load(P100/'D_n30new.npz')['D'][:,9:].astype(np.int64)%7
Y0=np.load(P100/'D_n30new.npz')['D'][:,:9].astype(np.int64)%7
Ys=np.unique(Y0,axis=0)
# v = min weight D21p
Xp=np.unique(X1[Y0[:,5]==1],axis=0)
v=Xp[(Xp%7!=0).sum(axis=1).argmin()]%7
v=np.where(v>3,v-7,v)  # signed rep for weights
assert v[13]==-1
D9_0=np.array([y for y in Ys if y[5]==0])
D9_1=np.array([y for y in Ys if y[5]==1])
# D21 rows: coeff = x[:13] (chart), all rows
c0=D21[:,:13].astype(np.int64)
w0=np.array([u**int(w) for w in wt21])
# Xp rows: coeff=(x-v)[:13] mod7, weight u^wt(x)
c1=((Xp - v[None,:])%7)[:,:13].astype(np.int64)
w1=np.array([u**int((r%7!=0).sum()) for r in Xp])
print('M0',len(c0),'M1',len(c1),'Y0',len(D9_0),'Y1',len(D9_1))
# D9 rows: y[:6] chart; weight u^wt(y)
y0=D9_0[:,:6].astype(np.int64); y1=D9_1[:,:6].astype(np.int64)
wy0=np.array([u**int((r!=0).sum()) for r in D9_0]); wy1=np.array([u**int((r!=0).sum()) for r in D9_1])
# write binary: header doubles and ints
with open(OUT/'n30_factor.bin','wb') as f:
    import struct
    def wd(x): f.write(struct.pack('<d',float(x)))
    def wi(x): f.write(struct.pack('<i',int(x)))
    wd(Z); wd(u); wd(pstar); wi(len(c0)); wi(len(c1)); wi(len(y0)); wi(len(y1))
    c0.astype(np.int8).tofile(f); w0.astype('<f8').tofile(f)
    c1.astype(np.int8).tofile(f); w1.astype('<f8').tofile(f)
    y0.astype(np.int8).tofile(f); wy0.astype('<f8').tofile(f)
    y1.astype(np.int8).tofile(f); wy1.astype('<f8').tofile(f)
B21=rref(D21)[0]; B9=rref(Ys)[0]
json.dump(dict(B21=B21.tolist(),B9=B9.tolist(),piv21=list(range(13)),Z=Z,u=u,pstar=pstar,theta30=1-1/Z-pstar,M0=len(c0),M1=len(c1),y0=len(y0),y1=len(y1),
    y0rows=[[int(x) for x in r] for r in D9_0.tolist()],y1rows=[[int(x) for x in r] for r in D9_1.tolist()],
    wy0=wy0.tolist(),wy1=wy1.tolist(),v=v.tolist()),open(OUT/'n30_factor_meta.json','w'),indent=1)
# Also save classical instance rows for validation: coeffs and weights text is big; binary enough
print('Z',repr(Z),'theta30',repr(1-1/Z-pstar))
