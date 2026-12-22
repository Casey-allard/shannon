#!/usr/bin/env python3
"""Improved prefix bound: g_det(tau)+D0rem*max_r F0_tau(r)+2*D1rem*max_r F1_tau(r)."""
import json,time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
m=json.load(open(OUT/'n30_factor_meta.json')); Z=m['Z']; ps=m['pstar']; W0=sum(m['wy0']); W1=sum(m['wy1'])
y0=np.array([r[:6] for r in m['y0rows']],dtype=np.int64)%7; y1=np.array([r[:6] for r in m['y1rows']],dtype=np.int64)%7
wy0=np.array(m['wy0']); wy1=np.array(m['wy1'])
bi=np.load(OUT/'basis_info.npz'); B=bi['B']; alpha=bi['alpha']; sup=bi['support_max']; agg=bi['agg']
Z21=float(agg[:,0].sum())
d=np.indices((7,)*6).reshape(6,-1).T.astype(np.int64)
yv0=(d@y0.T)%7; yv1=(d@y1.T)%7; NT=len(d)
# precompute mF0,mF1 for each tau
H0=np.zeros((NT,7)); H1=np.zeros((NT,7))
for v in range(7):
    H0[:,v]=((yv0==v)*wy0[None,:]).sum(axis=1)
    H1[:,v]=((yv1==v)*wy1[None,:]).sum(axis=1)
# F(r)=H[(1-r)%7]+H[(-1-r)%7]; pair values shift by2; max over r covers all adjacent-by2 pairs
mF0=np.stack([H0[:,u]+H0[:,(u+2)%7] for u in range(7)],axis=1).max(axis=1)
mF1=np.stack([H1[:,u]+H1[:,(u+2)%7] for u in range(7)],axis=1).max(axis=1)
print('mF0 range',mF0.min(),mF0.max(),'mF1',mF1.min(),mF1.max())
def bounds(c,verbose=False):
    v=(B@np.array(c,dtype=np.int64))%7; rowsval=(alpha@v)%7
    out=[]; out2=[]
    for k in range(14):
        mask=sup<=k-1
        if mask.any():
            rv=rowsval[mask]; D0=np.bincount(rv,weights=agg[mask,0],minlength=7); D1=np.bincount(rv,weights=agg[mask,1],minlength=7)
        else: D0=np.zeros(7);D1=np.zeros(7)
        Q0=np.array([D0[(1-s)%7]+D0[(6-s)%7] for s in range(7)])
        Q1=np.array([D1[(1-s)%7]+D1[(6-s)%7] for s in range(7)])
        g=wy0@Q0[yv0].T+2*wy1@Q1[yv1].T
        D0rem=Z21-D0.sum(); D1rem=Z21-D1.sum()
        g2=g+D0rem*mF0+2*D1rem*mF1
        out.append(float(g.max()+W0*D0rem+2*W1*D1rem)/Z)
        out2.append(float(g2.max())/Z)
        if verbose: print(' k',k,'old',round(out[-1],5),'new',round(out2[-1],5),'gmax',round(float(g.max()),3),'g2max',round(float(g2.max()),3))
    return out,out2
if __name__=='__main__':
    B21=m['B21']; c22=[B21[i][13]%7 for i in range(13)]
    o1,o2=bounds(c22,True)
    rng=np.random.default_rng(1020010); vals=[]; t0=time.time()
    for i in range(40):
        o1,o2=bounds(rng.integers(0,7,size=13)); vals.append(o2)
    vals=np.array(vals)
    print('random improved bound fractions <=ps and mean:')
    for k in range(14):
        col=vals[:,k]; print(' k',k,'frac',round(float((col<=ps).mean()),3),'mean',round(float(col.mean()),4),'min',round(float(col.min()),4))
    print('sec',round(time.time()-t0,2))
