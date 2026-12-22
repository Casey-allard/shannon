#!/usr/bin/env python3
"""Estimate BnB pruning depth with low-weight basis: bound=gmax(determined)+undetermined mass."""
import json, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
m=json.load(open(OUT/'n30_factor_meta.json')); Z=m['Z']; ps=m['pstar']; W0=sum(m['wy0']); W1=sum(m['wy1'])
y0=np.array([r[:6] for r in m['y0rows']],dtype=np.int64)%7; y1=np.array([r[:6] for r in m['y1rows']],dtype=np.int64)%7
wy0=np.array(m['wy0']); wy1=np.array(m['wy1'])
bi=np.load(OUT/'basis_info.npz'); B=bi['B']; alpha=bi['alpha']; sup=bi['support_max']; agg=bi['agg']
Z21=float(np.sum(agg[:,0])) # raw D21 sum = Z21
# all tau tvec
d=np.indices((7,)*6).reshape(6,-1).T.astype(np.int64) # NT x6
yv0=(d@y0.T)%7; yv1=(d@y1.T)%7
NT=len(d)
target=ps*Z
print('Z',Z,'target num',target,'NT',NT,'Z21',Z21,'agg sums',agg[:,0].sum(),agg[:,1].sum())
def prefix_bounds(c,verbose=False):
    v=(B@np.array(c,dtype=np.int64))%7  # values on basis rows: v_i = c . B_i
    rowsval=(alpha@v)%7
    out=[]
    for k in range(14):
        mask=sup<=k-1
        if mask.any():
            rv=rowsval[mask]
            D0=np.bincount(rv,weights=agg[mask,0],minlength=7)
            D1=np.bincount(rv,weights=agg[mask,1],minlength=7)
        else:
            D0=np.zeros(7); D1=np.zeros(7)
        Q0=np.array([D0[(1-s)%7]+D0[(6-s)%7] for s in range(7)])
        Q1=np.array([D1[(1-s)%7]+D1[(6-s)%7] for s in range(7)])
        g=wy0@Q0[yv0].T + 2*wy1@Q1[yv1].T  # NT
        gmax=float(g.max())
        Urem=W0*(Z21-D0.sum())+2*W1*(Z21-D1.sum())
        b=(gmax+Urem)/Z
        out.append(b)
        if verbose: print(' k',k,'gmax',round(gmax,4),'Urem',round(Urem,4),'bound',round(b,5),'massD',round(D0.sum()+D1.sum(),3))
    return out
if __name__=='__main__':
    # e22 physical chart vector
    B21=m['B21']; v=m['v']
    c22=[B21[i][13]%7 for i in range(13)]
    print('e22',c22)
    b=prefix_bounds(c22,True)
    # random phi
    rng=np.random.default_rng(1020009)
    depths=[]; vals=[]
    t0=time.time()
    for i in range(40):
        c=rng.integers(0,7,size=13)
        b=prefix_bounds(c)
        # earliest k where b<=ps
        hit=next((k for k,x in enumerate(b) if x<=ps),None)
        depths.append(hit); vals.append(b)
    print('random earliest prune depth counts:',{k:depths.count(k) for k in sorted(set(depths))})
    print('bounds at depths (mean/min/max) for random:')
    vals=np.array(vals,dtype=float)
    for k in range(14):
        col=vals[:,k]
        print(' k',k,'frac<=ps',round(float((col<=ps).mean()),3),'mean',round(float(col.mean()),4),'min',round(float(col.min()),4))
    print('sec',round(time.time()-t0,2))
