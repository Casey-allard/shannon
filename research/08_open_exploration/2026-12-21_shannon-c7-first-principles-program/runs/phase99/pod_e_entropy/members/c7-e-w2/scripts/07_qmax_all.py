#!/usr/bin/env python3
"""p99-w2: exact max over all n21 cosets of coordinate nonzero probability q_{tau,k};
bound on any (arbitrary) map pmax; scan rank1 coordinate-map mixtures."""
import json, sys, time
from pathlib import Path
import numpy as np
sdir=Path(__file__).resolve().parent
W=sdir.parent; OUT=W/'outputs'
runs=sdir.parents[4]
P95W1=runs/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'
sys.path.insert(0,str(P95W1/'scripts'))
import lib95 as M
import lib94_copy as L
Uf=float(M.U); K=L.K21_NP.astype(np.int64)
Z=np.load(OUT/'n21_Pall.npy').ravel()
r=7; SHAPE=(7,)*7
def shift_plus(arr, vec):
    out=arr
    for i in range(r):
        ki=int(vec[i])%7
        if ki: out=np.roll(out,ki,axis=r-1-i)
    return out
def product_excluding(exclude):
    a=np.zeros(SHAPE,dtype=np.float64); a[(0,)*r]=1.0
    for l in range(21):
        if l==exclude: continue
        k=K[:,l]
        a=a+Uf*(shift_plus(a,k)+shift_plus(a,-k))
    return a
pstar=0.526047541800843515323827385989659804076866996857
full=np.zeros(SHAPE); qmax=np.zeros(21); argmaxcos=np.zeros(21,dtype=np.int64)
for k in range(21):
    Pm=product_excluding(k)
    Wp=Uf*shift_plus(Pm,K[:,k]); Wm=Uf*shift_plus(Pm,-K[:,k])
    qnz=((Wp+Wm).reshape(-1))/Z
    im=int(np.argmax(qnz)); qmax[k]=float(qnz.flat[im]); argmaxcos[k]=im
    # also coset0 and scalar cosets
    print(f'k={k:2d}: qmax={qmax[k]:.12f} >p*? {qmax[k]>pstar} argcoset={im} q0={float(qnz.flat[0]):.12f}')
res=dict(pstar=pstar,qmax=qmax.tolist(),argmaxcos=argmaxcos.tolist(),
         any_gt=bool((qmax>pstar).any()),maxq=float(qmax.max()))
(OUT/'07_qmax_all.json').write_text(json.dumps(res,indent=1))
print('max qmax',qmax.max(),'exceeds p*?',bool((qmax>pstar).any()))
