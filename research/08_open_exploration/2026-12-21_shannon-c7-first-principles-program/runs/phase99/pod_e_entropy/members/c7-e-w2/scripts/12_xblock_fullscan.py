#!/usr/bin/env python3
"""p99-w2: full structured global min over all (u,s,t) (reduced exactly to a,b in -2..2)
for n63 x-block coupling pairs (j42,l) for promising j42 list. Reports R0/min/delta/eff at p*."""
import json, sys, time
from pathlib import Path
import numpy as np
sdir=Path(__file__).resolve().parent; W=sdir.parent; OUT=W/'outputs'
runs=sdir.parents[4]
P95W1=runs/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'
sys.path.insert(0,str(P95W1/'scripts'))
import lib95 as M
import lib94_copy as L
Uf=float(M.U); K=L.K21_NP.astype(np.int64)
R=np.load(P95W1/'outputs'/'spectrum_n21_Rphi.npy').astype(np.float64)
Z=np.load(OUT/'n21_Pall.npy').ravel()
qscalar=np.array(json.loads((OUT/'04_scan_j.json').read_text())['qscalar'])
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64); r=7; SHAPE=(7,)*7
def code(vec):
    out=0
    for i in range(7): out+=int(vec[i]%7)*(7**i)
    return out
scodes=np.array([code((c*tstar)%7) for c in range(7)],dtype=np.int64)
Rs=np.array([R[c] for c in scodes]); slist=list(range(-2,3)); wvals=[0,1,-1]
pstar=0.526047541800843515323827385989659804076866996857
gamma21=0.0450754588091453278950621047272676807100671097336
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
        k=K[:,l]; a=a+Uf*(shift_plus(a,k)+shift_plus(a,-k))
    return a
def W_for_coord(j):
    Pm=product_excluding(j)
    return np.stack([Pm,Uf*shift_plus(Pm,K[:,j]),Uf*shift_plus(Pm,-K[:,j])]).reshape(3,-1)
res={}
t0=time.time()
for j42 in [13,10,9,15,4,8,12]:
    Wj=W_for_coord(j42)
    A=np.stack([Wj[0]/Z,Wj[1]/Z,Wj[2]/Z],axis=1)
    H=np.zeros((len(Z),5))
    for ia,a in enumerate(slist):
        for iw,w in enumerate(wvals):
            H[:,ia]+=A[:,iw]*Rs[(a+w)%7]
    for l in range(21):
        B=np.zeros((len(Z),5,3))
        for ia,a in enumerate(slist):
            for iw,w in enumerate(wvals):
                B[:,ia,:]+=A[:,iw,None]*qscalar[(a+w)%7,l,:]
        Mx=np.full((len(Z),5),np.inf); argx=np.zeros((len(Z),5),dtype=np.int8)
        for b in slist:
            val=B[:,:,0]*Rs[b%7]+B[:,:,1]*Rs[(b+1)%7]+B[:,:,2]*Rs[(b-1)%7]
            m=val<Mx; Mx=np.where(m,val,Mx); argx=np.where(m,b,argx)
        cand=R[:,None]+H+Mx
        flat=cand.ravel(); imin=int(np.argmin(flat)); tm,ia=divmod(imin,5)
        R0=float(cand[0,2]); Rmin=float(flat[imin]); delta=R0-Rmin
        geff=(R0-delta*pstar)/63
        rec=dict(j42=j42,l=l,tcode=tm,s_a=slist[ia],arg_u=int(argx[tm,ia]),
                 R0=R0,Rmin=Rmin,delta=delta,gamma_eff=geff,diff=geff-gamma21,
                 reqp=(R0-63*gamma21)/delta)
        res[f'{j42},{l}']=rec
        if l in (13,15,9,10,12) or geff<=gamma21+1e-9:
            print(f"j42={j42:2d} l={l:2d}: R0={R0:.12f} min={Rmin:.12f} delta={delta:.12g} eff={geff:.15f} diff={geff-gamma21:+.3e} t={tm} s={slist[ia]} u={argx[tm,ia]}",flush=True)
print('elapsed',time.time()-t0)
allv=sorted(res.values(),key=lambda d:d['gamma_eff'])
print('TOP by eff:')
for d in allv[:10]: print(d)
(OUT/'12_xblock_fullscan.json').write_text(json.dumps(res,indent=1))
