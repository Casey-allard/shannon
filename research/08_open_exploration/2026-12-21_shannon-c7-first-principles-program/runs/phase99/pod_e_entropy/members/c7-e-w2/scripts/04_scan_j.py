#!/usr/bin/env python3
"""p99-w2: scan all 42 choices of U coupling column j in B=n42new for n63new=A21 over B42.
Compute full structured coset min over all u,s,t in F7^21 (reduced exactly to a,b in -2..2)
using n21 spectrum & exact group-algebra/scalar-coset marginals. Also R0_j, delta_j, argmin.
"""
import json, time, sys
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
R=np.load(P95W1/'outputs'/'spectrum_n21_Rphi.npy').astype(np.float64)
Pall=np.load(OUT/'n21_Pall.npy'); Z=Pall.ravel()
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
r=7; SHAPE=(7,)*7
def code(vec):
    out=0
    for i in range(7): out += int(vec[i]%7)*(7**i)
    return out
scodes=np.array([code((c*tstar)%7) for c in range(7)],dtype=np.int64)
Rs=np.array([R[c] for c in scodes])
slist=list(range(-2,3)); wvals=[0,1,-1]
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
def W_for_coord(j):
    Pm=product_excluding(j)
    return np.stack([Pm,Uf*shift_plus(Pm,K[:,j]),Uf*shift_plus(Pm,-K[:,j])]).reshape(3,-1)
def M_from_W(Wc):
    p0=Wc[0]/Z; pp=Wc[1]/Z; pm=Wc[2]/Z
    out=np.full(len(Z),np.inf); arg=np.zeros(len(Z),dtype=np.int8)
    for a in slist:
        val=p0*Rs[a%7]+pp*Rs[(a+1)%7]+pm*Rs[(a-1)%7]
        m=val<out; out=np.where(m,val,out); arg=np.where(m,a,arg)
    return out,arg

t0=time.time()
# weights for coord10 & 13 and M10
W10=W_for_coord(10)
A=np.stack([W10[0]/Z,W10[1]/Z,W10[2]/Z],axis=1)  # N,3 order 0,+1,-1
# H[t,a] = sum_w A_w Rs[(a+w)%7]  (depends on coord10 marginal of coset t)
H=np.zeros((len(Z),5))
for ia,a in enumerate(slist):
    for iw,w in enumerate(wvals):
        H[:,ia]+=A[:,iw]*Rs[(a+w)%7]
M10=M_from_W(W10)[0]
print('M10 computed',time.time()-t0,'max gap H0-M10',float(np.max(np.abs(H[:,2]-M10))))
# scalar coset marginals for all coords l at cosets c t* via MITM
eng=L.N21CosetEngine()
qscalar=np.zeros((7,21,3)) # c, coord, v order 0,+1,-1
for c in range(7):
    D,wt=eng.coset(int(scodes[c]))
    w=Uf**wt.astype(np.float64); pr=w/float(w.sum())
    for l in range(21):
        qscalar[c,l,0]=float(pr[D[:,l]==0].sum())
        qscalar[c,l,1]=float(pr[D[:,l]==1].sum())
        qscalar[c,l,2]=float(pr[D[:,l]==-1].sum())
    print('scalar coset',c,'size',len(D),'qsum maxerr',float(np.max(np.abs(qscalar[c].sum(axis=1)-1))))
print('qscalar done',time.time()-t0)
results={}
# z-block j=0..20
M10_0=float(M10[0])
for j in range(21):
    Wj=W_for_coord(j)
    Mj,argj=M_from_W(Wj)
    D=R+M10+Mj
    imin=int(np.argmin(D))
    R0=float(R[0]+M10_0+Mj[0])
    results[j]=dict(j=j,block='z',R0=R0,Rmin=float(D[imin]),delta=R0-float(D[imin]),
                    tcode=imin,argj=int(argj[imin]),argj0=int(argj[0]),
                    a_s_min=int(slist[int(np.argmin(H[imin]))]),
                    R0_check=float(D[0]))
    print(f'j={j:2d} z: R0={R0:.15f} Rmin={D[imin]:.15f} delta={R0-D[imin]:.12g} t={imin} arg_u={argj[imin]}',flush=True)
# x-block j=21+l
for l in range(21):
    Hmin=H.min(axis=1); aarg=H.argmin(axis=1)
    # B[N,5,3]
    B=np.zeros((len(Z),5,3))
    for ia,a in enumerate(slist):
        for iw,w in enumerate(wvals):
            B[:,ia,:]+=A[:,iw,None]*qscalar[(a+w)%7,l,:]
    # M min over b
    Mx=np.full((len(Z),5),np.inf); argx=np.zeros((len(Z),5),dtype=np.int8)
    for b in slist:
        val=B[:,:,0]*Rs[b%7]+B[:,:,1]*Rs[(b+1)%7]+B[:,:,2]*Rs[(b-1)%7]
        m=val<Mx; Mx=np.where(m,val,Mx); argx=np.where(m,b,argx)
    cand=R[:,None]+H+Mx
    flat=cand.ravel(); imin=int(np.argmin(flat)); tm,ia=divmod(imin,5)
    R0=float(cand[0,2])
    results[21+l]=dict(j=21+l,block='x',l=l,R0=R0,Rmin=float(flat[imin]),
                       delta=R0-float(flat[imin]),tcode=tm,s_a=slist[ia],
                       arg_u=int(argx[tm,ia]),arg_u0=int(argx[0,2]),
                       R0_check=float(R[:,None][0,0]+H[0,2]+Mx[0,2]))
    print(f'j={21+l:2d} x{l:2d}: R0={R0:.15f} Rmin={flat[imin]:.15f} delta={R0-flat[imin]:.12g} t={tm} s_a={slist[ia]} arg_u={argx[tm,ia]}',flush=True)
res=dict(results=results,elapsed=time.time()-t0,
         qscalar=qscalar.tolist())
(OUT/'04_scan_j.json').write_text(json.dumps(res,indent=1))
# summary sorted by delta desc and Rmin asc
items=sorted(results.values(),key=lambda d:-d['delta'])
print('\nTOP by delta:')
for d in items[:10]:
    print(d['j'],d['block'],'R0',d['R0'],'Rmin',d['Rmin'],'delta',d['delta'],'t',d['tcode'])
print('elapsed',time.time()-t0)
