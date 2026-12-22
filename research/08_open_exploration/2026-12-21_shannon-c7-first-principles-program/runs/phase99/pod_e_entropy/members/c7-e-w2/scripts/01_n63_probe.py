#!/usr/bin/env python3
"""p99-w2 probe 1: group-algebra coordinate marginals for n21; validate vs MITM;
compute structured n63 (A=n21,B=n42new,j=13) min over full coset space."""
import sys, json, time
from pathlib import Path
import numpy as np

sdir=Path(__file__).resolve().parent
W=sdir.parent; OUT=W/'outputs'; OUT.mkdir(exist_ok=True)
runs=sdir.parents[4]
P95W1=runs/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'
sys.path.insert(0,str(P95W1/'scripts'))
import lib95 as M
import lib94_copy as L
U=float(M.U)
K=L.K21_NP.astype(np.int64)
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
R=np.load(P95W1/'outputs'/'spectrum_n21_Rphi.npy').astype(np.float64)
r=7
SHAPE=(7,)*r

def shift_plus(arr, vec):
    out=arr
    for i in range(r):
        ki=int(vec[i])%7
        if ki:
            out=np.roll(out,ki,axis=r-1-i)
    return out

def codes_of(vecs):
    vecs=np.asarray(vecs,dtype=np.int64)%7
    return vecs@np.array([7**i for i in range(vecs.shape[-1])],dtype=np.int64)

def product_excluding(exclude=None):
    a=np.zeros(SHAPE,dtype=np.float64); a[(0,)*r]=1.0
    for l in range(21):
        if l==exclude: continue
        k=K[:,l]
        a=a+U*(shift_plus(a,k)+shift_plus(a,-k))
    return a

t0=time.time()
Pall=product_excluding(None)
print('Pall built',time.time()-t0,'Z range',Pall.min(),Pall.max(),'rel spread',(Pall.max()-Pall.min())/Pall.mean())
Pm10=product_excluding(10)
Pm13=product_excluding(13)
print('Pm built',time.time()-t0)

tvecs_codes=np.arange(7**r,dtype=np.int64)
def decode(codes,r):
    V=np.empty((len(codes),r),dtype=np.int64); c=codes.copy()
    for i in range(r): V[:,i]=c%7; c//=7
    return V

# scalar coset codes for c*t*
ccodes=codes_of([(c*tstar)%7 for c in range(7)])
scal=np.array([R[c] for c in ccodes])
print('scalar',scal, 'delta',R[0]-scal.min())
# verify W arrays vs MITM cosets c=0,1,6 for coords 10 and 13
eng=L.N21CosetEngine()
maxerr=0.0
for c in [0,1,6]:
    D,wt=eng.coset(int(ccodes[c]))
    w=U**wt.astype(np.float64)
    for coord, Pm in ((10,Pm10),(13,Pm13)):
        for v in (0,1,-1):
            if v==0: Wa=Pm
            elif v==1: Wa=U*shift_plus(Pm,K[:,coord])
            else: Wa=U*shift_plus(Pm,-K[:,coord])
            val=float(Wa.flat[int(ccodes[c])])
            direct=float(w[D[:,coord]==v].sum())
            maxerr=max(maxerr,abs(val-direct))
            print(f'check c{c} coord{coord} v{v}: alg={val:.15g} mitm={direct:.15g} diff={val-direct:.3g}')
print('maxerr',maxerr)
np.save(OUT/'n21_Pall.npy',Pall)
np.save(OUT/'n21_Pm10.npy',Pm10)
np.save(OUT/'n21_Pm13.npy',Pm13)
np.save(OUT/'n21_W10.npy',np.stack([Pm10,U*shift_plus(Pm10,K[:,10]),U*shift_plus(Pm10,-K[:,10])]))
np.save(OUT/'n21_W13.npy',np.stack([Pm13,U*shift_plus(Pm13,K[:,13]),U*shift_plus(Pm13,-K[:,13])]))
print('saved arrays')
print('R loss min other', float(np.min(np.delete(R,np.array(ccodes.tolist()+[int(ccodes[2]),int(ccodes[5])])))-R[0]))
