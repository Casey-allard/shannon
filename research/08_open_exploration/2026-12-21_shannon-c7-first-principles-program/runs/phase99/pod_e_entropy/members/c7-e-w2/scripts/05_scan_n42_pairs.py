#!/usr/bin/env python3
"""p99-w2: scan n42new over all coupling columns j42 in B=n21; scan n63 over (j42,j63)
with j63 in z-block (separable). Report R0/min/delta/ideal/effective rate at p*21."""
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
pstar=0.526047541800843515323827385989659804076866996857
gamma21=0.0450754588091453278950621047272676807100671097336
def code(vec):
    out=0
    for i in range(7): out += int(vec[i]%7)*(7**i)
    return out
scodes=np.array([code((c*tstar)%7) for c in range(7)],dtype=np.int64)
Rs=np.array([R[c] for c in scodes])
slist=list(range(-2,3))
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
Mz=np.empty((21,len(Z))); Argz=np.zeros((21,len(Z)),dtype=np.int8)
for j in range(21):
    Mz[j],Argz[j]=M_from_W(W_for_coord(j))
print('Mz done',time.time()-t0)
R0_atom=float(R[0]); Rmin_atom=float(R[0]-0.000595336259905821)
n42={}
for j in range(21):
    D=R+Mz[j]; imin=int(np.argmin(D)); R0=R0_atom+float(Mz[j,0]); mn=float(D[imin])
    g_ideal=(R0-(R0-mn))/42
    g_eff=(R0-(R0-mn)*pstar)/42
    n42[j]=dict(j=j,R0=R0,Rmin=mn,delta=R0-mn,tcode=imin,
                ideal_Rmin_over_n=g_ideal,gamma_eff=g_eff,
                beats_eff=bool(g_eff<gamma21),
                req_p=(R0-42*gamma21)/(R0-mn))
    print(f'n42 j{j:2d}: R0={R0:.15f} min={mn:.15f} delta={R0-mn:.12g} effgam={g_eff:.15f} diff={g_eff-gamma21:+.3e} reqp={n42[j]["req_p"]:.6f} t={imin}',flush=True)
print('n42 best eff:',min(n42.values(),key=lambda d:d['gamma_eff']))
# n63 z-block pairs (j42,j63)
n63z={}
best=[]
for a in range(21):
    for b in range(a,21):
        D=R+Mz[a]+Mz[b]
        imin=int(np.argmin(D)); R0=R0_atom+float(Mz[a,0])+float(Mz[b,0]); mn=float(D[imin]); delta=R0-mn
        g_eff=(R0-delta*pstar)/63
        rec=dict(j42=a,j63=b,R0=R0,Rmin=mn,delta=delta,tcode=imin,
                 ideal=mn/63,gamma_eff=g_eff,diff=g_eff-gamma21,
                 req_p=(R0-63*gamma21)/delta)
        n63z[f'{a},{b}']=rec
        best.append(rec)
print('pair scan done',time.time()-t0)
best_eff=sorted(best,key=lambda d:d['gamma_eff'])[:10]
print('TOP n63 z-pairs by eff gamma:')
for d in best_eff: print(f"  j42={d['j42']} j63={d['j63']} R0={d['R0']:.12f} delta={d['delta']:.12g} eff={d['gamma_eff']:.15f} diff={d['diff']:+.3e} reqp={d['req_p']:.6f} t={d['tcode']}")
# also n63 pairs with single term repeated? include note
res=dict(n42=n42,n63z=n63z,top_eff=best_eff,elapsed=time.time()-t0)
(OUT/'05_scan_n42_pairs.json').write_text(json.dumps(res,indent=1))
