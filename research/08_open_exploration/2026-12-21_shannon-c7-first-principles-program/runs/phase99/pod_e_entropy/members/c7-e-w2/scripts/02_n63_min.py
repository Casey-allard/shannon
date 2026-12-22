#!/usr/bin/env python3
"""p99-w2: exact (float64) structured n63 coset minimization over ALL (u,s,t) in F7^21 targets.
n63new = F2 outer A=n21 over B=n42new (j=13).
R63(u,s,t)=R21(t)+F13(t,u)+F10(t,s), F_c(t,x)=sum_v P_t(y_c=v) R21(x+v t*).
Proves minimizer x in {a t*: a=-2..2}: outside, all x+vt* outside {0,+-t*}, so F>=R0+lossmin>R0>=F(0).
"""
import json, time
from pathlib import Path
import numpy as np

sdir=Path(__file__).resolve().parent
W=sdir.parent; OUT=W/'outputs'
runs=sdir.parents[4]
P95W1=runs/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'
R=np.load(P95W1/'outputs'/'spectrum_n21_Rphi.npy').astype(np.float64)
Pall=np.load(OUT/'n21_Pall.npy')
W10=np.load(OUT/'n21_W10.npy'); W13=np.load(OUT/'n21_W13.npy')
Z=Pall.ravel()
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
def code(vec):
    out=0
    for i in range(7): out += int(vec[i]%7)*(7**i)
    return out
scodes=np.array([code((c*tstar)%7) for c in range(7)],dtype=np.int64)
Rs=np.array([R[c] for c in scodes])
R0=float(Rs[0]); delta21=float(R[0]-R.min())
lossmin=float(R[0]+0.05588606702368182)
# W order: [v=0, v=+1, v=-1]
# F_c(t,a) = p0*Rs[a] + pp*Rs[a+1] + pm*Rs[a-1]  (mod7 scalar index)
def F_all(Wc):
    Wc=Wc.reshape(3,-1); p0=(Wc[0]/Z)[:,None]; pp=(Wc[1]/Z)[:,None]; pm=(Wc[2]/Z)[:,None]
    aa=np.arange(-2,3)
    idx0=(aa%7); idxp=((aa+1)%7); idxm=((aa-1)%7)
    F=p0*Rs[idx0][None,:]+pp*Rs[idxp][None,:]+pm*Rs[idxm][None,:]
    return F,aa
F10,aa=F_all(W10); F13,_=F_all(W13)
# verify outside candidate exclusion: for every t, min candidate <= R0
print('max over t of min_a F10',float(F10.min(axis=1).max()),'R0',R0,'lossmin',lossmin)
print('max over t of min_a F13',float(F13.min(axis=1).max()),'R0',R0)
a10=F10.argmin(axis=1); a13=F13.argmin(axis=1)
M10=F10[np.arange(len(Z)),a10]; M13=F13[np.arange(len(Z)),a13]
D=R+M10+M13
imin=int(np.argmin(D))
R0_63=float(D[0])
delta63=R0_63-float(D[imin])
print('R63(0,0,0) =',repr(R0_63))
print('expected Phase97 record 2.840086430179001913...')
print('R63_min =',repr(float(D[imin])),'at t code',imin,'delta63=',repr(delta63))
print('gamma ideal=(R0-delta)/63', (R0_63-delta63)/63)
print('gamma21=', 0.0450754588091453278950621047272676807)
pstar=0.526047541800843515323827385989659804076866996857
gamma21=0.0450754588091453278950621047272676807100671097336
print('L0=R0_63-63*gamma21=',repr(R0_63-63*gamma21))
print('at p* rate=',repr((R0_63-delta63*pstar)/63),'diff from gamma21=',(R0_63-delta63*pstar)/63-gamma21)
print('required p for gamma21=',repr((R0_63-63*gamma21)/delta63))
# all near minimizers within 1e-9 of min
near=np.flatnonzero(D<=D.min()+1e-9)
print('n near-min <=1e-9:',len(near))
for idx in near[:20]:
    # decode t
    c=int(idx); tv=[]
    for i in range(7): tv.append(c%7); c//=7
    print('  tcode',int(idx),'tvec',tv,'D',repr(float(D[idx])),'R',repr(float(R[idx])),'a10',int(aa[a10[idx]]),'a13',int(aa[a13[idx]]))
# distribution of argmin a
print('a10 argmin counts',dict(zip(*np.unique(aa[a10],return_counts=True))))
print('a13 argmin counts',dict(zip(*np.unique(aa[a13],return_counts=True))))
# Check R63(0,0,0) at t=0 values
print('t=0 R',R[0],'M10',M10[0],'M13',M13[0],'a10',aa[a10[0]],'a13',aa[a13[0]])
# also compute R63 at t=0 as function of u,s to inspect coset spectrum structure at B=0
# Save summary
res=dict(R63_0=R0_63,R63_min=float(D[imin]),imin_t=int(imin),delta63=delta63,
         gamma_ideal=float((R0_63-delta63)/63),L0=float(R0_63-63*gamma21),
         rate_at_pstar=float((R0_63-delta63*pstar)/63),
         p_required_gamma21=float((R0_63-63*gamma21)/delta63),
         lossmin_other=float(lossmin-R0),Zmean=float(Z.mean()),
         max_minF10=float(F10.min(axis=1).max()),max_minF13=float(F13.min(axis=1).max()),
         near_minimizers=[int(x) for x in near[:100]],n_near=int(len(near)))
(OUT/'02_n63_min.json').write_text(json.dumps(res,indent=1))
