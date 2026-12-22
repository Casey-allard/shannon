#!/usr/bin/env python3
"""p99-w2: general multi-coset/multi-column map search on B=n21 zero coset.
Outer A=n21 full spectrum: gain G(U)=R0 - E_p[R_A(-Uy)].
Search rank1 functionals w (U=t* w^T) by ILS; sparse multi-column U supports 2-4
by coordinate-ascent/ILS; optimize effective pmax at coord13 E[q13(-Uy)].
Rigorous threshold: if P(Uy outside {0,+-t*}) >= Pout*, cannot beat coordinate gain.
"""
import json, sys, time
from pathlib import Path
import numpy as np
sdir=Path(__file__).resolve().parent; W=sdir.parent; OUT=W/'outputs'
runs=sdir.parents[4]
P95W1=runs/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'
sys.path.insert(0,str(P95W1/'scripts'))
import lib95 as M
import lib94_copy as L
Uf=float(M.U)
R=np.load(P95W1/'outputs'/'spectrum_n21_Rphi.npy').astype(np.float64)
R0=float(R[0]); delta=float(R[0]-R.min())
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
def code(vec):
    out=0
    for i in range(7): out += int(vec[i]%7)*(7**i)
    return out
scodes=np.array([code((c*tstar)%7) for c in range(7)],dtype=np.int64)
Rs=np.array([R[c] for c in scodes])
g=Rs[0]-Rs  # gain per scalar coset
eng=L.N21CosetEngine()
D,wt=eng.coset(0)
w=Uf**wt.astype(np.float64); p=w/float(w.sum())
N=len(D); print('D0 size',N,'R0',R0,'delta',delta,'best coord gain',delta*p[D[:,10]!=0].sum())
# scalar coset q13 from W13 saved
W13=np.load(OUT/'n21_W13.npy').reshape(3,-1)
Z=np.load(OUT/'n21_Pall.npy').ravel()
q13=(W13[1]+W13[2])/Z
# loss threshold for other cosets
loss_min=float(np.min(R[(R>R0+1e-13)])-R0)
print('loss_min other cosets',loss_min,'Pout threshold to beat coord10',delta*(1-p[D[:,10]!=0].sum())/(loss_min+delta))
# coordinate gains
cg=[]
for j in range(21):
    vals=p[D[:,j]!=0].sum()*delta
    cg.append(float(vals))
print('best coordinate gain j',int(np.argmax(cg)),max(cg))
# rank1 ILS for gain
rng=np.random.default_rng(990001)
best_gain=0.0; best_a=None
def eval_rank1(a):
    c=(D@a)%7
    return float(p@g[c])
# coordinate starts + random starts + sparse pairs exhaustive partly
starts=[]
for j in range(21):
    a=np.zeros(21,dtype=np.int64); a[j]=1; starts.append(a)
for _ in range(80):
    a=np.zeros(21,dtype=np.int64)
    supp=rng.choice(21,size=int(rng.integers(1,5)),replace=False)
    a[supp]=rng.integers(1,7,size=len(supp))
    starts.append(a)
for st in range(240):
    a=rng.integers(0,7,size=21)
    if not a.any(): a[0]=1
    starts.append(a)
t0=time.time()
for a in starts:
    a=a.copy(); val=eval_rank1(a)
    improved=True
    while improved:
        improved=False
        for j in range(21):
            old=int(a[j]); bs=val; bv=old
            for v in range(7):
                if v==old: continue
                a[j]=v
                nv=eval_rank1(a)
                if nv>bs+1e-16: bs=nv; bv=v
            a[j]=bv
            if bs>val+1e-16: val=bs; improved=True
    if val>best_gain:
        best_gain=val; best_a=a.copy()
print('rank1 ILS best gain',best_gain,'beats coord?',best_gain>max(cg)+1e-15,'a',best_a.tolist(),'sec',time.time()-t0)
# rank1 pmax13 search
best_pm=0.0; best_pm_a=None
def eval_pm13(a):
    c=(D@a)%7
    return float(p@q13[scodes[c]])
# note target coset = -(a.y)t*; q symmetric so +=same; use mod values mapping
for a in starts:
    a=a.copy(); val=eval_pm13(a)
    improved=True
    while improved:
        improved=False
        for j in range(21):
            old=int(a[j]); bs=val; bv=old
            for v in range(7):
                if v==old: continue
                a[j]=v
                nv=eval_pm13(a)
                if nv>bs+1e-16: bs=nv; bv=v
            a[j]=bv
            if bs>val+1e-16: val=bs; improved=True
    if val>best_pm: best_pm=val; best_pm_a=a.copy()
print('rank1 pmax13 best',best_pm,'pstar',0.5260475418008435,'exceeds?',best_pm>0.5260475418008435,'a',best_pm_a.tolist())
# sparse multi-column ILS: support s coords, U columns arbitrary 7-vectors; targets = D[:,supp] @ U_s.T mod7
# We'll represent U_s as (s,7) rows columns u_l in F7^7; target = sum_l y_l u_l; evaluate R by encoding target code
q13_sym=q13  # use target tau = -Uy; q nonzero symmetric q(-tau)=q(tau)? check numerically later; compute both
def eval_U(cols, Us):
    # cols list s, Us shape (s,7) ints => target vector (N,7) = D[:,cols] @ Us mod7 = sum y_l * u_l
    T=(D[:,cols] @ Us)%7  # (N,7)
    codes=np.zeros(N,dtype=np.int64); mul=1
    for i in range(7):
        codes+=T[:,i]*mul; mul*=7
    E_R=float(p@R[codes])  # target = -Uy vs Uy; R symmetric under negation? R[target] vs R[-target] may not equal? n21 spectrum symmetric likely; use -Uy:
    # recompute correct sign target=-T mod7
    Tn=(-T)%7
    codesn=np.zeros(N,dtype=np.int64); mul=1
    for i in range(7):
        codesn+=Tn[:,i]*mul; mul*=7
    gain=float(R0-p@R[codesn])
    pm=float(p@q13[codesn])
    return gain,pm
best_g=best_gain; best_gU=None; best_p=best_pm; best_pU=None
t1=time.time()
for supp_size in (2,3,4):
    for st in range(14):
        cols=sorted(rng.choice(21,size=supp_size,replace=False).tolist())
        Us=np.zeros((supp_size,7),dtype=np.int64)
        # initialize random sparse/dense small
        for i in range(supp_size):
            if rng.random()<0.6:
                v=int(rng.integers(0,7)); Us[i]=((v*tstar)%7)
            else:
                Us[i]=rng.integers(0,7,size=7)
        val,pm=eval_U(cols,Us)
        for sweep in range(3):
            improved=False
            for i in range(supp_size):
                for k in range(7):
                    old=int(Us[i,k]); bs=val; bpm=pm; bv=old; bpv=old
                    for v in range(7):
                        if v==old: continue
                        Us[i,k]=v
                        nv,npm=eval_U(cols,Us)
                        if nv>bs+1e-15: bs=nv; bv=v
                        if npm>bpm+1e-15: bpm=npm; bpv=v
                    # choose for gain objective then separately pm? keep simple: optimize gain first
                    Us[i,k]=bv; val=bs
            # after gain sweep do pm sweep separately? skip
        if val>best_g: best_g=val; best_gU=(cols,Us.copy())
        if pm>best_p: best_p=pm; best_pU=(cols,Us.copy())
print('multi-col best gain',best_g,'vs rank1',best_gain,'best pmax13',best_p,'pstar',0.5260475418008435,'exceeds?',best_p>0.5260475418008435,'sec',time.time()-t1)
print('best_gU',None if best_gU is None else (best_gU[0],best_gU[1].tolist()))
print('best_pU',None if best_pU is None else (best_pU[0],best_pU[1].tolist()))
res=dict(D0_size=N,R0=R0,delta=delta,loss_min_other=loss_min,
         best_coordinate_gain=max(cg),best_coordinate_j=int(np.argmax(cg)),
         rank1_best_gain=best_gain,rank1_best_a=best_a.tolist(),
         rank1_beats_coordinate=bool(best_gain>max(cg)+1e-15),
         rank1_pmax13_best=best_pm,rank1_pmax13_a=best_pm_a.tolist(),
         rank1_pmax13_exceeds_pstar=bool(best_pm>0.526047541800843515),
         multicol_best_gain=best_g,best_gU=None if best_gU is None else dict(cols=best_gU[0],Us=best_gU[1].tolist()),
         multicol_pmax13_best=best_p,best_pU=None if best_pU is None else dict(cols=best_pU[0],Us=best_pU[1].tolist()),
         multicol_pmax13_exceeds_pstar=bool(best_p>0.526047541800843515),
         pout_threshold_beat_coord=delta*(1-float(p[D[:,10]!=0].sum()))/(loss_min+delta),
         elapsed=time.time()-t0)
(OUT/'10_multimap.json').write_text(json.dumps(res,indent=1))
