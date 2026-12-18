#!/usr/bin/env python3
import numpy as np, math, sys, itertools
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond'
sys.path.insert(0,HERE)
import b02_tseng_yu as B
import b06_d4_allcuts as C6

d=4; DD=B.data(d); n=DD['n']
# brute kappa via nullspace enumeration for a few bases
rng=np.random.default_rng(0)
Zall=np.array(list(itertools.product(range(7),repeat=d)),dtype=int)
tidx={t:i for i,t in enumerate(DD['ty'])}
ztype=np.array([tidx[tuple([int(sum(1 for x in z if min(x,7-x)==cl)) for cl in range(4)])] for z in Zall])
devs=[]
for _ in range(30):
    t=int(rng.integers(1,d))
    Bm=rng.integers(0,7,size=(t,d))
    kk=C6.kappa_basis(Bm,DD)
    mask=np.all((Zall@Bm.T)%7==0,axis=1)
    cnt=np.bincount(ztype[mask],minlength=n)/DD['N']
    devs.append(np.abs(kk-cnt).max())
print('kappa K-sum vs brute maxdev over 30 random:',max(devs))
# check b06 final a: min slack vs brute KR of all subspaces
a=np.load(HERE+'/results/b06_d4_final_a.npy')
subs=C6.rref_enum(d); dims=np.array([s.shape[0] for s in subs]); qs=7.0**dims
# compute brute KR for all (slow but ok d=4: 3651*2401 masks -> maybe 15 sec)
KR=np.zeros((len(subs),n))
for i,W in enumerate(subs):
    mask=np.all((Zall@W.T)%7==0,axis=1); cnt=np.bincount(ztype[mask],minlength=n); KR[i]=cnt/DD['N']
r=121%qs; rhs=(121**2+r*(qs-r))/(121*qs)
sl=KR@a-rhs
print('b06 final a: min slack brute all subspaces',float(sl.min()),'n<-1e-9',int((sl<-1e-9).sum()))
