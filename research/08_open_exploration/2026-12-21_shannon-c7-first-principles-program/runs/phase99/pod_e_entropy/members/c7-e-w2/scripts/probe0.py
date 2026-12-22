#!/usr/bin/env python3
import sys
from pathlib import Path
import numpy as np
sdir=Path(__file__).resolve().parent
W=sdir.parent
runs=sdir.parents[4]
P95W1=runs/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'
sys.path.insert(0,str(P95W1/'scripts'))
import lib95 as M
import lib94_copy as L
U=M.U
R=np.load(P95W1/'outputs'/'spectrum_n21_Rphi.npy').astype(np.float64)
print('R shape',R.shape,'R0',repr(float(R[0])))
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
codes=[int(L.encode_mod7(((c*tstar)%7)[None,:])[0]) for c in range(7)]
print('scalar codes',codes,'vals',[repr(float(R[x])) for x in codes])
print('R0-min',float(R[0]-R.min()),'argmin',int(np.argmin(R)))
eng=L.N21CosetEngine()
for c in [0,1,6]:
    D,wt=eng.coset(codes[c])
    w=U**wt.astype(np.float64)
    Z=float(w.sum())
    pr=w/Z
    q=np.array([float(pr[D[:,k]!=0].sum()) for k in range(21)])
    p0=float(pr[D[:,10]==0].sum()); pp=float(pr[D[:,10]==1].sum()); pm=float(pr[D[:,10]==-1].sum())
    p0b=float(pr[D[:,13]==0].sum()); ppb=float(pr[D[:,13]==1].sum()); pmb=float(pr[D[:,13]==-1].sum())
    cnt=np.array([int((D[:,k]==0).sum()) for k in range(21)])
    print('coset c=',c,'size',len(D),'Z',repr(Z),'q10',q[10],'q13',q[13])
    print('   y10 (p0,pp,pm)',p0,pp,pm,' y13',p0b,ppb,pmb)
    print('   zeros per coord min/max',cnt.min(),cnt.max(), 'cnt10',cnt[10],'cnt13',cnt[13])
    print('   q first 6',q[:6])
