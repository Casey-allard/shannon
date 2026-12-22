import sys, json, math
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[5]  # runs
P95W2 = R/'phase95'/'pod_e_entropy'/'members'/'c7-e-w2'/'scripts'
P95W1 = R/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'/'scripts'
for p in (str(P95W1), str(P95W2)):
    if p not in sys.path: sys.path.insert(0,p)
import lib95 as P95
import lib94_copy as L94
K21 = P95.K21; K12 = P95.K12
t21 = np.array([0,0,3,0,0,6,0]); t12 = np.array([0,0,0,5])
# spectra Rphi
SP = {}
for n in (3,6,9,12,15,18,21):
    f = P95W1/f'lib95.py'
# spectra files phase95 w1 outputs
P95W1OUT = R/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'/'outputs'
for n in (12,21):
    SP[n]=np.load(P95W1OUT/f'spectrum_n{n}_Rphi.npy')
print('spectra', {n:(SP[n].shape, float(SP[n][0])) for n in SP})
# R9 etc
tabs={}
for Aname,t in (('n21',t21),('n12',t12)):
    n=int(Aname[1:]); Rtab=SP[n]
    vals=[]
    for c in range(7):
        code=int(P95.encode_mod7(((c*t)%7)[None,:])[0])
        vals.append(float(Rtab[code]))
    tabs[Aname]=vals
    print(Aname, 'R0', vals[0], 'coset vals', [f'{v:.15g}' for v in vals], 'deltas', [f'{vals[0]-v:.6g}' for v in vals])
# coset q all c
eng21=P95.CosetEngine(K21)
# n12 direct ternary
T12=P95.ternary_table(12,dtype=np.int8); Tm=np.where(T12==-1,6,T12).astype(np.int64)
S=(Tm@K12.T)%7; cc=np.asarray(P95.encode_mod7(S)) if False else None
# use w1 encode_mod7 from lib94
ccw=L94.encode_mod7((Tm@K12.T)%7)
for Aname,t in (('n21',t21),('n12',t12)):
    qs=[]
    for c in range(7):
        code=int(L94.encode_mod7(((c*t)%7)[None,:])[0])
        if Aname=='n21':
            rows,wts=eng21.coset(((c*t)%7).astype(np.int64))
        else:
            idx=np.flatnonzero(ccw==code); rows=T12[idx]; wts=(rows!=0).sum(axis=1).astype(np.int16)
        w=P95.U1**wts.astype(float); Z=float(w.sum())
        q=np.array([float(w[rows[:,k]!=0].sum()/Z) for k in range(rows.shape[1])])
        qs.append((q,len(rows),Z))
    print(Aname, 'sizes', [x[1] for x in qs], 'Zs', [f'{x[2]:.9g}' for x in qs])
    # max diff across nonzero c
    q0=qs[0][0]
    for c in range(1,7):
        print('  c',c,'maxdiff qc vs q1', float(np.max(np.abs(qs[c][0]-qs[1][0]))), 'maxdiff q0 vs q1',float(np.max(np.abs(q0-qs[1][0]))))
    q0=qs[0][0]; qt=qs[1][0]
    # H fixed point: max_k [(1-p)q0+p qt]
    # for each k solve p = q0_k + p(qt_k-q0_k) => p*=q0_k/(1-qt_k+q0_k)
    pks=[]
    for k in range(len(q0)):
        a=q0[k]; b=qt[k]
        if b>a:
            pk=a/(1-(b-a))
        else:
            pk=a
        pks.append(pk)
    kbest=int(np.argmax(pks))
    print('  fixed candidates max', max(pks), 'at k',kbest,'q0,qt',q0[kbest],qt[kbest])
    # also evaluate H at p near fixed
    for p in (0.5,0.52,0.526,0.528,0.53,0.55):
        v=(1-p)*q0+p*qt
        print('   p',p,'H',max(p,float(v.max())),'argmax',int(v.argmax()),'vmax',float(v.max()))
