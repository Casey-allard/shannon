import sys,time
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parents[5]
for p in ('phase95/pod_e_entropy/members/c7-e-w1/scripts','phase95/pod_e_entropy/members/c7-e-w2/scripts'):
    if str(R/p) not in sys.path: sys.path.insert(0,str(R/p))
import lib95 as P95, lib94_copy as L94
t0=time.time()
K={3:np.array([[1,2,3]],dtype=np.int64),6:P95.K6,9:P95.K9,12:P95.K12,15:P95.K15,18:P95.K18,21:P95.K21}
for n in (3,6,9,12,15,18,21):
    t=time.time()
    D,wt=L94.build_D_rref(K[n],n,K[n].shape[0])
    st=L94.decimal_stats_D(D,wt,n=n,prec=150)
    print('atom',n,'sec',round(time.time()-t,2),'R',str(st['R_phi'])[:50],flush=True)
print('total atoms',round(time.time()-t0,2))
# n21 coset t
eng=P95.CosetEngine(K[21]); tv=np.array([0,0,3,0,0,6,0])
rows,wts=eng.coset(tv)
t=time.time(); st=L94.decimal_stats_D(rows,wts,n=21,prec=150); print('n21_t sec',round(time.time()-t,2),'R',str(st['R_phi'])[:50],flush=True)
