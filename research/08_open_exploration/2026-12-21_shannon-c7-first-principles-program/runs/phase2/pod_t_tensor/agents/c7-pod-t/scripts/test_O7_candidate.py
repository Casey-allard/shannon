import sys,os,json,itertools
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import least_squares
N=7; m=4
HERE=os.path.dirname(os.path.abspath(__file__))
O=[tuple(t) for t in json.load(open(os.path.join(HERE,'..','outputs','coord_blocking_escape_P3.json')))['O']]
T=np.zeros((N,N,N))
for v in range(N): T[v,v,v]=1.0
for t in O: T[t]=1.0
def residual(p):
    A=p[:m*N].reshape(m,N); B=p[m*N:2*m*N].reshape(m,N); C=p[2*m*N:].reshape(m,N)
    R=np.einsum('ia,jb,kc,abc->ijk',A,B,C,T)
    for i in range(m): R[i,i,i]-=1.0
    return R.ravel()
rng=np.random.default_rng(20261221)
best=1e9; bestx=None
for s in range(30):
    p0=rng.normal(size=3*m*N)
    sol=least_squares(residual,p0,method='trf',max_nfev=8000,xtol=1e-15,ftol=1e-15,gtol=1e-15)
    val=np.max(np.abs(sol.fun))
    if val<best: best=val; bestx=sol.x
    if val<1e-12: break
print('O7 candidate best D4 residual',best,'start',s)
# also test coordinate W diagonal? none by construction
# test whether O2 contains a 77 E_D from w4 enum77_F357.json
for f in ['enum77_F357.json','verify77.json']:
    p=os.path.join(HERE,'..','..','..','..','..','..','runs','phase1','pod_t_tensor','agents','c7-t-w4','outputs',f)
    if os.path.exists(p):
        d=json.load(open(p)); print(f,'keys',list(d)[:10] if isinstance(d,dict) else type(d))
