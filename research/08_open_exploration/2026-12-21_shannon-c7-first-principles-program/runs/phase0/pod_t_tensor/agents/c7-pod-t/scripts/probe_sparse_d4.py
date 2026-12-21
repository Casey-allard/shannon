import sys, os, json, itertools
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import least_squares
N=7; m=4
def residual(p,T):
    A=p[:N*m].reshape(N,m); B=p[N*m:2*N*m].reshape(N,m); C=p[2*N*m:].reshape(N,m)
    R=np.einsum('abc,ai,bj,ck->ijk',T,A,B,C)
    out=R.copy()
    for i in range(m): out[i,i,i]-=1.0
    return out.ravel()
def tryr(T,tries=12,seed=0):
    rng=np.random.default_rng(seed); best=np.inf
    for tr in range(tries):
        p0=rng.normal(size=3*N*m)
        sol=least_squares(residual,p0,args=(T,),method='trf',max_nfev=4000,xtol=1e-14,ftol=1e-14)
        best=min(best,float(np.max(np.abs(sol.fun))))
    return best
d=json.load(open('../outputs/minimal_hitting.json'))
O=[tuple(t) for t in d['O']]
T=np.zeros((N,N,N))
for v in range(N): T[v,v,v]=1.0
for t in O: T[t]=1.0
print('sparse support (diag+20 offdiag) D4 residual:', tryr(T, tries=10, seed=1))
# also try its transpose/mode permutations same
# also all-ones on the 36-zero complement? try random values on O
rng=np.random.default_rng(5)
for s in range(3):
    Tr=T.copy()
    for t in O: Tr[t]=rng.normal()
    print('random values',s, tryr(Tr,tries=4,seed=10+s))
# also try tensor with support only the 20 offdiag + diag but coefficients making W-like? skip
