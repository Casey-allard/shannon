import sys, math
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert')
import numpy as np
from qpsi_lib import build_K, edge_mask
from scipy.optimize import linprog
THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
ALPHA={1:3,2:10,3:33,4:108,5:367}

def data(d):
    ex=build_K(d, exact=True); ty=ex['types']; N=np.array(ex['N'],float); ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    return ty,phi,i0,em,N

for d in (1,2,3,4):
    ty,phi,i0,em,N=data(d); n=len(ty)
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    passband=np.array([t[3]==0 for t in ty])
    c=np.zeros(n)
    for m in range(n):
        if passband[m]:
            c += N[m]*phi[m]/7**d
    # constraints: a_i0=1; Delsarte phi[Drows] a>=0; sum a = alpha_d; a>=0, a[em]=0
    A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows))
    A_eq=np.vstack([np.eye(n)[i0], np.ones((1,n))])
    b_eq=np.array([1.0, float(ALPHA[d])])
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(c,A_ub=A_ub,b_ub=b_ub,A_eq=A_eq,b_eq=b_eq,bounds=bounds,method='highs')
    z=(THETA/7)**d
    print('d',d,'status',res.status, 'min P_pass',res.fun, 'threshold',z, 'ratio',res.fun/z if res.fun else None)
    if res.x is not None:
        a=res.x; ahat=phi@a
        print('   check sum',a.sum(),' ahat0',ahat[i0], 'pass mass', float(np.sum(N[passband]*ahat[passband])/7**d))
        print('   P_null_max_lp=',1-res.fun, ' delta=', res.fun-z)
