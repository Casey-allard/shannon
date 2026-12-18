import json, math, sys
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond')
from qpsi_lib import build_K, edge_mask
THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
def data(d):
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0); K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty]); m3=np.array([t[3] for t in ty]); c=K[m3==0].sum(axis=0)
    return dict(d=d,ty=ty,N=N,phi=phi,i0=i0,em=em,wt=wt,n=len(ty),c=c,K=K)
for d in (2,3):
    D=data(d); n=D['n']; phi=D['phi']; i0=D['i0']; em=D['em']; wt=D['wt']; c=D['c']
    Drows=np.array([m for m in range(n) if m!=i0]); Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=0])
    A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows)); E=np.eye(n)[i0][None,:]; b=np.array([1.0])
    bounds=[(0,0) if em[i] else (0,None) for i in range(n)]
    r=linprog(c,A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=b,bounds=bounds,method='highs')
    print('d',d,'min c.a',r.fun,'status',r.status,'Ppass',r.fun/7**d,'threshold',(THETA/7)**d)
    a=r.x
    print('  min slack of Delsarte', (phi[Drows]@a).min(), 'edge mass',a[em].sum(),'a0',a[i0])
    print('  support types:',[(D['ty'][i],round(a[i],4)) for i in range(n) if a[i]>1e-8][:30])
    # also objective sum a at this min-Ppass point:
    print('  sum a at min-Ppass point:',a.sum())
    # and min Ppass at sum a = theta^d:
    E2=np.vstack([E,np.ones(n)]); b2=np.array([1.0,THETA**d])
    r2=linprog(c,A_ub=A_ub,b_ub=b_ub,A_eq=E2,b_eq=b2,bounds=bounds,method='highs')
    print('  min c.a at sum=theta^d:',r2.fun if r2.status==0 else r2.status,'Ppass',r2.fun/7**d if r2.status==0 else None)
    r3=linprog(-np.ones(n),A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=b,bounds=bounds,method='highs')
    print('  max sum a (base LP):',-r3.fun,'sum a of its optim ','?')
    print('  Ppass of base optimum:', c@r3.x/7**d, 'threshold',(THETA/7)**d)
