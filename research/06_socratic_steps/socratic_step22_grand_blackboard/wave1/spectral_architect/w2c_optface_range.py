import json, math, sys
import numpy as np
from scipy.optimize import linprog
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond')
from qpsi_lib import build_K, edge_mask
TH=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
def data(d):
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0); K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    wt=np.array([sum(t[1:]) for t in ty]); m3=np.array([t[3] for t in ty]); c=K[m3==0].sum(axis=0)
    return dict(d=d,ty=ty,N=N,phi=phi,i0=i0,em=em,wt=wt,n=len(ty),c=c,K=K)
rng=np.random.default_rng(0)
for d in (2,3):
    D=data(d); n=D['n']; phi=D['phi']; i0=D['i0']; em=D['em']; wt=D['wt']; c=D['c']
    Drows=np.array([m for m in range(n) if m!=i0])
    A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows)); E=np.vstack([np.eye(n)[i0], np.ones(n)]); b=np.array([1.0, TH**d])
    bounds=[(0,0) if em[i] else (0,None) for i in range(n)]
    r1=linprog(c,A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=b,bounds=bounds,method='highs')
    r2=linprog(-c,A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=b,bounds=bounds,method='highs')
    print('d',d,'min c.a',r1.fun,'max c.a',-r2.fun,'Ppass range',r1.fun/7**d, -r2.fun/7**d,'thr',(TH/7)**d)
    # random objective range on optimal face
    for t in range(5):
        v=rng.normal(size=n)
        ra=linprog(v,A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=b,bounds=bounds,method='highs')
        rb=linprog(-v,A_ub=A_ub,b_ub=b_ub,A_eq=E,b_eq=b,bounds=bounds,method='highs')
        print('   random obj range',ra.fun,-rb.fun, 'gap',-rb.fun-ra.fun)
