import sys, math
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/qpsi_cert')
import numpy as np
from qpsi_lib import build_K, edge_mask
from scipy.optimize import linprog
THETA=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))

def data(d):
    ex=build_K(d, exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0)
    K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty)
    return ty,phi,i0,em,N

def solve(d,T):
    ty,phi,i0,em,N=data(d); n=len(ty)
    Drows=np.array([m for m in range(n) if m!=i0],dtype=int)
    wt=np.array([sum(t[1:]) for t in ty])
    Orows=np.array([m for m in range(n) if m!=i0 and wt[m]<=T],dtype=int)
    A_ub=-phi[Drows]; b_ub=np.zeros(len(Drows))
    A_eq=np.vstack([np.eye(n)[i0][None,:], phi[Orows]]) if len(Orows) else np.eye(n)[i0][None,:]
    b_eq=np.zeros(len(A_eq)); b_eq[0]=1.0
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(-np.ones(n),A_ub=A_ub,b_ub=b_ub,A_eq=A_eq,b_eq=b_eq,bounds=bounds,method='highs')
    return res,ty,phi,N,wt

for d in (1,2,3):
    res,ty,phi,N,wt=solve(d,0)
    print('d',d,'status',res.status,'val',-res.fun, 'theta^d',THETA**d)
    a=res.x
    ahat=phi@a
    pass_mask=np.array([t[3]==0 for t in ty])
    Ppass=float(np.sum(N[pass_mask]*ahat[pass_mask])/7**d)
    print('   Ppass=%.8g  threshold=%.8g  ratio=%.4f'%(Ppass,(THETA/7)**d,Ppass/(THETA/7)**d))
    print('   #passband freq types with ahat>1e-8:', int(np.sum((ahat>1e-8)&pass_mask)))
    # also 0-freq value
    i0=ty.index(tuple([d]+[0]*3))
    print('   ahat0/7^d=',ahat[i0]/7**d, ' (theta/7)^d=',(THETA/7)**d)
    print('   ahat passband (nonzero):', [(ty[i],round(float(ahat[i]),5)) for i in range(len(ty)) if pass_mask[i] and ahat[i]>1e-7][:20])
