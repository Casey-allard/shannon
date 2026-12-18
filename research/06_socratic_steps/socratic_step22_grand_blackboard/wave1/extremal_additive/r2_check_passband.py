import sys, math, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond')
from qpsi_lib import build_K, edge_mask
THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
for d in [1,2,3]:
    ex=build_K(d, exact=True); ty=ex['types']; N=ex['N']; Ka=ex['K_alg']
    al=2*math.cos(2*math.pi/7); K=Ka[0].astype(float)+Ka[1].astype(float)*al+Ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty); n=len(ty)
    rows=[m for m in range(n) if m!=i0]
    A_ub=-phi[rows]; b_ub=np.zeros(len(rows)); A_eq=np.eye(n)[i0][None,:]; b_eq=np.array([1.0])
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    passmask=np.array([ty[m][3]==0 for m in range(n)])
    coef=(N[passmask][:,None]*phi[passmask]).sum(axis=0)/7**d
    res=linprog(coef, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
    print('d',d,'MIN P_pass over Delsarte feasible=',res.fun,'thr=',(THETA/7)**d,'ratio=',res.fun/((THETA/7)**d),'status',res.status)
    resmax=linprog(-coef, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
    print('   MAX P_pass=',-resmax.fun)
