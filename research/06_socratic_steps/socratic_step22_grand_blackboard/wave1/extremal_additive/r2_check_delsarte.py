import sys, math, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, '/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond')
from qpsi_lib import build_K, edge_mask

THETA=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
for d in [1,2]:
    ex=build_K(d, exact=True); ty=ex['types']; N=ex['N']; Ka=ex['K_alg']
    al=2*math.cos(2*math.pi/7); K=Ka[0].astype(float)+Ka[1].astype(float)*al+Ka[2].astype(float)*al**2
    phi=K/N[:,None]; i0=ty.index(tuple([d]+[0]*3)); em=edge_mask(ty); wt=np.array([sum(t[1:]) for t in ty])
    n=len(ty)
    # Delsarte only, T=0: a_i0=1, edge a=0, phi_m(a)>=0 for all m != i0, a>=0, max sum a
    A_ub=-phi[[m for m in range(n) if m!=i0]]; b_ub=np.zeros(n-1)
    A_eq=np.eye(n)[i0][None,:]; b_eq=np.array([1.0])
    bounds=[(0.0,0.0) if em[i] else (0.0,None) for i in range(n)]
    res=linprog(-np.ones(n), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
    a=res.x; M=a.sum(); X=phi@a
    # P_pass = sum_{m: wt(m)=0...} need definition: pass band = all freq coords in {0,+-1,+-2} => for d=1, m type has m3=0
    passm=[m for m in range(n) if ty[m][3]==0]
    # p_m = X_m * N_m / (7^d * M)?  Check sum_m N_m X_m = 7^d * M?
    p=N*X/(7**d*M)
    print('d',d,'LP M=',M,'theta^d=',THETA**d,'status',res.status)
    print(' a=',np.round(a,6))
    print(' sum N X /(7^d M)=', (N*X).sum()/(7**d*M), ' P_pass=',p[passm].sum(), ' thr=', (THETA/7)**d, ' ratio=', p[passm].sum()/(THETA/7)**d)
    print(' X=',np.round(X,5),' p=',np.round(p,5))
    print(' types=',ty)
