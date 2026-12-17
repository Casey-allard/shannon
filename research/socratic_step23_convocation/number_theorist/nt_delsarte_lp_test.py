import numpy as np
from scipy.optimize import linprog
import itertools

def delsarte_lp(n):
    allt=list(itertools.product(range(7),repeat=n))
    N=7**n
    zero=tuple([0]*n)
    def inB(t): return all(x in (0,1,6) for x in t)
    D=[t for t in allt if not inB(t)]
    # p symmetric: use all d in D, with symmetry p_d=p_{-d}; just use full vars with equality.
    idx={t:i for i,t in enumerate(D)}
    nv=len(D)
    # constraints: sum_{d in all} p_d =1 -> p_0 = 1 - sum..., objective min p_0 = max sum p_d
    # solve: maximize sum_D p_d (then p0=1-sum), s.t. hat p >=0
    # hat p(xi) = p0 + sum_D p_d zeta^{xi.d} = 1 + sum_D p_d (zeta^{xi.d}-1) >=0
    M=np.zeros((N,nv))
    for r,xi in enumerate(allt):
        for j,t in enumerate(D):
            v=sum(xi[i]*t[i] for i in range(n))%7
            M[r,j]=np.cos(2*np.pi*v/7)-1
    # need 1 + M p >= 0 -> -M p <= 1
    c=-np.ones(nv)
    res=linprog(c, A_ub=-M, b_ub=np.ones(N), bounds=[(0,None)]*nv, method='highs')
    val=1/(1-res.fun)
    print('n',n,'LP theta=',val, 'status',res.status)
    return val,res

for n in [1,2]: delsarte_lp(n)
print('theta', 7*np.cos(np.pi/7)/(1+np.cos(np.pi/7)), 'theta^2', (7*np.cos(np.pi/7)/(1+np.cos(np.pi/7)))**2)