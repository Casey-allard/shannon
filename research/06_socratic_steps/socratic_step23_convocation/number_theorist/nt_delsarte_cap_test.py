import numpy as np
from scipy.optimize import linprog
import itertools

def delsarte_lp(n, add_cap=False):
    allt=list(itertools.product(range(7),repeat=n)); N=7**n
    def inB(t): return all(x in (0,1,6) for x in t)
    D=[t for t in allt if not inB(t)]; nv=len(D)
    M=np.zeros((N,nv))
    for r,xi in enumerate(allt):
        for j,t in enumerate(D):
            v=sum(xi[i]*t[i] for i in range(n))%7
            M[r,j]=np.cos(2*np.pi*v/7)-1
    # vars: p_D only; p0 = 1 - sum p; constraints 1 + M p >= 0 (i.e. -M p <= 1)
    A=[]; b=[]
    A.append(-M); b.append(np.ones(N))
    if add_cap:
        # p_d <= p0 = 1 - sum p  => p_d + sum p <= 1
        A.append(np.ones((nv,nv)) + np.eye(nv)); b.append(np.ones(nv))
    res=linprog(-np.ones(nv), A_ub=np.vstack(A), b_ub=np.concatenate(b), bounds=[(0,None)]*nv, method='highs')
    val=1/(1+res.fun)  # 1/p0 = 1/(1 - sum*) ; res.fun=-sum*
    print('n',n,'add_cap',add_cap,'status',res.status,'theta_LP=',val)
    return val,res

th=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
for n in [1,2]:
    delsarte_lp(n,False); delsarte_lp(n,True)
print('theta',th)