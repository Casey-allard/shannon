import numpy as np, cvxpy as cp
from scipy.optimize import minimize
zeta=np.exp(2j*np.pi/7)
def f(v):
    z=v[0]+1j*v[1]
    return np.mean(np.abs(1+z*zeta**np.arange(7)+np.conj(z)*zeta**(-np.arange(7))))
for x0 in [(0,0.5),(0.5,0),(0.2,0.2),(-0.2,0.3)]:
    res=minimize(f,x0,method='Nelder-Mead',options={'xatol':1e-12,'fatol':1e-14,'maxiter':5000})
    print('scipy',x0,res.fun,res.x)
r=1
F0=cp.Variable((r,r),hermitian=True); F1=cp.Variable((r,r),complex=True)
P0=cp.Variable((r,r),hermitian=True); N0=cp.Variable((r,r),hermitian=True)
cons=[P0>>0,N0>>0,F0==P0-N0,cp.real(cp.trace(P0))+cp.real(cp.trace(N0))==1]
objs=[]
for w in range(7):
    W=F0+F1*(zeta**w)+F1.H*(zeta**(-w))
    P=cp.Variable((r,r),hermitian=True); N=cp.Variable((r,r),hermitian=True)
    cons += [P>>0,N>>0,W==P-N]
    objs.append(cp.real(cp.trace(P))+cp.real(cp.trace(N)))
prob=cp.Problem(cp.Minimize(sum(objs)/7),cons); prob.solve(solver='CLARABEL')
print('sdp',prob.status,prob.value)
print('F0',F0.value,'F1',F1.value)
print('P0',P0.value,'N0',N0.value)