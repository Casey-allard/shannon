import numpy as np, itertools
from scipy.optimize import linprog
n=3; allt=list(itertools.product(range(7),repeat=n)); N=343
inB=lambda t: all(x in (0,1,6) for x in t)
D=[t for t in allt if not inB(t)]; nv=len(D)
A=np.zeros((N,nv))
for r,xi in enumerate(allt):
    for j,t in enumerate(D):
        v=sum(xi[i]*t[i] for i in range(n))%7
        A[r,j]=2*np.cos(2*np.pi*v/7)
M=(A/2)-1
res=linprog(-np.ones(nv), A_ub=np.vstack([-M, np.ones((nv,nv))+np.eye(nv)]), b_ub=np.concatenate([np.ones(N),np.ones(nv)]), bounds=[(0,None)]*nv, method='highs')
p=res.x; p0=1-p.sum(); p2=((33/34)/(1-p0))*p; Nv=1156*p2
print('max viol ub', (A@Nv-34).max(), 'eq', Nv.sum()-1122, 'minN',Nv.min(),'maxN',Nv.max())
print('min hat', (34+A@Nv).min())
res3=linprog(np.zeros(nv), A_ub=-A, b_ub=np.full(N,34.0), A_eq=np.ones((1,nv)), b_eq=np.array([1122.0]), bounds=[(0,34)]*nv, method='highs')
print('again',res3.status,res3.message)
res4=linprog(np.zeros(nv), A_ub=-A, b_ub=np.full(N,34.0), A_eq=np.ones((1,nv)), b_eq=np.array([1122.0]), bounds=[(0,None)]*nv, method='highs')
print('nobound',res4.status,res4.message)
print('viol of known point', (-A@Nv-34).max(), (-A@Nv).max())
