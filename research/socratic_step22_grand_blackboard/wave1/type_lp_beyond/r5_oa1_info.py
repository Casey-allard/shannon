#!/usr/bin/env python3
"""r5_oa1_vertices_info: inspect the 13 OA(1) LP vertices and try DNN cert for (star)."""
import numpy as np, json, os, sys
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from r5_oa_ceiling import load, TH2, THETA

V1=np.load(os.path.join(HERE,'results','r5_oa1_vertices.npy'))
D=load()
print('V1 shape',V1.shape)
for i,a in enumerate(V1):
    print(i,'sum=%.9f'%a.sum(),'nz=',[(j,round(float(x),3)) for j,x in enumerate(a) if abs(x)>1e-7])
opt=np.where(V1.sum(axis=1)>TH2-1e-8)[0]
print('non-optimal vertices:',[i for i in range(len(V1)) if i not in opt],'opt:',list(opt))
# try DNN certificate over V1
import cvxpy as cp
G=D['G']; Dinv=np.diag(1.0/D['D'])
As=np.stack([G@np.diag(a)@G.T for a in V1])
nv=len(V1)
lam=cp.Variable(nv,nonneg=True)
M=sum(lam[i]*(As[i]-TH2*Dinv) for i in range(nv))
prob=cp.Problem(cp.Minimize(0),[cp.sum(lam)==1,M>>0])
try:
    prob.solve(solver=cp.CLARABEL)
    print('DNN (PSD mixture) status',prob.status)
    if prob.status in ('optimal','optimal_inaccurate'):
        lv=np.asarray(lam.value).ravel()
        print(' support',[(i,round(float(lv[i]),3)) for i in range(nv) if lv[i]>1e-4])
        print(' mineig', np.linalg.eigvalsh(sum(lv[i]*(As[i]-TH2*Dinv) for i in range(nv)))[0])
except Exception as e: print('cvxpy err',e)
# signed-q check (curiosity): min over q in R^10 of max_v q^T A_v q/(q^T Dinv q)
from scipy.optimize import minimize
def f(z):
    q=z
    num=max(float(q@As[i]@q) for i in range(nv)); den=float((q*q/D['D']).sum())
    return num/den
rng=np.random.default_rng(0)
best=1e9; bq=None
for _ in range(30):
    z=rng.normal(size=10)
    r=minimize(f,z,method='Nelder-Mead',options={'maxiter':500})
    if r.fun<best: best=r.fun; bq=r.x
print('signed-q NCQP min',best,'at',np.round(bq,3))
json.dump({'n_vertices':int(len(V1)),'opt_vertices':[int(x) for x in opt],'signed_q_min':float(best),
           'sums':[float(x) for x in V1.sum(axis=1)]}, open(os.path.join(HERE,'results','r5_oa1_vertices_info.json'),'w'),indent=1)
