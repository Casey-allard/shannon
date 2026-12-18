#!/usr/bin/env python3
"""Level-1 Lasserre / theta moment matrix at n=2: solve and record rank spectrum."""
import numpy as np, itertools, json, time
import cvxpy as cp

q=7; n=2; N=49
coords=list(itertools.product(range(q), repeat=n))
def is_adj(i,j):
    di=(coords[i][0]-coords[j][0])%q; dj=(coords[i][1]-coords[j][1])%q
    return min(di,q-di)<=1 and min(dj,q-dj)<=1 and (i!=j)
adj=np.zeros((N,N),bool)
for i in range(N):
    for j in range(N):
        if i!=j and is_adj(i,j): adj[i,j]=True

M=cp.Variable((50,50), symmetric=True)
cons=[M[0,0]==1]
for v in range(N):
    cons.append(M[1+v,1+v]==M[0,1+v])
for u in range(N):
    for v in range(u+1,N):
        if adj[u,v]:
            cons.append(M[1+u,1+v]==0)
obj=cp.Maximize(cp.sum(M[0,1:]))
prob=cp.Problem(obj,cons+[M>>0])
t=time.time()
prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11, max_iter=1000)
print('status',prob.status,'val',prob.value,'time',time.time()-t)
Mv=np.array(M.value); ev=np.linalg.eigvalsh(Mv)
print('mineig',ev[0]); print('top20',np.round(ev[::-1][:20],5)); print('bottom20',np.round(ev[:20],8))
for th in [1e-9,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3]:
    print('rank>',th,int((ev>th).sum()))
np.save('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/level1_M.npy',Mv)
json.dump(dict(val=float(prob.value), eig=[float(x) for x in ev]), open('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/level1_moment.json','w'), indent=1)
print('saved')
