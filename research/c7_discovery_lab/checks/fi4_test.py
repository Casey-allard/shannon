#!/usr/bin/env python3
# FI-4 test: fractional-cover block-Marton on the 33-code at n=3.
# Compare (1/2) sum_{pairs} Lambda_2(pair marginal) with log 33.
import numpy as np, cvxpy as cp, math, json

def cycle_adj(n):
    A=np.zeros((n,n))
    for i in range(n): A[i,(i-1)%n]=A[i,(i+1)%n]=1.0
    return A

def strong2(A): return np.kron(A+np.eye(len(A)),A+np.eye(len(A)))-np.eye(len(A)**2)

def theta_body(A):
    N=len(A); Y=cp.Variable((N+1,N+1),symmetric=True)
    cons=[Y>>0,Y[0,0]==1,Y[0,1:]==cp.diag(Y[1:,1:])]
    for i in range(N):
        for j in range(i+1,N):
            if A[i,j]: cons.append(Y[i+1,j+1]==0)
    x=cp.diag(Y[1:,1:])
    return Y,x,cons

def lambda2(q, solvers=('CLARABEL','SCS')):
    A=strong2(cycle_adj(7)); N=49; q=np.asarray(q,dtype=float); q=q/q.sum()
    H=float(-(q[q>0]*np.log(q[q>0])).sum())
    vals=[]
    for sol in solvers:
        Y=cp.Variable((N+1,N+1),symmetric=True)
        cons=[Y>>0,Y[0,0]==1,Y[0,1:]==cp.diag(Y[1:,1:])]
        for i in range(N):
            for j in range(i+1,N):
                if A[i,j]: cons.append(Y[i+1,j+1]==0)
        x=cp.diag(Y[1:,1:]); pos=np.flatnonzero(q>0)
        obj=cp.Maximize(cp.sum(cp.multiply(q[pos],cp.log(x[pos]))))
        prob=cp.Problem(obj,cons)
        try:
            if sol=='CLARABEL': val=prob.solve(solver=sol,tol_gap_abs=1e-9,tol_gap_rel=1e-9)
            else: val=prob.solve(solver=sol,eps=1e-6,max_iters=200000)
            vals.append((sol,prob.status,float(val)))
        except Exception as e: vals.append((sol,'exception',str(e)[:200]))
    return H, H+max(v[2] for v in vals if isinstance(v[2],float)), vals, q

p=np.load('/tmp/p1proof_code33_0.600.npy'); p=np.asarray(p,float); p=p/p.sum()
assert p.shape==(343,)
print('p sum,min,max,nnz',p.sum(),p[p>0].min(),p.max(),(p>0).sum())
# all 3 coordinate pair marginals
outs={}
for pair in [(0,1),(0,2),(1,2)]:
    q=np.zeros(49)
    for idx,pr in enumerate(p):
        if pr==0: continue
        digs=[]; z=idx
        for _ in range(3): digs.append(z%7); z//=7
        a,b=digs[pair[0]],digs[pair[1]]
        q[a*7+b]+=pr
    H,L,vals,qq=lambda2(q)
    outs[str(pair)]={'H':H,'Lambda':L,'solver_vals':vals,'min_q':float(q.min()),'nnz':int((q>0).sum())}
    print(pair,'H',H,'Lambda',L,'solvers',vals,'minq',q.min(),'nnz',(q>0).sum())
tri=0.5*sum(outs[str(p)]['Lambda'] for p in [(0,1),(0,2),(1,2)])
print('0.5 sum Lambda =',tri,'log33 =',math.log(33),'margin =',tri-math.log(33))
outs['tri']=tri; outs['log33']=math.log(33); outs['margin']=tri-math.log(33)
with open('fi4_test_out.json','w') as f: json.dump(outs,f,indent=2)