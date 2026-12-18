#!/usr/bin/env python3
"""Verify level-1 Lasserre optimum -> theta-SDP X map; scan remaining bias orbits."""
import numpy as np, itertools, json, time
import cvxpy as cp

q=7; N=49
coords=list(itertools.product(range(q), repeat=2))
def adj(i,j):
    if i==j: return False
    di=abs(coords[i][0]-coords[j][0]); dj=abs(coords[i][1]-coords[j][1])
    return min(di,q-di)<=1 and min(dj,q-dj)<=1
edges=[(i,j) for i in range(N) for j in range(i+1,N) if adj(i,j)]
TH=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7)); TH2=TH**2
D='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/'
Mv=np.load(D+'level1_M.npy')
Y=Mv[1:,1:].copy(); y=Mv[0,1:].copy()
print('y sum',y.sum(),'TH2',TH2)
X=Y/TH2
print('sum X',X.sum(),'trace X',np.trace(X))
print('X1 vs TH2 diag', np.max(np.abs(X.sum(1)-TH2*y)), np.max(np.abs(X.sum(1)-TH2*np.diag(X))))
print('X symmetric max antisym', np.max(np.abs(X-X.T)),'mineig',np.linalg.eigvalsh(X)[0])
print('X_edges max', max(abs(X[i,j]) for i,j in edges))

def maxbias(ell, phase):
    M=cp.Variable((50,50), symmetric=True)
    cons=[M[0,0]==1, cp.sum(M[0,1:])==TH2]
    for v in range(N): cons.append(M[1+v,1+v]==M[0,1+v])
    for u,v in edges: cons.append(M[1+u,1+v]==0)
    w=np.array([np.cos(2*np.pi*(ell[0]*coords[v][0]+ell[1]*coords[v][1])/q - phase) for v in range(N)])
    prob=cp.Problem(cp.Maximize(cp.sum(cp.multiply(w, M[0,1:]))/TH2), cons+[M>>0])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=800)
    return float(prob.value)

out=json.load(open(D+'thetacebias_level1.json'))
for ell in [(1,0),(2,0),(1,2),(2,2)]:
    v=max(abs(maxbias(ell,0.0)),abs(maxbias(ell,np.pi/2)))
    out[str(ell)]=v
    print(ell,v,flush=True)
json.dump(out, open(D+'thetacebias_level1.json','w'), indent=1)
print('all types',out)
