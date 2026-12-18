#!/usr/bin/env python3
# Round-5 checks: (a) single-mode Fourier profiles of the d=2 theta-ceiling inequality (star).
# (b) twisted C14 facts: tau-invariant theta = C7 theta; anti-periodic dual identity.
import numpy as np, json, math, itertools
HERE='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier'
CH='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy'
THETA=3.3176672073940954
G=np.load(CH+'/r4_G_matrix.npy'); V=np.load(CH+'/r4_lp_vertices.npy')
j=json.load(open(CH+'/r4_lp_vertices.json'))
free=j['free']; i0=j['i0']; edges=j['edges']
nv=len(V); n=10
A=np.zeros((nv,n))
A[:,free]=V; A[:,i0]=1.0; A[:,edges]=0.0
D=np.array([4.,4.,4.,8.,8.,8.,1.,4.,4.,4.])
out={}
th2=THETA**2
rows=[]
for w in range(n):
    vals=A@(G[w,:]**2)
    b=D[w]*vals.max()
    rows.append((w, float(b), float(b/th2), float(vals.max())))
    print('w=%d B_sharp(e_w)=%.6f ratio=%.6f'%(w,b,b/th2))
out['single_mode']=rows
best=(1e9,None)
for w in range(n):
    for u in range(w+1,n):
        q=np.zeros(n); q[w]=q[u]=1.0; q=q/q.sum()
        k=(q@G)**2; b=q@np.diag(1/D)@q; val=(A@k).max()/b
        if val<best[0]: best=(val,(w,u))
print('min over 45 equal pairs ratio= %.8f at %s'%(best[0],best[1]))
out['best_pair']=[float(best[0]), list(best[1])]
n14=14
A14=np.zeros((n14,n14))
for i in range(n14):
    A14[i,(i+1)%14]=1; A14[i,(i-1)%14]=1
import cvxpy as cp
def theta_sdp(A):
    m=A.shape[0]; X=cp.Variable((m,m), symmetric=True)
    cons=[X>>0, cp.trace(X)==1]
    for i in range(m):
        for k in range(m):
            if A[i,k]>0: cons.append(X[i,k]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(X)),cons); prob.solve(solver=cp.CLARABEL)
    return float(prob.value), X.value
val14,X14=theta_sdp(A14)
print('theta(C14)=',val14)
m=14; T=np.zeros((m,m)); T[np.arange(m),(np.arange(m)+7)%m]=1
X=cp.Variable((m,m), symmetric=True)
cons=[X>>0, cp.trace(X)==1, X==T@X@T.T]
for i in range(m):
    for k in range(m):
        if A14[i,k]>0: cons.append(X[i,k]==0)
prob=cp.Problem(cp.Maximize(cp.sum(X)),cons); prob.solve(solver=cp.CLARABEL)
print('tau-invariant theta(C14)=',prob.value,' vs theta(C7)=',THETA)
out['theta_C14']=val14; out['tau_invariant_theta']=float(prob.value)
I=sorted([0,2,4,7,9,11])
rng=np.random.default_rng(0)
h=rng.normal(size=14); h=np.array([h[i] if i<7 else -h[i-7] for i in range(14)])
s=sum(h[(x-y)%14] for x in I for y in I)
print('anti-periodic sum over lifted 3-set =',s)
out['antiper_sum']=float(s)
h2=rng.normal(size=14); s2=sum(h2[(x-y)%14] for x in I for y in I); out['random_sum']=float(s2)
print('random h sum =',s2)
json.dump(out, open(HERE+'/r5_checks.json','w'), indent=1)
print('saved r5_checks.json')