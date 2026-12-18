#!/usr/bin/env python3
"""Max Fourier bias |p_hat(l)| over the theta-optimal SDP face (trace-one correlation form).
Theta SDP: X PSD, Tr X=1, X_uv=0 on edges, sum X = theta^2.
p = diag(X), p_hat(l) = sum_v p_v omega^{l.v}.
"""
import numpy as np, itertools, json, time
import cvxpy as cp

q=7; n=2; N=49
coords=list(itertools.product(range(q), repeat=n))
def adj(i,j):
    if i==j: return False
    di=abs(coords[i][0]-coords[j][0]); dj=abs(coords[i][1]-coords[j][1])
    return min(di,q-di)<=1 and min(dj,q-dj)<=1
edges=[(i,j) for i in range(N) for j in range(i+1,N) if adj(i,j)]
print('edges',len(edges))
TH=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7)); TH2=TH**2

def solve(ell=None, phase=0.0):
    X=cp.Variable((N,N), symmetric=True)
    cons=[X>>0, cp.trace(X)==1, cp.sum(X)==TH2]
    for i,j in edges: cons.append(X[i,j]==0)
    if ell is None:
        obj=cp.Maximize(0)
    else:
        w=np.array([np.cos(2*np.pi*(ell[0]*coords[v][0]+ell[1]*coords[v][1])/q - phase) for v in range(N)])
        obj=cp.Maximize(cp.sum(cp.multiply(w, cp.diag(X))))
    p=cp.Problem(obj, cons)
    p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=800)
    return p.status, p.value, X.value

st,val,X=solve(None)
print('theta SDP status',st,'value(sumX)',float(np.sum(X)),'trace',np.trace(X))
p=np.diag(X); print('diag bias max',np.abs(np.fft.fft2(p.reshape(7,7))).ravel()[1:].max())
json.dump(dict(theta2=TH2,val=float(np.sum(X))), open('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/thetacebias_base.json','w'))

# orbit reps of characters
reps=[(0,0),(1,0),(2,0),(3,0),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
out={}
for ell in reps:
    if ell==(0,0): continue
    vals=[]
    for phase in [0.0, np.pi/2, np.pi]:
        st,v,X=solve(ell,phase)
        vals.append(v)
    out[str(ell)]=dict(maxcos=float(vals[0]), maxsin=float(vals[1]), maxneg=float(vals[2]), maxabs=float(max(abs(v) for v in vals)))
    print(ell, out[str(ell)], flush=True)
json.dump(out, open('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/thetacebias.json','w'), indent=1)
print('saved')
