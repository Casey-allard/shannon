#!/usr/bin/env python3
"""Max Fourier bias over the level-1 Lasserre (theta) optimal face via its fast moment-matrix SDP.
p_v = y_v / theta^2 (diagonal law). Also compare with trace-one theta SDP diagonal."""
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

def base_solve():
    M=cp.Variable((50,50), symmetric=True)
    cons=[M[0,0]==1]
    for v in range(N): cons.append(M[1+v,1+v]==M[0,1+v])
    for u,v in edges: cons.append(M[1+u,1+v]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(M[0,1:])), cons+[M>>0])
    t=time.time(); prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=800)
    print('base',prob.status,prob.value,'time',round(time.time()-t,2),flush=True)
    return M.value

Mv=base_solve()
y=Mv[0,1:]; print('y range',y.min(),y.max()); p=y/TH2
print('bias of level1 centre:',np.abs(np.fft.fft2(p.reshape(7,7))).ravel()[1:].max())
# compare trace-one theta SDP diagonal
X=cp.Variable((N,N), symmetric=True)
cons=[X>>0, cp.trace(X)==1, cp.sum(X)==TH2]
for u,v in edges: cons.append(X[u,v]==0)
prob=cp.Problem(cp.Maximize(0),cons); t=time.time(); prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
print('theta-sdp',prob.status,'time',round(time.time()-t,2)); dd=np.diag(X.value)
print('theta sdp diag range',dd.min(),dd.max(),'bias',np.abs(np.fft.fft2(dd.reshape(7,7))).ravel()[1:].max())
print('match level1 y/TH2 vs dd?', np.max(np.abs(p-dd)))

# bias maximization on level1 face
def maxbias(ell, phase):
    M=cp.Variable((50,50), symmetric=True)
    cons=[M[0,0]==1, cp.sum(M[0,1:])==TH2]
    for v in range(N): cons.append(M[1+v,1+v]==M[0,1+v])
    for u,v in edges: cons.append(M[1+u,1+v]==0)
    w=np.array([np.cos(2*np.pi*(ell[0]*coords[v][0]+ell[1]*coords[v][1])/q - phase) for v in range(N)])
    prob=cp.Problem(cp.Maximize(cp.sum(cp.multiply(w, M[0,1:]))/TH2), cons+[M>>0])
    t=time.time(); prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=800)
    return prob.status, prob.value, time.time()-t

reps=[(1,3),(3,3),(1,1),(2,3),(3,0)]
out={}
for ell in reps:
    st,v,tm=maxbias(ell,0.0)
    st2,v2,tm2=maxbias(ell,np.pi/2)
    out[str(ell)]=float(max(abs(v),abs(v2)))
    print(ell,'max|bias|',out[str(ell)],'cos',v,'sin',v2,'times',round(tm,1),round(tm2,1),flush=True)
json.dump(out, open('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/thetacebias_level1.json','w'), indent=1)
print('saved')
