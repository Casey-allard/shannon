#!/usr/bin/env python3
import numpy as np, itertools, json
import cvxpy as cp
q=7; N=49
coords=list(itertools.product(range(q), repeat=2))
def adj(i,j):
    if i==j: return False
    di=abs(coords[i][0]-coords[j][0]); dj=abs(coords[i][1]-coords[j][1])
    return min(di,q-di)<=1 and min(dj,q-dj)<=1
edges=[(i,j) for i in range(N) for j in range(i+1,N) if adj(i,j)]
TH=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7)); TH2=TH**2
X=cp.Variable((N,N), symmetric=True)
cons=[X>>0, cp.trace(X)==1, cp.sum(X)==TH2]+[X[i,j]==0 for i,j in edges]
p=cp.Problem(cp.Maximize(0),cons); p.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
Xv=X.value; d=np.diag(Xv)
print('X1 - TH2 diag:', np.max(np.abs(Xv.sum(1)-TH2*d)))
print('sum X',Xv.sum(),'trace',np.trace(Xv),'mineig',np.linalg.eigvalsh(Xv)[0])
# construct level-1 M from X: y=TH2*d ; Y=TH2*X
y=TH2*d; Y=TH2*Xv
M=np.block([[np.array([[1.0]]), y[None,:]],[y[:,None], Y]])
print('M mineig',np.linalg.eigvalsh(M)[0], 'M[0,0]',M[0,0])
print('M diag equals y?', np.max(np.abs(np.diag(M)[1:]-y)))
print('obj sum y', y.sum())
# compare with level1_M
Mv=np.load('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/level1_M.npy')
print('M vs level1_M maxdiff', np.max(np.abs(M-Mv)))
# Fourier bias of this diagonal law
P=d.reshape(7,7); F=np.abs(np.fft.fft2(P)); print('diag law bias',F.ravel()[1:].max())
json.dump(dict(X1_minus_TH2diag=float(np.max(np.abs(Xv.sum(1)-TH2*d))), mineigM=float(np.linalg.eigvalsh(M)[0]), diag_bias=float(F.ravel()[1:].max())),
          open('/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/theta_face_map_check.json','w'))
