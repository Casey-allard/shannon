#!/usr/bin/env python3
"""One-vertex split of TH(C7^2): SDP probe (adversary; numerical only)."""
import math, itertools, numpy as np, cvxpy as cp

def c7sq_adj():
    xs=[(i//7,i%7) for i in range(49)]
    A=np.zeros((49,49))
    for i in range(49):
        for j in range(49):
            if i!=j and all(((xs[i][t]-xs[j][t])%7) in (0,1,6) for t in range(2)):
                A[i,j]=1.0
    return A

def main():
    N=49; A=c7sq_adj(); print('edges',int(A.sum()/2), flush=True)
    lam=cp.Variable()
    M0=cp.Variable((N+1,N+1),symmetric=True); M1=cp.Variable((N+1,N+1),symmetric=True)
    b0=M0[0,1:]; b1=M1[0,1:]
    cons=[M0>>0, M1>>0, M0[0,0]==lam, M1[0,0]==1-lam, lam>=0, lam<=1]
    for i in range(N):
        cons += [M0[i+1,i+1]==b0[i], M1[i+1,i+1]==b1[i]]
    for i in range(N):
        for j in range(i+1,N):
            if A[i,j]:
                cons += [M0[i+1,j+1]==0, M1[i+1,j+1]==0]
    cons.append(b0[0]==0)
    cons.append(b1[0]>=1-lam)
    prob=cp.Problem(cp.Maximize(cp.sum(b0)+cp.sum(b1)), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False, max_iter=1000, tol_gap_abs=1e-12, tol_gap_rel=1e-12, tol_feas=1e-12)
    print('status',prob.status,'value',prob.value,'theta^2',(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))**2, flush=True)

if __name__=='__main__': main()
