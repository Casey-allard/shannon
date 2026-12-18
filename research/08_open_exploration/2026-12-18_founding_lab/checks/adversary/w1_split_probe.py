#!/usr/bin/env python3
"""Small probe: one-variable split of TH(C_q) (q=5,7; n=1) via a 2-branch SDP."""
import math, numpy as np, cvxpy as cp

def adj_cycle(q):
    A=np.zeros((q,q))
    for i in range(q): A[i,(i+1)%q]=A[(i+1)%q,i]=1
    return A

def split_probe(q):
    A=adj_cycle(q); N=q; v=0
    lam=cp.Variable()
    M0=cp.Variable((N+1,N+1),symmetric=True); M1=cp.Variable((N+1,N+1),symmetric=True)
    b0=M0[0,1:]; b1=M1[0,1:]
    cons=[M0>>0, M1>>0, M0[0,0]==lam, M1[0,0]==1-lam, lam>=0, lam<=1]
    # scaled theta body: diag(lower)=first row, edges zero
    for i in range(N):
        cons.append(M0[i+1,i+1]==b0[i]); cons.append(M1[i+1,i+1]==b1[i])
    for i in range(N):
        for j in range(i+1,N):
            if A[i,j]:
                cons.append(M0[i+1,j+1]==0); cons.append(M1[i+1,j+1]==0)
    cons.append(b0[v]==0)  # branch x_v=0
    cons.append(b1[v]>=1-lam)  # branch x_v>=1 scaled
    prob=cp.Problem(cp.Maximize(cp.sum(b0)+cp.sum(b1)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_feas=1e-10, max_iter=200)
    return float(prob.value), prob.status

if __name__=='__main__':
    for q in (5,7):
        val,status=split_probe(q)
        th=q*math.cos(math.pi/q)/(1+math.cos(math.pi/q))
        print(q, 't1_single_vertex_split', val, 'theta', th, 'status', status)
