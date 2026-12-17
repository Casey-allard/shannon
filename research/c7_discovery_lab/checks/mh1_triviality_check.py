#!/usr/bin/env python3
# MH-1 triviality check: uniform is in the theta-body max face of C7 and C7^2.
# Independent CLARABEL / SCS feasibility solves, no claim from infeasible SDP.
import numpy as np, cvxpy as cp, math, json, sys

def cycle_adj(n):
    A=np.zeros((n,n),dtype=float)
    for i in range(n):
        A[i,(i-1)%n]=A[i,(i+1)%n]=1.0
    return A

def strong_product_adj(A,B):
    return np.kron(A+np.eye(A.shape[0]), B+np.eye(B.shape[0])) - np.eye(A.shape[0]*B.shape[0])

def theta_body_feasible(A, diag_val, solver):
    N=A.shape[0]
    Y=cp.Variable((N+1,N+1), symmetric=True)
    cons=[Y>>0, Y[0,0]==1, Y[0,1:]==cp.diag(Y[1:,1:]).T]
    cons += [Y[1:,1:][np.ix_(np.arange(N)[np.newaxis,:], np.arange(N)[np.newaxis,:])][... ]==0]
    # replace loop with explicit edge constraints
    cons=[c for c in cons if c is not None]
    return cons, Y

def feasibility(A, diag_val, solver):
    N=A.shape[0]
    Y=cp.Variable((N+1,N+1), symmetric=True)
    cons=[Y>>0, Y[0,0]==1, Y[0,1:]==cp.diag(Y[1:,1:])]
    for i in range(N):
        for j in range(i+1,N):
            if A[i,j]: cons.append(Y[i+1,j+1]==0)
    cons.append(cp.diag(Y[1:,1:])==diag_val)
    prob=cp.Problem(cp.Minimize(0),cons)
    try:
        val=prob.solve(solver=solver, tol_gap_abs=1e-9, tol_gap_rel=1e-9) if solver=='CLARABEL' else prob.solve(solver=solver, eps=1e-7, max_iters=200000)
    except Exception as e:
        return {'solver':solver,'status':'exception','err':str(e)[:200]}
    res={'solver':solver,'status':prob.status,'val':None if val is None else float(val)}
    if prob.status in ('optimal','optimal_inaccurate') and Y.value is not None:
        Yv=np.asarray(Y.value)
        res['min_eig']=float(np.linalg.eigvalsh((Yv+Yv.T)/2).min())
        res['max_diag_err']=float(np.max(np.abs(np.diag(Yv[1:,1:])-diag_val)))
        res['sym_err']=float(np.max(np.abs(Yv-Yv.T)))
    return res

if __name__=='__main__':
    theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
    A1=cycle_adj(7); A2=strong_product_adj(A1,A1)
    print('theta=',repr(theta),'theta^2=',repr(theta*theta))
    out={}
    for name,A,th in [('C7',A1,theta),('C7^2',A2,theta*theta)]:
        out[name]={}
        for solver in ['CLARABEL','SCS']:
            out[name][solver]=feasibility(A,np.full(A.shape[0],th/A.shape[0]),solver)
        print(name,out[name])
    # Positive control: a point that must not be feasible (diag 1.01*theta/n) 
    out['negative_control']=feasibility(A1,np.full(7,1.01*theta/7),'CLARABEL')
    print('negctl',out['negative_control'])
    with open('mh1_triviality_check.json','w') as f: json.dump(out,f,indent=2)
