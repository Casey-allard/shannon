#!/usr/bin/env python3
# RED TEAM 1: independent numerical confirmation of T-01 (uniform theta-design).
# Uses only the lifted theta-body feasibility formulation, not mh1_triviality_check.py.
import numpy as np, cvxpy as cp, math, json, warnings

def A7():
    A=np.zeros((7,7)); 
    for i in range(7): A[i,(i+1)%7]=A[i,(i-1)%7]=1
    return A

def strong(A,B):
    return np.kron(A+np.eye(len(A)), B+np.eye(len(B))) - np.eye(len(A)*len(B))

def th_sdp(A):
    N=A.shape[0]
    Y=cp.Variable((N+1,N+1), symmetric=True)
    x=cp.Variable(N)
    cons=[Y>>0, Y[0,0]==1, Y[0,1:]==x, cp.diag(Y[1:,1:])==x]
    iu=np.triu_indices(N,1)
    cons.append(Y[1:,1:][iu][A[iu]==1]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(x)), cons)
    val=prob.solve(solver='CLARABEL', tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    return float(val), prob.status

def feasible(A, xval):
    N=A.shape[0]
    Y=cp.Variable((N+1,N+1), symmetric=True)
    cons=[Y>>0, Y[0,0]==1, Y[0,1:]==xval, cp.diag(Y[1:,1:])==xval]
    iu=np.triu_indices(N,1)
    cons.append(Y[1:,1:][iu][A[iu]==1]==0)
    prob=cp.Problem(cp.Minimize(0), cons)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            prob.solve(solver='CLARABEL', tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    except Exception as e:
        return dict(status='exception', err=str(e)[:200])
    if Y.value is None: return dict(status=prob.status)
    ev=float(np.linalg.eigvalsh((Y.value+Y.value.T)/2).min())
    resid=float(np.max(np.abs(np.diag(Y.value)[1:]-xval)))
    return dict(status=prob.status, min_eig=ev, max_diag_resid=resid)

if __name__=='__main__':
    theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
    A=A7(); out={}
    for k in [1,2]:
        Ak=A if k==1 else strong(A,A) if k==2 else strong(strong(A,A),A)
        val,st=th_sdp(Ak)
        x=np.full(Ak.shape[0], theta**k/Ak.shape[0])
        f=feasible(Ak,x)
        out[k]=dict(N=Ak.shape[0], theta_max=val, theta_pow=theta**k,
                   diff=val-theta**k, status=st, uniform_feasible=f)
        print(k, out[k])
        neg=feasible(Ak, 1.01*x)
        out[k]['negative_control']=neg
        print('  negctl', neg)
    import sys
    if len(sys.argv)>1 and sys.argv[1]=='3':
        A3=strong(strong(A,A),A); N=A3.shape[0]; x=np.full(N, theta**3/N)
        f3=feasible(A3,x); out[3]=dict(N=N, uniform_feasible=f3); print('3 feasibility', f3)
    with open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/red_team_1_t01_out.json','w') as f: json.dump(out,f,indent=2,default=str)