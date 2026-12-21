import numpy as np, cvxpy as cp, json, os, math

def cycle(n):
    A=np.zeros((n,n))
    for i in range(n):
        A[i,(i+1)%n]=1; A[i,(i-1)%n]=1
    return A

def theta_sdp(A, sign=None):
    n=A.shape[0]
    X=cp.Variable((n,n),symmetric=True)
    cons=[X>>0, cp.trace(X)==1]
    edges=np.argwhere((A>0) & (~np.eye(n,dtype=bool)))
    idx=np.argwhere((A==0) & (~np.eye(n,dtype=bool)))
    for i,j in edges:
        if i<j: cons.append(X[i,j]==0)
    if sign=='nonneg':
        for i,j in idx:
            if i<j: cons.append(X[i,j]>=0)
    elif sign=='nonpos':
        for i,j in idx:
            if i<j: cons.append(X[i,j]<=0)
    prob=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return float(prob.value), X.value

out={}
for n in [5,7]:
    A=cycle(n)
    for sign in [None,'nonneg','nonpos']:
        val,X=theta_sdp(A,sign)
        out[f'C{n}_{sign or "theta"}']=val
        print(f'C{n} sign={sign}: {val:.12f}')
th7=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7))
print('theta(C7) exact',th7)
out['theta_C7_exact']=th7
# odd cycle G27
import sys
sys.path.insert(0,'/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/scripts')
from calibration_suite import build_g27
_, G27 = build_g27()
for sign in [None,'nonneg','nonpos']:
    val,X=theta_sdp(G27.astype(float),sign)
    out[f'G27_{sign or "theta"}']=val
    print(f'G27 sign={sign}: {val:.12f}')
outdir='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_a_algebraic/agents/lead/outputs'
os.makedirs(outdir,exist_ok=True)
with open(os.path.join(outdir,'probe_theta_sign_variants.json'),'w') as f:
    json.dump(out,f,indent=2)
