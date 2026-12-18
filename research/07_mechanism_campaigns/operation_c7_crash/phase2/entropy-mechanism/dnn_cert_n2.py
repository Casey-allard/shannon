import numpy as np, math, cvxpy as cp
import warnings; warnings.filterwarnings('ignore')
u1=1/(2*math.cos(math.pi/7))
A=np.zeros((7,7))
for i in range(7): A[i,(i+1)%7]=1; A[i,(i-1)%7]=1
W1=np.eye(7)+0.6*A; W=np.kron(W1,W1); m=0.09325707016762994
M=W-m*np.ones((49,49))
S=cp.Variable((49,49),symmetric=True)
cons=[S>>0, S<=M]
prob=cp.Problem(cp.Maximize(0),cons)
for solver in ['CLARABEL','SCS']:
    try:
        prob.solve(solver=solver)
        print(solver,prob.status,'S min eig',np.linalg.eigvalsh(S.value).min() if S.value is not None else None)
    except Exception as e: print('err',e)
# If infeasible, find best t: S <= M - t*? instead: maximize t s.t. S>=0PSD, S<=M+t*11?
t=cp.Variable()
cons=[S>>0, S<=M+t*np.ones((49,49))]
prob2=cp.Problem(cp.Minimize(t),cons)
for solver in ['CLARABEL','SCS']:
    try:
        prob2.solve(solver=solver); print('best t',solver,float(t.value),prob2.status)
    except Exception as e: print(e)

