import sys, math, time, json
import numpy as np
import gutil as gl
import cvxpy as cp

def theta_sdp(A):
    n=A.shape[0]
    X=cp.Variable((n,n), symmetric=True)
    edges=gl.edge_list(A)
    cons=[X>>0, cp.trace(X)==1]
    if edges:
        rows=np.array([i for i,_ in edges]); cols=np.array([j for _,j in edges])
        cons.append(X[rows,cols]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ('optimal','optimal_inaccurate'):
        raise RuntimeError(prob.status)
    return float(prob.value), prob.status

G=gl.gate_graphs()
res={}
for k,A in G.items():
    t=time.time()
    val,st=theta_sdp(A)
    res[k]=val
    print(k, 'theta_sdp=', repr(val), st, 'time', round(time.time()-t,3), flush=True)
print(json.dumps(res,indent=2))
