import numpy as np, cvxpy as cp

def lovasz_theta(adj):
    n=len(adj)
    X=cp.Variable((n,n),symmetric=True)
    cons=[X >> 0, cp.trace(X)==1]
    for i in range(n):
        for j in range(i+1,n):
            if (adj[i]>>j)&1:
                cons.append(X[i,j]==0)
    prob=cp.Problem(cp.Maximize(cp.sum(X)),cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value), prob.status
