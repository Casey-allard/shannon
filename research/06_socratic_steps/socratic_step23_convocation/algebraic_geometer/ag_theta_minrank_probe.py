import warnings; warnings.filterwarnings("ignore")
import numpy as np, cvxpy as cp, json, time

def c7sq_adj(n):
    N = 7**n
    def conf(a,b):
        d = [((a//(7**k))%7 - (b//(7**k))%7)%7 for k in range(n)]
        return all(x in (0,1,6) for x in d)
    A = np.zeros((N,N), dtype=bool)
    for i in range(N):
        for j in range(N):
            if i!=j and conf(i,j): A[i,j]=True
    return A

def opt_and_minrank(A):
    N=A.shape[0]
    ii,jj=np.where(np.triu(A,1))
    def cons(X):
        c=[X>>0, cp.trace(X)==1]
        c += [X[i,j]==0 for i,j in zip(ii,jj)]
        return c
    X=cp.Variable((N,N), symmetric=True)
    p=cp.Problem(cp.Maximize(cp.sum(X)), cons(X))
    p.solve(solver='CLARABEL', tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=500)
    val=p.value
    Y=cp.Variable((N,N), symmetric=True)
    cons2=cons(Y)+[cp.sum(Y)>=val*(1-1e-9)]
    p2=cp.Problem(cp.Minimize(cp.sum(cp.square(Y))), cons2)
    p2.solve(solver='CLARABEL', tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=800)
    ev=np.linalg.eigvalsh(Y.value)
    return dict(val=val, val2=float(np.sum(Y.value)), minfro=float(p2.value), status2=p2.status, minev=float(ev.min()), evtop=ev[-12:].tolist(), r1=int((ev>1e-6).sum()), r2=int((ev>1e-4).sum()), r3=int((ev>1e-3).sum()))

out={}
for n in (1,2):
    A=c7sq_adj(n); r=opt_and_minrank(A); out[n]=r; print(n, r)
with open('theta_minrank_probe.json','w') as f: json.dump(out, f, indent=1)
