import numpy as np, cvxpy as cp, json, time

def c7sq_adj(n):
    import itertools
    N = 7**n
    def conf(a,b):
        d = [(a//(7**k))%7 - (b//(7**k))%7 for k in range(n)]
        d = [x%7 for x in d]
        return all((x==0 or x==1 or x==6) for x in d)
    A = np.zeros((N,N), dtype=bool)
    for i in range(N):
        for j in range(N):
            if i!=j and conf(i,j): A[i,j]=True
    return A

def theta(A, solver='CLARABEL'):
    N=A.shape[0]
    X=cp.Variable((N,N), symmetric=True)
    cons=[X>>0, cp.trace(X)==1]
    ii,jj=np.where(np.triu(A,1))
    for i,j in zip(ii,jj): cons.append(X[i,j]==0)
    p=cp.Problem(cp.Maximize(cp.sum(X)), cons)
    t=time.time(); p.solve(solver=solver, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=500)
    ev=np.linalg.eigvalsh(X.value)
    return dict(status=p.status, val=p.value, time=time.time()-t, minev=float(ev.min()), ev=ev.tolist())

out={}
for n in (1,2):
    A=c7sq_adj(n)
    r=theta(A)
    ev=np.array(r['ev'])
    out[n]=dict(status=r['status'], val=r['val'], time=r['time'], minev=r['minev'], n_eig_gt=[int((ev>1e-6).sum()), int((ev>1e-4).sum()), int((ev>1e-3).sum())], top=ev[-8:].tolist())
    print(n, out[n])
with open('theta_rank_probe.json','w') as f: json.dump(out, f, indent=1)
