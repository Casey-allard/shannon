"""02b: Marton lambda(P) for all exact types P at n=2,3 and first comparison with type-class alpha."""
import itertools, json, math
import numpy as np
import cvxpy as cp
from scipy.optimize import minimize

PENT = [(0,1),(1,2),(2,3),(3,4),(4,0)]

def H(p):
    p = np.asarray(p,float); p=p[p>0]
    return float(-np.sum(p*np.log(p)))

def lam_th(q, tol=1e-10):
    q = np.asarray(q,float); n=len(q); nz = q>0
    if nz.sum()<=1: return 0.0
    idx=[i for i in range(n) if nz[i]]
    # restrict to support: edges among support; vertices not in support unused
    m=len(idx); pos={v:i for i,v in enumerate(idx)}
    qq=q[idx]
    Y=cp.Variable((m+1,m+1), symmetric=True)
    x=cp.hstack([Y[i+1,i+1] for i in range(m)])
    cons=[Y>>0, Y[0,0]==1]
    for i in range(m): cons.append(Y[0,i+1]==Y[i+1,i+1])
    for i in range(m):
        for j in range(i+1,m):
            if (idx[i],idx[j]) in PENT or (idx[j],idx[i]) in PENT:
                cons.append(Y[i+1,j+1]==0)
    pr=cp.Problem(cp.Maximize(qq@cp.log(x)), cons)
    pr.solve(solver="CLARABEL", tol_gap_abs=tol, tol_gap_rel=tol)
    if pr.status not in ("optimal","optimal_inaccurate") or pr.value is None:
        return None
    return H(qq)+float(pr.value)

def theta(nq):
    q=np.asarray(nq,float); n=len(q); s=np.sqrt(q)
    X=cp.Variable((n,n), symmetric=True)
    cons=[X>>0, cp.trace(X)==1]+[X[a,b]==0 for a,b in PENT if a<n and b<n]
    pr=cp.Problem(cp.Maximize(s@X@s), cons); pr.solve(solver="CLARABEL")
    return float(pr.value) if pr.value is not None else None

def lam_inf(q):
    q=np.asarray(q,float); nz=q>0
    if nz.sum()<=1: return 0.0
    idx=[i for i in range(len(q)) if nz[i]]; qq=q[idx]; m=len(idx)
    # subgraph adjacency
    E=[(pos_i,pos_j) for (a,b) in PENT for pos_i,pos_j in [(idx.index(a) if a in idx else -1, idx.index(b) if b in idx else -1)] if pos_i>=0 and pos_j>=0]
    def th(s):
        w=np.exp(s); ss=np.sqrt(w)
        X=cp.Variable((m,m), symmetric=True)
        cons=[X>>0, cp.trace(X)==1]+[X[a,b]==0 for a,b in E]
        pr=cp.Problem(cp.Maximize(ss@X@ss), cons); pr.solve(solver="CLARABEL")
        return pr.value
    f=lambda s: math.log(th(s))-float(qq@s)
    r=minimize(f, np.zeros(m), method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-9, fatol=1e-12))
    return float(r.fun)

out={}
for n in (2,3):
    rows={}
    for c in itertools.product(range(n+1), repeat=5):
        if sum(c)!=n: continue
        q=np.array(c,float)/n
        lam=lam_th(q)
        rows[",".join(map(str,c))]=dict(counts=list(c), H=H(q), lam_TH=lam)
        print(n, c, "H=%.6f"%H(q), "lam=%s"%lam, flush=True)
    out[n]=rows
with open("results/02b_type_lambdas.json","w") as f: json.dump(out,f,indent=1)
