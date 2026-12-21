"""Numerically search for a rank-r fitting matrix M=U V^T for Q_H over R:
M_ij=0 on nonedges (both directions), M_ii nonzero (normalize =1)."""
import numpy as np, json, os, sys
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
A=np.load(os.path.join(OUT,'QH_adjacency.npy')).astype(np.int8)
n=49
nonedges=[(i,j) for i in range(n) for j in range(i+1,n) if A[i,j]==0]
pairs=[(i,j) for i,j in nonedges]+[(j,i) for i,j in nonedges]
print('nonedges',len(nonedges),'ordered constraints',len(pairs))
def unpack(x,r): return x[:n*r].reshape(n,r), x[n*r:].reshape(n,r)
def fg(x,r,lam=10.0):
    U,V=unpack(x,r); UV=U@V.T
    # objective sum over ordered nonedges UV^2 + lam*sum diag (UV_ii-1)^2
    val=0.0
    res=UV*UV
    val=float(np.sum(res[np.array([p[0] for p in pairs]),np.array([p[1] for p in pairs])]))
    diag=np.diag(UV)
    val+=lam*float(np.sum((diag-1.0)**2))
    # gradient wrt M: for nonedges 2*M ; diag 2*lam*(Mii-1) at diag
    G=np.zeros((n,n))
    for i,j in pairs: G[i,j]=2*UV[i,j]
    for i in range(n): G[i,i]+=2*lam*(UV[i,i]-1.0)
    gU=G@V; gV=G.T@U
    return val,np.concatenate([gU.ravel(),gV.ravel()])
rng=np.random.default_rng(7)
out={}
for r in [5,6,7,8]:
    best=1e9; bx=None
    for t in range(25):
        scale=0.5
        U=rng.normal(0,scale,size=(n,r)); V=rng.normal(0,scale,size=(n,r))
        x=np.concatenate([U.ravel(),V.ravel()])
        try:
            sol=minimize(lambda z: fg(z,r), x, jac=True, method='L-BFGS-B', options={'maxiter':1500,'ftol':1e-16,'gtol':1e-12,'maxls':50})
            if sol.fun<best: best=sol.fun; bx=sol.x.copy()
        except Exception: pass
    # residual diagnostics at best
    U,V=unpack(bx,r); UV=U@V.T
    maxne=float(np.max(np.abs(UV[np.array([p[0] for p in pairs]),np.array([p[1] for p in pairs])]))) if pairs else 0
    diagerr=float(np.max(np.abs(np.diag(UV)-1)))
    out[str(r)]={'best_obj':float(best),'max_nonedges':maxne,'max_diag_err':diagerr,'success_approx':bool(maxne<1e-6 and diagerr<1e-6)}
    print('r',r,out[str(r)],flush=True)
    np.save(os.path.join(OUT,f'qh_minrank_factor_r{r}.npy'),bx)
with open(os.path.join(OUT,'qh_minrank_factor_search.json'),'w') as f: json.dump(out,f,indent=1)
