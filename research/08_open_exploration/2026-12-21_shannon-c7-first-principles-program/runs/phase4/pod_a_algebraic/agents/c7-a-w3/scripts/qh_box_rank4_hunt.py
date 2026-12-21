#!/usr/bin/env python3
"""Intensive rank-3/4 box-secant hunt for Q_H with axis/register starts."""
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
import qh_common_copy as qh
from qh_box_secant import get_data, objective_and_grad
OUT = Path(__file__).resolve().parent.parent / "outputs"

def hunt(r, N, non, n_starts=36, seed=777, betas=(4.,12.,40.,120.,400.)):
    rng=np.random.default_rng(seed+r)
    best=(1e9,None)
    for s in range(n_starts):
        if s < 6:
            V0 = rng.standard_normal((N,r))*0.1
        elif s < 12:
            V0 = rng.standard_normal((N,r))*1.0
        else:
            V0 = rng.standard_normal((N,r))
        V0 = V0/np.maximum(np.linalg.norm(V0,axis=1,keepdims=True),1e-12)
        x=V0.ravel()
        for b in betas:
            res=minimize(objective_and_grad,x,args=(N,r,non,b),method='L-BFGS-B',jac=True,
                         options={'maxiter':800,'ftol':1e-15,'gtol':1e-11})
            x=res.x
        V=x.reshape(N,r); U=V/np.maximum(np.linalg.norm(V,axis=1,keepdims=True),1e-12)
        G=U@U.T; md=float(G[non].max())
        if md<best[0]: best=(md,U.copy())
    return best

def main():
    verts,A,non=get_data(); N=A.shape[0]
    out={}
    for r in (3,4):
        md,U=hunt(r,N,non,n_starts=36,seed=777)
        G=U@U.T
        out[str(r)]={"best_max_nonedge_dot":md,
                     "valid_strict_minus":bool(md<0),
                     "rank_float":int(np.linalg.matrix_rank(G,tol=1e-7)),
                     "diag_max_dev":float(np.max(np.abs(np.diag(G)-1)))}
        print('r',r,'md',md,flush=True)
        if md<0:
            np.save(OUT/f"qh_box_witness_rank{r}.npy",U)
    (OUT/"qh_box_rank4_hunt.json").write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2))
if __name__=='__main__': main()
