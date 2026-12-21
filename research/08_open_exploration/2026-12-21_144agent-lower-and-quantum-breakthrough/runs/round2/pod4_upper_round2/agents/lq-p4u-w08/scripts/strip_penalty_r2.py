#!/usr/bin/env python3
"""Refined strip-local multi-message search: strong quadratic penalties, start from T=3d or random."""
import json, time, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from strip_search_r2 import loss_grad, classical_init, OUT

def run(d, m=11, iters=600, lr=0.01, seed=0, lam=200.0, init=None, scale=0.25):
    g = np.random.default_rng(seed)
    V = (classical_init(d) + g.normal(scale=0.03, size=(m,7,d,d))) if init=='classical' else g.normal(scale=scale,size=(m,7,d,d))
    mt=np.zeros_like(V); vt=np.zeros_like(V); best=None
    for it in range(iters):
        X=np.einsum('ibxy,ibzy->ibxz',V,V)
        L,G,tr,Ps,Po=loss_grad(X,lam,lam)
        if best is None or L<best[0]: best=(L,V.copy(),X.copy(),tr,Ps,Po,it)
        GV=2.0*np.einsum('ibxz,ibzy->ibxy',G,V)
        mt=0.9*mt+0.1*GV; vt=0.999*vt+0.001*GV*GV
        mh=mt/(1-0.9**(it+1)); vh=vt/(1-0.999**(it+1))
        V=V-lr*mh/(np.sqrt(vh)+1e-12)
    L,V,X,tr,Ps,Po,it=best
    Smax=0.0; orthmax=0.0; mineig=1e9
    for i in range(m):
        S=X[i].sum(axis=0); Smax=max(Smax,float(np.linalg.eigvalsh(0.5*(S+S.T))[-1]))
        for b in range(7): mineig=min(mineig,float(np.linalg.eigvalsh(0.5*(X[i,b]+X[i,b].T))[0]))
    for i in range(m):
        for j in range(i+1,m):
            for delta in (0,1,-1):
                idx=(np.arange(7)+delta)%7
                orthmax=max(orthmax,float(np.max(np.abs(np.matmul(X[i],X[j][idx])))))
    return {"d":d,"m":m,"iters":iters,"seed":seed,"lam":lam,"loss":float(L),"objective_T":float(tr/d),
            "sum_le_I_violation":max(0.0,Smax-1.0),"orthogonality_max_abs":orthmax,"min_eig_X":mineig,
            "penalty_sum":float(Ps),"penalty_orth":float(Po)}, X

if __name__=="__main__":
    res=[]
    for d in (2,3,4):
        for init,tag,seed in (("classical","classical",101+d),("random","random",201+d)):
            t=time.time(); r,X=run(d,init=init,seed=seed)
            r["tag"]=tag; r["seconds"]=time.time()-t; res.append(r); print(json.dumps(r),flush=True)
            with open(OUT/"strip_multimessage_refined.json","w") as f: json.dump(res,f,indent=2)
