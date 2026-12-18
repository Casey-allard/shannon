#!/usr/bin/env python3
"""r5_oa1_ceiling_more: local perturb checks around the three theta^2 profiles for P_1,
and whether active vertices are unique; try to find q with B<theta^2."""
import numpy as np, json, os, sys
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from r5_oa_ceiling import load, TH2

D=load(); G=D['G']; Dvec=D['D']; Dinv=1.0/Dvec
V1=np.load(os.path.join(HERE,'results','r5_oa1_vertices.npy'))
# precompute A_v = G diag(a) G^T
As=np.stack([G@np.diag(a)@G.T for a in V1])
def ratios(q):
    den=float((q*q*Dinv).sum())
    return np.array([float(q@As[i]@q)/den for i in range(len(V1))])
for name,qi in [('e0',0),('e6',6),('e9',9)]:
    q=np.zeros(10); q[qi]=1
    r=ratios(q); print(name,'max',r.max(),'active',[(i,round(float(r[i]),5)) for i in np.argsort(-r)[:5]], flush=True)
    # local perturbation
    rng=np.random.default_rng(0)
    best=1e9; bq=None
    for _ in range(200):
        eps=10**rng.uniform(-4,-1)
        u=rng.dirichlet(np.ones(10)); qq=(1-eps)*q+eps*u
        b=(qq@As.reshape(-1,10,10).transpose(0,1,2).reshape(-1,10)).max() if False else None
        rr=ratios(qq).max()
        if rr<best: best=rr; bq=qq
    print('  local best ratio',best,'ratio/th2',best/TH2, flush=True)
# global: project gradient on simplex many restarts
def f_logit(z):
    q=np.exp(z-z.max()); q/=q.sum()
    return float(ratios(q).max())
rng=np.random.default_rng(5)
best=1e9; bz=None
for it in range(60):
    z=rng.normal(scale=2.0,size=10)
    r=minimize(f_logit,z,method='Nelder-Mead',options={'maxiter':2000,'xatol':1e-10,'fatol':1e-13})
    if r.fun<best: best=r.fun; bz=r.x
print('global NM best',best,'ratio',best/TH2, flush=True)
q=np.exp(bz-bz.max()); q/=q.sum(); print('q',np.round(q,4),flush=True)
# projected gradient directly on simplex
def f_q(q):
    q=np.maximum(q,0); q=q/q.sum(); return float(ratios(q).max())
for it in range(50):
    q=rng.dirichlet(np.ones(10)*rng.uniform(0.05,1))
    lr=0.05
    for step in range(500):
        rr=ratios(q); i=int(np.argmax(rr)); ai=i
        # numerical gradient of max? use subgradient of active component
        g=2*As[ai]@q - 2*rr[ai]*Dinv*q
        q=q-lr*g; q=np.maximum(q,0)
        if q.sum()==0: break
        q/=q.sum()
    v=float(ratios(q).max())
    if v<best: best=v; bz=q.copy(); print('pg improved',best, v/TH2, flush=True)
print('final best',best, best/TH2)
json.dump({'best':float(best),'ratio':float(best/TH2),'q':[float(x) for x in q]},open(os.path.join(HERE,'results','r5_oa1_ceiling_more.json'),'w'),indent=1)
