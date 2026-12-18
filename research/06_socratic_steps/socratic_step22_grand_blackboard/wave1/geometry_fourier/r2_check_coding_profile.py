#!/usr/bin/env python3
"""Independent global check of the coding_hierarchy n=2 profile-optimized bound (21.975837?)."""
import json, numpy as np
from scipy.optimize import minimize

D2='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_graph_results.json'
d=json.load(open(D2))
smin=0.3887395330
out={}
for En in ['triv','sgn','psgn','bsgn']:
    rec=d[En]; P=np.array(rec['P']); D=np.array(rec['D'])
    n=len(D)
    def bound(y):
        y=np.maximum(y,1e-300); y=y/y.sum()
        S=P.T@y
        lam=np.min(S/np.maximum(y,1e-300))
        if lam<=smin: return 1e9
        return (1-smin)/(lam-smin)/np.sum(y*y/D)
    # grid scan over lambda0 with QP: min sum y^2/D s.t. P^T y >= lam0 y, sum y=1, y>=0
    best=(1e9,None)
    for lam0 in np.linspace(smin+1e-4, 0.9999, 60):
        # parametrize unconstrained via cvxpy if available
        try:
            import cvxpy as cp
            y=cp.Variable(n)
            cons=[y>=0, cp.sum(y)==1, P.T@y - lam0*y >= 0]
            prob=cp.Problem(cp.Minimize(cp.sum_squares(cp.multiply(y, 1/np.sqrt(D)))), cons)
            prob.solve(solver=cp.CLARABEL)
            if prob.status in ('optimal','optimal_inaccurate'):
                yy=np.maximum(np.array(y.value).ravel(),0); yy=yy/yy.sum()
                v=bound(yy)
                if v<best[0]: best=(v, (lam0, yy.copy()))
        except ImportError:
            break
    # also Nelder-Mead from their y and random
    rng=np.random.default_rng(0)
    y0=np.array(rec['weights'],float); y0=y0/y0.sum()
    starts=[y0]+[rng.dirichlet(np.ones(n)) for _ in range(30)]
    for st in starts:
        r=minimize(lambda y: bound(y), st, method='Nelder-Mead', options={'maxiter':20000,'xatol':1e-12,'fatol':1e-14})
        if r.fun<best[0]: best=(float(r.fun), tuple(r.x))
    print(En, 'their best', rec['best'], 'my best', best[0], 'improved' if best[0]<rec['best']-1e-6 else 'not-improved')
    out[En]={'theirs':rec['best'],'mine':best[0]}
json.dump(out, open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier/r2_check_coding_profile.json','w'), indent=1)