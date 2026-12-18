import json, numpy as np
from scipy.optimize import minimize
Pj='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_graph_results.json'
d=json.load(open(Pj))['triv']; D=np.array(d['D'],float); P=np.array(d['P'],float); s=0.3887395330
def solve_for_lam(lam):
    cons=[{'type':'eq','fun':lambda y: y.sum()-1},
          {'type':'ineq','fun':lambda y: P.T@y - lam*y}]
    bnds=[(0,1)]*10
    best=None
    for t in range(8):
        rng=np.random.default_rng(t); y0=rng.random(10); y0/=y0.sum()
        r=minimize(lambda y: float(np.sum(y*y/D)), y0, method='SLSQP', bounds=bnds, constraints=cons,
                   options=dict(maxiter=5000, ftol=1e-14))
        if r.success and (best is None or r.fun<best.fun): best=r
    if best is None: return None
    return best
best=(1e9,None)
for lam in np.linspace(s+0.01,1.0,60):
    r=solve_for_lam(lam)
    if r is not None:
        B=(1-s)/(lam-s)/r.fun
        if B<best[0]: best=(B,lam,r.x.copy())
print('envelope best',best[0],'at lam',best[1])
print('y',np.round(best[2],5),'sum',best[2].sum())
print('check lam min',np.min(P.T@best[2]/best[2]),'Deff',1/np.sum(best[2]**2/D))
# also compare to claimed 21.9758 and our 18.30
print('ratio improvement', best[0]/21.97583682974007)
