import json, numpy as np
from scipy.optimize import minimize
Pj='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_graph_results.json'
d=json.load(open(Pj))['triv']; D=np.array(d['D'],float); P=np.array(d['P'],float); s=0.3887395330
def obj_from_y(y):
    y=np.maximum(np.asarray(y,float),0); y=y/y.sum()
    mask=y>0
    lam=float(np.min((P.T@y)[mask]/y[mask]))
    if lam<=s: return 1e9
    return (1-s)/(lam-s)/float(np.sum(y**2/D))
rng=np.random.default_rng(1); best=(1e9,None)
# sparse random restarts
for t in range(20000):
    k=rng.integers(2,5); S=rng.choice(10,size=k,replace=False)
    w=rng.dirichlet(np.ones(k)*0.5); y=np.zeros(10); y[S]=w
    v=obj_from_y(y)
    if v<best[0]: best=(v,y.copy())
print('sparse random best',best[0], np.round(best[1],4))
# multi-start NM from best and from random sparse
for t in range(3000):
    if t==0: x0=np.log(np.maximum(best[1],1e-8))
    else:
        k=rng.integers(2,5); S=rng.choice(10,size=k,replace=False); w=rng.dirichlet(np.ones(k)*0.3); y=np.full(10,1e-6); y[S]=w
        x0=np.log(y)
    r=minimize(lambda x: obj_from_y(np.exp(np.clip(x-x.max(),-400,0))), x0, method='Nelder-Mead',
               options=dict(maxiter=20000,xatol=1e-12,fatol=1e-14))
    if r.fun<best[0]: best=(r.fun, np.exp(r.x-r.x.max())/np.exp(r.x-r.x.max()).sum()); print('t',t,'best',best[0],np.round(best[1],4))
print('final',best[0])
json.dump(dict(best=float(best[0]), y=best[1].tolist()), open('results/w2_profile_better.json','w'))
