import json, math
import numpy as np
from scipy.optimize import minimize
Pj='/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/coding_hierarchy/n2_graph_results.json'
d=json.load(open(Pj))['triv']
D=np.array(d['D'],float); P=np.array(d['P'],float); s=0.3887395330
def bound_from_y(y):
    y=np.asarray(y,float); y=y/y.sum()
    S=P.T@y; lamw=float(np.min(S/y))
    Deff=1.0/float(np.sum(y**2/D))
    return (1-s)/(lamw-s)*Deff, lamw, Deff
# find better by random search
rng=np.random.default_rng(0); best=(1e9,None)
for t in range(200000):
    y=np.exp(rng.normal(scale=2.5,size=10)); y/=y.sum()
    S=P.T@y; lamw=float(np.min(S/y))
    if lamw<=s: continue
    b=(1-s)/(lamw-s)/float(np.sum(y**2/D))
    if b<best[0]: best=(b,y.copy())
print('best random bound',best[0])
y=best[1]
def neg(x):
    yy=np.exp(np.clip(x-x.max(),-400,0)); yy/=yy.sum()
    S=P.T@yy; lamw=float(np.min(S/yy))
    if lamw<=s: return 1e6
    return (1-s)/(lamw-s)/float(np.sum(yy**2/D))
r=minimize(neg, np.log(y), method='Nelder-Mead', options=dict(maxiter=100000,xatol=1e-12,fatol=1e-14))
print('local opt bound',r.fun)
yy=np.exp(np.clip(r.x-r.x.max(),-400,0)); yy/=yy.sum()
print('y',np.round(yy,5),'lam',np.min((P.T@yy)/yy),'Deff',1/np.sum(yy**2/D))
print('claimed best',d['best'], 'attained with their weights yield', bound_from_y(d['weights'])[0])
# cross-check: reproduce their neg at their weights: 
res=bound_from_y(d['weights']); print('their weights ->',res)
# maybe they optimise x with normalization 1/N? no effect.
