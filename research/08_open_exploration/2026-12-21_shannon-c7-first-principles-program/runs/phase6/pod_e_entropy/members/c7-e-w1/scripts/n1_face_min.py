#!/usr/bin/env python3
"""Phase-5: n=1 stationary face M_1 at s=u1 (3D polytope, 7 vertices = shifts of p1).
Sample convex combinations and minimize TRMI ratio numerically over the simplex of vertex weights."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from entropy_lib import features, OUT, U1
# p1 vertex (shift matching branch formula)
den=5-U1-U1*U1; pb=np.zeros(7); pb[0]=1/den; pb[1]=(1-U1)/den; pb[2]=(1-U1)/den; pb[3]=1/den; pb[5]=(1+U1-U1*U1)/den
V=np.array([np.roll(pb,k) for k in range(7)])  # 7 x 7
def ratio_w(w):
    w=np.maximum(w,0); w=w/w.sum(); p=w@V; p=np.maximum(p,0); p=p/p.sum()
    f=features(p,U1,1); return f['Delta']/(f['Iq'])
rng=np.random.default_rng(5); rows=[]
best=None
for t in range(3000):
    w=rng.dirichlet(np.ones(7)*0.5)
    r=ratio_w(w)
    if best is None or r<best[0]: best=(r,w.copy())
for t in range(20):
    w0=rng.dirichlet(np.ones(7))
    res=minimize(lambda w: ratio_w(w), w0, method='SLSQP', bounds=[(0,1)]*7,
                 constraints=[{'type':'eq','fun':lambda w: w.sum()-1}], options={'maxiter':200,'ftol':1e-12})
    if res.success and (best is None or res.fun<best[0]): best=(float(res.fun),res.x.copy())
# vertex ratios
vr=[ratio_w(np.eye(7)[k]) for k in range(7)]
out=dict(vertex_ratios=vr,vertex_min=min(vr),random_3000_min=float(min(ratio_w(rng.dirichlet(np.ones(7)*.5)) for _ in range(1000))) if False else None,
         best_min_ratio=float(best[0]),best_weights=[float(x) for x in best[1]],uniform_ratio=ratio_w(np.ones(7)/7))
# recompute random min separately stored
rr=[ratio_w(rng.dirichlet(np.ones(7)*.5)) for _ in range(3000)]
out['random_3000_min']=float(min(rr))
(OUT/'n1_face_min.json').write_text(json.dumps(out,indent=1)+'\n')
print(out)
