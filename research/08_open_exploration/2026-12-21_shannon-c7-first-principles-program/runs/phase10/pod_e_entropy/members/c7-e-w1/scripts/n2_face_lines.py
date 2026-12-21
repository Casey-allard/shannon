#!/usr/bin/env python3
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
from entropy_lib import tensor_W, features, OUT, U1, THETA
N=49; W=tensor_W(U1,2); R=W-(THETA**(-2))*np.ones((N,N)); ev,evec=np.linalg.eigh(R)
ker=[evec[:,i] for i in range(N) if abs(ev[i])<1e-8]; one=np.ones(N)/math.sqrt(N); B=[]
for v in ker:
 v=v-one*(one@v)
 for b in B: v=v-b*(b@v)
 nv=np.linalg.norm(v)
 if nv>1e-7: B.append(v/nv)
B=np.array(B).T; p0=np.ones(N)/N
J2=json.loads((OUT/'n2_minimizers.json').read_text()); p2=np.array([o for o in J2 if abs(o['s']-U1)<1e-12][0]['p'])
def ratio(p):
 p=np.maximum(p,0); p=p/p.sum(); f=features(p,U1,2); return f['Delta']/(f['Iq']/2),f
rng=np.random.default_rng(909); vertices=[]
for t in range(30):
 c=rng.standard_normal(N); res=linprog(B.T@c,A_ub=-B,b_ub=p0,bounds=[(None,None)]*B.shape[1],method='highs')
 if res.success:
  pv=np.maximum(p0+B@res.x,0); pv/=pv.sum(); vertices.append(pv)
best=None; best_line=None
for i,pv in enumerate(vertices):
 for t in np.linspace(0,1,41):
  p=(1-t)*p2+t*pv; r,f=ratio(p)
  if best is None or r<best: best=r; best_line=dict(i=i,t=float(t),ratio=float(r),Delta=f['Delta'],Iq=f['Iq'])
# random convex combos biased near p2
for _ in range(500):
 w=rng.dirichlet(np.ones(len(vertices)+1)*0.3); p=w[0]*p2+sum(w[i+1]*vertices[i] for i in range(len(vertices))); r,f=ratio(p)
 if r<best: best=r; best_line=dict(kind='mix',ratio=float(r),Delta=f['Delta'],Iq=f['Iq'])
out=dict(n_random_vertices=len(vertices),best=best_line,p2_ratio=ratio(p2)[0])
(OUT/'n2_face_lines.json').write_text(json.dumps(out,indent=1)+'\n')
print(out)
