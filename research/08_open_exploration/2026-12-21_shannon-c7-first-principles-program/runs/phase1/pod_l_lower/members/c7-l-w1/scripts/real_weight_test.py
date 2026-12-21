"""Side test: noninteger/fractional vertex weights on fixed conflict graphs H_A."""
import json, math, random, time, numpy as np
from vbp_core import *
theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); th2=theta*theta
rows=json.load(open('outputs/random_search.json'))
rng=random.Random(31415)
# pick non-tight s=17, non-tight s=22, and a small tight one
picks=[]
for r in rows:
    if abs(r['theta_w']-r['alpha_w_N1'])>1e-4 and r['actual_s'] in (17,22):
        picks.append(('nontight_s%d'%r['actual_s'],r))
for r in rows:
    if r['actual_s']==8:
        picks.append(('tight_s8',r)); break
out=[]
for name,r in picks:
    blocks=r['blocks']; s=len(blocks); w=r['w']; W=sum(w)
    e=[]
    for i in range(s):
        for j in range(i+1,s):
            if any(any(rel(u,v) for v in []) for u in blocks[i] for v in blocks[j]): pass
    V,A=conflict_matrix(2)
    e=[(i,j) for i in range(s) for j in range(i+1,s) if any(A[x,y] for x in blocks[i] for y in blocks[j])]
    base,_,_=theta_w(w,e,tol=1e-7)
    vals=[]
    for alpha in [0.5,1.0,2.0]:
        for t in range(6):
            g=np.random.default_rng(100+t)
            ww=g.dirichlet([alpha]*s)*W
            val,st,_=theta_w(ww.tolist(),e,tol=1e-7)
            if val is not None: vals.append(val)
    rec={'name':name,'s':s,'sum_w':W,'w':w,'theta_base':base,'theta_base_root':math.sqrt(base),
         'max_sampled_theta':max(vals) if vals else None,'max_sampled_root':math.sqrt(max(vals)) if vals else None,
         'n_samples':len(vals),'theta2':th2}
    out.append(rec)
    print(name,"s",s,"W",W,"base",base,"base_root",math.sqrt(base),"max sampled theta",max(vals),"root",math.sqrt(max(vals)),"theta2",th2,flush=True)
with open('outputs/real_weight_test.json','w') as f: json.dump(out,f,indent=1)
