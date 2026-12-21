import math, random, time, json
from vbp_core import *
V,A=conflict_matrix(2); theta=7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)); th2=theta*theta
rng=random.Random(7)
print("== induced subgraphs on random subsets U, all singletons ==",flush=True)
rows=[]
for r in [1,2,4,6,8,10,12,15,18,20,24,28,32,36,40,44]:
    U=rng.sample(range(49),r)
    w=[1]*r
    e=[(i,j) for i in range(r) for j in range(i+1,r) if A[U[i],U[j]]]
    t=time.time(); val,st,_=theta_w(w,e,tol=1e-8); dt=time.time()-t
    print(f"|U|={r:2d} edges={len(e):3d} theta={val:.9f} root={math.sqrt(val):.9f} diff_th2={val-th2:+.4e} t={dt:.1f}s",flush=True)
    rows.append({'size':r,'theta':val,'root':math.sqrt(val),'diff':val-th2})
with open('outputs/induced_probe.json','w') as f: json.dump(rows,f,indent=1)
