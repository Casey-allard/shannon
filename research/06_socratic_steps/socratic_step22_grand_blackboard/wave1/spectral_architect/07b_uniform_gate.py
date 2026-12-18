import json, math
import numpy as np, cvxpy as cp
PENT=[(0,1),(1,2),(2,3),(3,4),(4,0)]
def wtheta(q):
    q=np.asarray(q,float); s=np.sqrt(q); X=cp.Variable((5,5),symmetric=True)
    pr=cp.Problem(cp.Maximize(s@X@s), [X>>0, cp.trace(X)==1]+[X[a,b]==0 for a,b in PENT])
    pr.solve(solver="CLARABEL"); return float(pr.value)
rng=np.random.default_rng(0)
f0=math.log(wtheta(np.ones(5)))
print("f(0)=",f0,"log sqrt5=",0.5*math.log(5))
vals=[]
for t in range(200):
    s=rng.normal(scale=0.3,size=5)
    v=math.log(wtheta(np.exp(s)))-s.mean()
    vals.append(v)
print("min random f(s)=",min(vals)," #<f0:",sum(1 for v in vals if v<f0-1e-9))
# small perturbations in symmetric directions
for t in range(50):
    s=rng.normal(scale=0.01,size=5); v=math.log(wtheta(np.exp(s)))-s.mean(); vals.append(v)
print("min all=",min(vals), "f0-1e-9",f0-1e-9)
json.dump(dict(f0=f0,log_sqrt5=0.5*math.log(5),min_random=min(vals),n_below=sum(1 for v in vals if v<f0-1e-9)), open("results/07b_uniform_gate.json","w"))
