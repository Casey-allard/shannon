import itertools, numpy as np, json, time
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
n=2; N=49; C=11
allt=list(itertools.product(range(7),repeat=n))
inB=lambda t: all(x in (0,1,6) for x in t)
D=[t for t in allt if not inB(t)]
reps=[]; seen=set()
for t in D:
    if t in seen: continue
    neg=tuple((-x)%7 for x in t); reps.append(t); seen.add(t); seen.add(neg)
nv=len(reps)
A=np.zeros((N,nv))
for r,xi in enumerate(allt):
    for j,t in enumerate(reps):
        v=sum(xi[i]*t[i] for i in range(n))%7
        A[r,j]=2*np.cos(2*np.pi*v/7)
for C in [11]:
    t0=time.time()
    cons=[LinearConstraint(A, -float(C), np.inf), LinearConstraint(np.ones((1,nv)), (C*C-C)/2, (C*C-C)/2)]
    res=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,float(C))), constraints=cons, options={'time_limit':300})
    print('C',C,'status',res.status,'success',res.success,'msg',res.message,'time',time.time()-t0)
    print('  mip_node_count', getattr(res,'mip_node_count',None), 'mip_dual_bound', getattr(res,'mip_dual_bound',None), 'mip_gap', getattr(res,'mip_gap',None))
# witness at C=10
C=10
res=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,float(C))), constraints=[LinearConstraint(A, -float(C), np.inf), LinearConstraint(np.ones((1,nv)), (C*C-C)/2, (C*C-C)/2)], options={'time_limit':60})
print('C10',res.status,res.success)
x=np.round(res.x).astype(int); print('sum',x.sum(),'minhat',(C+A@x).min())