import numpy as np, itertools, math
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
N=7
verts=[(a,b) for a in range(N) for b in range(N)]
idx={v:i for i,v in enumerate(verts)}
def rel(u,v):
    return all((u[k]-v[k])%N in (0,1,N-1) for k in range(2))
# edges distinct
edges=[(i,j) for i in range(49) for j in range(i+1,49) if rel(verts[i],verts[j])]
print("distinct conflict edges:",len(edges),"degree:",set(sum(1 for e in edges if i in e) for i in range(49)))
A=lil_matrix((len(edges),49))
for t,(i,j) in enumerate(edges): A[t,i]=1; A[t,j]=1
res=milp(c=-np.ones(49), integrality=np.ones(49), bounds=Bounds(0,1), constraints=LinearConstraint(A.tocsr(), -np.inf, 1), options={'mip_rel_gap':0})
print("status",res.status,res.message,"alpha=",-res.fun)
code=[verts[i] for i in range(49) if res.x[i]>0.5]
print("code",sorted(code))
# check
print("independent check", all(not rel(u,v) for u,v in itertools.combinations(code,2)))
