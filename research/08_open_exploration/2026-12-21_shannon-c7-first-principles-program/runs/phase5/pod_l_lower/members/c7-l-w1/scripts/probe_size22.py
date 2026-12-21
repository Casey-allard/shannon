import json, numpy as np, random
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
A=lil_matrix((len(cl),49))
for r,C in enumerate(cl):
    for i in C: A[r,i]=1
A=A.tocsr(); ones=np.ones((1,49))
Aall=csr_matrix(np.vstack([A.toarray(),ones]))
lb=np.r_[np.full(len(cl),-np.inf),22.0]; ub=np.r_[np.full(len(cl),4.0),22.0]
rng=np.random.default_rng(1)
print("random size22 integer patterns:")
for t in range(8):
    c=-rng.random(49)
    res=milp(c=c,integrality=np.ones(49),bounds=Bounds(0,4),constraints=LinearConstraint(Aall,lb,ub),options={'mip_rel_gap':0.0})
    if res.status==0:
        m=[int(round(x)) for x in res.x]
        print("m",m,"hist",{v:m.count(v) for v in set(m)}, "sum",sum(m))
    else: print("status",res.status)
# binary support size22?
res=milp(c=np.zeros(49),integrality=np.ones(49),bounds=Bounds(0,1),constraints=LinearConstraint(Aall,lb,ub),options={'mip_rel_gap':0.0})
print("binary size22 feasible?",res.status,res.message, None if res.x is None else sum(int(round(x)) for x in res.x))
if res.x is not None: print("binary support",[i for i,x in enumerate(res.x) if x>0.5])
