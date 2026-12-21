import json,time,sys,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import lil_matrix,csr_matrix
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)
cliques=cl['cliques']
A=lil_matrix((len(cliques),49))
for r,C in enumerate(cliques):
    for i in C: A[r,i]=1
A=A.tocsr(); ones=np.ones((1,49))
Aall=csr_matrix(np.vstack([A.toarray(),ones]))
lb=np.r_[np.full(len(cliques),-np.inf),23.0]; ub=np.r_[np.full(len(cliques),4.0),23.0]
bounds=Bounds(np.r_[1.0,np.zeros(48)],np.ones(49))
sols=[]; cutrows=[]; cutb=[]; t0=time.time(); TL=float(sys.argv[1]) if len(sys.argv)>1 else 300.0
while True:
    if time.time()-t0>TL:
        print("TIME LIMIT",len(sols),flush=True); break
    if cutrows:
        Ac=csr_matrix(np.vstack([Aall.toarray(),np.array(cutrows)]))
        cons=LinearConstraint(Ac,np.r_[lb,np.full(len(cutrows),-np.inf)],np.r_[ub,np.array(cutb,dtype=float)])
    else: cons=LinearConstraint(Aall,lb,ub)
    res=milp(c=np.zeros(49),integrality=np.ones(49),bounds=bounds,constraints=cons,options={'mip_rel_gap':0.0,'time_limit':30.0})
    if res.status!=0:
        print("STOP status",res.status,res.message,"total",len(sols),"time",round(time.time()-t0,2),flush=True); break
    S=tuple(i for i,v in enumerate(res.x) if v>0.5)
    if S in sols: print("dup",flush=True); break
    sols.append(S); row=[0.0]*49
    for i in S: row[i]=1.0
    cutrows.append(row); cutb.append(22.0)
    if len(sols)%10==0: print("sols",len(sols),"time",round(time.time()-t0,2),flush=True)
print("TOTAL",len(sols),"elapsed",round(time.time()-t0,2))
with open('outputs/size23_fix0_supports.json','w') as f: json.dump([list(s) for s in sols],f)
