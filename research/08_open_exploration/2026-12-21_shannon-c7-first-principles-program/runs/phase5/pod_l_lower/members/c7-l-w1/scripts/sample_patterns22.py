import json, sys, time, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix, csr_matrix
sys.path.insert(0,'scripts')
from csp_general import solve_pattern, verify_pattern
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
A=lil_matrix((len(cl),49))
for r,C in enumerate(cl):
    for i in C: A[r,i]=1
A=A.tocsr(); ones=np.ones((1,49)); Aall=csr_matrix(np.vstack([A.toarray(),ones]))
lb=np.r_[np.full(len(cl),-np.inf),22.0]; ub=np.r_[np.full(len(cl),4.0),22.0]
rng=np.random.default_rng(123)
res_list=[]
for t in range(14):
    c=-rng.random(49)
    res=milp(c=c,integrality=np.ones(49),bounds=Bounds(0,4),constraints=LinearConstraint(Aall,lb,ub),options={'mip_rel_gap':0.0})
    if res.status!=0: print("milp status",res.status); continue
    m=[int(round(x)) for x in res.x]
    t0=time.time(); sol=solve_pattern(m); dt=time.time()-t0
    if isinstance(sol,tuple): sol=sol[0]
    status="SAT" if isinstance(sol,list) else ("LIMIT" if sol=='LIMIT' else "UNSAT")
    print(f"sample{t}: hist {sorted((v,m.count(v)) for v in set(m))} -> {status} nodes {__import__('csp_general').nodes} time {dt:.2f}",flush=True)
    res_list.append({'m':m,'status':status,'time':dt})
    if status=="SAT":
        # reconstruct rows/assign for verify
        from csp_general import lift_adj, verify_pattern
        rows,edges,nbr=lift_adj(m)
        ok,pts=verify_pattern(m,rows,sol)
        print("VERIFY22",ok,len(pts),flush=True)
        with open('outputs/size22_witness.json','w') as f: json.dump({'m':m,'assignment':sol,'rows':rows,'points':pts,'verified':ok},f,indent=1)
        break
with open('outputs/sample_patterns22.json','w') as f: json.dump(res_list,f,indent=1)
