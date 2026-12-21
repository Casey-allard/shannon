import sys,json,time,random,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import lil_matrix,csr_matrix
sys.path.insert(0,'scripts')
from csp_fast import solve as solve_bin
from csp_general import solve_pattern,verify_pattern,lift_adj
import csp_fast,csp_general
lead=[0,1,4,5,9,11,14,17,19,23,24,26,27,29,32,35,38,39,41,44,45,47]
t=time.time(); res=solve_bin(lead); print("lead support ->",("SAT" if res is not None else "UNSAT"),"nodes",csp_fast.nodes,"time",round(time.time()-t,3),flush=True)
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
A=lil_matrix((len(cl),49))
for r,C in enumerate(cl):
    for i in C: A[r,i]=1
A=A.tocsr(); ones=np.ones((1,49)); Aall=csr_matrix(np.vstack([A.toarray(),ones]))
lb=np.r_[np.full(len(cl),-np.inf),22.0]; ub=np.r_[np.full(len(cl),4.0),22.0]
rng=np.random.default_rng(4242)
reslist=[]
for t in range(10):
    # force a random row x to have m_x>=2
    x=int(rng.integers(49)); lbx=np.zeros(49); lbx[x]=2
    c=-rng.random(49)
    r=milp(c=c,integrality=np.ones(49),bounds=Bounds(lbx,4),constraints=LinearConstraint(Aall,lb,ub),options={'mip_rel_gap':0.0,'time_limit':20.0})
    if r.status!=0: print("milp skip",r.status); continue
    m=[int(round(v)) for v in r.x]
    t0=time.time(); sol=solve_pattern(m); dt=time.time()-t0
    if isinstance(sol,tuple): sol=sol[0]
    status="SAT" if isinstance(sol,list) else ("LIMIT" if sol=='LIMIT' else "UNSAT")
    print("forced x",x,"hist",{v:m.count(v) for v in set(m)},"->",status,"nodes",csp_general.nodes,"time",round(dt,2),flush=True)
    reslist.append({'m':m,'status':status,'nodes':csp_general.nodes})
    if status=="SAT":
        rows,edges,nbr=lift_adj(m); ok,pts=verify_pattern(m,rows,sol)
        print("VERIFY22",ok)
        with open('outputs/size22_witness.json','w') as f: json.dump({'m':m,'assignment':sol,'points':pts,'verified':ok},f,indent=1)
        break
with open('outputs/test_more22.json','w') as f: json.dump({'lead_support':lead,'lead_status':'UNSAT','forced_patterns':reslist},f,indent=1)
