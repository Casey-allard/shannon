#!/usr/bin/env python3
import itertools,json,time,numpy as np,highspy
p=7
D4=[d for d in itertools.product((-1,0,1),repeat=4) if any(d)]
H=(0,1,1,2)
# project F7^4 -> F7^3 quotient by H (pivot coordinate 3, H[3]=2 invertible)
v=list(H); piv=next(i for i,x in enumerate(v) if x%7); others=[i for i in range(4) if i!=piv]
def pi(x):
    c=x[piv]%p
    return tuple((x[k]-c*v[k])%p for k in others)
S=sorted(set(pi(d) for d in D4))
V=list(itertools.product(range(7),repeat=3)); idx={x:i for i,x in enumerate(V)}
adj=[set() for _ in range(343)]
for i,x in enumerate(V):
    for s in S:
        y=tuple((x[k]+s[k])%p for k in range(3)); j=idx[y]
        if j!=i: adj[i].add(j)
print('own audit rep',H,'degree',len(S),'edges_total',sum(len(a) for a in adj)//2,flush=True)
assert len(S)==68
allowed=[i for i in range(1,343) if i not in adj[0]]; pos={u:k for k,u in enumerate(allowed)}
assert len(allowed)==274
E=[]
for u in allowed:
    for w in adj[u]:
        if w in pos and w>u: E.append((pos[u],pos[w]))
print('allowed',len(allowed),'edges_in',len(E),flush=True)
h=highspy.Highs(); h.setOptionValue('output_flag',True); h.setOptionValue('log_to_console',True)
h.setOptionValue('time_limit',600.0); h.setOptionValue('threads',8); h.setOptionValue('parallel','on'); h.setOptionValue('presolve','on'); h.setOptionValue('mip_detect_symmetry',True); h.setOptionValue('mip_rel_gap',0.0)
h.addVars(len(allowed),np.zeros(len(allowed)),np.ones(len(allowed)))
for k in range(len(allowed)): h.changeColIntegrality(k,highspy.HighsVarType.kInteger)
for u,w in E: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,w],dtype=np.int32),np.array([1.0,1.0]))
h.addRow(15.0,highspy.kHighsInf,len(allowed),np.arange(len(allowed),dtype=np.int32),np.ones(len(allowed)))
t=time.time(); h.run(); dt=time.time()-t; st=str(h.getModelStatus()); info=h.getInfo(); sol=h.getSolution(); hasx=bool(sol.value_valid and sol.col_value is not None)
res={'check':'independent no16_0112 fixed-vertex0 feasibility MILP','rep':H,'degree':len(S),'edges_total':sum(len(a) for a in adj)//2,'allowed_free_nonneighbors':len(allowed),'edges_in_allowed':len(E),'rows':h.getNumRow(),'cols':h.getNumCol(),'require_free_sum':15,'objective':0,'status':st,'time_s':dt,'nodes':int(info.mip_node_count),'has_x':hasx,'primal_status':int(info.primal_solution_status)}
print('RESULT',json.dumps(res),flush=True); json.dump(res,open('outputs/audit_no16_0112.json','w'),indent=1)
