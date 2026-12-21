"""Prove no 16-set for Q_H by fixed-0 feasibility MILP: x0=1 (vertex transitivity),
variables free = non-neighbours of 0; edges x_u+x_v<=1; sum_free>=15 (total>=16);
objective0. HiGHS status2 kInfeasible => alpha(Q_H)<=15."""
import itertools,json,time,sys,highspy,numpy as np
p=7; D4=[x for x in itertools.product((-1,0,1),repeat=4) if any(x)]
Hrep=tuple(int(x) for x in sys.argv[1].split(',')); tlim=float(sys.argv[2]) if len(sys.argv)>2 else 300.0; threads=int(sys.argv[3]) if len(sys.argv)>3 else 8
v=list(Hrep); piv=next(i for i,x in enumerate(v) if x%7!=0); others=[i for i in range(4) if i!=piv]
def pi(x):
    c=x[piv]%7; return tuple((x[k]-c*v[k])%7 for k in others)
S=sorted({pi(d) for d in D4}); V=list(itertools.product(range(7),repeat=3)); idx={x:i for i,x in enumerate(V)}
adj=[set() for _ in range(343)]
for i,x in enumerate(V):
    for s in S:
        y=tuple((x[k]+s[k])%7 for k in range(3)); j=idx[y]
        if j!=i: adj[i].add(j)
nbr0=adj[0]; allowed=[i for i in range(1,343) if i not in nbr0]; pos={v:i for i,v in enumerate(allowed)}; D=len(allowed)
E=[]
for u in allowed:
    for w in adj[u]:
        if w in pos and w>u: E.append((pos[u],pos[w]))
print('rep',Hrep,'degree',len(S),'allowed',D,'edges_in',len(E),flush=True)
h=highspy.Highs(); h.setOptionValue('output_flag',True); h.setOptionValue('log_to_console',True)
h.setOptionValue('time_limit',tlim); h.setOptionValue('threads',threads); h.setOptionValue('parallel','on')
h.setOptionValue('presolve','on'); h.setOptionValue('mip_detect_symmetry',True); h.setOptionValue('mip_rel_gap',0.0)
h.addVars(D,np.zeros(D),np.ones(D))
for i in range(D): h.changeColIntegrality(i,highspy.HighsVarType.kInteger)
for u,w in E: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,w],dtype=np.int32),np.array([1.0,1.0]))
# sum free >=15
h.addRow(15.0,highspy.kHighsInf,D,np.arange(D,dtype=np.int32),np.ones(D))
t0=time.time(); h.run(); dt=time.time()-t0
st=str(h.getModelStatus()); info=h.getInfo(); sol=h.getSolution(); hasx=(sol.value_valid and sol.col_value is not None)
print('STATUS',st,'time',round(dt,1),'nodes',info.mip_node_count,'hasx',hasx,'primal',info.primal_solution_status,'dual',info.dual_solution_status,flush=True)
res={'rep':list(Hrep),'degree':len(S),'allowed':D,'edges_in':len(E),'status':st,'time':dt,'nodes':int(info.mip_node_count),'has_x':bool(hasx)}
if hasx:
    sel=[allowed[i] for i in range(D) if sol.col_value[i]>0.5]; res['free_set']=sel; print('free selected',len(sel),'total',len(sel)+1,flush=True)
    with open(f'outputs/witness16_{Hrep[0]}{Hrep[1]}{Hrep[2]}{Hrep[3]}.json','w') as f: json.dump({'rep':list(Hrep),'total':len(sel)+1,'indices':[0]+sel,'coords':[list(V[i]) for i in [0]+sel]},f,indent=1)
with open(f'outputs/no16_{Hrep[0]}{Hrep[1]}{Hrep[2]}{Hrep[3]}.json','w') as f: json.dump(res,f,indent=1)
