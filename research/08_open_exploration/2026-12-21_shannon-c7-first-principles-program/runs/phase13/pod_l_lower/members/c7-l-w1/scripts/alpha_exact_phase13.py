"""Flat 343-variable independent-set MILP (x_i binary, x_i+x_j<=1 on edges,
maximize sum x) for quotient Q_H=C7^4/H, H independent line in F7^4.
No alpha(C7^4) assumption.  HiGHS direct, log to stdout."""
import itertools,json,time,sys,highspy,numpy as np
p=7; D4=[x for x in itertools.product((-1,0,1),repeat=4) if any(x)]
Hrep=tuple(int(x) for x in sys.argv[1].split(','))
tlim=float(sys.argv[2]) if len(sys.argv)>2 else 600.0
threads=int(sys.argv[3]) if len(sys.argv)>3 else 8
# build graph via quotient map
v=list(Hrep); piv=next(i for i,x in enumerate(v) if x%7!=0); others=[i for i in range(4) if i!=piv]
def pi(x):
    c=x[piv]%7
    return tuple((x[k]-c*v[k])%7 for k in others)
S=sorted({pi(d) for d in D4})
V=list(itertools.product(range(7),repeat=3)); idx={x:i for i,x in enumerate(V)}
E=[]
for i,x in enumerate(V):
    for s in S:
        y=tuple((x[k]+s[k])%7 for k in range(3)); j=idx[y]
        if j>i: E.append((i,j))
print('rep',Hrep,'degree',len(S),'edges',len(E),flush=True)
h=highspy.Highs(); h.setOptionValue('output_flag',True); h.setOptionValue('log_to_console',True)
h.setOptionValue('time_limit',tlim); h.setOptionValue('threads',threads); h.setOptionValue('parallel','on')
h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('presolve','on'); h.setOptionValue('mip_detect_symmetry',True)
# variables binary objective -1
h.addVars(343,np.zeros(343),np.ones(343))
for i in range(343): h.changeColIntegrality(i,highspy.HighsVarType.kInteger); h.changeColCost(i,-1.0)
for u,w in E:
    h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,w],dtype=np.int32),np.array([1.0,1.0]))
t0=time.time(); h.run(); dt=time.time()-t0
st=str(h.getModelStatus()); info=h.getInfo(); sol=h.getSolution(); hasx=sol.value_valid and sol.col_value is not None
alpha=None; chosen=None; valid=None
if hasx:
    chosen=[i for i,x in enumerate(sol.col_value) if x>0.5]; alpha=len(chosen)
    chosen_set=set(chosen); valid=all((w not in chosen_set) for u,w in E if u in chosen_set)
print('STATUS',st,'time',round(dt,1),'nodes',info.mip_node_count,'incumbent',alpha,'dual_bound',getattr(info,'mip_dual_bound',None),'valid',valid,flush=True)
res={'rep':list(Hrep),'degree':len(S),'edges':len(E),'status':st,'time':dt,'nodes':int(info.mip_node_count),'alpha':alpha,'dual_bound':None if getattr(info,'mip_dual_bound',None) is None else float(info.mip_dual_bound),'witness':chosen,'valid':valid,'has_x':bool(hasx)}
with open(f'outputs/alpha_{Hrep[0]}{Hrep[1]}{Hrep[2]}{Hrep[3]}.json','w') as f: json.dump(res,f,indent=1)
if hasx:
    with open(f'outputs/witness_{Hrep[0]}{Hrep[1]}{Hrep[2]}{Hrep[3]}.json','w') as f: json.dump({'indices':chosen,'coords':[list(V[i]) for i in chosen],'alpha':alpha,'valid':valid},f,indent=1)
