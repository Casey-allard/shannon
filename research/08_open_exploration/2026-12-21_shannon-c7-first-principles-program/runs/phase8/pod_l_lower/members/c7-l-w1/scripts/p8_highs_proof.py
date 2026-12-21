"""Direct HiGHS proof attempt with all known90 orbit cuts, tuned MIP options."""
import json,itertools,time,sys,numpy as np,highspy
sys.path.insert(0,'scripts')
from qh_common import *
verts=verts2(); idx={v:i for i,v in enumerate(verts)}; S0set=S0(B_LINES[0])
def gl2():
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7!=0: yield (a,b,c,d)
def applyM(M,x):
    a,b,c,d=M; return ((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7)
stabs=[M for M in gl2() if {applyM(M,x) for x in S0set if x!=(0,0)}=={x for x in S0set if x!=(0,0)}]
perms=[]
for M in stabs:
    bv=[idx[applyM(M,v)] for v in verts]
    for t in itertools.product(range(7),repeat=2):
        perms.append([idx[((verts[bv[i]][0]+t[0])%7,(verts[bv[i]][1]+t[1])%7)] for i in range(49)])
with open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json') as f: reps=json.load(f)['reps']
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
tlim=float(sys.argv[1]) if len(sys.argv)>1 else 300.0
threads=int(sys.argv[2]) if len(sys.argv)>2 else 8
h=highspy.Highs(); h.setOptionValue('output_flag',True); h.setOptionValue('log_to_console',True)
h.setOptionValue('time_limit',tlim); h.setOptionValue('threads',threads); h.setOptionValue('parallel','on')
h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('mip_heuristic_effort',0.0); h.setOptionValue('mip_detect_symmetry',True); h.setOptionValue('presolve','on')
# add 98 integer vars q_i,r_i bounds 0/1
h.addVars(98,np.zeros(98),np.ones(98))
for i in range(98): h.changeColIntegrality(i,highspy.HighsVarType.kInteger)
h.changeColBounds(0,1.0,1.0); h.changeColBounds(49,0.0,0.0)
# rows
def addrow(ind,val,ub):
    h.addRow(-highspy.kHighsInf,float(ub),len(ind),np.array(ind,dtype=np.int32),np.array(val,dtype=float))
for i in range(49): addrow([i,49+i],[-1.0,1.0],0.0)
for C in cl:
    ind=[];val=[]
    for i in C: ind += [i,49+i]; val += [1.0,1.0]
    addrow(ind,val,4.0)
# sum=22 equality: add row lb=ub=22 via addRow
ind=list(range(98)); val=[1.0]*98
h.addRow(22.0,22.0,98,np.array(ind,dtype=np.int32),np.array(val,dtype=float))
ncuts=0
for m in reps:
    for p in perms:
        im=[m[p[i]] for i in range(49)]
        if im[0]!=1: continue
        y=[1 if im[i]>=1 else 0 for i in range(49)]+[1 if im[i]>=2 else 0 for i in range(49)]
        ones=sum(y)
        ind=[j for j,v in enumerate(y) if v==1]
        addrow(ind,[1.0]*len(ind),ones-1.0); ncuts+=1
print('cuts',ncuts,'vars',h.getNumCol(),'rows',h.getNumRow(),flush=True)
t0=time.time(); h.run(); dt=time.time()-t0
st=str(h.getModelStatus()); info=h.getInfo()
print('STATUS',st,'time',round(dt,1),'primal_status',info.primal_solution_status,'dual_status',info.dual_solution_status,'obj',info.objective_function_value,'nodes',info.mip_node_count,'bound',getattr(info,'mip_dual_bound',None),flush=True)
sol=h.getSolution(); hasx=(sol.value_valid and sol.col_value is not None)
print('hasx',hasx,flush=True)
res={'status':st,'time':dt,'nodes':int(info.mip_node_count),'primal_status':int(info.primal_solution_status),'dual_status':int(info.dual_solution_status),'has_x':bool(hasx),'cuts':ncuts}
if hasx:
    x=list(sol.col_value); m=[int(round(x[i]+x[49+i])) for i in range(49)]
    res['m']=m; print('m',m,'sum',sum(m),'m0',m[0],flush=True)
with open('outputs/p8_highs_result.json','w') as f: json.dump(res,f,indent=1)
