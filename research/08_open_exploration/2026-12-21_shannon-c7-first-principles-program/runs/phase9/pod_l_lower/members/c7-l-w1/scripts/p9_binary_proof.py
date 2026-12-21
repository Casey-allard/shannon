"""Phase9: binary (a=0) size-22 row-fibre supports.  Normalize u0=1, u1=0
(translate a vertex x in U with x+e1 notin U to 0).  49 binary vars, clique rows,
sum22, sparse exact-assignment cuts only for known binary orbit images with u0=1,u1=0.
Direct HiGHS; status2 => no unknown binary orbits."""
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
binary=[m for m in reps if all(v in (0,1) for v in m) and sum(m)==22]
print('binary known orbits',len(binary),flush=True)
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
# gather normalized images
imgs=set()
for m in binary:
    for p in perms:
        im=tuple(m[p[i]] for i in range(49))
        if im[0]==1 and im[1]==0: imgs.add(im)
print('normalized distinct binary images (u0=1,u1=0):',len(imgs),flush=True)
tlim=float(sys.argv[1]) if len(sys.argv)>1 else 300.0; threads=int(sys.argv[2]) if len(sys.argv)>2 else 8
# optional branch on u2/u3: args u2val,u3val if provided
u2fix=int(sys.argv[3]) if len(sys.argv)>3 else -1
u3fix=int(sys.argv[4]) if len(sys.argv)>4 else -1
h=highspy.Highs(); h.setOptionValue('output_flag',True); h.setOptionValue('log_to_console',True)
h.setOptionValue('time_limit',tlim); h.setOptionValue('threads',threads); h.setOptionValue('parallel','on')
h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('mip_heuristic_effort',0.0); h.setOptionValue('mip_detect_symmetry',True); h.setOptionValue('presolve','on')
h.addVars(49,np.zeros(49),np.ones(49))
for i in range(49): h.changeColIntegrality(i,highspy.HighsVarType.kInteger)
h.changeColBounds(0,1.0,1.0); h.changeColBounds(1,0.0,0.0)
if u2fix in (0,1): h.changeColBounds(2,float(u2fix),float(u2fix))
if u3fix in (0,1): h.changeColBounds(3,float(u3fix),float(u3fix))
def addrow(ind,val,ub):
    h.addRow(-highspy.kHighsInf,float(ub),len(ind),np.array(ind,dtype=np.int32),np.array(val,dtype=float))
for C in cl: addrow(C,[1.0]*len(C),4.0)
h.addRow(22.0,22.0,49,np.arange(49,dtype=np.int32),np.ones(49))
for im in imgs:
    ind=[i for i,v in enumerate(im) if v==1]
    addrow(ind,[1.0]*len(ind),21.0)
print('rows',h.getNumRow(),'vars',h.getNumCol(),'cuts',len(imgs),'u2',u2fix,'u3',u3fix,flush=True)
t0=time.time(); h.run(); dt=time.time()-t0
st=str(h.getModelStatus()); info=h.getInfo(); sol=h.getSolution(); hasx=(sol.value_valid and sol.col_value is not None)
print('STATUS',st,'time',round(dt,1),'nodes',info.mip_node_count,'primal',info.primal_solution_status,'dual',info.dual_solution_status,'obj',info.objective_function_value,'hasx',hasx,flush=True)
res={'status':st,'time':dt,'nodes':int(info.mip_node_count),'primal_status':int(info.primal_solution_status),'dual_status':int(info.dual_solution_status),'has_x':bool(hasx),'cuts':len(imgs),'binary_orbits':len(binary),'u2fix':u2fix,'u3fix':u3fix}
if hasx:
    x=[int(round(v)) for v in sol.col_value]; m=x; res['m']=m
    print('m',m,'sum',sum(m),'m0',m[0],'m1',m[1],flush=True)
    # check if known orbit
    def canon(mm): return tuple(min(tuple(mm[p[i]] for i in range(49)) for p in perms))
    knownset={canon(mm) for mm in binary}
    c=canon(m); print('known?',c in knownset,flush=True); res['known']=c in knownset
    if c not in knownset:
        import csp_general
        sol2=csp_general.solve_pattern(m)
        print('lift result', 'SAT' if isinstance(sol2,list) else ('LIMIT' if sol2=='LIMIT' else 'UNSAT'),'nodes',csp_general.nodes,flush=True)
with open('outputs/p9_result.json','w') as f: json.dump(res,f,indent=1)
