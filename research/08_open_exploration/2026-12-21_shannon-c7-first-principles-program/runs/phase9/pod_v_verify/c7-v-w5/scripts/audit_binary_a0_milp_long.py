import itertools,json,time,sys,os
import numpy as np, highspy
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
OUT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/outputs'
P=7
B_LINES=[(1,b,c) for b in (2,3,4,5) for c in (2,3,4,5) if (b*c)%7 in (1,6)]
D3=[x for x in itertools.product((6,0,1),repeat=3) if any(x)]
def reduce_line(x,B):
    c=x[0]%7; return ((x[1]-c*B[1])%7,(x[2]-c*B[2])%7)
s0=set({reduce_line(x,B_LINES[0]) for x in D3})|{(0,0)}
verts=list(itertools.product(range(7),repeat=2)); idx={v:i for i,v in enumerate(verts)}
stabs=[]
for a,b,c,d in itertools.product(range(7),repeat=4):
    if (a*d-b*c)%7==0: continue
    img={((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7) for x in s0}
    if img==s0: stabs.append((a,b,c,d))
perms=[]
for M in stabs:
    a,b,c,d=M; base=[idx[((a*v[0]+b*v[1])%7,(c*v[0]+d*v[1])%7)] for v in verts]
    for t0,t1 in itertools.product(range(7),repeat=2):
        perms.append(tuple(idx[((verts[base[i]][0]+t0)%7,(verts[base[i]][1]+t1)%7)] for i in range(49)))
known=json.load(open(ROOT+'/runs/phase8/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'))['reps']
binary=[m for m in known if all(x in (0,1) for x in m) and sum(m)==22]
clq=json.load(open(ROOT+'/runs/phase9/pod_l_lower/members/c7-l-w1/outputs/qh_max_cliques.json'))['cliques']
imgs=set()
for m in binary:
    for p in perms:
        im=tuple(m[p[i]] for i in range(49))
        if im[0]==1 and im[1]==0: imgs.add(im)
print('binary',len(binary),'perms',len(perms),'cliques',len(clq),'imgs',len(imgs),flush=True)
h=highspy.Highs(); h.setOptionValue('output_flag',True); h.setOptionValue('log_to_console',True)
h.setOptionValue('time_limit',900.0); h.setOptionValue('threads',8); h.setOptionValue('parallel','on')
h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('mip_heuristic_effort',0.0); h.setOptionValue('mip_detect_symmetry',True); h.setOptionValue('presolve','on')
h.addVars(49,np.zeros(49),np.ones(49))
for i in range(49): h.changeColIntegrality(i,highspy.HighsVarType.kInteger)
h.changeColBounds(0,1.0,1.0); h.changeColBounds(1,0.0,0.0)
def addrow(ind,val,ub):
    h.addRow(-highspy.kHighsInf,float(ub),len(ind),np.array(ind,dtype=np.int32),np.array(val,dtype=float))
for C in clq: addrow(C,[1.0]*len(C),4.0)
h.addRow(22.0,22.0,49,np.arange(49,dtype=np.int32),np.ones(49))
for im in imgs:
    ind=[i for i,v in enumerate(im) if v==1]; addrow(ind,[1.0]*len(ind),21.0)
print('rows',h.getNumRow(),'vars',h.getNumCol(),'cuts',len(imgs),flush=True)
t0=time.time(); h.run(); dt=time.time()-t0; st=str(h.getModelStatus()); info=h.getInfo(); sol=h.getSolution(); hasx=(sol.value_valid and sol.col_value is not None)
print('STATUS',st,'time',round(dt,1),'nodes',info.mip_node_count,'primal',info.primal_solution_status,'dual',info.dual_solution_status,'obj',info.objective_function_value,'hasx',hasx,flush=True)
res={'status':st,'time':dt,'nodes':int(info.mip_node_count),'primal_status':int(info.primal_solution_status),'dual_status':int(info.dual_solution_status),'has_x':bool(hasx),'cuts':len(imgs),'binary_orbits':len(binary),'rows':int(h.getNumRow()),'vars':int(h.getNumCol())}
json.dump(res,open(OUT+'/audit_binary_a0_milp_long.json','w'),indent=1)
print('RESULT_JSON',json.dumps(res),flush=True)
