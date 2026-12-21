#!/usr/bin/env python3
"""Independent max-a MILP audit using max_cliques.txt (1379 cliques).
u_i=1[m_i>=1], w_i=1[m_i=2], m=u+w, w<=u, sum m=22, clique sums m<=4; maximize sum w.
"""
import json,time,sys,os
from pathlib import Path
import highspy,numpy as np
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
CLQ=[]
with open(ROOT+'/runs/phase9/pod_l_lower/members/c7-l-w3/outputs/max_cliques.txt') as f:
    count=int(f.readline().strip())
    for line in f:
        a=[int(x) for x in line.split()]
        if len(a)>=2: CLQ.append(a[1:])
print('cliques',len(CLQ),'declared',count,'max size',max(map(len,CLQ)),flush=True)
# verify known90 constraints
known=json.load(open(ROOT+'/runs/phase8/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'))['reps']
print('known90 all clique-feasible',all(all(sum(m[i] for i in C)<=4 for C in CLQ) for m in known),flush=True)
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',300.0); h.setOptionValue('mip_rel_gap',0.0)
for i in range(98): h.addVariable(lb=0.0,ub=1.0,obj=(-1.0 if i>=49 else 0.0),type=highspy.HighsVarType.kInteger)
def addrow(inds,vals,lb,ub): h.addRow(float(lb),float(ub),len(inds),np.array(inds,dtype=np.int32),np.array(vals,dtype=float))
for C in CLQ:
    inds=C+[49+i for i in C]; addrow(inds,[1.0]*len(inds),-highspy.kHighsInf,4.0)
for i in range(49): addrow([i,49+i],[-1.0,1.0],-highspy.kHighsInf,0.0)
addrow(list(range(98)),[1.0]*98,22.0,22.0)
t0=time.time(); h.run(); st=str(h.getModelStatus()); dt=time.time()-t0
sol=h.getSolution(); vals=sol.col_value if sol.value_valid and sol.col_value is not None and len(sol.col_value)==98 else None
out={'status':st,'time_sec':dt,'max_a':None,'a_ge4_infeasible':False,'witness_m':None}
if vals is not None:
    u=[int(round(vals[i])) for i in range(49)]; w=[int(round(vals[49+i])) for i in range(49)]; m=[u[i]+w[i] for i in range(49)]
    valid=(sum(m)==22 and all(x in (0,1,2) for x in m) and all(sum(m[v] for v in C)<=4 for C in CLQ) and all(w[i]<=u[i] for i in range(49)))
    out['max_a']=int(sum(w)); out['witness_m']=m; out['witness_valid']=valid
    out['a_ge4_infeasible']=('Optimal' in st and sum(w)==3 and valid)
json.dump(out,open(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))+'/outputs/audit_max_twos.json','w'),indent=1)
print(json.dumps({k:v for k,v in out.items() if k!='witness_m'},indent=1),flush=True)
print('witness',out.get('witness_m'),flush=True)
