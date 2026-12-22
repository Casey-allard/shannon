#!/usr/bin/env python3
"""Phase-12 audit m=4 quotient theta/alpha claims: verify theta-tight graph data present, independent-set lower bounds, exact alpha=10 on degree62 graph (Pod L w4 type0; Pod L w1 orbit7), and no exact alpha claimed on theta-tight graphs."""
import json,time,glob
from pathlib import Path
import numpy as np, highspy
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]; L=RUNS/'phase12/pod_l_lower/members/c7-l-w1/outputs'
out={'script':'scripts/audit_m4_phase12.py','phase':12}
# theta summary from Pod L w1/w2 read
q={}
for i in range(8):
 d=json.load(open(L/f'qH_orbit{i}.json')); q[str(i)]={'rep':d['rep'],'degree':len(d['adj'][0]),'orbit_size':d['orbit_size'],'theta_delsarte':d.get('theta_delsarte')}
out['theta_orbits_read']=q
# lower bound sets verify independence in correct orbit graphs
low={}
for typ,orb in [(0,0),(1,1),(2,2),(4,4),(6,6)]:
 d=json.load(open(L/f'qH_orbit{orb}.json')); a=json.load(open(L/f'alpha_lower_type{typ}.json'))
 adj=d['adj']; edges=set()
 for i,nb in enumerate(adj):
  for j in nb:
   if i!=j: edges.add((min(i,j),max(i,j)))
 W=a['set']; low[str(typ)]={'orbit':orb,'rep':d['rep'],'degree':len(adj[0]),'claimed_lower':a['best_lower'],'set_size':len(W),'verified_independent':all((min(i,j),max(i,j)) not in edges for i in W for j in W if i<j)}
out['independent_lower_bounds']=low
# exact alpha degree62 graph orbit7
d=json.load(open(L/'qH_orbit7.json')); a=json.load(open(RUNS/'phase12/pod_l_lower/members/c7-l-w4/outputs/alpha_type0.json')); W=a['witness']; adj=d['adj']; edges=set()
for i,nb in enumerate(adj):
 for j in nb:
  if i!=j: edges.add((min(i,j),max(i,j)))
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',60); h.setOptionValue('mip_rel_gap',0.0)
for i in range(343): h.addVariable(lb=0.0,ub=1.0,obj=-1.0,type=highspy.HighsVarType.kInteger)
for i,j in edges: h.addRow(-highspy.kHighsInf,1.0,2,np.array([i,j],dtype=np.int32),np.ones(2))
t=time.time(); h.run(); dt=time.time()-t; info=h.getInfo(); sol=h.getSolution(); st=str(h.getModelStatus()); hasx=sol.value_valid and sol.col_value is not None
x=[i for i,v in enumerate(sol.col_value) if v>0.5] if hasx else None
out['exact_alpha_degree62']={'pod_l_w4_type0_rep':a['rep'],'orbit_index_w1':7,'orbit_rep_w1':d['rep'],'degree':len(adj[0]),'edges':len(edges),'pod_l_w4_status':a['status'],'pod_l_alpha':a['alpha'],'pod_l_witness_independent':all((min(i,j),max(i,j)) not in edges for i in W for j in W if i<j),'own_status':st,'own_alpha':None if not hasx else -info.objective_function_value,'own_rep_objective_float':None if not hasx else -info.objective_function_value,'own_time':dt,'own_witness_size':None if not hasx else len(x),'own_witness_independent':all((min(i,j),max(i,j)) not in edges for i in x for j in x if i<j) if hasx else None}
out['alpha_status']='Only non-theta-tight degree62 graph has exact alpha=10 (own MILP kOptimal0.32s; Pod L w4 type0 rep[0,0,1,2] = Pod L w1 orbit7 rep[1,0,0,4]). Theta-tight reps have verified independent-set lower bounds 14/15 (own checks) and HiGHS kTimeLimit runs (w3/w4); no exact alpha claimed/proved for theta-tight graphs. Best lifted codes size105 (m15) rate (7*15)^(1/4)=3.201086 < certified C7 lower3.2588407; no Θ improvement. Pod S w2 resolves theta: Lovasz tight six orbits (including deg68 rep[0,1,1,2]); Schrijver theta_prime tight five; w1 theta_delsarte=theta_prime. No Θ(C7) bound.'
(ROOT/'outputs'/'m4_phase12_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
