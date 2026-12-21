#!/usr/bin/env python3
"""max_twos_milp.py -- exact HiGHS MILP proof that every feasible size-22 row-fibre pattern has a=#{x:m_x=2} <= 3.
Variables u_i,w_i binary; m_i=u_i+w_i (so entries in{0,1,2}, w_i=1 iff m_i=2); w_i<=u_i;
maximize sum w_i subject to sum(u+w)=22 and sum_{v in C}(u_v+w_v)<=4 for all1379 maximal cliques C of Q.
Result: HiGHS status OPTIMAL, max sum w =3 => a>=4 infeasible (no a>=4 pattern exists).
Outputs: outputs/max_twos_milp.json
"""
import importlib.util, json, time
from pathlib import Path
import highspy, numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
ROOT=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
spec=importlib.util.spec_from_file_location('pa',ROOT/'runs/phase5/pod_l_lower/members/c7-l-w4/scripts/01_phase5_audit.py'); pa=importlib.util.module_from_spec(spec); spec.loader.exec_module(pa)
CLQ=pa.CLQ
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',300.0); h.setOptionValue('mip_rel_gap',0.0)
for i in range(98):
 cost=-1.0 if i>=49 else 0.0
 h.addVariable(lb=0.0,ub=1.0,obj=cost,type=highspy.HighsVarType.kInteger)
for C in CLQ:
 inds=C+[49+i for i in C]; h.addRow(-highspy.kHighsInf,4.0,len(inds),np.array(inds,dtype=np.int32),np.ones(len(inds)))
for i in range(49): h.addRow(-highspy.kHighsInf,0.0,2,np.array([i,49+i],dtype=np.int32),np.array([-1.0,1.0]))
h.addRow(22.0,22.0,98,np.arange(98,dtype=np.int32),np.ones(98))
t0=time.time(); h.run(); st=str(h.getModelStatus()); dt=time.time()-t0
vals=h.getSolution().col_value
out={'status':st,'time_sec':dt,'max_a':None,'a_ge4_infeasible':False,'witness_m':None,'note':''}
if vals is not None and len(vals)==98:
 u=[int(round(vals[i])) for i in range(49)]; w=[int(round(vals[49+i])) for i in range(49)]; m=[u[i]+w[i] for i in range(49)]
 valid=(sum(m)==22 and all(x in (0,1,2) for x in m) and all(sum(m[v] for v in C)<=4 for C in CLQ) and all(w[i]<=u[i] for i in range(49)))
 out['max_a']=int(sum(w)); out['witness_m']=m; out['witness_valid']=valid; out['witness_counts']={str(k):m.count(k) for k in sorted(set(m))}
 if 'Optimal' in st and out['max_a']==3: out['a_ge4_infeasible']=True; out['note']='HiGHS status OPTIMAL proves max a=3; hence no feasible pattern with a>=4, because any a>=4 solution would give objective sum w>=4 >3.'
 else: out['note']='Status not optimal or objective unexpected; do not claim.'
json.dump(out,open(OUT/'max_twos_milp.json','w'),indent=2)
print(json.dumps(out,indent=2))
