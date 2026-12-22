#!/usr/bin/env python3
"""Phase-13 independent audit of m=4 alpha exact closures.
Verifies witnesses in own-built quotient graphs and reruns own fixed-vertex0 MILP
for new exact candidates (0,1,2,3)=14, (0,1,1,3)=14 non-tight, (1,1,2,3)=15.
No alpha(C7^4) assumption used.
"""
import itertools,json,time,sys
from pathlib import Path
import numpy as np, highspy
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]; P=7
D4=[x for x in itertools.product((-1,0,1),repeat=4) if any(x)]
def make_graph(v):
 j=next(i for i,x in enumerate(v) if x!=0); others=[i for i in range(4) if i!=j]
 def pi(x):
  coeff=x[j] % P
  return tuple((x[k]-coeff*v[k])%P for k in others)
 S=sorted({pi(d) for d in D4}); Sset=set(S); V=list(itertools.product(range(P),repeat=3)); idx={x:i for i,x in enumerate(V)}
 edges=[]
 for i,x in enumerate(V):
  for jj in range(i+1,len(V)):
   y=V[jj]; d=tuple((y[k]-x[k])%P for k in range(3))
   if d in Sset: edges.append((i,jj))
 return {'rep':list(v),'degree':len(S),'edges':edges,'V':V}
def check_set(g,indices):
 S=set(indices); bad=sum(1 for u,w in g['edges'] if u in S and w in S)
 return {'size':len(S),'distinct':len(S)==len(indices),'conflicts':bad,'independent':bad==0}
def milp(g,tl=240.0,threads=8):
 h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',tl); h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('threads',threads); h.setOptionValue('mip_detect_symmetry',True)
 n=343
 for i in range(n): h.addVariable(lb=0.0,ub=1.0,obj=-1.0,type=highspy.HighsVarType.kInteger)
 h.changeColBounds(0,1.0,1.0)
 for u,w in g['edges']: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,w],dtype=np.int32),np.array([1.0,1.0]))
 t=time.time(); h.run(); dt=time.time()-t; info=h.getInfo(); sol=h.getSolution(); hasx=bool(sol.value_valid and sol.col_value is not None); st=str(h.getModelStatus()); chosen=[i for i,v in enumerate(sol.col_value) if v>0.5] if hasx else None
 return {'status':st,'time':dt,'nodes':int(info.mip_node_count),'incumbent':None if not hasx else len(chosen),'upper_bound':None if getattr(info,'mip_dual_bound',None) is None else float(-info.mip_dual_bound),'has_x':hasx,'witness_size':None if not hasx else len(chosen),'witness_independent':None if not hasx else all((u not in set(chosen) or w not in set(chosen)) for u,w in g['edges'])}
out={'script':'scripts/audit_m4_alpha_phase13.py','phase':13}
# read Pod L w3 results
L=RUNS/'phase13/pod_l_lower/members'; p=L/'c7-l-w3/outputs/alpha_quotients.json'
if p.is_file():
 d=json.load(open(p)); rr=[]
 for rec in d['results']:
  g=make_graph(rec['rep']); inds=[g['V'].index(tuple(x)) for x in rec['solution_indices']]
  rr.append({'rep':rec['rep'],'degree':g['degree'],'edges':len(g['edges']),'pod_l_status':rec['status'],'pod_l_incumbent':rec['incumbent'],'pod_l_upper':rec['upper_bound'],'pod_l_time':rec['time_sec'],'own_witness_check':check_set(g,inds)})
 out['pod_l_w3_results_checked']=rr
# deg74 result
p=L/'c7-l-w4/outputs/deg74_result.json'
if p.is_file():
 r=json.load(open(p)); g=make_graph(r['rep']); out['deg74_result_checked']={'rep':r['rep'],'degree':g['degree'],'pod_l_status':r['status'],'pod_l_alpha':r['alpha_incumbent'],'pod_l_time':r['elapsed'],'own_witness_check':check_set(g,r['witness'])}
# own MILPs for new exact closures
runs={}
for rep in [(0,1,2,3),(0,1,1,3),(1,1,2,3)]:
 g=make_graph(rep); key=str(rep); print('own MILP',key,'deg',g['degree'],'edges',len(g['edges']),flush=True)
 runs[key]=milp(g)
 print(' ->',runs[key],flush=True)
 (ROOT/'outputs'/'m4_alpha_phase13_audit.json').write_text(json.dumps({**out,'own_milps':runs},indent=2)+'\n')
out['own_milps']=runs
out['note']='m=4 theta-tight reps: [0,1,2,3] deg80 deg; [1,1,2,3] deg80; [1,1,1,2] deg72; [1,1,2,2] deg76; [1,1,1,3] deg78; [0,1,1,2] deg68 (six Lovasz). Non-tight [0,1,1,3] deg74, [0,0,1,2] deg62. No alpha(C7^4)=108 used. Pod L w1 alpha_1113 alpha0 was invalid bug; excluded. Pod L lead alpha_1_1_1_3 early duplicate-edge artifact invalid; later rerun kTimeLimit size14 only.'
(ROOT/'outputs'/'m4_alpha_phase13_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
