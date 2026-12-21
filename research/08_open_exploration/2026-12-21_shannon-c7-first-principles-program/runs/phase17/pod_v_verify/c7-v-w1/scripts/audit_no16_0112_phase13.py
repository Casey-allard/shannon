#!/usr/bin/env python3
"""Independent verification of no16_0112: own graph build, witness14 lower check, own no16 feasibility MILP."""
import itertools,json,time
from pathlib import Path
import numpy as np, highspy
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]; P=7
D4=[x for x in itertools.product((-1,0,1),repeat=4) if any(x)]
rep=(0,1,1,2); v=list(rep); j=next(i for i,x in enumerate(v) if x!=0); others=[i for i in range(4) if i!=j]
def pi(x):
 c=x[j]%P; return tuple((x[k]-c*v[k])%P for k in others)
S=sorted({pi(d) for d in D4}); Sset=set(S); V=list(itertools.product(range(P),repeat=3)); idx={x:i for i,x in enumerate(V)}
adj=[set() for _ in range(343)]
for i,x in enumerate(V):
 for s in S:
  y=tuple((x[k]+s[k])%P for k in range(3)); k=idx[y]
  if k!=i: adj[i].add(k)
nbr0=adj[0]; allowed=[i for i in range(1,343) if i not in nbr0]; pos={u:i for i,u in enumerate(allowed)}
E=[]
for u in allowed:
 for w in adj[u]:
  if w in pos and w>u: E.append((pos[u],pos[w]))
out={'script':'scripts/audit_no16_0112_phase13.py','phase':13,'rep':list(rep),'own_degree':len(S),'own_allowed':len(allowed),'own_edges_in':len(E),'expected_pod_l':{'degree':68,'allowed':274,'edges_in':8094},'counts_match':len(S)==68 and len(allowed)==274 and len(E)==8094}
# verify lower 14-set from deg68_heur.json mapped via V coordinates -> integer indices row-major
heur=json.load(open(RUNS/'phase13/pod_l_lower/members/c7-l-w4/outputs/deg68_heur.json'))
W=heur['witness']; B=set(W); bad=sum(1 for u in W for w in W if w>u and w in adj[u]); out['lower14_witness_indices']=W; out['lower14_size']=len(set(W)); out['lower14_conflicts']=bad; out['lower14_independent']=bad==0 and len(set(W))==14
# also deg68_result witness
r=json.load(open(RUNS/'phase13/pod_l_lower/members/c7-l-w4/outputs/deg68_result.json')); W2=r['witness']; bad2=sum(1 for u in W2 for w in W2 if w>u and w in adj[u]); out['deg68_milp_incumbent']={'status':r['status'],'size':len(set(W2)),'conflicts':bad2,'valid':bad2==0 and len(set(W2))==len(W2),'time':r['elapsed'],'witness':W2}
# own no16 feasibility MILP on allowed nonneighbors with sum_free>=15
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',300.0); h.setOptionValue('threads',8); h.setOptionValue('parallel','on'); h.setOptionValue('presolve','on'); h.setOptionValue('mip_detect_symmetry',True); h.setOptionValue('mip_rel_gap',0.0)
D=len(allowed); h.addVars(D,np.zeros(D),np.ones(D))
for i in range(D): h.changeColIntegrality(i,highspy.HighsVarType.kInteger)
for u,w in E: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,w],dtype=np.int32),np.ones(2))
h.addRow(15.0,highspy.kHighsInf,D,np.arange(D,dtype=np.int32),np.ones(D))
t=time.time(); h.run(); dt=time.time()-t; st=str(h.getModelStatus()); info=h.getInfo(); sol=h.getSolution(); hasx=bool(sol.value_valid and sol.col_value is not None)
out['own_no16_milp']={'status':st,'time':dt,'nodes':int(info.mip_node_count),'has_x':hasx,'primal_status':int(info.primal_solution_status),'dual_status':int(info.dual_solution_status)}
if hasx:
 sel=[allowed[i] for i,vv in enumerate(sol.col_value) if vv>0.5]; out['own_no16_milp']['free_selected']=len(sel); out['own_no16_milp']['total']=len(sel)+1
out['verdict']='If own_no16_milp status kInfeasible: no independent set size>=16 in Q_H rep(0,1,1,2), so alpha<=15; with verified lower14 => alpha in {14,15}. Pod L no16_0112 kInfeasible149.0s/nodes32594 matches model audit. No exact14 (deg68_feas_ge15 timed out); no alpha=14/15 claim beyond interval.'
(ROOT/'outputs'/'no16_0112_audit.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
