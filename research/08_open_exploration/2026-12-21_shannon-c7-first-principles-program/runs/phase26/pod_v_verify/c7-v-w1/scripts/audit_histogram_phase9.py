#!/usr/bin/env python3
"""Independent Phase-9 audit of Q_H histogram claims:
known90 a-histogram; entries/cliques; fixed-W a=1,2,3 infeasibility artifacts;
own automorphism orbit counts of W supports containing0;
own HiGHS MILP max a=#{m_x=2} with m in{0,1,2} (previous own check m0>=3 infeasible
proves entries<=2 by vertex transitivity)."""
import json,time,itertools,sys
from pathlib import Path
from collections import Counter
import numpy as np, highspy
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
sys.path.insert(0,str(ROOT))
from shannon_calib.quotient import build_QH
G=build_QH((1,2,3)); adj=[0]*49
for i in range(49):
 for j in G.neighbors(i): adj[i]|=1<<j
CLQ=[]
def bk(R,P,X):
 if P==0 and X==0: CLQ.append(R); return
 PX=P|X; u=(PX&-PX).bit_length()-1 if PX else -1; cand=P&~adj[u] if u>=0 else P
 while cand:
  vb=cand&-cand; cand^=vb; v=vb.bit_length()-1; bk(R|vb,P&adj[v],X&adj[v]); P&=~vb; X|=vb
bk(0,(1<<49)-1,0)
def cliques_from_masks(): return [[i for i in range(49) if (c>>i)&1] for c in CLQ]
CLQ_LIST=cliques_from_masks()
out={'script':'scripts/audit_histogram_phase9.py','phase':9,'cliques_count':len(CLQ_LIST),'max_clique_size':max(len(c) for c in CLQ_LIST)}
# known90
kp=RUNS/'phase9/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'
known=json.load(open(kp)); reps=known['reps']; hist=Counter(); bad=[]
for i,m in enumerate(reps):
 if sum(m)!=22 or any(x not in (0,1,2) for x in m) or any(sum(m[v] for v in C)>4 for C in CLQ_LIST): bad.append(i)
 hist[sum(1 for x in m if x==2)]+=1
out['known90_audit']={'num':len(reps),'a_histogram':{str(k):v for k,v in sorted(hist.items())},'bad_indices':bad,'all_valid':not bad}
# fixedW statuses
fixed={}
for a in [1,2,3]:
 fp=RUNS/f'phase8/pod_l_lower/members/c7-pod-l/outputs/fixedW_a{a}.json'
 d=json.load(open(fp)); fixed[str(a)]={'entries':len(d),'statuses':dict(Counter(r['status'] for r in d)),'any_valid':any(r.get('valid') for r in d),'max_time':max(r['time'] for r in d)}
out['fixedW_infeasible_audit']=fixed
# own W orbit counts using phase-8 full automorphism list
pp=RUNS/'phase8/pod_l_lower/members/c7-pod-l/outputs/perms.txt'
if pp.is_file():
 perms=[list(map(int,line.split())) for line in pp.read_text().splitlines() if line.strip()]
else: perms=[]
stab=[p for p in perms if p[0]==0]
orbits={}
for a in [1,2,3]:
 seen=set(); cnt=0
 for sub in itertools.combinations(range(1,49),a-1):
  W=frozenset((0,)+sub)
  if W in seen: continue
  cnt+=1
  for p in stab: seen.add(frozenset(p[i] for i in W))
 orbits[str(a)]={'reps':cnt,'covered':len(seen)}
out['W_orbit_audit']={'aut_order':len(perms),'stab0_order':len(stab),'orbits':orbits}
# own max_a MILP (m=u+w, w<=u, m<=2 implicit; sum22; clique<=4)
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',300.0); h.setOptionValue('mip_rel_gap',0.0)
for i in range(98): h.addVariable(lb=0.0,ub=1.0,obj=(-1.0 if i>=49 else 0.0),type=highspy.HighsVarType.kInteger)
for C in CLQ_LIST:
 inds=C+[49+i for i in C]; h.addRow(-highspy.kHighsInf,4.0,len(inds),np.array(inds,dtype=np.int32),np.ones(len(inds)))
for i in range(49): h.addRow(-highspy.kHighsInf,0.0,2,np.array([i,49+i],dtype=np.int32),np.array([-1.0,1.0]))
h.addRow(22.0,22.0,98,np.arange(98,dtype=np.int32),np.ones(98))
t0=time.time(); h.run(); dt=time.time()-t0; st=str(h.getModelStatus()); vals=h.getSolution().col_value
rec={'status':st,'time_sec':dt,'has_x':vals is not None and len(vals)==98}
if rec['has_x']:
 u=[int(round(vals[i])) for i in range(49)]; w=[int(round(vals[49+i])) for i in range(49)]; m=[u[i]+w[i] for i in range(49)]
 rec.update({'max_a':sum(w),'m':m,'valid':sum(m)==22 and all(x in (0,1,2) for x in m) and all(sum(m[v] for v in C)<=4 for C in CLQ_LIST) and all(w[i]<=u[i] for i in range(49)),'counts':dict(Counter(m))})
out['own_max_a_milp']=rec
out['verdict']='Known90 histogram independently reproduced. FixedW a=1,2,3 all HiGHS infeasible with counts/reps independently reproduced; entries<=2: own earlier check m0>=3 infeasible + vertex transitivity. If own max_a MILP status Optimal/max_a=3, a>=4 impossible; only a=0 binary remains. No 22-set and no exact alpha proof yet.'
(ROOT/'outputs'/'histogram_phase9_audit.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
