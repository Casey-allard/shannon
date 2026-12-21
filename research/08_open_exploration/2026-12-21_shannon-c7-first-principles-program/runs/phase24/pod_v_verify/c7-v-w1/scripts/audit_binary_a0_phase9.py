#!/usr/bin/env python3
"""Independent Phase-9 audit of Pod L binary a=0 normalized MILP infeasibility.
Own Q_H, own affine Aut(Q_H) (294), own cliques (1379), own binary orbit images,
own normalized cuts (6763), own HiGHS model:
49 binary vars; sum=22; u0=1,u1=0; all clique rows<=4; cuts sum_{i in image} u_i<=21.
If kInfeasible => no binary size-22 row-fibre patterns other than known normalized images.
WLOG: U size22 not divisible by7 => some x in U has x+v notin U for any nonzero v
(e.g. v=(0,1)); translate x to0. Own check all norm images are known binary sum22.
"""
import sys,itertools,json,time
from pathlib import Path
import numpy as np, highspy
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
sys.path.insert(0,str(ROOT))
from shannon_calib.quotient import build_QH
V=[(a,b) for a in range(7) for b in range(7)]; idx={v:i for i,v in enumerate(V)}
G=build_QH((1,2,3)); S0={V[i] for i in G.neighbors(0)}
# own cliques
adj=[0]*49
for i in range(49):
 for j in G.neighbors(i): adj[i]|=1<<j
CLQ=[]
def bk(R,P,X):
 if P==0 and X==0: CLQ.append(R); return
 PX=P|X; u=(PX&-PX).bit_length()-1 if PX else -1; cand=P&~adj[u] if u>=0 else P
 while cand:
  vb=cand&-cand; cand^=vb; v=vb.bit_length()-1; bk(R|vb,P&adj[v],X&adj[v]); P&=~vb; X|=vb
bk(0,(1<<49)-1,0)
CLQ_LIST=[[i for i in range(49) if (c>>i)&1] for c in CLQ]
# own group: linear maps preserving S0, affine translations
mats=[(a,b,c,d) for a,b,c,d in itertools.product(range(7),repeat=4) if (a*d-b*c)%7 and all(((a*x+b*y)%7,(c*x+d*y)%7) in S0 for x,y in S0)]
edges=set()
for i in range(49):
 for j in G.neighbors(i): edges.add((V[i],V[j]))
def apply(M,t,v):
 a,b,c,d=M; return ((a*v[0]+b*v[1]+t[0])%7,(c*v[0]+d*v[1]+t[1])%7)
perms=[]
for M in mats:
 for t in itertools.product(range(7),repeat=2):
  per=[idx[apply(M,t,v)] for v in V]
  if all((V[per[idx[u]]],V[per[idx[v]]]) in edges for u,v in edges): perms.append(per)
known=json.load(open(RUNS/'phase9/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'))
binary=[m for m in known['reps'] if all(x in (0,1) for x in m) and sum(m)==22]
norm=set()
for m in binary:
 for p in perms:
  inv=[0]*49
  for i,j in enumerate(p): inv[j]=i
  im=tuple(m[inv[i]] for i in range(49))
  if im[0]==1 and im[1]==0: norm.add(im)
print('own setup: cliques',len(CLQ_LIST),'linear stabs',len(mats),'perms',len(perms),'binary reps',len(binary),'norm cuts',len(norm),flush=True)
# model
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',600.0); h.setOptionValue('threads',8); h.setOptionValue('parallel','on'); h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('mip_heuristic_effort',0.0); h.setOptionValue('mip_detect_symmetry',True); h.setOptionValue('presolve','on')
h.addVars(49,np.zeros(49),np.ones(49))
for i in range(49): h.changeColIntegrality(i,highspy.HighsVarType.kInteger)
h.changeColBounds(0,1.0,1.0); h.changeColBounds(1,0.0,0.0)
for C in CLQ_LIST:
 h.addRow(-highspy.kHighsInf,4.0,len(C),np.array(C,dtype=np.int32),np.ones(len(C)))
h.addRow(22.0,22.0,49,np.arange(49,dtype=np.int32),np.ones(49))
for im in norm:
 ind=[i for i,x in enumerate(im) if x==1]
 h.addRow(-highspy.kHighsInf,21.0,len(ind),np.array(ind,dtype=np.int32),np.ones(len(ind)))
print('model rows',h.getNumRow(),'cols',h.getNumCol(),flush=True)
t0=time.time(); h.run(); dt=time.time()-t0; info=h.getInfo(); sol=h.getSolution(); st=str(h.getModelStatus()); hasx=bool(sol.value_valid and sol.col_value is not None)
res={'status':st,'time':dt,'nodes':int(info.mip_node_count),'primal_status':int(info.primal_solution_status),'dual_status':int(info.dual_solution_status),'has_x':hasx,'cliques':len(CLQ_LIST),'linear_stabs':len(mats),'aut_order':len(perms),'binary_reps':len(binary),'cuts':len(norm),'own_checks':{'normalized_count_6763':len(norm)==6763,'all_cuts_binary_sum22':all(sum(im)==22 and set(im)<={0,1} for im in norm)}}
if hasx:
 x=[int(round(v)) for v in sol.col_value]; res['m']=x
 res['valid_unknown']=sum(x)==22 and x[0]==1 and x[1]==0 and all(sum(x[i] for i in C)<=4 for C in CLQ_LIST) and tuple(x) not in norm
print('RESULT',res,flush=True)
(ROOT/'outputs'/'binary_a0_independent_result.json').write_text(json.dumps(res,indent=2)+'\n')
