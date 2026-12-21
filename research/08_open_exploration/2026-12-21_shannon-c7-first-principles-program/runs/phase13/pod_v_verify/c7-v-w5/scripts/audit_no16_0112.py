#!/usr/bin/env python3
"""Independent rebuild+rerun of w1 no16 feasible MILP for H=(0,1,1,2) deg68.
Also independently verify an available 14-set witness for this graph (if found in w5 p13_search.json)."""
import itertools,json,time,os,sys
import numpy as np, highspy
P=7; H=(0,1,1,2); D4=[v for v in itertools.product((-1,0,1),repeat=4) if any(v)]
piv=next(i for i,x in enumerate(H) if x%7); inv=pow(H[piv],-1,7); others=[i for i in range(4) if i!=piv]
def pi(x):
 c=x[piv]*inv%7; return tuple((x[k]-c*H[k])%7 for k in others)
def build():
 S=sorted({pi(d) for d in D4}); V=list(itertools.product(range(P),repeat=3)); idx={x:i for i,x in enumerate(V)}
 adj=[set() for _ in V]
 for i,x in enumerate(V):
  for s in S:
   y=tuple((x[k]+s[k])%P for k in range(3)); j=idx[y]
   if j!=i: adj[i].add(j)
 return S,V,adj
S,V,adj=build()
print('H',H,'S_size/degree',len(S),'symmetric_edges?',all(i in adj[j] for i in range(343) for j in adj[i]),'regular?',all(len(a)==len(adj[0]) for a in adj),flush=True)
nbr0=adj[0]; allowed=[i for i in range(1,343) if i not in nbr0]; pos={v:k for k,v in enumerate(allowed)}; D=len(allowed)
E=[]
for u in allowed:
 for w in adj[u]:
  if w in pos and w>u: E.append((pos[u],pos[w]))
print('allowed/nonneighbors0',D,'edges_in',len(E),'expected274/8094',D==274 and len(E)==8094,flush=True)
# verify a 14-set witness from w5 p13_search.json if present
wp='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase13/pod_l_lower/members/c7-l-w5/outputs/p13_search.json'
low=None
if os.path.exists(wp):
 d=json.load(open(wp));
 for g in d.get('graphs',[]):
  if list(g.get('H',[]))==list(H):
   w=g.get('witness_Z7_3') or g.get('witness'); 
   if w is not None:
    pts=[tuple(x) for x in w]; idxs=[V.index(x) for x in pts]; ok=all(not (idxs[j] in adj[idxs[i]]) for i in range(len(idxs)) for j in range(i+1,len(idxs)))
    print('w5 witness for0112 len',len(idxs),'independent?',ok)
    if ok and len(idxs)>0: low=idxs
# model
h=highspy.Highs(); h.setOptionValue('output_flag',True); h.setOptionValue('log_to_console',True)
h.setOptionValue('time_limit',400.0); h.setOptionValue('threads',8); h.setOptionValue('parallel','on'); h.setOptionValue('presolve','on'); h.setOptionValue('mip_detect_symmetry',True); h.setOptionValue('mip_rel_gap',0.0)
h.addVars(D,np.zeros(D),np.ones(D))
for i in range(D): h.changeColIntegrality(i,highspy.HighsVarType.kInteger)
for u,w in E: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,w],dtype=np.int32),np.ones(2))
h.addRow(15.0,highspy.kHighsInf,D,np.arange(D,dtype=np.int32),np.ones(D))
print('model rows',h.getNumRow(),'cols',h.getNumCol(),flush=True)
t0=time.time(); h.run(); dt=time.time()-t0; st=str(h.getModelStatus()); info=h.getInfo(); sol=h.getSolution(); hasx=bool(sol.value_valid and sol.col_value is not None)
print('STATUS',st,'time',round(dt,2),'nodes',info.mip_node_count,'hasx',hasx,'primal',info.primal_solution_status,'dual',info.dual_solution_status,flush=True)
out={'rep':list(H),'degree':len(S),'allowed':D,'edges_in':len(E),'status':st,'time':dt,'nodes':int(info.mip_node_count),'has_x':hasx,'primal_status':int(info.primal_solution_status),'dual_status':int(info.dual_solution_status),'w5_witness_len':None if low is None else len(low)}
if hasx:
 sel=[allowed[i] for i in range(D) if sol.col_value[i]>0.5]; out['free_set']=sel; out['total']=1+len(sel); print('FEAS total',out['total'],flush=True)
json.dump(out,open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'outputs','audit_no16_0112.json'),'w'),indent=1)
print('RESULT',json.dumps(out),flush=True)
