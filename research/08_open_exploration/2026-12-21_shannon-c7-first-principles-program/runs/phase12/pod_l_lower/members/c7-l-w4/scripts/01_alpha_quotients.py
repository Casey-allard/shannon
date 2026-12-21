#!/usr/bin/env python3
"""Independently build Q_H = C7^strong-product^4 / H for independent line reps
(cosets of H in F7^4, adjacency differences in image of D4={0,+-1}^4\\0),
then compute exact alpha via HiGHS binary MILP and verify each witness set
(pairwise 0 conflicts / independent in graph)."""
import itertools,json,time,sys
from pathlib import Path
import highspy,numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
P=7
REPS=[(0,0,1,2),(0,1,1,2),(0,1,1,3),(0,1,2,3),(1,1,1,2),(1,1,1,3),(1,1,2,2),(1,1,2,3)]
D=[v for v in itertools.product((6,0,1),repeat=4) if any(v)]
def build(rep):
 H=[tuple((k*x)%P for x in rep) for k in range(7)]
 def crep(v): return min(tuple((v[i]+h[i])%P for i in range(4)) for h in H)
 V=sorted({crep(v) for v in itertools.product(range(P),repeat=4)}); idx={v:i for i,v in enumerate(V)}
 adj=[set() for _ in range(343)]
 for i,v in enumerate(V):
  for s in D:
   w=crep(tuple((v[j]+s[j])%P for j in range(4))); k=idx[w]
   if k!=i: adj[i].add(k)
 assert all(len(adj[i])==len(adj[0]) for i in range(343))
 return V,idx,adj

def solve_type(ti,rep,tlim):
 t0=time.time(); V,idx,adj=build(rep)
 # Translation symmetry: any maximum IS can be translated to contain vertex0.
 # Fix x0=1; its neighbors forced0; restrict MILP to allowed = {0} U nonneighbors(0).
 allowed=[0]+[v for v in range(1,343) if v not in adj[0]]
 amap={v:i for i,v in enumerate(allowed)}
 edges=[(amap[u],amap[v]) for u in allowed for v in adj[u] if v in amap and u<v]
 h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',8);h.setOptionValue('mip_rel_gap',0.0);h.setOptionValue('time_limit',float(tlim))
 for j,v in enumerate(allowed):
  lb=1.0 if v==0 else 0.0
  h.addVariable(lb=lb,ub=1.0,obj=(-1.0 if v!=0 else 0.0),type=highspy.HighsVarType.kInteger)
 for u,v in edges: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,v],dtype=np.int32),np.ones(2))
 h.run(); st=str(h.getModelStatus()); vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
 S=[]
 if vals is not None:
  S=sorted(allowed[j] for j,x in enumerate(vals) if x>0.5)
 # verify independent every pair (worst-case O(n2) small)
 valid=False
 if S:
  ss=set(S); valid=all(v not in adj[u] for u in S for v in S if v!=u) and len(set(S))==len(S)
 # also check graph adjacency set for all pairs
 if S: valid=all(not (v in adj[u]) for i,u in enumerate(S) for v in S[i+1:])
 rec={'type':ti,'rep':list(rep),'degree':len(adj[0]),'edges':len(edges),'allowed':len(allowed),'status':st,'alpha':len(S) if S else None,'witness':S,'witness_valid':valid,
      'upper_obj':-h.getObjectiveValue() if vals is not None and -h.getObjectiveValue()>0 else None,'elapsed':round(time.time()-t0,1)}
 print(json.dumps({k:rec[k] for k in ['type','rep','degree','edges','status','alpha','witness_valid','elapsed']}),flush=True)
 return rec
if __name__=='__main__':
 tlim=float(sys.argv[1]) if len(sys.argv)>1 else 30.0
 # optional type indices args after
 idxs=[int(x) for x in sys.argv[2:]] if len(sys.argv)>2 else list(range(8))
 out=[]
 for ti in idxs:
  rec=solve_type(ti,REPS[ti],tlim); out.append(rec)
  (OUT/f'alpha_type{ti}.json').write_text(json.dumps(rec,indent=1)+'\n')
 (OUT/'alpha_all.json').write_text(json.dumps(out,indent=1)+'\n')
