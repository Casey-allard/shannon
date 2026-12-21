#!/usr/bin/env python3
"""Feasibility of a size>=15 independent set in deg68 Q_H (x0=1 + >=14 allowed).
Infeasible => alpha<=14 => alpha=14; feasible => returns verified 15-set => alpha=15
(given upper15 from deg68 MILP dual bound -14)."""
import itertools,json,time,sys
from pathlib import Path
import highspy,numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
P=7; rep=(0,1,1,2); D=[v for v in itertools.product((6,0,1),repeat=4) if any(v)]
def build(rep):
 H=[tuple((k*x)%P for x in rep) for k in range(7)]
 def crep(v): return min(tuple((v[i]+h[i])%P for i in range(4)) for h in H)
 V=sorted({crep(v) for v in itertools.product(range(P),repeat=4)}); idx={v:i for i,v in enumerate(V)}
 adj=[0]*343
 for i,v in enumerate(V):
  for s in D:
   k=idx[crep(tuple((v[j]+s[j])%P for j in range(4)))]
   if k!=i: adj[i]|=1<<k
 return adj
t0=time.time(); adj=build(rep); allowed=[0]+[v for v in range(1,343) if not ((adj[0]>>v)&1)]; amap={v:i for i,v in enumerate(allowed)}; n=len(allowed)
edges=[(u,v) for u in range(n) for v in range(u+1,n) if (adj[allowed[u]]>>allowed[v])&1]
print('n',n,'edges',len(edges),flush=True)
h=highspy.Highs();h.setOptionValue('output_flag',True);h.setOptionValue('log_to_console',True);h.setOptionValue('threads',int(sys.argv[2]) if len(sys.argv)>2 else 8);h.setOptionValue('mip_rel_gap',0.0);h.setOptionValue('time_limit',float(sys.argv[1]) if len(sys.argv)>1 else 180.0);h.setOptionValue('mip_detect_symmetry',True)
for j,v in enumerate(allowed):
 lb=1.0 if v==0 else 0.0
 h.addVariable(lb=lb,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
for u,v in edges: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,v],dtype=np.int32),np.ones(2))
# require at least 14 of the non-fixed allowed vertices => total >=15
others=[j for j,v in enumerate(allowed) if v!=0]
h.addRow(14.0,highspy.kHighsInf,len(others),np.array(others,dtype=np.int32),np.ones(len(others)))
h.run();st=str(h.getModelStatus());vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
S=sorted(allowed[j] for j,x in enumerate(vals) if x>0.5) if vals is not None else []
valid=bool(S) and len(S)>=15 and all(not ((adj[u]>>v)&1) for i,u in enumerate(S) for v in S[i+1:])
rec={'name':'deg68_feas_ge15','status':st,'witness':S,'size':len(S),'witness_valid':valid,'elapsed':round(time.time()-t0,1)}
print('RESULT',json.dumps({k:rec[k] for k in ['name','status','size','witness_valid','elapsed']}),flush=True)
(OUT/'deg68_feas_ge15.json').write_text(json.dumps(rec,indent=1)+'\n')
