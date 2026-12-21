#!/usr/bin/env python3
"""Independent MILP check alpha(Q_H) for non-tight rep (0,0,1,2): claimed exact10."""
import itertools,json,os,time
import numpy as np, highspy
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); P=7
D4=[x for x in itertools.product((-1,0,1),repeat=4) if any(x)]
v=(0,0,1,2); k=next(i for i,x in enumerate(v) if x); inv=pow(v[k],-1,P); inds=[i for i in range(4) if i!=k]
def pi(x): return tuple((x[i]-x[k]*v[i]*inv)%P for i in inds)
S=sorted({pi(tuple(d)) for d in D4}); V=list(itertools.product(range(7),repeat=3)); idx={x:i for i,x in enumerate(V)}
edges=set()
for i,x in enumerate(V):
 for s in S:
  j=idx[tuple((x[t]+s[t])%P for t in range(3))]
  if j!=i: edges.add((min(i,j),max(i,j)))
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',60.0); h.setOptionValue('mip_rel_gap',0.0); h.setOptionValue('threads',8)
for i in range(len(V)): h.addVariable(lb=0.0,ub=1.0,obj=-1.0,type=highspy.HighsVarType.kInteger)
for i,j in edges: h.addRow(0.0,1.0,2,np.array([i,j],dtype=np.int32),np.array([1.0,1.0]))
t0=time.time(); h.run(); dt=time.time()-t0; st=str(h.getModelStatus()); info=h.getInfo(); sol=h.getSolution(); vals=sol.col_value if sol.col_value is not None else None
chosen=[i for i in range(len(V)) if vals is not None and vals[i]>0.5]
valid=vals is not None and all((min(i,j),max(i,j)) not in edges for i,j in itertools.combinations(chosen,2))
out={'rep':list(v),'degree':len(S),'edges':len(edges),'status':st,'alpha':len(chosen) if vals is not None else None,'witness_valid':bool(valid),'time_sec':dt,'nodes':int(info.mip_node_count),'witness':chosen}
json.dump(out,open(os.path.join(OUT,'audit_m4_alpha.json'),'w'),indent=1); print(out)
