#!/usr/bin/env python3
"""deg68 exact alpha with triangle clique inequalities added (all triangles in allowed graph)."""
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
# allowed adjacency masks on local indices
am=[0]*n
for j,v in enumerate(allowed):
 m=adj[v]; row=0
 for k,u in enumerate(allowed):
  if (m>>u)&1: row|=1<<k
 am[j]=row
edges=[]; tris=[]
for a in range(n):
 ma=am[a]
 for b in range(a+1,n):
  if (ma>>b)&1:
   edges.append((a,b))
   common=ma & am[b]
   # local indices >b
   cc=common >> (b+1)
   while cc:
    lb=cc&-cc; kk=lb.bit_length()-1+b+1; cc^=lb; tris.append((a,b,kk))
print('n',n,'edges',len(edges),'triangles',len(tris),'build',round(time.time()-t0,1),flush=True)
h=highspy.Highs();h.setOptionValue('output_flag',True);h.setOptionValue('log_to_console',True);h.setOptionValue('threads',8);h.setOptionValue('mip_rel_gap',0.0);h.setOptionValue('time_limit',float(sys.argv[1]) if len(sys.argv)>1 else 120.0);h.setOptionValue('mip_detect_symmetry',True)
for j,v in enumerate(allowed):
 lb=1.0 if v==0 else 0.0
 h.addVariable(lb=lb,ub=1.0,obj=(-1.0 if v!=0 else 0.0),type=highspy.HighsVarType.kInteger)
for u,v in edges: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,v],dtype=np.int32),np.ones(2))
for a,b,c in tris: h.addRow(-highspy.kHighsInf,1.0,3,np.array([a,b,c],dtype=np.int32),np.ones(3))
print('model built rows',h.getNumRow(),'time',round(time.time()-t0,1),flush=True)
h.run();st=str(h.getModelStatus());vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
S=sorted(allowed[j] for j,x in enumerate(vals) if x>0.5) if vals is not None else []
valid=bool(S) and all(not ((adj[u]>>v)&1) for i,u in enumerate(S) for v in S[i+1:])
rec={'name':'deg68_tri','rep':list(rep),'degree':adj[0].bit_count(),'allowed':n,'edges':len(edges),'triangles':len(tris),'status':st,'alpha_incumbent':len(S) if S else None,'witness':S,'witness_valid':valid,'elapsed':round(time.time()-t0,1)}
print('RESULT',json.dumps({k:rec[k] for k in ['name','allowed','edges','triangles','status','alpha_incumbent','witness_valid','elapsed']}),flush=True)
(OUT/'deg68_tri_result.json').write_text(json.dumps(rec,indent=1)+'\n')
