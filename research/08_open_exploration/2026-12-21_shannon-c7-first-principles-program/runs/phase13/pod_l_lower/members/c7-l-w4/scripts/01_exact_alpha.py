#!/usr/bin/env python3
"""Phase-13 exact alpha for two theta-tight quotient Q_H types, no alpha(C7^4)
assumption: H=(0,1,1,2) deg68 and H=(0,1,1,3) deg74.
Build Q_H on cosets F7^4/H, adjacency D4={0,+-1}^4\\0 modulo H; fix vertex0=1
by transitivity, exclude its neighbors; HiGHS binary MIS MILP (long, threads).
"""
import itertools,json,time,sys
from pathlib import Path
import highspy,numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
P=7
REPS={'deg68':(0,1,1,2),'deg74':(0,1,1,3)}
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
 assert all(len(a)==len(adj[0]) for a in adj)
 return V,idx,adj
def main():
 name=sys.argv[1]; tlim=float(sys.argv[2]); threads=int(sys.argv[3]) if len(sys.argv)>3 else 8
 rep=REPS[name]; t0=time.time(); V,idx,adj=build(rep)
 allowed=[0]+[v for v in range(1,343) if v not in adj[0]]
 amap={v:i for i,v in enumerate(allowed)}
 edges=[(amap[u],amap[v]) for u in allowed for v in adj[u] if v in amap and u<v]
 # count triangles in allowed induced graph for possible clique cuts
 tri=0
 for i,u in enumerate(allowed):
  au=adj[u]
  for j in range(i+1,len(allowed)):
   v=allowed[j]
   if v in au:
    common=au & adj[v]
    for w in allowed[j+1:]:
     if w in common: tri+=1
 print(name,'rep',rep,'degree',len(adj[0]),'allowed',len(allowed),'edges_allowed',len(edges),'triangles_allowed',tri,flush=True)
 h=highspy.Highs();h.setOptionValue('output_flag',True);h.setOptionValue('log_to_console',True);h.setOptionValue('threads',threads);h.setOptionValue('mip_rel_gap',0.0);h.setOptionValue('time_limit',float(tlim));h.setOptionValue('mip_detect_symmetry',True)
 # x0 fixed1; other allowed vars0/1. Objective maximize number of other chosen => total 1+sum
 for j,v in enumerate(allowed):
  lb=1.0 if v==0 else 0.0
  h.addVariable(lb=lb,ub=1.0,obj=(-1.0 if v!=0 else 0.0),type=highspy.HighsVarType.kInteger)
 for u,v in edges: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,v],dtype=np.int32),np.ones(2))
 h.run();st=str(h.getModelStatus());vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
 S=sorted(allowed[j] for j,x in enumerate(vals) if x>0.5) if vals is not None else []
 valid=bool(S) and all(not (v in adj[u]) for i,u in enumerate(S) for v in S[i+1:]) and len(set(S))==len(S)
 rec={'name':name,'rep':list(rep),'degree':len(adj[0]),'allowed':len(allowed),'status':st,'alpha_incumbent':len(S) if S else None,'witness':S,'witness_valid':valid,'elapsed':round(time.time()-t0,1),'time_limit':tlim,'threads':threads,'triangles_allowed':tri}
 print('RESULT',json.dumps({k:rec[k] for k in ['name','degree','allowed','status','alpha_incumbent','witness_valid','elapsed','triangles_allowed']}),flush=True)
 (OUT/f'{name}_result.json').write_text(json.dumps(rec,indent=1)+'\n')
if __name__=='__main__': main()
