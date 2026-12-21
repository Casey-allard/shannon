#!/usr/bin/env python3
"""Exact/certified alpha of the 8 independent-line quotient graphs Q_H=C7^4/H on 343 vertices (m=4).
Line reps enumerate independent lines (no nonzero multiple in D4={-1,0,1}^4 minus {0}) classified under signed coordinate permutations (8 orbits).
Q_H: vertices F7^4/H via pi(x)=coords(k!=pivot) of x - x_pivot v; connection S_H=pi(D4 minus {0}); edges diff in S_H.
MILP: max sum x_i, x_i in{0,1}, x_u+x_v<=1 for each edge. Highs returns incumbent/witness, dual bound, status.
Outputs: outputs/alpha_quotients.json + per-type witness files; log stdout.
"""
import itertools, json, time
from pathlib import Path
import highspy, numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
p=7
D4=[x for x in itertools.product((-1,0,1),repeat=4) if any(x)]
LINE_REPS=[(1,1,2,3),(0,1,1,2),(0,1,1,3),(1,1,2,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(0,0,1,2)]
def make_graph(v):
 j=next(i for i,x in enumerate(v) if x!=0); others=[i for i in range(4) if i!=j]
 def pi(x):
  coeff=x[j]
  return tuple((x[k]-coeff*v[k])%7 for k in others)
 S=sorted({pi(d) for d in D4})
 V=list(itertools.product(range(7),repeat=3)); idx={x:i for i,x in enumerate(V)}
 edges=[]
 for i,x in enumerate(V):
  for jj in range(i+1,len(V)):
   y=V[jj]; d=tuple((y[k]-x[k])%7 for k in range(3))
   if d in set(S): edges.append((i,jj))
 return {'rep':list(v),'pivot':j,'others':others,'S':[list(s) for s in S],'degree':len(S),'V':V,'idx':idx,'edges':edges}
def solve_alpha(g,tl=120.0,fix0=True):
 V=g['V']; n=len(V); edges=g['edges']
 h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',tl); h.setOptionValue('mip_rel_gap',0.0)
 h.setOptionValue('threads', int(__import__('os').environ.get('HIGHS_THREADS','4')))
 for i in range(n): h.addVariable(lb=0.0,ub=1.0,obj=-1.0,type=highspy.HighsVarType.kInteger)
 if fix0: h.changeColBounds(0,1.0,1.0)
 for (u,w) in edges: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,w],dtype=np.int32),np.array([1.0,1.0]))
 t0=time.time(); h.run(); dt=time.time()-t0
 info=h.getInfo(); sol=h.getSolution().col_value
 inc=None; chosen=None
 if sol is not None and len(sol)==n:
  chosen=[int(round(sol[i])) for i in range(n)]
  # verify
  if sum(chosen)==22: pass
  inc=sum(chosen)
  # verify independent
  bad=sum(1 for (u,w) in edges if chosen[u]+chosen[w]>1)
  if bad>0: inc=None; chosen=None
 bestbound=getattr(info,'mip_dual_bound',None)
 # HiGHS minimizes negative objective; alpha upper = -dual bound
 ub=None if bestbound is None else -float(bestbound)
 return {'status':str(h.getModelStatus()),'n':n,'edges':len(edges),'incumbent':inc,'upper_bound':ub,'gap':float(getattr(info,'mip_gap',float('nan'))) if info else None,'time_sec':dt,'solution_indices':[g['V'][i] for i in range(n) if chosen and chosen[i]]}
def main(tl=120.0, only=None):
 import os
 out={'theta_target':'theta(C7)^4/7=17.307456172184565','line_reps':LINE_REPS,'results':[]}
 existing={}
 p=OUT/'alpha_quotients.json'
 if os.path.exists(p):
  try:
   old=json.load(open(p))
   for rec in old.get('results',[]): existing[tuple(rec.get('rep',[]))]=rec
  except Exception: pass
 reps=LINE_REPS if only is None else [LINE_REPS[i] for i in only]
 for v in reps:
  key=tuple(v)
  if key in existing and 'Optimal' in str(existing[key].get('status','')) and existing[key].get('incumbent')==existing[key].get('upper_bound'):
   out['results'].append(existing[key]); print('skip optimal',v,flush=True); continue
  g=make_graph(v); print('type',v,'degree',g['degree'],'edges',len(g['edges']),flush=True)
  rec=solve_alpha(g,tl)
  rec['rep']=list(v); rec['degree']=g['degree']; rec['edges']=len(g['edges']); rec['n']=343
  print('  status',rec['status'],'inc',rec['incumbent'],'ub',rec['upper_bound'],'gap',rec['gap'],'time',round(rec['time_sec'],1),flush=True)
  out['results']=list(existing.values())+[r for r in out['results'] if tuple(r.get('rep',[]))!=key]
  existing[key]=rec; out['results']=[existing[k] for k in existing]
  json.dump(out,open(p,'w'),indent=2)
if __name__=='__main__':
 import sys
 tl=float(sys.argv[1]) if len(sys.argv)>1 else 120.0
 only=[int(x) for x in sys.argv[2:]] if len(sys.argv)>2 else None
 main(tl,only)
