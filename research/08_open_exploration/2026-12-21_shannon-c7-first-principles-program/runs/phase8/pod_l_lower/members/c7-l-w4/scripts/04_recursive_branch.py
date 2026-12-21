#!/usr/bin/env python3
"""Recursive variable-branching refutation: persistent HiGHS model with all
known90 m0=1 cuts; branch on m_v values when node solve times out; prune on
infeasible; report any feasible new orbit. m0=1 fixed."""
import importlib.util,json,sys,time
from pathlib import Path
import highspy,numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; RUNS=HERE.parents[4]
spec=importlib.util.spec_from_file_location('p5',RUNS/'phase5/pod_l_lower/members/c7-l-w4/scripts/01_phase5_audit.py')
pa=importlib.util.module_from_spec(spec); spec.loader.exec_module(pa); PERMS=pa.PERMS; CLQ=pa.CLQ
reps=json.loads((RUNS/'phase7/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json').read_text())['reps']
def canon(m):
 best=None
 for p in PERMS:
  img=[0]*49
  for i,x in enumerate(m):
   if x: img[p[i]]=x
  t=tuple(img)
  if best is None or t<best: best=t
 return best
known={canon(tuple(m)) for m in reps}
def cuts(m):
 u=[1 if x>=1 else 0 for x in m]; w=[1 if x>=2 else 0 for x in m]; seen=set()
 for p in PERMS:
  uu=[0]*49;ww=[0]*49
  for i in range(49):
   if u[i]: uu[p[i]]=1
   if w[i]: ww[p[i]]=1
  if uu[0] and not ww[0]: seen.add((tuple(uu),tuple(ww)))
 rows=[]
 for uu,ww in seen:
  row=np.zeros(98);ones=0
  for i in range(49):
   row[i]=1.0 if uu[i] else -1.0; row[49+i]=1.0 if ww[i] else -1.0; ones+=uu[i]+ww[i]
  rows.append((row,ones-1))
 return rows
t0=time.time(); h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('mip_rel_gap',0.0);h.setOptionValue('threads',8)
for i in range(98): h.addVariable(lb=0,ub=1,obj=0.0,type=highspy.HighsVarType.kInteger)
for C in CLQ:
 inds=C+[49+i for i in C]; h.addRow(-highspy.kHighsInf,4.0,len(inds),np.array(inds,dtype=np.int32),np.ones(len(inds)))
for i in range(49): h.addRow(-highspy.kHighsInf,0.0,2,np.array([i,49+i],dtype=np.int32),np.array([-1.0,1.0]))
h.addRow(22.0,22.0,98,np.arange(98,dtype=np.int32),np.ones(98))
h.changeColBounds(0,1.0,1.0); h.changeColBounds(49,0.0,0.0)
nc=0
for m in reps:
 for row,ub in cuts(m): h.addRow(-highspy.kHighsInf,float(ub),98,np.arange(98,dtype=np.int32),row); nc+=1
print('model built cuts',nc,flush=True)
# static variable order by co-clique score with0
score=[]
cl_by=[[] for _ in range(49)]
for i,C in enumerate(CLQ):
 for v in C: cl_by[v].append(i)
for v in range(1,49):
 s=sum(1 for cid in cl_by[v] if 0 in CLQ[cid])
 score.append((-s,v))
order=[v for _,v in sorted(score)]
print('order first',order[:12],flush=True)
stats={'infeas':0,'timeout':0,'feasible':0,'nodes':0,'maxdepth':0}
leaf_results=[]
new_found=[]

def set_bounds(v,val):
 if val==0: h.changeColBounds(v,0.0,0.0); h.changeColBounds(49+v,0.0,0.0)
 elif val==1: h.changeColBounds(v,1.0,1.0); h.changeColBounds(49+v,0.0,0.0)
 else: h.changeColBounds(v,1.0,1.0); h.changeColBounds(49+v,1.0,1.0)
def reset_bounds(v):
 h.changeColBounds(v,0.0,1.0); h.changeColBounds(49+v,0.0,1.0)

def solve_node(assign, depth, tlim):
 stats['nodes']+=1; stats['maxdepth']=max(stats['maxdepth'],depth)
 h.setOptionValue('time_limit',tlim); h.run(); st=str(h.getModelStatus())
 vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
 if 'Infeasible' in st:
  stats['infeas']+=1; return 'infeas',None
 if vals is not None:
  m=[int(round(vals[i]))+int(round(vals[49+i])) for i in range(49)]
  if sum(m)==22 and max(m)<=2:
   stats['feasible']+=1
   key=canon(tuple(m)); isnew=key not in known
   print('FEASIBLE at depth',depth,'new',isnew,'m',m,'elapsed',round(time.time()-t0,1),flush=True)
   if isnew: new_found.append(m)
   return ('new' if isnew else 'known'),m
 stats['timeout']+=1; return 'timeout',None

deadline=float(sys.argv[1]) if len(sys.argv)>1 else 120.0
tlim=float(sys.argv[2]) if len(sys.argv)>2 else 4.0
sys.setrecursionlimit(1000)
def dfs(k,assign,depth):
 if time.time()-t0>deadline: return 'aborted'
 # choose next unassigned var in static order starting k
 while k<len(order) and order[k] in assign: k+=1
 # solve current node only if depth>0 or k enough? root already known timeout; still solve first few
 r,m=solve_node(assign,depth,tlim)
 if r=='infeas': return 'infeas'
 if r=='new': return 'new'
 if r=='known': return 'timeout'  # shouldn't happen
 if r=='timeout':
  if k>=len(order): return 'timeout'
  v=order[k]
  for val in [2,1,0]:
   if time.time()-t0>deadline: return 'aborted'
   set_bounds(v,val); assign[v]=val
   rr=dfs(k+1,assign,depth+1)
   reset_bounds(v); del assign[v]
   if rr=='new': return 'new'
   if time.time()-t0>deadline: return 'aborted'
  return 'branched'
 return 'other'
assign={}
r=dfs(0,assign,0)
print('RESULT',r,'stats',stats,'new_found',len(new_found),'elapsed',round(time.time()-t0,1),flush=True)
res={'status':r,'stats':stats,'new_found':new_found,'tlim':tlim,'deadline':deadline,'elapsed':round(time.time()-t0,1)}
(OUT/'recursive_branch.json').write_text(json.dumps(res,indent=1)+'\n')
