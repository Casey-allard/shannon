#!/usr/bin/env python3
"""Continue size-22 Aut(Q)-orbit enumeration from lead canonical union of 90 orbits using highspy incremental MILP + full-orbit cuts; lift-test each new orbit (w4 MAC helper). Completion only on HiGHS status Infeasible."""
import importlib.util, json, os, time, itertools
from pathlib import Path
import highspy, numpy as np
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/'outputs'; OUT.mkdir(exist_ok=True)
ROOT=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
W4P5=ROOT/'runs/phase5/pod_l_lower/members/c7-l-w4/scripts/01_phase5_audit.py'
spec=importlib.util.spec_from_file_location('p5audit',W4P5); pa=importlib.util.module_from_spec(spec); spec.loader.exec_module(pa)
PERMS=pa.PERMS; CLQ=pa.CLQ
UNION=ROOT/'runs/phase7/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'
def canon(m):
 best=None
 for p in PERMS:
  img=[0]*49
  for i,x in enumerate(m):
   if x: img[p[i]]=x
  t=tuple(img)
  if best is None or t<best: best=t
 return best
def cuts_for(m):
 u=[1 if x>=1 else 0 for x in m]; w=[1 if x>=2 else 0 for x in m]; seen=set()
 for p in PERMS:
  uu=[0]*49; ww=[0]*49
  for i in range(49):
   if u[i]: uu[p[i]]=1
   if w[i]: ww[p[i]]=1
  if uu[0]: seen.add((tuple(uu),tuple(ww)))
 rows=[]
 for uu,ww in seen:
  row=np.zeros(98); ones=0
  for i in range(49):
   row[i]=1.0 if uu[i] else -1.0; row[49+i]=1.0 if ww[i] else -1.0; ones+=uu[i]+ww[i]
  rows.append((row,ones-1))
 return rows
t0=time.time()
data=json.load(open(UNION))
reps={}
for m in data['reps']:
 if len(m)==49 and sum(m)==22 and max(m)<=2: reps[canon(m)]=list(m)
print('known union loaded',len(reps),'expected',data.get('num_orbits'),flush=True)
# lift-test all known
known_lifts={}
for k,m in list(reps.items()):
 ex,nodes=pa.lift_feasible(m)
 known_lifts[str(k)]={'m':m,'exists':ex,'nodes':nodes}
 if ex is True:
  print('FOUND LIFT in known!',m,flush=True)
print('known lifts all false?',all(v['exists'] is False for v in known_lifts.values()),'max nodes',max(v['nodes'] for v in known_lifts.values()),'elapsed',round(time.time()-t0,1),flush=True)
progress={'completed':False,'known_orbits':len(reps),'cuts':0,'new_orbits':[],'known_lifts_all_false':all(v['exists'] is False for v in known_lifts.values()),'known_lifts_max_nodes':max(v['nodes'] for v in known_lifts.values())}
(OUT/'progress.json').write_text(json.dumps({**progress,'reps':list(reps.values())},indent=2))
# build highspy
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('mip_rel_gap',0.0)
for i in range(98): h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
for C in CLQ:
 inds=C+[49+i for i in C]
 h.addRow(-highspy.kHighsInf,4.0,len(inds),np.array(inds,dtype=np.int32),np.ones(len(inds)))
for i in range(49): h.addRow(-highspy.kHighsInf,0.0,2,np.array([i,49+i],dtype=np.int32),np.array([-1.0,1.0]))
h.addRow(22.0,22.0,98,np.arange(98,dtype=np.int32),np.ones(98))
h.changeColBounds(0,1.0,1.0)
ncuts=0
for m in reps.values():
 for row,ub in cuts_for(m):
  h.addRow(-highspy.kHighsInf,float(ub),98,np.arange(98,dtype=np.int32),row); ncuts+=1
print('initial cuts',ncuts,'model time',round(time.time()-t0,1),flush=True)
progress['cuts']=ncuts
(OUT/'progress.json').write_text(json.dumps({**progress,'reps':list(reps.values()),'known_lifts':known_lifts},indent=2))
# mapping lift test to recover 22-set if SAT
def lift_mapping(m):
 from collections import deque
 rows=[]
 for x,c in enumerate(m):
  for _ in range(int(c)): rows.append(x)
 h=len(rows); neigh=[[] for _ in range(h)]
 for i,j in itertools.combinations(range(h),2):
  if rows[i]==rows[j] or pa.ADJQ[rows[i]][rows[j]]: neigh[i].append(j); neigh[j].append(i)
 full=(1<<49)-1
 def prop(dom,queue):
  q=deque(queue)
  while q:
   i,j=q.popleft(); ndi=dom[i]
   for v in range(49):
    if dom[i]>>v&1 and (pa.ALLOW[v]&dom[j])==0: ndi&=~(1<<v)
   if ndi!=dom[i]:
    if ndi==0:return False
    dom[i]=ndi
    for k in neigh[i]:
     if k!=j:q.append((k,i))
  return True
 dom0=[full]*h; dom0[0]=1
 if not prop(dom0,[(j,0) for j in neigh[0]]):return None
 nodes=[0]
 def dfs(dom):
  nodes[0]+=1
  if nodes[0]>200000: raise RuntimeError('limit')
  best=-1;bs=100
  for i in range(h):
   c=dom[i].bit_count()
   if c==0:return None
   if c>1 and c<bs:bs=c;best=i
  if best<0:return dom[:]
  x=dom[best]
  while x:
   b=x&-x;x-=b;nd=dom[:];nd[best]=b
   if prop(nd,[(k,best) for k in neigh[best]]):
    r=dfs(nd)
    if r is not None:return r
  return None
 try: sol=dfs(dom0)
 except RuntimeError:return 'LIMIT'
 if sol is None:return None
 return [(rows[i],sol[i].bit_length()-1) for i in range(h)]
budget=900.0; new_orbits=[]
while time.time()-t0<budget:
 h.setOptionValue('time_limit',30.0)
 h.run(); st=str(h.getModelStatus())
 print('run status',st,'elapsed',round(time.time()-t0,1),'orbits',len(reps),'cuts',ncuts,flush=True)
 if 'Infeasible' in st:
  progress['completed']=True; progress['final_status']=st; break
 vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
 if vals is None or ('Optimal' not in st and 'Time limit' not in st):
  progress['final_status']=st; break
 u=[int(round(vals[i])) for i in range(49)]; w=[int(round(vals[49+i])) for i in range(49)]; m=[u[i]+w[i] for i in range(49)]
 key=canon(tuple(m))
 if key in reps:
  print('known orbit returned; adding cuts if missing?',flush=True); progress['note']='known returned'; break
 ex,nodes=pa.lift_feasible(m)
 reps[key]=m
 rec={'m':m,'exists':ex,'nodes':nodes,'counts':{str(k):m.count(k) for k in sorted(set(m))}}
 new_orbits.append(rec); progress['new_orbits']=new_orbits; progress['known_orbits']=len(reps)
 if ex is True:
  mp=lift_mapping(m); progress['SAT_lift']={'m':m,'mapping':mp}; progress['completed']=True; progress['final_status']='SAT_LIFT_FOUND'; (OUT/'M22_FOUND.json').write_text(json.dumps(progress['SAT_lift'],indent=2)); print('SAT LIFT FOUND',m,flush=True); break
 for row,ub in cuts_for(m):
  h.addRow(-highspy.kHighsInf,float(ub),98,np.arange(98,dtype=np.int32),row); ncuts+=1
 progress['cuts']=ncuts
 print('NEW orbit',len(reps),'m',m,'exists',ex,'nodes',nodes,'cuts',ncuts,'elapsed',round(time.time()-t0,1),flush=True)
 (OUT/'progress.json').write_text(json.dumps({**progress,'reps':list(reps.values())},indent=2))
else:
 progress['final_status']='BUDGET'; progress['note']='stopped by internal 900s budget'
(OUT/'final.json').write_text(json.dumps({**progress,'all_new_lifts_false':all(x['exists'] is False for x in new_orbits),'elapsed':round(time.time()-t0,1)},indent=2))
(OUT/'progress.json').write_text(json.dumps({**progress,'reps':list(reps.values())},indent=2))
print('END completed',progress.get('completed'),'known',len(reps),'new',len(new_orbits),'status',progress.get('final_status'),'time',round(time.time()-t0,1),flush=True)
