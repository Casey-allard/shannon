#!/usr/bin/env python3
"""Highspy incremental enumeration from all90 union orbits using random objectives to find new feasible orbits; completed only on Infeasible."""
import importlib.util, json, time, itertools
from collections import deque
from pathlib import Path
import highspy, numpy as np
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/'outputs'; OUT.mkdir(exist_ok=True)
ROOT=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
spec=importlib.util.spec_from_file_location('p5audit',ROOT/'runs/phase5/pod_l_lower/members/c7-l-w4/scripts/01_phase5_audit.py'); pa=importlib.util.module_from_spec(spec); spec.loader.exec_module(pa)
PERMS=pa.PERMS; CLQ=pa.CLQ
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
t0=time.time(); data=json.load(open(ROOT/'runs/phase7/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'))
reps={}
for m in data['reps']:
 if len(m)==49 and sum(m)==22 and max(m)<=2: reps[canon(m)]=list(m)
print('loaded',len(reps),flush=True)
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('mip_rel_gap',0.0)
for i in range(98): h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
for C in CLQ:
 inds=C+[49+i for i in C]; h.addRow(-highspy.kHighsInf,4.0,len(inds),np.array(inds,dtype=np.int32),np.ones(len(inds)))
for i in range(49): h.addRow(-highspy.kHighsInf,0.0,2,np.array([i,49+i],dtype=np.int32),np.array([-1.0,1.0]))
h.addRow(22.0,22.0,98,np.arange(98,dtype=np.int32),np.ones(98)); h.changeColBounds(0,1.0,1.0)
ncuts=0
for m in reps.values():
 for row,ub in cuts_for(m): h.addRow(-highspy.kHighsInf,float(ub),98,np.arange(98,dtype=np.int32),row); ncuts+=1
print('model built cuts',ncuts,'time',round(time.time()-t0,1),flush=True)
progress={'completed':False,'known_orbits':len(reps),'cuts':ncuts,'new_orbits':[],'all_lifts_false':True,'final_status':None}
rng=np.random.default_rng(987654); trials=0; miss=0; budget=1200.0
while time.time()-t0<budget:
 trials+=1; c=rng.normal(size=98)
 for i in range(98): h.changeColCost(i,float(c[i]))
 h.setOptionValue('time_limit',60.0); h.run(); st=str(h.getModelStatus())
 print('trial',trials,'status',st,'elapsed',round(time.time()-t0,1),'orbits',len(reps),'cuts',ncuts,flush=True)
 if 'Infeasible' in st:
  progress['completed']=True; progress['final_status']=st; break
 vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
 if vals is None or len(vals)!=98:
  miss+=1; progress['final_status']=st; print(' no primal; miss',miss,flush=True); continue
 u=[int(round(vals[i])) for i in range(49)]; w=[int(round(vals[49+i])) for i in range(49)]; m=[u[i]+w[i] for i in range(49)]
 if sum(m)!=22 or max(m)>2 or min(m)<0 or any(v not in (0,1,2) for v in m):
  miss+=1; progress['final_status']=st; print(' invalid/zero primal sum',sum(m),'max',max(m),'miss',miss,flush=True); continue
 key=canon(tuple(m))
 if key in reps:
  print('WARNING returned known orbit',flush=True); progress['note']='known returned'; break
 ex,nodes=pa.lift_feasible(m)
 reps[key]=m; rec={'m':m,'exists':ex,'nodes':nodes,'counts':{str(k):m.count(k) for k in sorted(set(m))}}
 progress['new_orbits'].append(rec); progress['known_orbits']=len(reps); progress['all_lifts_false']=progress['all_lifts_false'] and (ex is False)
 if ex is True:
  progress['completed']=True; progress['final_status']='SAT_LIFT_FOUND'; (OUT/'M22_FOUND.json').write_text(json.dumps(rec,indent=2)); print('SAT LIFT FOUND',m,flush=True); break
 for row,ub in cuts_for(m): h.addRow(-highspy.kHighsInf,float(ub),98,np.arange(98,dtype=np.int32),row); ncuts+=1
 progress['cuts']=ncuts
 print('NEW orbit total',len(reps),'m',m,'nodes',nodes,'cuts',ncuts,'elapsed',round(time.time()-t0,1),flush=True)
 (OUT/'progress_random.json').write_text(json.dumps({**progress,'reps':list(reps.values())},indent=2))
else:
 progress['final_status']='BUDGET'
(OUT/'final_random.json').write_text(json.dumps({**progress,'num_orbits':len(reps),'elapsed':round(time.time()-t0,1),'trials':trials},indent=2))
(OUT/'progress_random.json').write_text(json.dumps({**progress,'reps':list(reps.values()),'elapsed':round(time.time()-t0,1)},indent=2))
print('END completed',progress.get('completed'),'orbits',len(reps),'new',len(progress['new_orbits']),'status',progress.get('final_status'),'time',round(time.time()-t0,1),flush=True)
