#!/usr/bin/env python3
"""Scipy MILP randomized-objective continuation from all90 union orbits (full-orbit cuts u0=1; lifts via w4 MAC). Completed only if scipy/HiGHS status==2 (infeasible)."""
import importlib.util, itertools, json, time
from pathlib import Path
import numpy as np, scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/'outputs'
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
 rows=[];ubs=[]
 for uu,ww in seen:
  row=np.zeros(98); ones=0
  for i in range(49):
   row[i]=1.0 if uu[i] else -1.0; row[49+i]=1.0 if ww[i] else -1.0; ones+=uu[i]+ww[i]
  rows.append(row);ubs.append(ones-1)
 return rows,ubs
t0=time.time(); data=json.load(open(ROOT/'runs/phase7/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'))
reps={}
for m in data['reps']:
 if len(m)==49 and sum(m)==22 and max(m)<=2: reps[canon(m)]=list(m)
print('loaded reps',len(reps),flush=True)
# build base model
n=49
cl=[]
# adjacency/cliques via pa.CLQ
base_rows=[]; base_lb=[]; base_ub=[]
for C in CLQ:
 row=np.zeros(98)
 for i in C: row[i]=1;row[n+i]=1
 base_rows.append(row);base_lb.append(-np.inf);base_ub.append(4.0)
for i in range(n):
 row=np.zeros(98); row[i]=-1; row[n+i]=1
 base_rows.append(row);base_lb.append(-np.inf);base_ub.append(0.0)
row=np.zeros(98); row[:98]=1; base_rows.append(row);base_lb.append(22.0);base_ub.append(22.0)
cutrows=[];cutubs=[]
for m in reps.values():
 r,u=cuts_for(m); cutrows+=r;cutubs+=u
print('base rows',len(base_rows),'cuts',len(cutrows),'build time',round(time.time()-t0,1),flush=True)
A_all=np.array(base_rows+cutrows); lb_all=np.array(base_lb+[-np.inf]*len(cutrows)); ub_all=np.array(base_ub+cutubs)
A_all=sp.csr_matrix(A_all)
lb=np.zeros(98);ub=np.ones(98);lb[0]=1;ub[0]=1
progress={'completed':False,'known_orbits':len(reps),'cuts':len(cutrows),'new_orbits':[],'all_lifts_false':True,'final_status':None}
rng=np.random.default_rng(777); trials=0; miss=0; budget=900.0
while time.time()-t0<budget:
 trials+=1; c=rng.integers(-1,2,size=98).astype(float)
 res=milp(c=c,integrality=np.ones(98),bounds=Bounds(lb,ub),constraints=LinearConstraint(A_all,lb_all,ub_all),options={'time_limit':60,'mip_rel_gap':0.0})
 print('trial',trials,'status',res.status,'hasx',res.x is not None,'elapsed',round(time.time()-t0,1),'orbits',len(reps),flush=True)
 if res.status==2:
  progress['completed']=True; progress['final_status']='INFEASIBLE'; break
 if res.x is None:
  miss+=1; progress['final_status']='status%d'%res.status; continue
 z=np.round(res.x).astype(int); m=[int(z[i]+z[n+i]) for i in range(n)]
 if sum(m)!=22 or max(m)>2 or min(m)<0 or any(v not in (0,1,2) for v in m):
  print(' invalid m sum',sum(m),'max',max(m),flush=True); miss+=1; continue
 key=canon(tuple(m))
 if key in reps:
  print(' WARNING known orbit returned',flush=True); progress['note']='known returned'; break
 ex,nodes=pa.lift_feasible(m)
 reps[key]=m; rec={'m':m,'exists':ex,'nodes':nodes,'counts':{str(k):m.count(k) for k in sorted(set(m))}}
 progress['new_orbits'].append(rec); progress['known_orbits']=len(reps); progress['all_lifts_false']=progress['all_lifts_false'] and (ex is False)
 if ex is True:
  progress['completed']=True; progress['final_status']='SAT_LIFT_FOUND'; (OUT/'M22_FOUND.json').write_text(json.dumps(rec,indent=2)); print('SAT LIFT FOUND',m,flush=True); break
 r,u=cuts_for(m); cutrows+=r; cutubs+=u
 lb_all=np.r_[lb_all,np.full(len(r),-np.inf)]; ub_all=np.r_[ub_all,np.array(u)]
 A_all=sp.vstack([A_all,sp.csr_matrix(np.array(r))])
 progress['cuts']=len(cutrows)
 print(' NEW orbit',len(reps),'m',m,'exists',ex,'nodes',nodes,'cuts',len(cutrows),'elapsed',round(time.time()-t0,1),flush=True)
 (OUT/'progress_scipy.json').write_text(json.dumps({**progress,'reps':list(reps.values())},indent=2))
else:
 progress['final_status']='BUDGET'
(OUT/'final_scipy.json').write_text(json.dumps({**progress,'num_orbits':len(reps),'elapsed':round(time.time()-t0,1),'trials':trials},indent=2))
(OUT/'progress_scipy.json').write_text(json.dumps({**progress,'reps':list(reps.values()),'elapsed':round(time.time()-t0,1)},indent=2))
print('END completed',progress.get('completed'),'orbits',len(reps),'new',len(progress['new_orbits']),'status',progress.get('final_status'),'time',round(time.time()-t0,1),flush=True)
