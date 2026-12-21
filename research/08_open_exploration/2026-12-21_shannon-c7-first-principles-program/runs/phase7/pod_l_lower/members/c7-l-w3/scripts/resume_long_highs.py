#!/usr/bin/env python3
"""Highspy incremental from all90 known orbits, zero objective, long time limit; completion only if Infeasible."""
import importlib.util,json,time
from pathlib import Path
import highspy,numpy as np
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/'outputs'
ROOT=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
spec=importlib.util.spec_from_file_location('pa',ROOT/'runs/phase5/pod_l_lower/members/c7-l-w4/scripts/01_phase5_audit.py'); pa=importlib.util.module_from_spec(spec); spec.loader.exec_module(pa)
PERMS=pa.PERMS; CLQ=pa.CLQ
def canon(m):
 best=None
 for p in PERMS:
  img=[0]*49
  for i,x in enumerate(m):
   if x: img[p[i]]=x
  t=tuple(img)
  if best is None or t<best:best=t
 return best
def cuts_for(m):
 u=[1 if x>=1 else 0 for x in m]; w=[1 if x>=2 else 0 for x in m]; seen=set()
 for p in PERMS:
  uu=[0]*49;ww=[0]*49
  for i in range(49):
   if u[i]:uu[p[i]]=1
   if w[i]:ww[p[i]]=1
  if uu[0]:seen.add((tuple(uu),tuple(ww)))
 rows=[]
 for uu,ww in seen:
  row=np.zeros(98);ones=0
  for i in range(49):
   row[i]=1 if uu[i] else -1;row[49+i]=1 if ww[i] else -1;ones+=uu[i]+ww[i]
  rows.append((row,ones-1))
 return rows
t0=time.time();data=json.load(open(ROOT/'runs/phase7/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'))
reps={}
for m in data['reps']:
 if len(m)==49 and sum(m)==22 and max(m)<=2:reps[canon(m)]=list(m)
h=highspy.Highs();h.setOptionValue('output_flag',True);h.setOptionValue('mip_rel_gap',0.0);h.setOptionValue('time_limit',600.0)
for i in range(98):h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
for C in CLQ:
 inds=C+[49+i for i in C];h.addRow(-highspy.kHighsInf,4.0,len(inds),np.array(inds,dtype=np.int32),np.ones(len(inds)))
for i in range(49):h.addRow(-highspy.kHighsInf,0.0,2,np.array([i,49+i],dtype=np.int32),np.array([-1.0,1.0]))
h.addRow(22.0,22.0,98,np.arange(98,dtype=np.int32),np.ones(98));h.changeColBounds(0,1.0,1.0)
ncuts=0
for m in reps.values():
 for row,ub in cuts_for(m):h.addRow(-highspy.kHighsInf,float(ub),98,np.arange(98,dtype=np.int32),row);ncuts+=1
print('built known',len(reps),'cuts',ncuts,'time',round(time.time()-t0,1),flush=True)
h.run();st=str(h.getModelStatus());info=h.getInfo();print('status',st,'elapsed',round(time.time()-t0,1),flush=True)
vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
out={'completed':('Infeasible' in st),'status':st,'known_orbits':len(reps),'cuts':ncuts,'elapsed':round(time.time()-t0,1)}
if vals is not None and len(vals)==98:
 u=[int(round(vals[i])) for i in range(49)];w=[int(round(vals[49+i])) for i in range(49)];m=[u[i]+w[i] for i in range(49)]
 if sum(m)==22:out['primal_m']=m;print('primal m',m,flush=True)
 else:out['primal_note']='no valid primal (sum=%d)'%sum(m)
json.dump(out,open(OUT/'long_highs_result.json','w'),indent=2);print('END',out['completed'],st,flush=True)
