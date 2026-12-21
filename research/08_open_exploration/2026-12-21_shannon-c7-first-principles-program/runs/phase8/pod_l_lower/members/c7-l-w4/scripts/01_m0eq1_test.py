#!/usr/bin/env python3
"""Experiment: exact normalization m0=1 (single row at0; all-2 pattern infeasible)
and only m0=1 Aut(Q) images in no-good cuts. Report cut count and HiGHS status."""
import importlib.util,itertools,json,sys,time
from pathlib import Path
import highspy,numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; RUNS=HERE.parents[4]; CAM=RUNS.parent
spec=importlib.util.spec_from_file_location('p5',RUNS/'phase5/pod_l_lower/members/c7-l-w4/scripts/01_phase5_audit.py')
pa=importlib.util.module_from_spec(spec); spec.loader.exec_module(pa)
PERMS=pa.PERMS; CLQ=pa.CLQ
reps=json.loads((RUNS/'phase7/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json').read_text())['reps']
def cuts(m):
 u=[1 if x>=1 else 0 for x in m]; w=[1 if x>=2 else 0 for x in m]
 seen=set()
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
t0=time.time(); allcuts=[]
for m in reps: allcuts+=cuts(m)
print('reps',len(reps),'m0=1 cuts',len(allcuts),flush=True)
h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('mip_rel_gap',0.0);h.setOptionValue('threads',8)
for i in range(98): h.addVariable(lb=0,ub=1,obj=0.0,type=highspy.HighsVarType.kInteger)
for C in CLQ:
 inds=C+[49+i for i in C]; h.addRow(-highspy.kHighsInf,4.0,len(inds),np.array(inds,dtype=np.int32),np.ones(len(inds)))
for i in range(49): h.addRow(-highspy.kHighsInf,0.0,2,np.array([i,49+i],dtype=np.int32),np.array([-1.0,1.0]))
h.addRow(22.0,22.0,98,np.arange(98,dtype=np.int32),np.ones(98))
h.changeColBounds(0,1.0,1.0); h.changeColBounds(49,0.0,0.0)  # m0=1
for row,ub in allcuts: h.addRow(-highspy.kHighsInf,float(ub),98,np.arange(98,dtype=np.int32),row)
print('model rows',h.getNumRow(),'built',round(time.time()-t0,1),flush=True)
h.setOptionValue('time_limit',60.0); h.run()
st=str(h.getModelStatus()); vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
m=[int(round(vals[i]))+int(round(vals[49+i])) for i in range(49)] if vals is not None else None
print('STATUS',st,'m',m,'sum',sum(m) if m else None,'time',round(time.time()-t0,1))
res={'reps':len(reps),'m0eq1_cuts':len(allcuts),'rows':h.getNumRow(),'status':st,'found_m':m,'elapsed':round(time.time()-t0,1)}
(OUT/'m0eq1_test.json').write_text(json.dumps(res,indent=1)+'\n')
