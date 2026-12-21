#!/usr/bin/env python3
"""Phase-9 exact binary a=0 test with normalization u0=1,u1=0.
49 binary vars; 1379 clique rows <=4; sum=22; cuts for all known binary
orbit images satisfying u0=1,u1=0 (all294 Aut(Q) images), exact assignment.
"""
import importlib.util,json,time,sys
from pathlib import Path
import highspy,numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; RUNS=HERE.parents[4]; CAM=RUNS.parent
spec=importlib.util.spec_from_file_location('p5',RUNS/'phase5/pod_l_lower/members/c7-l-w4/scripts/01_phase5_audit.py')
pa=importlib.util.module_from_spec(spec); spec.loader.exec_module(pa); PERMS=pa.PERMS; CLQ=pa.CLQ
# load canonical known90 from phase8 lead (same as phase7) fallback
kp=RUNS/'phase8/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'
if not kp.exists(): kp=RUNS/'phase7/pod_l_lower/members/c7-pod-l/outputs/known_union_all.json'
reps=json.loads(kp.read_text())['reps']
binops=[m for m in reps if max(m)<=1]
print('known reps',len(reps),'binary reps',len(binops),flush=True)
# generate cuts for all binary orbit images with u0=1,u1=0
t0=time.time(); cuts=[]
for m in binops:
 supp=[i for i,x in enumerate(m) if x==1]
 seen=set()
 for p in PERMS:
  # image of support under p: i -> p[i]
  img=tuple(sorted(p[i] for i in supp))
  if 0 in img and 1 not in img:
   seen.add(img)
 for img in seen:
  row=np.zeros(49,dtype=np.float64)
  for i in range(49):
   row[i]=1.0 if i in img else -1.0
  cuts.append((row,21.0))
print('binary cuts with u0=1,u1=0:',len(cuts),'gen time',round(time.time()-t0,1),flush=True)
h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('mip_rel_gap',0.0);h.setOptionValue('threads',8)
for i in range(49): h.addVariable(lb=0,ub=1,obj=0.0,type=highspy.HighsVarType.kInteger)
for C in CLQ:
 h.addRow(-highspy.kHighsInf,4.0,len(C),np.array(C,dtype=np.int32),np.ones(len(C)))
h.addRow(22.0,22.0,49,np.arange(49,dtype=np.int32),np.ones(49))
h.changeColBounds(0,1.0,1.0); h.changeColBounds(1,0.0,0.0)
for row,ub in cuts: h.addRow(-highspy.kHighsInf,float(ub),49,np.arange(49,dtype=np.int32),row)
print('model rows',h.getNumRow(),'built',round(time.time()-t0,1),flush=True)
# optional branch cases from argv: list u2,u3 values e.g. "u2=0,u3=1"
for arg in sys.argv[2:]:
 var,val=arg.split('='); i=int(var[1:]); v=float(val); h.changeColBounds(i,v,v)
tl=float(sys.argv[1]) if len(sys.argv)>1 else 120.0
h.setOptionValue('time_limit',tl); h.run(); st=str(h.getModelStatus()); vals=h.getSolution().col_value if h.getSolution().col_value is not None else None
sol=[int(round(v)) for v in vals] if vals is not None else None
valid=sol is not None and sum(sol)==22 and all(sum(sol[i] for i in C)<=4 for C in CLQ) and sol[0]==1 and sol[1]==0
print('STATUS',st,'valid',valid,'sol',sol if valid else None,'elapsed',round(time.time()-t0,1),flush=True)
res={'known_binary_reps':len(binops),'cuts':len(cuts),'rows':h.getNumRow(),'status':st,'valid_solution':valid,'solution':sol if valid else None,'elapsed':round(time.time()-t0,1),'extra':sys.argv[2:]}
(OUT/'binary_a0_result.json').write_text(json.dumps(res,indent=1)+'\n')
