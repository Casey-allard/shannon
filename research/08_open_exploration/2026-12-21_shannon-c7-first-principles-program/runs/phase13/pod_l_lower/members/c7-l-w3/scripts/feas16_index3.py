#!/usr/bin/env python3
import importlib.util,json,time
from pathlib import Path
import highspy, numpy as np
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('aq',HERE/'alpha_quotients13.py'); aq=importlib.util.module_from_spec(spec); spec.loader.exec_module(aq)
v=(1,1,2,2); g=aq.make_graph(v); n=len(g['V']); edges=g['edges']
h=highspy.Highs(); h.setOptionValue('output_flag',False); h.setOptionValue('time_limit',300.0); h.setOptionValue('threads',4)
for i in range(n): h.addVariable(lb=0.0,ub=1.0,obj=0.0,type=highspy.HighsVarType.kInteger)
for (u,w) in edges: h.addRow(-highspy.kHighsInf,1.0,2,np.array([u,w],dtype=np.int32),np.array([1.0,1.0]))
# sum x >=16  -> -sum x <= -16
h.addRow(-highspy.kHighsInf,-16.0,n,np.arange(n,dtype=np.int32),-np.ones(n))
h.changeColBounds(0,1.0,1.0)
t0=time.time(); h.run(); dt=time.time()-t0; st=str(h.getModelStatus()); sol=h.getSolution().col_value
rec={'rep':list(v),'degree':g['degree'],'edges':len(edges),'constraint':'sum x >=16, x0=1','status':st,'time_sec':dt}
if sol is not None and len(sol)==n:
 chosen=[int(round(sol[i])) for i in range(n)]
 rec['incumbent']=sum(chosen); rec['bad_edges']=sum(1 for (u,w) in edges if chosen[u]+chosen[w]>1)
 if rec['incumbent']>=16 and rec['bad_edges']==0: rec['witness_points']=[g['V'][i] for i in range(n) if chosen[i]]
json.dump(rec,open(HERE.parent/'outputs'/'feas16_index3.json','w'),indent=2); print(json.dumps(rec,indent=2),flush=True)
