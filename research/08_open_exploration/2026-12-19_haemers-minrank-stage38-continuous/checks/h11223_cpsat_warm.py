#!/usr/bin/env python3
"""Warm-started CP-SAT on the 2401-vertex H_(1,1,2,2,3) graph using B_343."""
import itertools,json,time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model
HERE=Path(__file__).resolve().parent; OUT=HERE/'h11223_cpsat_warm_results.json'
def main():
 all5=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int16); h=np.array([1,1,2,2,3],dtype=np.int16); V=all5[(all5@h)%7==0]; N=len(V)
 idx={tuple(x):i for i,x in enumerate(V)}
 tern=np.array([v for v in itertools.product((-1,0,1),repeat=5) if any(x!=0 for x in v)],dtype=np.int16); th=tern[(tern@h)%7==0]
 B=None
 for r1c in itertools.product(range(7),repeat=4):
  r1=np.array([0]+list(r1c),dtype=np.int16)
  if np.all((th@r1)%7!=0):
   mask=((all5@h)%7==0)&((all5@r1)%7==0)
   if int(mask.sum())==343: B=all5[mask]; break
 assert B is not None; Bset={tuple(x) for x in B}; print('B343 found',len(B),flush=True)
 edges=[]
 for i in range(N):
  d=np.abs(V-V[i]); cd=np.minimum(d,7-d); nb=np.flatnonzero(np.all(cd<=1,axis=1)&(np.arange(N)!=i))
  for j in nb:
   if j>i: edges.append((i,int(j)))
 model=cp_model.CpModel(); x=[model.NewBoolVar(f'x{i}') for i in range(N)]
 for i,j in edges: model.Add(x[i]+x[j]<=1)
 for i,v in enumerate(V): model.AddHint(x[i],1 if tuple(v) in Bset else 0)
 model.Maximize(sum(x)); s=cp_model.CpSolver(); s.parameters.num_search_workers=32; s.parameters.max_time_in_seconds=600
 t=time.time(); st=s.Solve(model); dt=time.time()-t
 val=int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL,cp_model.FEASIBLE) else None
 rec={'B343':343,'status':s.StatusName(st),'value':val,'bound':float(s.BestObjectiveBound()),'seconds':dt}
 print(rec,flush=True)
 if val:
  chosen=[i for i in range(N) if s.Value(x[i])==1]; np.save(HERE/f'witness_h11223_2401_warm_{val}.npy',V[chosen].astype(np.int8)); rec['witness_file']=f'witness_h11223_2401_warm_{val}.npy'
 OUT.write_text(json.dumps(rec,indent=1)+'\n')
if __name__=='__main__': main()
