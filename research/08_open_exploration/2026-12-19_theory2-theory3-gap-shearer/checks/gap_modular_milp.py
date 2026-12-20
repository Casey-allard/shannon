#!/usr/bin/env python3
"""Exact min |G| with binary S,G and coverage c(x)+G(x) == 1 (mod m), c=1_S*1_{0,-1}^d.
d=2,3; m=2,4,8.  No independence constraint is added here (the parity/lifting models)."""
import sys,json,itertools,time
from pathlib import Path
from ortools.sat.python import cp_model
HERE=Path(__file__).resolve().parent
def run(d,m,tlimit=180):
 N=7**d
 coords=list(itertools.product(range(7),repeat=d)); idx={c:i for i,c in enumerate(coords)}
 shifts=list(itertools.product((0,1),repeat=d))
 model=cp_model.CpModel(); s=[model.NewBoolVar(f's{i}') for i in range(N)]; g=[model.NewBoolVar(f'g{i}') for i in range(N)]
 maxc=2**d; maxt=(maxc+1-1)//m if m>1 else 0
 for i,c0 in enumerate(coords):
  terms=[s[idx[tuple((c0[j]+u[j])%7 for j in range(d))]] for u in shifts]
  t=model.NewIntVar(0,(maxc+1-1)//m,f't{i}')
  model.Add(sum(terms)+g[i]==1+m*t)
 model.Minimize(sum(g))
 t0=time.time(); solver=cp_model.CpSolver(); solver.parameters.max_time_in_seconds=tlimit; solver.parameters.num_search_workers=10
 st=solver.Solve(model); ok=st in (cp_model.OPTIMAL,cp_model.FEASIBLE)
 val=int(round(solver.ObjectiveValue())) if ok else None; bound=int(round(solver.BestObjectiveBound())) if ok else None
 res={'d':d,'m':m,'status':solver.StatusName(st),'minG':val,'bound':bound,'optimal':st==cp_model.OPTIMAL,'elapsed_s':time.time()-t0,'N':N,'S_size':(N-val)//m if val is not None else None,'alpha_upper_from_disjoint':(N-val)/(2**d) if val is not None else None}
 print(json.dumps(res),flush=True); return res
if __name__=='__main__':
 out=[]
 for d in (2,3):
  for m in (2,4,8):
   try: out.append(run(d,m))
   except Exception as e: print('ERR',d,m,e)
 (HERE/'gap_modular_milp.json').write_text(json.dumps(out,indent=1)+'\n')
