#!/usr/bin/env python3
"""Exact CP-SAT maximum independent set on the 2401-vertex H_(1,1,2,2,3) hyperplane graph."""
import itertools,json,time
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model
HERE=Path(__file__).resolve().parent
OUT=HERE/'h11223_cpsat_results.json'
def main():
    all5=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int16)
    h=np.array([1,1,2,2,3],dtype=np.int16); V=all5[(all5@h)%7==0]; assert len(V)==2401
    print('vertices',len(V),flush=True)
    # adjacency via difference offsets (34-regular)
    edges=[]; deg=[]
    for i in range(len(V)):
        d=np.abs(V-V[i]); cd=np.minimum(d,7-d); nbrs=np.flatnonzero(np.all(cd<=1,axis=1)&(np.arange(len(V))!=i)); deg.append(len(nbrs))
        for j in nbrs:
            if j>i: edges.append((i,int(j)))
    print('edges',len(edges),'degminmax',min(deg),max(deg),flush=True)
    model=cp_model.CpModel(); x=[model.NewBoolVar(f'x{i}') for i in range(len(V))]
    for i,j in edges: model.Add(x[i]+x[j]<=1)
    model.Maximize(sum(x))
    solver=cp_model.CpSolver(); solver.parameters.num_search_workers=32; solver.parameters.max_time_in_seconds=600
    t=time.time(); st=solver.Solve(model); dt=time.time()-t
    val=int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL,cp_model.FEASIBLE) else None
    bound=float(solver.BestObjectiveBound())
    print('status',solver.StatusName(st),'val',val,'bound',bound,'time',dt,flush=True)
    rec={'vertices':2401,'edges':len(edges),'deg':int(min(deg)),'status':solver.StatusName(st),'value':val,'bound':bound,'seconds':dt}
    if val:
        sel=np.flatnonzero([solver.Value(x[i]) for i in range(2401)]); W=V[sel].astype(np.int8); np.save(HERE/'witness_h11223_2401.npy',W); rec['witness']=W.tolist(); print('witness',len(W),flush=True)
    OUT.write_text(json.dumps(rec,indent=1)+'\n')
if __name__=='__main__': main()
