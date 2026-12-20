#!/usr/bin/env python3
import sys,time,itertools,json
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model
seed=Path(sys.argv[1]); slices=list(map(int,sys.argv[2].split(','))); tlim=float(sys.argv[3]); out=sys.argv[4]
pts=np.loadtxt(seed,dtype=int); S=np.zeros((7,)*6,dtype=np.uint8); S[tuple(pts.T)]=1
fr=S.copy(); fr[slices]=0
block=(fr>0)
for ax in range(6):
 B=block.copy(); B|=np.roll(block,1,axis=ax); B|=np.roll(block,-1,axis=ax); block=B
mask=np.zeros_like(block,bool); mask[slices]=True
cand=(~block)&mask
coords=np.argwhere(cand).astype(np.int64); N=len(coords)
# var index map by base7 code (coords as integer shape non-zero dims; encode little endian)
pow7=7**np.arange(6); codes=coords@pow7; vmap=np.full(7**6,-1,dtype=np.int32); vmap[codes]=np.arange(N,dtype=np.int32)
model=cp_model.CpModel(); xs=[model.NewBoolVar(f'x{i}') for i in range(N)]
# half of 728 offsets
offs=[]
for o in itertools.product((-1,0,1),repeat=6):
 # canonical choose lex positive sign (first nonzero >0)
 if any(o): offs.append(o)
heur=offs
E=0
for o in heur:
 ncoords=(coords+np.array(o))%7; nc=ncoords@pow7; idx=vmap[nc]
 ok=np.where(idx>=0)[0]; jj=idx[ok]
 # add only edges i<j to avoid duplicate (though offsets canonical avoids)
 for i,j in zip(ok,jj):
  if i<j: model.AddBoolOr([xs[i].Not(),xs[j].Not()]); E+=1
print('cand',N,'edges',E,flush=True)
if len(sys.argv)>5: model.Add(sum(xs)>=int(sys.argv[5]))
model.Maximize(sum(xs)); solver=cp_model.CpSolver(); solver.parameters.max_time_in_seconds=tlim; solver.parameters.num_search_workers=32
t0=time.time(); st=solver.Solve(model); print('status',solver.StatusName(st),'obj',solver.ObjectiveValue() if st in (cp_model.OPTIMAL,cp_model.FEASIBLE) else None,'bound',solver.BestObjectiveBound(),'time',time.time()-t0,flush=True)
if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
 sel=np.array([coords[i] for i in range(N) if solver.Value(xs[i])]); print('band',len(sel),'fullM',int(fr.sum())+len(sel),flush=True)
 full=np.vstack([np.argwhere(fr),sel]); np.savetxt(out,full,fmt='%d'); json.dump({'slices':slices,'candidates':N,'band':len(sel),'fullM':len(full),'status':solver.StatusName(st),'bound':solver.BestObjectiveBound(),'edges':E,'time':time.time()-t0},open(out+'.json','w'),indent=1)
