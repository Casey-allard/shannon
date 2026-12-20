#!/usr/bin/env python3
import sys,time,itertools,json
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model
SEED=Path(sys.argv[5]) if len(sys.argv)>5 else Path('/tmp/no_default_seed.txt')
def main():
 a0,a1=int(sys.argv[1]),int(sys.argv[2]); tlim=float(sys.argv[3]) if len(sys.argv)>3 else 300.; out=sys.argv[4] if len(sys.argv)>4 else None
 pts=np.loadtxt(SEED,dtype=int); S=np.zeros((7,)*6,dtype=np.uint8); S[tuple(pts.T)]=1
 frozen=S.copy(); frozen[a0]=0; frozen[a1]=0
 blocked=np.zeros_like(S)
 for off in itertools.product((-1,0,1),repeat=6): blocked|=np.roll(frozen,off,axis=tuple(range(6)))
 cand=np.argwhere((1-blocked).astype(bool)&((np.indices(S.shape)[0]==a0)|(np.indices(S.shape)[0]==a1)))
 # split by layer
 C0=np.array([p[1:] for p in cand if p[0]==a0],dtype=np.int16); C1=np.array([p[1:] for p in cand if p[0]==a1],dtype=np.int16)
 n0,n1=len(C0),len(C1); print('cand',n0,n1,'total',n0+n1,flush=True)
 def adjmat(A,B,same=False):
  # all pair (i,j) where differences all <=1; if same exclude diagonal
  m=np.zeros((len(A),len(B)),dtype=bool)
  for i in range(len(A)):
   d=(A[i]-B)%7; ds=np.minimum(d,7-d); m[i]=np.all(ds<=1,axis=1)
  if same: np.fill_diagonal(m,False)
  return m
 model=cp_model.CpModel(); x=[model.NewBoolVar(f'x{i}') for i in range(n0+n1)]
 # within-layer
 for stats,A,off in [('s',C0,0),('s',C1,n0)]:
  m=adjmat(A,A,True); ii,jj=np.where(np.triu(m,1)); print('edges within',len(ii),flush=True)
  for i,j in zip(ii,jj): model.AddBoolOr([x[off+i].Not(),x[off+j].Not()])
 m=adjmat(C0,C1); ii,jj=np.where(m); print('edges cross',len(ii),flush=True)
 for i,j in zip(ii,jj): model.AddBoolOr([x[i].Not(),x[n0+j].Not()])
 if len(sys.argv)>6: model.Add(sum(x)>=int(sys.argv[6]))
 model.Maximize(sum(x))
 solver=cp_model.CpSolver(); solver.parameters.max_time_in_seconds=tlim; solver.parameters.num_search_workers=32
 t0=time.time(); st=solver.Solve(model); print('status',solver.StatusName(st),'obj',solver.ObjectiveValue() if st in (cp_model.OPTIMAL,cp_model.FEASIBLE) else None,'bound',solver.BestObjectiveBound(),'time',time.time()-t0,flush=True)
 if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
  sel=[];
  for i in range(n0):
   if solver.Value(x[i]): sel.append([a0]+list(map(int,C0[i])))
  for j in range(n1):
   if solver.Value(x[n0+j]): sel.append([a1]+list(map(int,C1[j])))
  # full witness = frozen points + sel
  fpts=[list(p) for p in np.argwhere(frozen)]
  full=fpts+sel
  print('full M',len(full),'band',len(sel),flush=True)
  if out:
   np.savetxt(out,np.array(full,dtype=int),fmt='%d'); json.dump({'pair':[a0,a1],'candidates':n0+n1,'band':len(sel),'full_M':len(full),'status':solver.StatusName(st),'bound':solver.BestObjectiveBound(),'time':time.time()-t0},open(out+'.json','w'),indent=1)
if __name__=='__main__':main()
