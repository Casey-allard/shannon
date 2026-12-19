#!/usr/bin/env python3
"""5D seed_d5_367 local window CP-SAT: freeze ~290-310 words, MIS in compatible free set."""
from __future__ import annotations
import itertools, json, time
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
OUT=HERE/'bragg5_window_search_results.json'
SEED=ROOT/'research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt'


def bitset_adj_matrix(P):
    # return adjacency among points P (numpy small): boolean n x n, no self
    d=np.abs(P[:,None,:]-P[None,:,:])%7; dist=np.minimum(d,7-d)
    A=(dist<=1).all(2); np.fill_diagonal(A,False); return A


def solve_mis(A):
    from ortools.sat.python import cp_model
    model=cp_model.CpModel(); n=len(A); x=[model.NewBoolVar(f'x{i}') for i in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            if A[i,j]: model.Add(x[i]+x[j]<=1)
    model.Maximize(sum(x)); s=cp_model.CpSolver(); s.parameters.num_search_workers=24
    st=s.Solve(model); ch=[i for i in range(n) if s.Value(x[i])==1]
    return int(round(s.ObjectiveValue())) if st in (cp_model.OPTIMAL,cp_model.FEASIBLE) else None, ch, s.StatusName(st)


def main():
    S=np.loadtxt(SEED,dtype=np.int16); allpts=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int16)
    rng=np.random.default_rng(20261224)
    out={'seed_size':len(S),'windows':[]}
    for label,freeze in [('random300',300),('random290',290),('random310',310)]:
        for t in range(10):
            idx=rng.choice(len(S),freeze,replace=False); F=S[idx]
            # allowed outer vertices: no adjacency to F
            d=np.minimum((allpts[:,None,:]-F[None,:,:])%7,(F[None,:,:]-allpts[:,None,:])%7)
            allowed=(d<=1).all(2).any(1)==False
            P=allpts[allowed]; A=bitset_adj_matrix(P)
            best,ch,st=solve_mis(A)
            rec={'label':label,'t':t,'freeze':freeze,'n_allowed':int(len(P)),'total':int(freeze+(best or 0)),'status':st,
                 'includes_all_unfrozen?':None}
            out['windows'].append(rec); print(rec,flush=True)
            if best is not None and freeze+best>=368:
                np.save(HERE/f'witness_bragg5_window_{label}_{t}.npy',P[ch].astype(np.int8)); rec['witness_file']=f'witness_bragg5_window_{label}_{t}.npy'
    OUT.write_text(json.dumps(out,indent=1)+'\n')
    best=max(w['total'] for w in out['windows']); print('BEST',best,flush=True)

if __name__=='__main__': main()
