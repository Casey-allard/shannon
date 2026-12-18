#!/usr/bin/env python3
"""Partition upper bound: split U_lowe_K6 by a coordinate (or function) and solve alpha exactly on each part."""
import numpy as np, itertools, json, sys, time
from ortools.sat.python import cp_model
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
P=np.loadtxt(f'{T}/frames/U_lowe_K6.txt',dtype=np.int64); n=len(P)
code={tuple(r):i for i,r in enumerate(P.tolist())}
offs=list(itertools.product([0,1],repeat=5))
def cliques_of(idx):
    ids={int(i) for i in idx}; cl=set()
    for base in itertools.product(range(7),repeat=5):
        mem=[]
        for o in offs:
            q=tuple((base[j]+o[j])%7 for j in range(5))
            if q in code and code[q] in ids: mem.append(code[q])
        if len(mem)>=2: cl.add(tuple(sorted(mem)))
    return list(cl)
def alpha_part(idx, tl=120, workers=1):
    idx=np.array(sorted(idx)); k=len(idx); mp={int(v):i for i,v in enumerate(idx)}
    cl=cliques_of(idx); Ed=set()
    for c in cl:
        for a,b in itertools.combinations(c,2): Ed.add((mp[a],mp[b]))
    # all edges via distance check to be safe
    Q=P[idx]; D=np.abs(Q[:,None,:]-Q[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
    for a,b in np.argwhere(np.triu(A,1)).tolist(): Ed.add((a,b))
    m=cp_model.CpModel(); x=[m.NewBoolVar(f'x{i}') for i in range(k)]
    for c in cl: m.Add(sum(x[mp[i]] for i in c)<=1)
    for a,b in Ed: m.Add(x[a]+x[b]<=1)
    m.Maximize(sum(x))
    sv=cp_model.CpSolver(); sv.parameters.max_time_in_seconds=tl; sv.parameters.num_search_workers=workers; sv.parameters.log_search_progress=False
    st=sv.Solve(m)
    return sv.StatusName(st), int(round(sv.ObjectiveValue())), int(np.floor(sv.BestObjectiveBound()+1e-6)), k, len(cl)
for label,key in [('x0',P[:,0]),('x1',P[:,1]),('x2',P[:,2]),('x3',P[:,3]),('x4',P[:,4]),('sum7',P.sum(1)%7)]:
    tot=0; info=[]; t0=time.time()
    for v in range(7):
        idx=np.nonzero(key==v)[0]
        st,lb,ub,k,nc=alpha_part(idx)
        info.append((st,lb,ub,k)); tot+=ub
    print(label,'sum of per-part alpha_ub:',tot,'info',info,'%.1fs'%(time.time()-t0), flush=True)