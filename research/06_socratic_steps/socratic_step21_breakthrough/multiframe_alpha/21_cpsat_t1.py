#!/usr/bin/env python3
"""CP-SAT feasibility: independent set of size >=368 in U_lowe_K6 with exactly one vertex in V6 = U6 minus U5."""
import numpy as np, itertools, json, sys, time
from ortools.sat.python import cp_model
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); n=len(P); code={tuple(r):i for i,r in enumerate(P.tolist())}
U5i=set(code[tuple(r)] for r in np.loadtxt(T+'/frames/U_lowe_K5.txt',dtype=np.int64).tolist())
V6=[i for i in range(n) if i not in U5i]
print('V6',len(V6),flush=True)
D=np.abs(P[:,None,:]-P[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
E=np.argwhere(np.triu(A,1))
offs=list(itertools.product([0,1],repeat=5)); cl=set()
for base in itertools.product(range(7),repeat=5):
    mem=[]
    for o in offs:
        q=tuple((base[j]+o[j])%7 for j in range(5))
        if q in code: mem.append(code[q])
    if len(mem)>=2: cl.add(tuple(sorted(mem)))
cl=sorted(cl,key=len,reverse=True); cov=set()
m=cp_model.CpModel(); x=[m.NewBoolVar(f'x{i}') for i in range(n)]
for c in cl:
    m.Add(sum(x[i] for i in c)<=1)
    for a,b in itertools.combinations(c,2): cov.add((a,b))
extra=0
for a,b in E.tolist():
    if (a,b) not in cov: m.Add(x[a]+x[b]<=1); extra+=1
for j in range(2,6):
    Q=np.loadtxt(f'{T}/frames/U_lowe_K{j}.txt',dtype=np.int64); idx=[code[tuple(r)] for r in Q.tolist()]
    m.Add(sum(x[i] for i in idx)<=367)
m.Add(sum(x[i] for i in V6)<=1)
m.Add(sum(x)>=368)
sv=cp_model.CpSolver(); sv.parameters.max_time_in_seconds=900; sv.parameters.num_search_workers=1; sv.parameters.log_search_progress=True; sv.parameters.random_seed=7
t0=time.time(); st=sv.Solve(m); secs=time.time()-t0
sol=[i for i in range(n) if sv.Value(x[i])]
res={'mode':'t1','n':n,'V6':len(V6),'status':sv.StatusName(st),'secs':secs,'sol_size':len(sol),'alpha_ub':int(np.floor(sv.BestObjectiveBound()+1e-6)) if False else None}
print(json.dumps(res),flush=True)
json.dump(res, open(R+'/results/cpsat_K6_t1.json','w'))
if sol: np.savetxt(R+'/results/cpsat_K6_t1_sol.txt', P[sol], fmt='%d')