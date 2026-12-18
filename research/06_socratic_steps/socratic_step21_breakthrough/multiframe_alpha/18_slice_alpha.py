#!/usr/bin/env python3
"""alpha of one x_j slice of U_lowe_K6 via CP-SAT (small subgraph)."""
import numpy as np, itertools, json, sys, time
from ortools.sat.python import cp_model
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
j=int(sys.argv[1]); v=int(sys.argv[2]); tl=float(sys.argv[3]); workers=int(sys.argv[4]) if len(sys.argv)>4 else 1
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64)
idx=np.nonzero(P[:,j]==v)[0]; Q=P[idx]; k=len(idx)
code={tuple(r):i for i,r in enumerate(Q.tolist())}
D=np.abs(Q[:,None,:]-Q[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
E=np.argwhere(np.triu(A,1))
offs=list(itertools.product([0,1],repeat=5)); cl=set()
for base in itertools.product(range(7),repeat=5):
    mem=[]
    for o in offs:
        q=tuple((base[d]+o[d])%7 for d in range(5))
        if q in code: mem.append(code[q])
    if len(mem)>=2: cl.add(tuple(sorted(mem)))
cl=list(cl); cov=set()
m=cp_model.CpModel(); x=[m.NewBoolVar(f'x{i}') for i in range(k)]
for c in cl:
    m.Add(sum(x[i] for i in c)<=1)
    for a,b in itertools.combinations(c,2): cov.add((a,b))
for a,b in E.tolist():
    if (a,b) not in cov: m.Add(x[a]+x[b]<=1)
m.Maximize(sum(x))
sv=cp_model.CpSolver(); sv.parameters.max_time_in_seconds=tl; sv.parameters.num_search_workers=workers; sv.parameters.log_search_progress=True
t0=time.time(); st=sv.Solve(m)
sol=[i for i in range(k) if sv.Value(x[i])]
res={'j':j,'v':v,'k':k,'m':int(len(E)),'cliques':len(cl),'status':sv.StatusName(st),'obj':int(round(sv.ObjectiveValue())),'bound':int(np.floor(sv.BestObjectiveBound()+1e-6)),'secs':time.time()-t0}
print(json.dumps(res), flush=True)
json.dump(res, open(f'{R}/results/slice_alpha_j{j}_v{v}.json','w'))
np.savetxt(f'{R}/results/slice_alpha_j{j}_v{v}_sol.txt', Q[sol], fmt='%d')