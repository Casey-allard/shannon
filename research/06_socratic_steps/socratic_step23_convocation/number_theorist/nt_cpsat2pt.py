from ortools.sat.python import cp_model
import itertools, numpy as np, json, time
n=3; N=343
allt=list(itertools.product(range(7),repeat=n))
inB=lambda t: all(x in (0,1,6) for x in t)
D=[t for t in allt if not inB(t)]
reps=[]; seen=set()
for t in D:
    if t in seen: continue
    neg=tuple((-x)%7 for x in t); reps.append(t); seen.add(t); seen.add(neg)
nv=len(reps)
SC=10**8
coef=np.zeros((N,nv),dtype=np.int64)
for r,xi in enumerate(allt):
    for j,t in enumerate(reps):
        v=sum(xi[i]*t[i] for i in range(n))%7
        coef[r,j]=int(round(2*np.cos(2*np.pi*v/7)*SC))
for C in [34,33]:
    m=cp_model.CpModel()
    x=[m.NewIntVar(0, C, f'x{j}') for j in range(nv)]
    m.Add(sum(x)==(C*C-C)//2)
    for r in range(N):
        m.Add(C*SC + sum(int(coef[r,j])*x[j] for j in range(nv)) >= 0)
    # also honor exact N_0=C (not variable here)
    solver=cp_model.CpSolver()
    solver.parameters.max_time_in_seconds=300
    solver.parameters.num_search_workers=16
    solver.parameters.log_search_progress=False
    t0=time.time(); st=solver.Solve(m)
    print('CP-SAT C',C, solver.StatusName(st), 'time', time.time()-t0, flush=True)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol=[solver.Value(v) for v in x]
        print('sum',sum(sol)); np.save(f'nt_cpsat_{C}.npy', np.array(sol))
        # verify exact float
        A=np.zeros((N,nv))
        for r,xi in enumerate(allt):
            for j,t in enumerate(reps):
                v=sum(xi[i]*t[i] for i in range(n))%7
                A[r,j]=2*np.cos(2*np.pi*v/7)
        print('minhat', (C + A@np.array(sol)).min())
