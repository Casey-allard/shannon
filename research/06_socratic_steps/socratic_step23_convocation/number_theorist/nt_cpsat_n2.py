from ortools.sat.python import cp_model
import itertools, numpy as np, time
def test(n,C):
    N=7**n; allt=list(itertools.product(range(7),repeat=n))
    inB=lambda t: all(x in (0,1,6) for x in t)
    D=[t for t in allt if not inB(t)]
    reps=[]; seen=set()
    for t in D:
        if t in seen: continue
        neg=tuple((-x)%7 for x in t); reps.append(t); seen.add(t); seen.add(neg)
    nv=len(reps); SC=10**8
    coef=np.zeros((N,nv),dtype=np.int64)
    for r,xi in enumerate(allt):
        for j,t in enumerate(reps):
            v=sum(xi[i]*t[i] for i in range(n))%7
            coef[r,j]=int(round(2*np.cos(2*np.pi*v/7)*SC))
    m=cp_model.CpModel()
    x=[m.NewIntVar(0,C,f'x{j}') for j in range(nv)]
    m.Add(sum(x)==(C*C-C)//2)
    for r in range(N): m.Add(C*SC + sum(int(coef[r,j])*x[j] for j in range(nv)) >= 0)
    s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=120; s.parameters.num_search_workers=16
    t0=time.time(); st=s.Solve(m); print('CP-SAT n',n,'C',C,s.StatusName(st),'t',time.time()-t0, flush=True)
    return st
test(2,11)