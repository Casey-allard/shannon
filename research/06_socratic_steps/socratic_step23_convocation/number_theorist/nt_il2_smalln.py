import itertools, numpy as np, time
from scipy.optimize import milp, LinearConstraint, Bounds, linprog

def make(n):
    N=7**n
    allt=list(itertools.product(range(7),repeat=n))
    inB=lambda t: all(x in (0,1,6) for x in t)
    D=[t for t in allt if not inB(t)]
    reps=[]; seen=set()
    for t in D:
        if t in seen: continue
        neg=tuple((-x)%7 for x in t); reps.append(t); seen.add(t); seen.add(neg)
    nv=len(reps)
    A=np.zeros((N,nv))
    for r,xi in enumerate(allt):
        for j,t in enumerate(reps):
            v=sum(xi[i]*t[i] for i in range(n))%7
            A[r,j]=2*np.cos(2*np.pi*v/7)
    return N,reps,nv,A

for n, Cs in [(1,[2,3,4]),(2,[9,10,11])]:
    N,reps,nv,A=make(n)
    print('n',n,'N',N,'nv',nv,'reps',reps, flush=True)
    for C in Cs:
        res=linprog(np.zeros(nv), A_ub=-A, b_ub=np.full(N,float(C)), A_eq=np.ones((1,nv)), b_eq=np.array([(C*C-C)/2],float), bounds=[(0,C)]*nv, method='highs')
        print(' LP C',C,res.status, flush=True)
        cons=[LinearConstraint(A, -float(C), np.inf), LinearConstraint(np.ones((1,nv)), (C*C-C)/2, (C*C-C)/2)]
        rm=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,float(C))), constraints=cons, options={'time_limit':60})
        print('  MILP C',C,'success',rm.success,'status',rm.status, flush=True)
        if rm.success: print('   x=',np.round(rm.x).astype(int))
