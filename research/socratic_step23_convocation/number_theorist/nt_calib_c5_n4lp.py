import itertools, numpy as np, time
from scipy.optimize import milp, LinearConstraint, Bounds, linprog

def build(q,n):
    N=q**n; allt=list(itertools.product(range(q),repeat=n))
    inB=lambda t: all(x in (0,1,q-1) for x in t)
    D=[t for t in allt if not inB(t)]
    reps=[]; seen=set()
    for t in D:
        if t in seen: continue
        neg=tuple((-x)%q for x in t); reps.append(t); seen.add(t); seen.add(neg)
    nv=len(reps); A=np.zeros((N,nv))
    for r,xi in enumerate(allt):
        for j,t in enumerate(reps):
            v=sum(xi[i]*t[i] for i in range(n))%q
            A[r,j]=2*np.cos(2*np.pi*v/q)
    return N,nv,reps,A

print('--- C5 n=3 calibration ---', flush=True)
N,nv,reps,A=build(5,3)
print('C5 n=3 N',N,'nv',nv, flush=True)
for C in [10,11]:
    r=linprog(np.zeros(nv), A_ub=-A, b_ub=np.full(N,float(C)), A_eq=np.ones((1,nv)), b_eq=np.array([(C*C-C)/2],float), bounds=[(0,C)]*nv, method='highs')
    print(' C5 n3 LP C',C,'status',r.status, flush=True)
    rm=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,float(C))),
            constraints=[LinearConstraint(A, -float(C), np.inf), LinearConstraint(np.ones((1,nv)), (C*C-C)/2, (C*C-C)/2)],
            options={'time_limit':120})
    print('  MILP C',C,rm.success,rm.status, 'time', flush=True)

print('--- C7 n=4 LP only ---', flush=True)
N,nv,reps,A=build(7,4)
print('C7 n=4 N',N,'nv',nv, flush=True)
th=7*np.cos(np.pi/7)/(1+np.cos(np.pi/7))
print('theta^4', th**4, flush=True)
# LP optimum via max sum p formulation
# maximize sum p -> minimize -sum; constraints: 1 + sum p (2cos-1)>=0? use q-convention: 1 + sum_ALLD p(ζ) >=0
# easier: solve for C=floor(theta^4)=121 feasibility
for C in [121]:
    r=linprog(np.zeros(nv), A_ub=-A, b_ub=np.full(N,float(C)), A_eq=np.ones((1,nv)), b_eq=np.array([(C*C-C)/2],float), bounds=[(0,C)]*nv, method='highs')
    print(' LP C',C, r.status, r.message[:80] if r.message else '', flush=True)
