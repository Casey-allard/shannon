import itertools, numpy as np, time
from scipy.optimize import milp, LinearConstraint, Bounds

Q=7
allt=list(itertools.product(range(Q),repeat=3))
absv=lambda t: tuple(sorted(min(x,Q-x) for x in t))
inB=lambda t: all(x in (0,1,Q-1) for x in t)
D=[t for t in allt if not inB(t)]
reps=[]; seen=set()
for t in D:
    if t in seen: continue
    neg=tuple((-x)%Q for x in t); reps.append(t); seen.add(t); seen.add(neg)
nv=len(reps)
A=np.zeros((343,nv))
for r,xi in enumerate(allt):
    for j,t in enumerate(reps):
        v=sum(xi[i]*t[i] for i in range(3))%Q
        A[r,j]=2*np.cos(2*np.pi*v/Q)
f35={(0,0,0):35,(0,0,1):0,(0,0,2):11,(0,0,3):6,(0,1,1):0,(0,1,2):6,(0,1,3):1,(0,2,2):6,(0,2,3):3,(0,3,3):2,(1,1,1):0,(1,1,2):2,(1,1,3):3,(1,2,2):4,(1,2,3):5,(1,3,3):4,(2,2,2):6,(2,2,3):1,(2,3,3):4,(3,3,3):4}
N35=np.array([f35[absv(t)] for t in reps],float)
nhat35=35+A@N35
print("nhat35 min",nhat35.min(),"sum reps",N35.sum())
# u MILP for C=36: nhat36 = nhat35 + 1 + A@u >=0 ; sum u = 35 ; u int >=0
cons=[LinearConstraint(A, -nhat35-1.0, np.inf), LinearConstraint(np.ones((1,nv)), 35.0, 35.0)]
t0=time.time()
res=milp(np.zeros(nv), integrality=np.ones(nv), bounds=Bounds(np.zeros(nv), np.full(nv,36.0)), constraints=cons, options={"time_limit":600,"disp":True})
print("u-MILP status",res.status,str(res.message)[:120],"time",round(time.time()-t0,1),flush=True)
if res.x is not None:
    u=np.round(res.x).astype(int)
    print("u sum",u.sum(),"nhat36 min",(nhat35+1+A@u).min())
    print("u:",u.tolist())
    if res.success:
        np.save("dint36_u.npy",u)
        N36=N35+u
        print("N36 sum reps",N36.sum())
        np.save("dint36_Nreps.npy",N36)
        np.save("dint36_reps.npy",np.array(reps))
