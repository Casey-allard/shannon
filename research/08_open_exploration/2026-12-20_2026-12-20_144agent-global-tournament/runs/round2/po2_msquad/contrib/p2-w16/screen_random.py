import numpy as np, time, sys
sys.path.insert(0,'.')
from explore_submult import strong, q_multi, q_val, T

def random_graph(n,rng,p=0.5):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n):
        for j in range(i+1,n):
            if rng.random()<p: A[i,j]=A[j,i]=True
    return A

def q_fast(A,starts=48,iters=3000,seed=0):
    n=A.shape[0]; M=np.eye(n)+T*A.astype(float)
    v,x=q_multi(M,n_starts=starts,iters=iters,seed=seed)
    return v,x

rng=np.random.default_rng(12345)
# cache single graph q values for random graphs sizes 3..6
graphs=[]
for n in [3,4,5,6]:
    for k in range(12):
        A=random_graph(n,rng,p=rng.uniform(0.25,0.8))
        v,x=q_fast(A,starts=64,iters=4000,seed=n*100+k)
        graphs.append((A,v))
print("single q examples:", [(A.shape[0],round(v,5)) for A,v in graphs[:10]])
best=[]
t0=time.time()
for it in range(120):
    i=int(rng.integers(len(graphs))); j=int(rng.integers(len(graphs)))
    A,qa=graphs[i]; B,qb=graphs[j]
    if A.shape[0]*B.shape[0]>36: continue
    P=strong(A,B); n=P.shape[0]; M=np.eye(n)+T*P.astype(float)
    qp,xp=q_multi(M,n_starts=96,iters=4000,seed=1000+it)
    ratio=qp/(qa*qb)
    best.append((ratio,it,A.shape[0],B.shape[0],qa,qb,qp,A,B,xp))
    if ratio<1.0:
        print("POTENTIAL VIOLATION",ratio,it,A.shape[0],B.shape[0],qa,qb,qp,flush=True)
best.sort(key=lambda r:r[0])
print("elapsed",round(time.time()-t0,1),"tested",len(best))
for r in best[:10]:
    print("ratio",round(r[0],6),"sizes",r[2],r[3],"qa",round(r[4],6),"qb",round(r[5],6),"qp",round(r[6],6))
# save best pair adjacency to npz for later inspection if violation
if best and best[0][0]<1.0:
    r=best[0]
    np.savez("violation_random.npz",A=r[7],B=r[8],x=r[9],ratio=r[0])
