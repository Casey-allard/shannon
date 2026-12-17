import numpy as np, math, json
rng=np.random.default_rng(1)

def logconc_of_f(A,sgrid):
    # f(s)=1/(1^T (I+sA)^-1 1); check log concavity
    vals=[]
    for s in sgrid:
        M=np.eye(A.shape[0])+s*A
        try:
            u=np.linalg.solve(M,np.ones(A.shape[0]))
        except np.linalg.LinAlgError:
            return None
        if u.sum()<=0 or not np.all(np.isfinite(u)): return None
        vals.append(-math.log(u.sum()))  # log f
    v=np.array(vals); dv=np.diff(v)/np.diff(sgrid)
    return bool(np.all(np.diff(dv)<=1e-8*max(1.0,np.abs(dv).max())))

sgrid=np.linspace(0.01,0.99,61)
# 1. graph subsets from random graphs
bad=0; tot=0; ex=None
for it in range(300):
    n=rng.integers(3,8)
    G=np.zeros((n,n))
    for i in range(n):
        for j in range(i+1,n):
            if rng.random()<0.5: G[i,j]=G[j,i]=1
    for mask in range(1,1<<n):
        S=[i for i in range(n) if mask>>i&1]
        A=G[np.ix_(S,S)]
        ok=logconc_of_f(A,sgrid); tot+=1
        if ok is False:
            bad+=1
            if ex is None: ex=(G.copy(),S)
print('graph-subset f_S tests',tot,'bad',bad, flush=True)

# 2. random symmetric nonneg matrices (A>=0 diag maybe 0)
bad2=0; tot2=0
for it in range(300):
    n=int(rng.integers(2,7))
    A=rng.random((n,n)); A=(A+A.T)/2; np.fill_diagonal(A,0)
    ok=logconc_of_f(A,sgrid); tot2+=1
    if ok is False: bad2+=1
print('random symmetric nonneg A tests',tot2,'bad',bad2,flush=True)

# 3. same but allow negative entries
bad3=0; tot3=0
for it in range(300):
    n=int(rng.integers(2,6))
    A=rng.normal(size=(n,n)); A=(A+A.T)/2; np.fill_diagonal(A,0)
    ok=logconc_of_f(A,sgrid); tot3+=1
    if ok is False: bad3+=1
print('random symmetric signed A tests',tot3,'bad',bad3,flush=True)

# 4. s>1 for graph f_S
bad4=0; tot4=0
sg=np.linspace(1.01,3,61)
for it in range(100):
    n=int(rng.integers(2,6)); G=np.zeros((n,n))
    for i in range(n):
        for j in range(i+1,n):
            if rng.random()<0.5: G[i,j]=G[j,i]=1
    ok=logconc_of_f(G,sg); tot4+=1
    if ok is False: bad4+=1
print('s>1 graph tests',tot4,'bad',bad4,flush=True)

