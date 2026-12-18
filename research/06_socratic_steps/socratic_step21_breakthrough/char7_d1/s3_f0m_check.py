
import numpy as np, itertools
q=7

def build(n):
    N=q**n
    idx=np.arange(N).reshape([q]*n)
    BAD=[tuple(x%q for x in b) for b in itertools.product([-1,0,1],repeat=n) if any(b)]
    badidx=np.array([idx[b] for b in BAD],dtype=np.int64)
    Bin=np.zeros((q,q),dtype=np.int64)
    for d in range(q):
        for a in range(min(d,6)+1):
            c=1
            for t in range(a): c=c*(d-t)//(t+1)
            Bin[d,a]=c%7
    T=Bin.T.copy()
    for _ in range(n-1): T=np.kron(T,Bin.T)
    alphas=np.array(list(itertools.product(range(q),repeat=n))); deg=alphas.sum(1)
    return N, badidx, T, deg

def nullspace_mod(A,p):
    A=(A%p).astype(np.int64).copy(); m,cols=A.shape; r=0; piv=[]
    for c in range(cols):
        pr=np.nonzero(A[r:,c])[0]
        if len(pr)==0: continue
        i=r+pr[0]
        if i!=r: A[[r,i]]=A[[i,r]]
        inv=pow(int(A[r,c]),p-2,p); A[r]=(A[r]*inv)%p
        nz=np.nonzero(A[:,c])[0]; nz=nz[nz!=r]
        if len(nz): A[nz]=(A[nz]-A[nz,c][:,None]*A[r][None,:])%p
        piv.append(c); r+=1
        if r==m: break
    free=[c for c in range(cols) if c not in piv]
    bs=[]
    for fc in free:
        v=np.zeros(cols,dtype=np.int64); v[fc]=1
        for i,pc in enumerate(piv): v[pc]=(-A[i,fc])%p
        bs.append(v)
    return np.array(bs,dtype=np.int64)

for n in [1,2,3]:
    N,badidx,T,deg=build(n)
    C=np.zeros((len(badidx),N),dtype=np.int64)
    for j,b in enumerate(badidx): C[j,b]=1
    F0=nullspace_mod(C,7)     # rows: basis vectors of F0 (dim x N)
    d0=F0.shape[0]
    Mk=(T[deg<1]@F0.T)%7
    ns=nullspace_mod(Mk,7)
    FF=(ns@F0)%7
    print(f"n={n} N={N} dimF0={d0} dim(F0∩m)={ns.shape[0]} f(0) possible vals in F0∩m: {sorted(set(FF[:,0].tolist()))}",flush=True)
    # also: in F0, is f(0) attainable nonzero? (yes by dim)
    print("   f(0) nonzero possible in F0:", bool(np.any(F0[:,0]!=0)))
    # what about f(0)!=0 and augmentation=0: count via nullspace of combined constraints
