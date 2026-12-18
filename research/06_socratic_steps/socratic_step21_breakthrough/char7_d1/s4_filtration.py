
import numpy as np, itertools, time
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
    T=Bin.T.copy()   # T[alpha,d]=C(d,alpha)
    for _ in range(n-1): T=np.kron(T,Bin.T)
    alphas=np.array(list(itertools.product(range(q),repeat=n))); deg=alphas.sum(1)
    return N,badidx,T,deg

def nullspace_mod(A,p):
    A=(A%p).astype(np.int64).copy(); m,cols=A.shape; r=0; piv=[]
    if m==0: return np.eye(cols,dtype=np.int64)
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

def rank_mod(M,p):
    A=(M%p).astype(np.int64).copy(); n=A.shape[0]; r=0
    for c in range(n):
        piv=np.nonzero(A[r:,c])[0]
        if len(piv)==0: continue
        i=r+piv[0]
        if i!=r: A[[r,i]]=A[[i,r]]
        inv=pow(int(A[r,c]),p-2,p); A[r]=(A[r]*inv)%p
        col=A[:,c].copy(); col[r]=0
        nz=np.nonzero(col)[0]
        if len(nz): A[nz]=(A[nz]-col[nz,None]*A[r][None,:])%p
        r+=1
        if r==n: break
    return r

def circ_matrix(f,n):
    verts=np.array(list(itertools.product(range(q),repeat=n)),dtype=np.int64)
    d=(verts[:,None,:]-verts[None,:,:])%q
    flat=np.ravel_multi_index(d.reshape(-1,n).T,[q]*n)
    return f[flat].reshape(q**n,q**n)

rng=np.random.default_rng(7)
for n in [1,2,3]:
    N,badidx,T,deg=build(n)
    C=np.zeros((len(badidx),N),dtype=np.int64)
    for j,b in enumerate(badidx): C[j,b]=1
    F0=nullspace_mod(C,7)
    print(f"=== n={n} N={N} dimF0={F0.shape[0]}",flush=True)
    for k in range(0,7):
        Mk=(T[deg<k]@F0.T)%7
        ns=nullspace_mod(Mk,7)
        if ns.shape[0]==0: 
            print(f"k={k} empty intersection",flush=True); break
        # functional f(0) on subspace
        Fsub=(ns@F0)%7     # rows: basis of F0 ∩ m^k
        f0vals=np.unique(Fsub[:,0])
        print(f"k={k} dim={ns.shape[0]} f(0)vals={f0vals[:8]}",flush=True)
        best=None; t0=time.time()
        for t in range(20):
            co=rng.integers(0,7,size=ns.shape[0])
            if not co.any(): continue
            f=(co@ns@F0)%7
            if f[0]==0: continue
            f=(f*pow(int(f[0]),5,7))%7
            rk=rank_mod(circ_matrix(f,n),7)
            if best is None or rk<best: best=rk
        print(f"   sampled min rank={best} ({time.time()-t0:.1f}s)",flush=True)
