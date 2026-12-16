
import numpy as np, itertools
z=np.exp(2j*np.pi/7)
A=list(itertools.product(range(7),repeat=1))
D=[d for d in itertools.product((-1,0,1),repeat=1) if any(d)]
ED=np.array([[z**((a[0]*d[0])%7) for a in A] for d in D])
print("ED shape",ED.shape)
found=None
for k in range(1,8):
    hits=[]
    for S in itertools.combinations(range(7),k):
        M=ED[:,list(S)]
        r=np.linalg.matrix_rank(M,tol=1e-9)
        Ma=np.vstack([M,np.ones((1,k))])
        ra=np.linalg.matrix_rank(Ma,tol=1e-9)
        if ra>r: hits.append(S)
    print("k",k,"hits",len(hits),hits[:5],flush=True)
    if hits and found is None: found=(k,hits[0])
print("n=1 char0 circulant min:",found)

# F11 on group Z7^n
def rank_mod(M,p):
    A=(M%p).astype(np.int64).copy(); n=A.shape[0]; r=0
    for c in range(n):
        piv=np.nonzero(A[r:,c])[0]
        if len(piv)==0: continue
        i=r+piv[0]
        if i!=r: A[[r,i]]=A[[i,r]]
        inv=pow(int(A[r,c]),p-2,p); A[r]=(A[r]*inv)%p
        col=A[:,c].copy(); col[r]=0; nz=np.nonzero(col)[0]
        if len(nz): A[nz]=(A[nz]-col[nz,None]*A[r][None,:])%p
        r+=1
        if r==n: break
    return r
for n in [2,3]:
    N=7**n
    verts=np.array(list(itertools.product(range(7),repeat=n)),dtype=np.int64)
    bad=[tuple(x%7 for x in b) for b in itertools.product([-1,0,1],repeat=n) if any(b)]
    badidx=[np.ravel_multi_index(b,(7,)*n) for b in bad]
    allowed=np.ones(N,dtype=bool); allowed[badidx]=False
    rng=np.random.default_rng(3)
    ranks=[]
    for t in range(6):
        f=np.zeros(N,dtype=np.int64); f[allowed]=rng.integers(0,11,size=allowed.sum()); f[0]=1
        d=(verts[:,None,:]-verts[None,:,:])%7
        flat=np.ravel_multi_index(d.reshape(-1,n).T,[7]*n)
        M=f[flat].reshape(N,N)
        ranks.append(rank_mod(M,11))
    print("F11 on Z7^%d random circulant ranks"%n, sorted(ranks),flush=True)
