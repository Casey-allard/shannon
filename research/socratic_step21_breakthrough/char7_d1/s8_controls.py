
import numpy as np, itertools, json
q=7
# ---- char-0 circulant min at n=1 via support enumeration ----
z=np.exp(2j*np.pi/7)
def min_circ_support(n, maxk=7):
    A=list(itertools.product(range(7),repeat=n))
    D=[d for d in itertools.product((-1,0,1),repeat=n) if any(d)]
    ED=np.array([[z**((sum(a[j]*d[j] for j in range(n)))%7) for a in A] for d in D])
    for k in range(1,maxk+1):
        hits=[]
        for combo in itertools.combinations(range(1,len(A)),k-1):
            idx=(0,)+combo
            M=ED[:,idx]
            u,s,vh=np.linalg.svd(M)
            if s[-1] < 1e-9*max(s[0],1):
                v=vh[-1].conj()
                if abs(v.sum())>1e-6: hits.append((idx,v))
        print("n",n,"k",k,"hits",len(hits),flush=True)
        if hits: return k,hits[0]
    return None,None
k,h=min_circ_support(1,7)
print("n=1 char-0 circulant min support",k, "vec", h[0] if h else None)

# ---- F11 random circulant ranks at n=2,3 ----
def buildF(p,n):
    N=p**n
    idx=np.arange(N).reshape([p]*n)
    BAD=[tuple(x%p for x in b) for b in itertools.product([-1,0,1],repeat=n) if any(b)]
    badidx=np.array([idx[b] for b in BAD],dtype=np.int64)
    return N,badidx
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
for p in [11]:
  for n in [2,3]:
    N,badidx=buildF(p,n)
    # random f satisfying f(d)=0 on BAD; f[0]=1
    rng=np.random.default_rng(3)
    ranks=[]
    allowed=np.ones(N,dtype=bool); allowed[badidx]=False
    for t in range(8):
        f=np.zeros(N,dtype=np.int64); f[allowed]=rng.integers(0,p,size=allowed.sum()); f[0]=1
        verts=np.array(list(itertools.product(range(p),repeat=n)),dtype=np.int64)
        d=(verts[:,None,:]-verts[None,:,:])%p
        flat=np.ravel_multi_index(d.reshape(-1,n).T,[p]*n)
        M=f[flat].reshape(N,N)
        ranks.append(rank_mod(M,p))
    print("F11 n",n,"random circulant ranks",sorted(ranks),flush=True)
