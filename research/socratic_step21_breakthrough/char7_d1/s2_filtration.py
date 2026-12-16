
import numpy as np, itertools, time
q=7
rng=np.random.default_rng(1)

def build(n):
    verts=np.array(list(itertools.product(range(q),repeat=n)),dtype=np.int64)
    N=q**n
    # index map: tuple->flat
    idx=np.arange(N).reshape([q]*n)
    # forbidden differences BAD = {-1,0,1}^n \ {0}
    BAD=[]
    for b in itertools.product([-1,0,1],repeat=n):
        if any(b): BAD.append(tuple(x%q for x in b))
    badidx=np.array([idx[b] for b in BAD],dtype=np.int64)
    return verts, idx, badidx, BAD

def rank_mod(M,p):
    A=(M%p).astype(np.int64).copy()
    n=A.shape[0]; r=0
    for c in range(n):
        piv=np.nonzero(A[r:,c])[0]
        if len(piv)==0: continue
        i=r+piv[0]
        if i!=r: A[[r,i]]=A[[i,r]]
        inv=pow(int(A[r,c]),p-2,p)
        A[r]=(A[r]*inv)%p
        col=A[:,c].copy(); col[r]=0
        nz=np.nonzero(col)[0]
        if len(nz): A[nz]=(A[nz]-col[nz,None]*A[r][None,:])%p
        r+=1
        if r==n: break
    return r

def circ(f,n,idx):
    verts=np.array(list(itertools.product(range(q),repeat=n)),dtype=np.int64)
    d=(verts[:,None,:]-verts[None,:,:])%q
    flat=np.ravel_multi_index(d.reshape(-1,n).T,[q]*n)
    return f[flat].reshape(q**n,q**n)

for n in [2,3]:
    verts, idx, badidx, BAD = build(n)
    N=q**n
    # y-basis transform: T[alpha,d] = prod C(d_i, alpha_i)
    # build for each coordinate the binomial matrix Bin[d,a]=C(d,a) mod 7 (q x q)
    Bin=np.zeros((q,q),dtype=np.int64)
    for d in range(q):
        for a in range(min(d,6)+1):
            c=1
            for t in range(a): c=c*(d-t)//(t+1)
            Bin[d,a]=c%7
    # T = kron of Bin (since alpha multi-index)
    T=Bin
    for _ in range(n-1): T=np.kron(T,Bin)
    # careful: order of kron: T[alpha,d]
    # dim of subspace of f with f(d)=0 for d in BAD:
    # build constraints matrix on f: rows = indicator of bad
    C=np.zeros((len(badidx),N),dtype=np.int64)
    for j,b in enumerate(badidx): C[j,b]=1
    # F0 basis: nullspace of C over F7 -> kernel via rref
    def nullspace_mod(A,p):
        A=A%p; m,cols=A.shape; r=0; piv=[]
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
    F0=nullspace_mod(C,7)
    print('n',n,'N',N,'dim F0',F0.shape[0],flush=True)
    # degrees of y-monomials:
    alphas=np.array(list(itertools.product(range(q),repeat=n)),dtype=np.int64)
    deg=alphas.sum(axis=1)
    # for each k, conditions on f: (T f)[alpha]=0 for deg<k. T maps f -> y-coeffs: (Tf)[alpha]= sum_d T[alpha,d] f[d]
    rows_f0 = T[deg<1]  # etc
    # intersection F0 ∩ {Tf zero on deg<k}: solve on F0 basis coordinates
    # use nullspace of [T_{deg<k} @ F0^T]^T
    for k in range(0,5):
        # matrix M = T_k @ F0.T  (nrows = #monomials deg<k, ncols= dim F0)
        Mk=(T[deg<k] @ F0.T) % 7
        ns=nullspace_mod(Mk,7)
        print('n',n,'k',k,'dim F0∩m^k =',ns.shape[0],flush=True)
        if ns.shape[0]>0:
            # sample random element, compute rank
            best=None
            for t in range(6):
                co=rng.integers(0,7,size=ns.shape[0] if ns.ndim==1 else ns.shape[0])
                if not co.any(): continue
                fcoef=(co@ns)%7
                # map: fcoef (dimF0) -> f = fcoef @ F0
                ff=(fcoef@F0)%7
                if ff[0]==0: continue
                M=circ(ff,n,idx)
                rk=rank_mod(M,7)
                best=rk if best is None else min(best,rk)
            print('n',n,'k',k,'sample rank min',best,flush=True)
