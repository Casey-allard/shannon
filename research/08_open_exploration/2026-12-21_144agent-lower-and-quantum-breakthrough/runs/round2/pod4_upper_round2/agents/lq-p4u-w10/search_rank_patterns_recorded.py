import itertools, numpy as np, time
rng=np.random.default_rng(12345)
def patterns(d, target):
    out=[]
    for r in itertools.product(range(d+1), repeat=7):
        if sum(r)>=target and all(r[b]+r[(b+1)%7]<=d for b in range(7)):
            out.append(r)
    return out
def polar(A):
    U,s,Vh=np.linalg.svd(A,full_matrices=False)
    return (U@Vh)
def penalty(U):
    # U list of (d,r_b)
    s=0.0
    for b in range(7):
        A=U[b].conj().T@U[(b+1)%7]
        s+=float(np.sum(np.abs(A)**2))
    return s
def descend(r,d,iters=400,eta=0.5,restarts=10,seed=0):
    rr=np.random.default_rng(seed)
    best=1e9; bestU=None
    for t in range(restarts):
        U=[]
        for rb in r:
            if rb==0: U.append(np.zeros((d,0),dtype=complex))
            else:
                Z=rr.normal(size=(d,rb))+1j*rr.normal(size=(d,rb))
                U.append(polar(Z))
        F=penalty(U)
        for it in range(iters):
            G=[]
            for b in range(7):
                if r[b]==0:
                    G.append(np.zeros((d,0),dtype=complex)); continue
                term=np.zeros((d,r[b]),dtype=complex)
                for nb in ((b+1)%7,(b-1)%7):
                    if r[nb]>0:
                        term += U[nb]@(U[nb].conj().T@U[b])
                G.append(term)
            # projected gradient step: U <- polar(U - eta*G), scale eta by 1/max
            gnorm=max(1e-12,max(np.linalg.norm(g) for g in G))
            U2=[]
            for b in range(7):
                if r[b]==0: U2.append(U[b]); continue
                U2.append(polar(U[b]- (eta/gnorm)*G[b]))
            F2=penalty(U2)
            if F2<F: U, F = U2, F2
            else:
                eta*=0.5
                if eta<1e-6: break
            if F<1e-22: break
        if F<best: best=F; bestU=U
        if best<1e-22: break
    return best
for d in (3,4):
    pats=patterns(d,3*d+1)
    print("d",d,"patterns",len(pats),flush=True)
    t0=time.time()
    for r in pats:
        best=descend(r,d,iters=250,restarts=6,seed=42)
        print(r,"best penalty",best, "realized?",best<1e-12,flush=True)
    print("time",time.time()-t0,flush=True)
