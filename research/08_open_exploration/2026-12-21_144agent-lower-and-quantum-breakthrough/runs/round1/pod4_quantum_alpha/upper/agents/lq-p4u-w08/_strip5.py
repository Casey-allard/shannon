import numpy as np, itertools
rng=np.random.default_rng(1)
def run(d,ranks,iters=800,restarts=6,lr=0.12):
    best=1e9
    n=len(ranks)
    for rr in range(restarts):
        g=np.random.default_rng(rr+100*sum(ranks))
        U=[]
        for r in ranks:
            if r==0: U.append(np.zeros((d,0)))
            else:
                A=g.normal(size=(d,r)); Q,_=np.linalg.qr(A); U.append(Q[:,:r])
        m=[np.zeros_like(x) for x in U]; v=[np.zeros_like(x) for x in U]
        for it in range(iters):
            G=[np.zeros((d,U[b].shape[1])) for b in range(n)]; L=0.0
            for b in range(n):
                c=(b+1)%n; M=U[b].T@U[c]; L+=np.sum(M*M); G[b]+=U[c]@M.T; G[c]+=U[b]@M
            for b in range(n):
                if U[b].shape[1]==0: continue
                gb=G[b]; St=U[b].T@gb; gb=gb-U[b]@(0.5*(St+St.T))
                m[b]=0.9*m[b]+0.1*gb; v[b]=0.999*v[b]+0.001*gb*gb
                mh=m[b]/(1-0.9**(it+1)); vh=v[b]/(1-0.999**(it+1))
                Q,_=np.linalg.qr(U[b]-lr*mh/(np.sqrt(vh)+1e-12)); U[b]=Q[:,:U[b].shape[1]]
            best=min(best,L)
            if best<1e-22: break
        if best<1e-22: break
    return best
print("C5 patterns sum>2d")
for d in [3,4]:
    for r in itertools.product(range(d+1),repeat=5):
        if sum(r)<=2*d: continue
        if sum(r)>2*d+1: continue
        rots=[r[i:]+r[:i] for i in range(5)]
        if r!=min(rots): continue
        L=run(d,r)
        print(d,r,sum(r),"loss %.3e"%L, "FEASIBLE" if L<1e-14 else "")
